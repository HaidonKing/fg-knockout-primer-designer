#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
del-primer engine —— 禾谷镰孢 1F–8R 敲除引物自动化设计   (规则 v1.6)

布局（整基因替换 / split-marker）:
   上游侧翼             基因(整段删除)               下游侧翼
 7F ── 1F ═════> 2R │ [ 5F ──> 6R ] │ 3F ═════> 4R ── 8R
        P1(800-1200)                    P2(800-1200)

v1.6：
  ① 相邻基因软避让与 UTR 深入罚分：涉及邻基因 UTR 越深压力越大（2R/3F 仍硬拒邻基因
     CDS/非 UTR 主体，UTR 仅在无更优位点时按深度递增加权进入）；修复旧版 check_span()
     中 overlaps_utr() 为死代码的 bug。
  ② 新增邻基因效应警告（建议补测邻基因 RT-qPCR 并做目标基因回补实验）。
  ③ 解析 GFF3 全部 reference_id（修复多参考 ID 仅取第一个的 bug）、CDS 与
     transcript_type=lncRNA；支持按转录本忽略 lncRNA 异构体/相邻转录本，并检测
     疑似顺反子/融合注释结构（多参考基因合并 / CDS 不重叠编码转录本 / 同链重叠）。
  ④ 新增 DesignError（继承 RuntimeError）携带结构化失败信息供模式图绘制失败原因。

v1.5：
  ① 支持两套筛选标记盒（HTK 潮霉素 / G418 遗传霉素）：2R、3F 的 5′ 端按所选盒贴
     对应的同源臂。臂只在最后一步接上，不参与选点打分——换盒不改变引物选在哪。
  ② 结果/导出都带盒名，避免拿 HTK 的表去下 G418 的单。

v1.4：
  ① 特异性扫描改为「3′ 末 8 nt 精确种子」——该区本来就要求零错配，
     因此命中判定由启发式变为完备（旧 12-mer 种子会漏掉错配落在种子上的位点）。
  ② check() 重构为 check_span(l, r)，统一用取向坐标 + 左闭右开区间，消除
     "参数名叫 p5 实际传右端" 的歧义。
  ③ 2R/3F 距离改由 d5()/d3() 统一计算（按链方向折算），正负链口径一致。
  ④ 新增 design_many() 与 region_genes()/neighbors()，供命令行与网页共用。

v0.4 规则:
  ① 全基因组基因索引 —— 任何引物都不许落在「本基因以外」的基因体内（硬拒），
     包括落在基因间区、但被相邻基因重叠占用的位置。
  ② GFF3 UTR 解析（five_prime_UTR / three_prime_UTR）作为**软避让区**，
     排序优先级：特异性 > UTR 避让 > Tm/GC 居中 > 二级结构。
  ③ 2R/3F 贴基因外 10–250 bp 放不下时，按 250 → 600 → 1000 逐级放宽并记录。
"""
import sys, os, gzip, re, json, bisect, argparse, traceback

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]

VERSION = "1.7"
GENOME_TAG = "Fusarium_graminearum PH-1 (ASM24013v3, 6 contigs)"
WHEATSCAB_URL = "http://www.wheatscab.com"
NEIGHBOR_WARN = "后续做转化子验证时建议补测邻基因 RT-qPCR 并做目标基因回补实验，以防出现邻基因效应。"


class DesignError(RuntimeError):
    """设计失败异常，附带结构化 fail_info 供失败模式图与报告直接读取。"""
    def __init__(self, msg, info=None):
        super().__init__(msg)
        self.info = info or {}

_here = os.path.dirname(os.path.abspath(__file__))
try:
    import boot
    BACKEND, BACKEND_VER = boot.ENGINE
    primer3 = sys.modules.get("primer3")
    HAVE_P3 = primer3 is not None and getattr(primer3, "calc_tm", None) is not None
except Exception:
    BACKEND, BACKEND_VER, HAVE_P3, primer3 = "pure", "thermo.py", False, None
if not HAVE_P3:
    import thermo as _th

# 后端来源（primer3 / pylibs / wheel / pure）与「模型」是两回事：
# 同一个 primer3 2.4.0 可能来自系统安装、pylibs/ 或 wheels/ 解压，选点结果相同，
# 所以对外的「后端」一律归一成模型名，只有排查问题时才看来源。
BACKEND_MODEL = "primer3" if BACKEND in ("primer3", "pylibs", "wheel") else "thermo"

_O = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50, temp_c=37)
# 热力学结果缓存：键含方向性，但二聚体把 (a,b) 排序后共用一条；总量设上限防止长跑膨胀
from collections import OrderedDict
_cache = OrderedDict()
_CACHE_MAX = 300000

def _c(fn, key, *a):
    k = (key,) + tuple(a)
    v = _cache.get(k)
    if v is None:
        v = fn(*a)
        _cache[k] = v
        if len(_cache) > _CACHE_MAX:
            _cache.popitem(last=False)
    return v

def tm(s):
    return _c((lambda x: primer3.calc_tm(x, mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50)) if HAVE_P3
              else (lambda x: _th.tm(x)), "tm", s)
def dhairpin(s):
    return _c((lambda x: primer3.calc_hairpin(x, **_O).dg/1000.0) if HAVE_P3
              else (lambda x: _th.hairpin(x)[0]), "hp", s)
def dhomodim(s):
    return _c((lambda x: primer3.calc_homodimer(x, **_O).dg/1000.0) if HAVE_P3
              else (lambda x: _th.homodimer(x)[0]), "hd", s)
def dhetero(a, b):
    # 二聚体与两条序列的先后无关，排序后共用缓存条目
    x, y = (a, b) if a <= b else (b, a)
    return _c((lambda u, v: primer3.calc_heterodimer(u, v, **_O).dg/1000.0) if HAVE_P3
              else (lambda u, v: _th.heterodimer(u, v)[0]), "he", x, y)
def thetero(a, b):
    x, y = (a, b) if a <= b else (b, a)
    return _c((lambda u, v: primer3.calc_heterodimer(u, v, **_O).tm) if HAVE_P3
              else (lambda u, v: _th.heterodimer(u, v)[1]), "hte", x, y)

# ---------------- 数据 ----------------
def load_genome(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
            if line[0] == ">":
                if name: seqs[name] = "".join(buf)
                name = line[1:].split()[0]; buf = []
            else: buf.append(line)
    if name: seqs[name] = "".join(buf)
    return {k: v.upper() for k, v in seqs.items()}

def _merge_intervals(ivs):
    if not ivs:
        return []
    arr = sorted((int(s), int(e)) for s, e in ivs if e >= s)
    merged = [list(arr[0])]
    for s, e in arr[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def load_gff(path):
    """返回 genes: gid -> {seqid,start,end,strand,tx,tx_info,exon_sets,alias,utr,cds,
    has_lnc,all_lnc,lnc_txs,ref_groups}"""
    op = gzip.open if path.endswith(".gz") else open
    genes, tx = {}, {}
    utr_tx = {}
    cds_tx = {}
    with op(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#": continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9: continue
            a = f[8]; ft = f[2]
            if ft == "mRNA":
                g = re.search(r"(?:^|;)gene_id=([^;]+)", a)
                i = re.search(r"(?:^|;)ID=([^;]+)", a)
                if not (g and i): continue
                gid, tid = g.group(1).strip(), i.group(1).strip()
                s, e, st = int(f[3]), int(f[4]), f[6]
                tt_m = re.search(r"transcript_type=([^;]+)", a)
                ttype = tt_m.group(1).strip() if tt_m else ""
                # 修复 v1.5 及以前只抓第一个 reference_id 的 bug：同一 mRNA 常有多个 FGSG/FGRAMPH1/FGRRES
                refs = [r.strip() for r in re.findall(r"reference_id=([^;]+)", a) if r.strip()]
                G = genes.setdefault(gid, dict(seqid=f[0], start=10**12, end=0,
                                               strand=st, tx=[], tx_info={}, alias=[],
                                               utr=[], cds=[], ref_groups={}))
                G["start"] = min(G["start"], s); G["end"] = max(G["end"], e)
                for r in refs:
                    if r not in G["alias"]:
                        G["alias"].append(r)
                    for pfx in ("FGSG_", "FGRAMPH1_", "FGRRES_"):
                        if r.startswith(pfx):
                            grp = G["ref_groups"].setdefault(pfx, [])
                            if r not in grp:
                                grp.append(r)
                G["tx"].append(tid)
                tx[tid] = dict(gene=gid, start=s, end=e, strand=st, ttype=ttype,
                               refs=refs, exons=[], cds=[], utr=[])
            elif ft == "exon":
                p = re.search(r"Parent=([^;]+)", a)
                if p:
                    iv = (int(f[3]), int(f[4]))
                    for t in p.group(1).split(","):
                        t = t.strip()
                        if t in tx: tx[t]["exons"].append(iv)
            elif ft == "CDS":
                p = re.search(r"Parent=([^;]+)", a)
                if p:
                    iv = (int(f[3]), int(f[4]))
                    for t in p.group(1).split(","):
                        t = t.strip()
                        cds_tx.setdefault(t, []).append(iv)
            elif ft in ("five_prime_UTR", "three_prime_UTR"):
                p = re.search(r"Parent=([^;]+)", a)
                if p:
                    iv = (int(f[3]), int(f[4]))
                    for t in p.group(1).split(","):
                        t = t.strip()
                        utr_tx.setdefault(t, []).append(iv)
    for t, d in tx.items():
        d["exons"].sort()
        d["cds"] = _merge_intervals(cds_tx.get(t, []))
        d["utr"] = _merge_intervals(utr_tx.get(t, []))
    for gid, G in genes.items():
        G["tx_info"] = {t: tx[t] for t in G["tx"] if t in tx}
        G["exon_sets"] = [tx[t]["exons"] for t in G["tx"] if t in tx]
        us, cs = [], []
        lnc_txs = []
        for t in G["tx"]:
            if t not in tx: continue
            us.extend(tx[t]["utr"])
            cs.extend(tx[t]["cds"])
            if tx[t]["ttype"].lower() == "lncrna":
                lnc_txs.append(t)
        G["utr"] = _merge_intervals(us)
        G["cds"] = _merge_intervals(cs)
        G["lnc_txs"] = lnc_txs
        G["has_lnc"] = bool(lnc_txs)
        G["all_lnc"] = bool(G["tx"]) and len(lnc_txs) == len(G["tx"])
        for pfx in list(G["ref_groups"]):
            G["ref_groups"][pfx].sort()
    return genes


def _effective_gene(G, ignore_tx=None):
    """按 ignore_tx 过滤掉被忽略的转录本，返回不修改全局数据的有效基因视图；
    若该基因的全部转录本都被忽略，返回 None。"""
    if not G:
        return None
    if not ignore_tx:
        return G
    tx_info = G.get("tx_info") or {}
    if not any(t in ignore_tx for t in G.get("tx", [])):
        return G
    kept = [t for t in G.get("tx", []) if t not in ignore_tx and t in tx_info]
    if not kept:
        return None
    us, cs, es = [], [], []
    s_min, e_max = 10**12, 0
    lnc_txs = []
    for t in kept:
        info = tx_info[t]
        s_min = min(s_min, info["start"])
        e_max = max(e_max, info["end"])
        es.append(info["exons"])
        us.extend(info["utr"])
        cs.extend(info["cds"])
        if info["ttype"].lower() == "lncrna":
            lnc_txs.append(t)
    return dict(G, start=s_min, end=e_max, tx=kept, exon_sets=es,
                utr=_merge_intervals(us), cds=_merge_intervals(cs),
                lnc_txs=lnc_txs, has_lnc=bool(lnc_txs),
                all_lnc=bool(kept) and len(lnc_txs) == len(kept))


def resolve_ignore(raw_ignore, genes):
    """把用户输入的转录本 ID 或基因 ID（列表/字符串）解析成全局转录本 ID 集合。
    返回 (ignore_tx_set, unknown_list)。"""
    if not raw_ignore:
        return set(), []
    if isinstance(raw_ignore, str):
        tokens = [x.strip() for x in re.split(r"[\s,;，；]+", raw_ignore) if x.strip()]
    else:
        tokens = [str(x).strip() for x in raw_ignore if str(x).strip()]
    tx_lookup = {}
    for gid, G in genes.items():
        for t in G.get("tx", []):
            tx_lookup[t.upper()] = t
    out, unknown = set(), []
    for tok in tokens:
        up = tok.upper()
        if up in tx_lookup:
            out.add(tx_lookup[up])
            continue
        g = resolve(tok, genes)
        if g and genes[g].get("tx"):
            out.update(genes[g]["tx"])
        else:
            unknown.append(tok)
    return out, unknown

# ---------------- 全基因组区间索引 ----------------
_GENES = {}
_IDX = {"gene": {}, "utr": {}}
_ST = {"gene": {}, "utr": {}}
_ML = {"gene": {}, "utr": {}}

def set_index(genes):
    from collections import defaultdict
    _GENES.clear(); _GENES.update(genes)
    gi, ui = defaultdict(list), defaultdict(list)
    for gid, G in genes.items():
        gi[G["seqid"]].append((G["start"], G["end"], gid))
        for s, e in G.get("utr", []):
            ui[G["seqid"]].append((s, e, gid))
    for d in (gi, ui):
        for k in list(d): d[k].sort()
    for name, d in (("gene", gi), ("utr", ui)):
        _IDX[name] = dict(d)
        _ST[name] = {k: [x[0] for x in v] for k, v in d.items()}
        _ML[name] = {k: max(x[1]-x[0] for x in v) for k, v in d.items()}
    return {"genes": sum(len(v) for v in gi.values()),
            "utr_feats": sum(len(v) for v in ui.values()),
            "chroms": len(gi)}

def hits(kind, chrom, s, e, exclude=None):
    arr = _IDX[kind].get(chrom)
    if not arr: return []
    st = _ST[kind][chrom]; ml = _ML[kind][chrom]
    out = []; k = bisect.bisect_right(st, e) - 1
    while k >= 0 and arr[k][0] >= s - ml:
        if arr[k][1] >= s:
            if arr[k][2] != exclude:
                out.append(arr[k])
        k -= 1
    return out

def _utr_depth_in_gene(G_other, s, e):
    """计算 [s, e] 落在相邻基因 UTR 的重叠碱基数与伸入深度。
    返回 (utr_bp, max_depth, corresponding_utr_len)。
    深度从 UTR 靠近基因外边界的一侧算起——越往 CDS/基因内部深入，破坏越大。"""
    gs, ge = G_other["start"], G_other["end"]
    tot, max_d, max_len = 0, 0, 0
    for us, ue in G_other.get("utr", []):
        if ue < s or us > e:
            continue
        ov = min(e, ue) - max(s, us) + 1
        tot += ov
        # 判断哪一侧是该 UTR 的外端（更靠近基因边界）
        if abs(us - gs) <= abs(ge - ue):
            depth = min(e, ue) - us + 1
        else:
            depth = ue - max(s, us) + 1
        if depth > max_d:
            max_d = depth
            max_len = ue - us + 1
    return tot, max_d, max_len


def _iv_overlap_bp(ivs, s, e):
    tot = 0
    for x, y in ivs:
        if y >= s and x <= e:
            tot += min(e, y) - max(s, x) + 1
    return tot


def adj_overlaps(chrom, s, e, me, ignore_tx=None):
    """返回 [s, e] 重叠的全部有效相邻基因详情列表（忽略 ignore_tx）。
    按严重度排序：非 UTR 主体重叠优先，其次 UTR 深入最深者。"""
    out = []
    seen = set()
    for _, _, gid in hits("gene", chrom, s, e, exclude=me):
        if gid == me or gid in seen:
            continue
        seen.add(gid)
        G = _effective_gene(_GENES.get(gid), ignore_tx)
        if not G or e < G["start"] or s > G["end"]:
            continue
        ov_bp = min(e, G["end"]) - max(s, G["start"]) + 1
        cds_bp = _iv_overlap_bp(G.get("cds", []), s, e)
        utr_bp, utr_depth, utr_len = _utr_depth_in_gene(G, s, e)
        # 计算是否有任何落在 [s, e] 内的碱基不在 UTR 中（即压到 CDS / 非 UTR 外显子 / 内含子）
        non_utr_bp = max(0, ov_bp - utr_bp)
        ex_hit = any(y >= s and x <= e for es in G.get("exon_sets", []) for x, y in es)
        if cds_bp > 0:
            kind = "CDS"
        elif ex_hit and non_utr_bp > 0:
            kind = "exon"
        elif utr_bp > 0 and non_utr_bp == 0:
            kind = "UTR"
        elif ex_hit:
            kind = "exon"
        else:
            kind = "intron"
        out.append(dict(gene=gid, kind=kind, ov_bp=ov_bp, cds_bp=cds_bp,
                        utr_bp=utr_bp, utr_depth=utr_depth, utr_len=utr_len,
                        non_utr_bp=non_utr_bp, is_lnc=bool(G.get("all_lnc"))))
    out.sort(key=lambda d: (0 if d["non_utr_bp"] > 0 else 1, -d["utr_depth"], -d["ov_bp"]))
    return out


def overlaps_other_gene(chrom, s, e, me, ignore_tx=None):
    ovs = adj_overlaps(chrom, s, e, me, ignore_tx=ignore_tx)
    return ovs[0]["gene"] if ovs else None


def other_gene_detail(chrom, s, e, me, ignore_tx=None):
    """返回 (基因号, 'CDS'|'exon'|'UTR'|'intron')，无重叠返回 (None, '')"""
    ovs = adj_overlaps(chrom, s, e, me, ignore_tx=ignore_tx)
    if not ovs:
        return (None, "")
    return (ovs[0]["gene"], ovs[0]["kind"])


def self_zone(chrom, s, e, me, target_gene=None):
    """引物落在目标基因自身何处：'exon'|'UTR'|'intron'|'outside'；整条落在同一区间才算"""
    G = target_gene or _GENES.get(me)
    if not G: return "outside"
    if s < G["start"] or e > G["end"]: return "outside"
    for es in G.get("exon_sets", []):
        for x, y in es:
            if x <= s and e <= y: return "exon"
    for x, y in G.get("utr", []):
        if x <= s and e <= y: return "UTR"
    return "intron"


def overlaps_utr(chrom, s, e, me, ignore_tx=None):
    for ov in adj_overlaps(chrom, s, e, me, ignore_tx=ignore_tx):
        if ov["utr_bp"] > 0:
            return True
    return False

# ---------------- 坐标 ----------------
def oriented(genome, G, up=4000, dn=4000):
    ch = genome[G["seqid"]]; s, e = G["start"], G["end"]
    a = max(0, s-1-up); b = min(len(ch), e+dn)
    sub = ch[a:b]
    if G["strand"] == "-":
        sub = rc(sub); gstart = b-e; gend = b-s+1
    else:
        gstart = s-1-a; gend = e-a
    return sub, gstart, gend, a, b

def gpos(p, a, b, strand):
    return (a+1+p) if strand == "+" else (b-p)

# ---------------- 参数 ----------------
CFG = dict(
    len=(19, 23), gc=(45.0, 60.0), tm=(58.0, 62.0), tm_target=60.0, gc_target=52.0,
    poly=5,
    margin_max=250, margin_tiers=(250, 600, 1000),
    p1=(800, 1200), p2=(800, 1200), p56=(400, 900),
    gap7=(200, 800), gap8=(200, 800),
    insert_len=1400,
    w_hairpin=6.0, w_homodimer=2.0, w_tm=3.0, w_gc=0.3, p_end_gc=4.0,
    p_utr=8.0, p_utr_frac=12.0, p_utr_depth=0.05, p_utr_cap=50.0,
    p_other=60.0, p_inside=1.5, inside_max=500,
    neighbor_warn_gap=500,
    top_k=40, top_k_pair=90, pool_mult=3,
    spec_tries=10,
    # 筛选标记盒的同源臂：(2R 5′ 端, 3F 5′ 端)。2R/3F 合成时直接带上，
    # 与 marker 盒两端的重叠区配对，用于融合 PCR 拼出 split-marker 片段。
    # 加第三种盒（NAT / bar）只要在这里加一行，UI 与导出会自动跟着多一个选项。
    markers={
        "HTK":  ("TTGACCTCCACTAGCTCCAGCCAAGCC", "CGTCCGCAATGTGTTATTAAGTCGAC"),
        "G418": ("CAGATACGGCAGAGAAATCGCAACCTC", "GTTTAGATTCCAAGTGTCTACTGCTGGC"),
    },
    marker="HTK")

MARKER_LABEL = {"HTK": "潮霉素", "G418": "遗传霉素"}


def marker_tails(cfg, marker):
    """取某个标记盒的两条同源臂；不认识的盒名直接报错，绝不悄悄退回默认值。"""
    m = (cfg.get("markers") or {})
    if marker not in m:
        raise ValueError("未知的筛选标记盒：%r（可选：%s）" % (marker, " / ".join(m) or "无"))
    t = m[marker]
    if not (isinstance(t, (list, tuple)) and len(t) == 2):
        raise ValueError("标记盒 %s 的臂配置应为 (2R 臂, 3F 臂) 两条序列" % marker)
    return str(t[0]).upper(), str(t[1]).upper()

def poly_ok(s, cfg):
    for b in "ATGC":
        if re.search(b + "{%d,}" % cfg["poly"], s): return False
    for u in (1, 2, 3):
        if len(s) % u == 0 and s == s[:u] * (len(s)//u): return False
    return True

def mk5(seq, p5, L, forward, struct=True):
    if forward:
        p0 = p5; site = seq[p0:p0+L]
        if len(site) < L: return None
        s = site
    else:
        p0 = p5-L+1
        if p0 < 0: return None
        site = seq[p0:p5+1]
        if len(site) < L: return None
        s = rc(site)
    if "N" in s: return None
    # p0 = 取向坐标左端，p1 = 右端；下游一律用 [p0, p1] 这对语义，避免 p5 的含义歧义
    return dict(seq=s, p5=p5, p0=p0, p1=p0+L-1, L=L, forward=forward,
                gc=100.0*(s.count("G")+s.count("C"))/len(s), tm=tm(s))

def cheap_score(c, cfg):
    s = c["seq"]
    p = abs(c["tm"]-cfg["tm_target"])*cfg["w_tm"] + abs(c["gc"]-cfg["gc_target"])*cfg["w_gc"]
    p += c.get("upen", 0.0)
    if s[-1] in "GC": p += cfg["p_end_gc"]
    if sum(ch in "GC" for ch in s[-5:]) >= 4: p += cfg["p_end_gc"]*2
    if re.search(r"(.)\1\1", s): p += 1.0
    return p

def one_score(c, cfg):
    p = cheap_score(c, cfg)
    p += max(0.0, -c["hp"]-1.0)*cfg["w_hairpin"]
    p += max(0.0, -c["hd"]-2.0)*cfg["w_homodimer"]
    return p

def three_prime_run(a, b):
    for k in range(min(len(a), len(b)), 1, -1):
        if a[-k:] == rc(b[-k:]): return k
    return 0

def pool(seq, p5_lo, p5_hi, forward, cfg, keep=None, check=None):
    out = []
    lo = max(0, int(p5_lo)); hi = min(len(seq)-1, int(p5_hi))
    if hi < lo: return []
    for L in range(cfg["len"][0], cfg["len"][1]+1):
        for p5 in range(lo, hi+1):
            c = mk5(seq, p5, L, forward, struct=False)
            if not c: continue
            if not (cfg["gc"][0] <= c["gc"] <= cfg["gc"][1]): continue
            if not (cfg["tm"][0] <= c["tm"] <= cfg["tm"][1]): continue
            if not poly_ok(c["seq"], cfg): continue
            if check:
                rej, pen, info = check(c["p0"], c["p1"])
                if rej: continue
                c["upen"] = pen
                c["zone"] = info
            c["sc"] = cheap_score(c, cfg)
            out.append(c)
    out.sort(key=lambda x: x["sc"])
    if keep: out = out[:keep*cfg["pool_mult"]]
    for c in out:
        c["hp"] = dhairpin(c["seq"]); c["hd"] = dhomodim(c["seq"])
        c["sc"] = one_score(c, cfg)
    out.sort(key=lambda x: x["sc"])
    return out[:keep] if keep else out

def amp(a, b):
    return b["p0"] - a["p0"] + 1

def pair_penalty(a, b, cfg):
    pen = a["sc"] + b["sc"]
    h = dhetero(a["seq"], b["seq"])
    pen += 2.5*max(0.0, -h-4.0)
    if three_prime_run(a["seq"], b["seq"]) >= 4: pen += 30.0
    return pen, h

# ---------------- 特异性 ----------------
_RCTAB = str.maketrans("ACGT", "TGCA")
def rcseq(s):
    return s[::-1].translate(_RCTAB)

# 3′ 末 8 nt 本就是「必须零错配」的区域，用它做种子可以**完整**枚举所有合格命中；
# 旧实现用 3′ 末 12 nt 做种子，会漏掉错配恰好落在第 9–12 位的位点。
_EDGE = 8
_spec_cache = {}

def _scan_plus(seq, g, max_mm):
    """在一条正链序列 g 上找 seq 的全部 ≤max_mm 错配命中，返回 [(1-based 起点, 错配数)]"""
    L = len(seq); st = seq[L - _EDGE:]
    out = []
    i = g.find(st)
    while i >= 0:
        w = i - (L - _EDGE)
        if w >= 0 and w + L <= len(g):
            win = g[w:w + L]
            mm = 0
            for a, b in zip(win, seq):
                if a != b:
                    mm += 1
                    if mm > max_mm:
                        break
            if mm <= max_mm:
                out.append((w + 1, mm))
        i = g.find(st, i + 1)
    return out

def specificity(seq, genome, seed=None, max_mm=2, edge=_EDGE):
    """两条链都搜：引物只与其互补链配对，只搜正链会漏掉全部反向引物。
    返回 [(染色体, 1-based 起点, 错配数), ...]，按位置排序。"""
    key = (seq, max_mm)
    v = _spec_cache.get(key)
    if v is not None:
        return v
    best = {}
    r = rcseq(seq)
    for chrom, g in genome.items():
        for hits_ in (_scan_plus(seq, g, max_mm), _scan_plus(r, g, max_mm)):
            for pos, mm in hits_:
                k = (chrom, pos)
                if k not in best or mm < best[k]:
                    best[k] = mm
    out = sorted((c, p, m) for (c, p), m in best.items())
    if len(_spec_cache) > 5000:
        _spec_cache.clear()
    _spec_cache[key] = out
    return out

def spec_count(seq, genome):
    return len(specificity(seq, genome))

def pick_specific(cands, genome, cfg, me=None):
    """特异性优先：取命中数最少者；同分取评分高者"""
    if not cands: return None, 99
    best, bestn = None, 99
    for c in cands[:cfg["spec_tries"]]:
        n = spec_count(c["seq"], genome)
        c["spec"] = n
        if n < bestn:
            best, bestn = c, n
        if n <= 1: break
    if best is not None and "spec" not in best: best["spec"] = bestn
    return best, bestn

def load_all(here=None):
    here = here or _here
    cfg = dict(CFG)
    p = os.path.join(here, "config.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8-sig") as fh:
            cfg.update({k: v for k, v in json.load(fh).items() if k in CFG})
    genome = load_genome(os.path.join(here, "data", "genome.fa.gz"))
    genes = load_gff(os.path.join(here, "data", "ann.gff3.gz"))
    cfg["_index"] = set_index(genes)
    return cfg, genome, genes

def resolve(gid, genes):
    g = gid.strip().replace(" ", "")
    if g in genes: return g
    g2 = re.sub(r"T\d+$", "", g)
    if g2 in genes: return g2
    up = g.upper(); up2 = g2.upper()
    for k, G in genes.items():
        if k.upper() == up or k.upper() == up2: return k
        for al in G.get("alias", []):
            if al.upper() == up: return k
    return None

# ---------------- 区域基因（模式图 / 邻居查询） ----------------
def region_genes(chrom, lo, hi):
    """返回与 [lo,hi] 有重叠的全部基因 [(gid, start, end, strand), ...]"""
    arr = _IDX["gene"].get(chrom)
    if not arr: return []
    st = _ST["gene"][chrom]; ml = _ML["gene"][chrom]
    out = []; k = bisect.bisect_right(st, hi) - 1
    while k >= 0 and arr[k][0] >= lo - ml:
        if arr[k][1] >= lo:
            gid = arr[k][2]
            G = _GENES.get(gid)
            out.append((gid, arr[k][0], arr[k][1], G["strand"] if G else "."))
        k -= 1
    return out

def neighbors(chrom, start, end, me, window=5000, ignore_tx=None, target_gene=None):
    """模式图用：返回 [start-window, end+window] 内的全部基因，按坐标排序。
    每项含 me 标记、gap（重叠时为负）、is_lnc/has_lnc、utr 区间以及 ignored 标记。"""
    lo, hi = max(1, start - window), end + window
    out = []
    for (gid, s, e, strand) in region_genes(chrom, lo, hi):
        raw_G = _GENES.get(gid)
        if gid == me:
            eff = target_gene or _effective_gene(raw_G, ignore_tx) or raw_G
            s, e = eff["start"], eff["end"]
            ignored = False
            gap = 0
        else:
            eff = _effective_gene(raw_G, ignore_tx)
            ignored = eff is None
            if eff is not None:
                s, e = eff["start"], eff["end"]
            if e < start:
                gap = start - e - 1
            elif s > end:
                gap = s - end - 1
            else:
                gap = -min(end, e) + max(start, s) - 1   # 负值 = 与目标基因重叠的 bp 数
        ignored_txs = [t for t in (raw_G or {}).get("tx", []) if ignore_tx and t in ignore_tx]
        use_G = eff or raw_G or {}
        out.append(dict(
            gene=gid, start=s, end=e, strand=strand, gap=gap, me=(gid == me),
            is_lnc=bool(use_G.get("all_lnc")), has_lnc=bool(use_G.get("has_lnc")),
            lnc_txs=list((raw_G or {}).get("lnc_txs", [])),
            tx_count=len((raw_G or {}).get("tx", [])),
            utr=[[us, ue] for us, ue in use_G.get("utr", []) if ue >= lo and us <= hi],
            ignored=ignored, ignored_txs=ignored_txs,
        ))
    out.sort(key=lambda x: (x["start"], x["end"]))
    return out[:40]


def polycistron_info(gid, G, neighbors_list=None):
    """检测疑似顺反子 / 多基因融合注释结构，返回简洁结构化结果。"""
    reasons = []
    # 1) 单一 FG 基因合并了多个同命名空间参考基因（FGSG_/FGRAMPH1_/FGRRES_）
    ref_groups = G.get("ref_groups") or {}
    merged = []
    for pfx in ("FGSG_", "FGRAMPH1_", "FGRRES_"):
        ids = ref_groups.get(pfx, [])
        if len(ids) > 1:
            merged.append("、".join(ids))
            break
    if merged:
        reasons.append("合并了多个参考基因（%s）" % merged[0])

    # 2) 非 lncRNA 编码转录本存在 CDS 完全不重叠的组合
    tx_info = G.get("tx_info") or {}
    coding = []
    for t in G.get("tx", []):
        info = tx_info.get(t)
        if not info or info.get("ttype", "").lower() == "lncrna":
            continue
        cds = info.get("cds") or []
        if cds:
            coding.append((cds[0][0], cds[-1][1], t))
    if len(coding) >= 2:
        coding.sort()
        max_e, prev_t = coding[0][1], coding[0][2]
        for cs, ce, t in coding[1:]:
            if cs > max_e:
                reasons.append("包含 CDS 不重叠的编码转录本（%s 与 %s）" % (prev_t, t))
                break
            if ce > max_e:
                max_e, prev_t = ce, t

    # 3) 与相邻非纯 lncRNA 基因同链重叠（排除已被忽略的邻基因）
    same_ov = []
    for n in (neighbors_list or []):
        if n.get("me") or n.get("ignored") or n.get("is_lnc"):
            continue
        if n.get("gap", 0) < 0 and n.get("strand") == G.get("strand"):
            same_ov.append((n["gene"], -n["gap"]))
    if same_ov:
        desc = "、".join("%s（重叠 %d bp）" % (g, bp) for g, bp in same_ov[:2])
        reasons.append("与同链邻基因 %s 重叠，可能存在共转录/顺反子" % desc)

    summary = ""
    if reasons:
        summary = "疑似顺反子/融合结构：" + "；".join(reasons) + "。"
    return dict(has_poly=bool(reasons), reasons=reasons, summary=summary)


def lnc_info_for_gene(gid, G, neighbors_list=None, ignore_tx=None):
    """汇总目标基因自身与相邻区域的 lncRNA 标记转录本，用于弹窗与报告。"""
    tx_info = G.get("tx_info") or {}
    ignore_tx = ignore_tx or set()
    coding_txs = [tx_info[t] for t in G.get("tx", [])
                  if t in tx_info and tx_info[t]["ttype"].lower() != "lncrna"]
    c_start = min((x["start"] for x in coding_txs), default=None)
    c_end = max((x["end"] for x in coding_txs), default=None)
    self_lnc = []
    for t in G.get("lnc_txs", []):
        info = tx_info.get(t)
        if not info:
            continue
        ext = 0
        if c_start is not None and c_end is not None:
            ext = max(0, c_start - info["start"]) + max(0, info["end"] - c_end)
        self_lnc.append(dict(
            gene=gid, tx=t, start=info["start"], end=info["end"],
            strand=info["strand"], extends_bp=ext,
            all_lnc=bool(G.get("all_lnc")), ignored=(t in ignore_tx)))

    adj_lnc = []
    for n in (neighbors_list or []):
        if n.get("me") or not n.get("lnc_txs"):
            continue
        ng = _GENES.get(n["gene"])
        if not ng:
            continue
        for t in n["lnc_txs"]:
            info = (ng.get("tx_info") or {}).get(t)
            if not info:
                continue
            s, e = info["start"], info["end"]
            if e < G["start"]:
                gap = G["start"] - e - 1
                rel = ("上游 %d bp" if G["strand"] == "+" else "下游 %d bp") % gap
            elif s > G["end"]:
                gap = s - G["end"] - 1
                rel = ("下游 %d bp" if G["strand"] == "+" else "上游 %d bp") % gap
            else:
                ov = min(G["end"], e) - max(G["start"], s) + 1
                gap = -ov
                rel = "重叠 %d bp" % ov
            if gap > 1500:
                continue
            adj_lnc.append(dict(
                gene=n["gene"], tx=t, start=s, end=e, strand=info["strand"],
                gap=gap, relation=rel, is_lnc_gene=bool(ng.get("all_lnc")),
                ignored=(t in ignore_tx)))
    adj_lnc.sort(key=lambda x: x["gap"])
    return dict(
        gene=gid, has_self=bool(self_lnc), has_adj=bool(adj_lnc),
        all_lnc=bool(G.get("all_lnc")),
        self_lnc=self_lnc, adj_lnc=adj_lnc, url=WHEATSCAB_URL)


def inspect_lnc(genes, gids, ignore_tx=None, window=1500):
    """检查一批输入基因中是否存在未忽略的 lncRNA 异构体/相邻转录本，供前端弹窗。"""
    ignore_set, _ = resolve_ignore(ignore_tx, genes)
    out = []
    for raw in gids:
        g = resolve(raw, genes)
        if not g:
            continue
        G = genes[g]
        nb = neighbors(G["seqid"], G["start"], G["end"], g, window=max(window, 2000))
        info = lnc_info_for_gene(g, G, nb, ignore_tx=ignore_set)
        un_self = [x for x in info["self_lnc"] if not x["ignored"]]
        un_adj = [x for x in info["adj_lnc"] if not x["ignored"]]
        if un_self or un_adj:
            out.append(info)
    return out


def meta(cfg=None):
    """导出与页面 footer 共用的元信息（写论文方法部分 / 报问题时要对得上）"""
    import datetime
    c = cfg or CFG
    warn = ""
    if BACKEND_MODEL != "primer3":
        warn = ("当前用的是纯 Python 热力学模型（primer3 未加载成功）：Tm/二级结构为近似口径，"
                "选点结果与 primer3 版本可能不同。要与他人结果一致，请用成品包自带的运行时。")
    return dict(version=VERSION, backend=BACKEND_MODEL, source=BACKEND,
                backend_ver=BACKEND_VER, warn=warn, wheatscab_url=WHEATSCAB_URL,
                rules="len %d-%d / GC %.0f-%.0f%% / Tm %.0f-%.0f℃ / 2R-3F %d-%d bp / 邻基因UTR深入软避让" % (
                    c["len"][0], c["len"][1], c["gc"][0], c["gc"][1],
                    c["tm"][0], c["tm"][1], c["p1"][0], c["p1"][1]),
                date=datetime.date.today().isoformat(), genome=GENOME_TAG)


def design_many(genome, genes, cfg, gids, marker=None, ignore_tx=None):
    """批量设计：遍历 → 解析 → 设计 → 告警 → 表格行。
    返回 (results, misses)：results 与输入顺序一一对应，未找到的基因以 miss=True 的
    失败项占位；设计失败的项也会附带 neighbors / poly_info / lnc_info / fail_info，
    供失败模式图与简洁报告直接渲染。"""
    marker = marker or cfg.get("marker") or "HTK"
    marker_tails(cfg, marker)          # 先校验，别等设计完才发现盒名写错
    ignore_set, unknown_ign = resolve_ignore(ignore_tx, genes)
    results, misses = [], []
    for raw in gids:
        g = resolve(raw, genes)
        if not g:
            d = dict(gene=raw.strip(), miss=True, failed=True,
                     error="未找到基因 %s（请检查编号，或改用 FGSG_ 编号）" % raw.strip())
            results.append(d); misses.append(d); continue
        G = genes[g]
        raw_nb = neighbors(G["seqid"], G["start"], G["end"], g, window=5000, ignore_tx=ignore_set)
        lnc_i = lnc_info_for_gene(g, G, raw_nb, ignore_tx=ignore_set)
        eff_G = _effective_gene(G, ignore_set)
        poly_i = polycistron_info(g, eff_G or G, raw_nb)
        rel_ign = sorted(t for t in ignore_set if any(
            t in ((_GENES.get(n["gene"]) or {}).get("tx") or []) for n in raw_nb))
        base = dict(gene=g, seqid=G["seqid"], start=(eff_G or G)["start"],
                    end=(eff_G or G)["end"], strand=G["strand"],
                    gene_len=(eff_G or G)["end"] - (eff_G or G)["start"] + 1,
                    neighbors=raw_nb, poly_info=poly_i, lnc_info=lnc_i,
                    ignored_tx=rel_ign, unknown_ignore=unknown_ign, marker=marker)
        if eff_G is None:
            msg = "目标基因 %s 的全部转录本均被忽略，无法设计；请取消忽略后重试。" % g
            results.append(dict(base, failed=True, error=msg,
                                fail_info=dict(stage="all_ignored", overlaps=[], lnc_blockers=[])))
            continue
        try:
            R = design(genome, eff_G, cfg, gid=g, marker=marker, ignore_tx=ignore_set)
        except DesignError as e:
            results.append(dict(base, failed=True, error=str(e), fail_info=e.info)); continue
        except RuntimeError as e:
            results.append(dict(base, failed=True, error=str(e),
                                fail_info=dict(stage="other", overlaps=[], lnc_blockers=[]))); continue
        except Exception:
            results.append(dict(base, failed=True,
                                error="内部错误：\n" + traceback.format_exc()[-600:],
                                fail_info=dict(stage="error", overlaps=[], lnc_blockers=[]))); continue
        R["poly_info"] = polycistron_info(g, eff_G, R["neighbors"])
        R["lnc_info"] = lnc_i
        R["ignored_tx"] = rel_ign
        R["unknown_ignore"] = unknown_ign
        R["warnings"] = warnings_of(R, cfg)
        R["rows"] = rows(R)
        results.append(R)
    return results, misses

# ---------------- 主设计 ----------------
def design(genome, G, cfg, gid="", marker=None, ignore_tx=None):
    """marker = 筛选标记盒名（HTK / G418）。它只决定 2R、3F 的 5′ 端贴哪段同源臂，
    不参与选点打分——同一条基因换盒，8 条引物的基因特异区完全不变。
    ignore_tx = 被用户忽略的转录本 ID 集合（来自 lncRNA 确认弹窗或 --ignore）。"""
    marker = marker or cfg.get("marker") or "HTK"
    ignore_set = set(ignore_tx or ())
    seq, gstart, gend, a, b = oriented(genome, G)
    strand = G["strand"]; n = gend-gstart
    chrom = G["seqid"]
    R = dict(gene=gid, seqid=chrom, start=G["start"], end=G["end"], strand=strand,
             gene_len=n, primers={}, notes=[], marker=marker)

    p_utr = cfg.get("p_utr", 8.0)
    p_utr_frac = cfg.get("p_utr_frac", 12.0)
    p_utr_depth = cfg.get("p_utr_depth", 0.05)
    p_utr_cap = cfg.get("p_utr_cap", 50.0)
    p_other = cfg.get("p_other", 60.0)

    def _utr_penalty(ov, L):
        # 按重叠占比而非绝对 bp 计分：避免靠「把 21 nt 引物缩成 19 nt」钻空子减罚分；
        # 深入邻基因 UTR 越深，压力递增，但上限低于非 UTR 主体（CDS）罚分。
        frac = ov["utr_bp"] / float(max(1, L))
        return min(p_utr_cap, p_utr + p_utr_frac * frac + p_utr_depth * ov["utr_depth"])

    def check_span(l, r, strict=False, side=None):
        """l/r 是**取向坐标**的左端与右端（l <= r）。

        v1.6 规则：
        * 相邻基因非 UTR 主体（CDS / 非 UTR 外显子 / 内含子）：
            strict=True（2R/3F）→ 硬拒；strict=False → 强软避让（严格高于任何 UTR 罚分）。
        * 相邻基因 UTR（软避让，修复旧版 overlaps_utr 死代码）：
            重叠占比越高、往 UTR 内深入越深，罚分越高（上限 p_utr_cap < p_other）。
            2R/3F 优先完全避开邻基因 UTR，仅在无干净位点时才被迫浅触 UTR。
        * 伸入目标基因自身（2R/3F）：只允许落在外显子/UTR，并按伸入深度罚分。
        """
        g1, g2 = gpos(l, a, b, strand), gpos(r, a, b, strand)
        s, e = (g1, g2) if g1 <= g2 else (g2, g1)
        L = max(1, e - s + 1)
        ovs = adj_overlaps(chrom, s, e, gid, ignore_tx=ignore_set)
        adj_pen = 0.0
        zone_tag = ""
        if ovs:
            if strict and any(o["non_utr_bp"] > 0 for o in ovs):
                return (True, 0.0, "")
            top = ovs[0]
            for o in ovs:
                if o["non_utr_bp"] > 0:
                    # 跨边界轻擦时按占比线性过渡，整条在 CDS 内恒为 p_other（不鼓励缩引物）
                    frac = o["non_utr_bp"] / float(L)
                    adj_pen += p_other * (0.5 + 0.5 * frac)
                elif o["utr_bp"] > 0:
                    adj_pen += _utr_penalty(o, L)
            if top["non_utr_bp"] > 0:
                zone_tag = "gene:%s:%s" % (top["gene"], top["kind"])
            else:
                zone_tag = "UTR:%s:%d:%d" % (top["gene"], top["utr_bp"], top["utr_depth"])
        if strict and side:
            if side == "up":
                d = (R["start"] - e) if strand == "+" else (s - R["end"])
            else:
                d = (s - R["end"]) if strand == "+" else (R["start"] - e)
            if d >= 0:
                return (False, adj_pen, zone_tag)
            depth = -d
            z = self_zone(chrom, s, e, gid, target_gene=G)
            if z == "intron":
                return (True, 0.0, "")
            return (False, adj_pen + cfg["p_inside"] * depth, zone_tag or ("keep%d" % depth))
        return (False, adj_pen, zone_tag)

    def nearest_free_far(side, limit=15000, L=21, step=4):
        """诊断用：在更大窗口重切片，返回 2R/3F 最近的可行距离（bp），无则 None"""
        seq2, gs2, ge2, a2, b2 = oriented(genome, G, limit, limit)
        def sp2(p0, p1):
            x = gpos(p0, a2, b2, strand); y = gpos(p1, a2, b2, strand)
            return (min(x, y), max(x, y))
        lim = cfg["margin_tiers"][-1] + 4
        if side == "up":
            for p5 in range(gs2 - lim, 0, -step):
                p0, q1 = p5 - L + 1, p5
                if p0 < 0: continue
                s2, e2 = sp2(p0, q1)
                if not any(o["non_utr_bp"] > 0 for o in adj_overlaps(chrom, s2, e2, gid, ignore_tx=ignore_set)):
                    return gs2 - p5
        else:
            for p5 in range(ge2 + lim, len(seq2) - 1, step):
                p0, q1 = p5, p5 + L - 1
                if q1 >= len(seq2): continue
                s2, e2 = sp2(p0, q1)
                if not any(o["non_utr_bp"] > 0 for o in adj_overlaps(chrom, s2, e2, gid, ignore_tx=ignore_set)):
                    return p5 - ge2
        return None

    def _diagnose_pool(p5_lo, p5_hi, forward, check=None):
        """仅在某个引物池为空时调用（成功路径零开销）：用一句话说明到底卡在什么条件。"""
        lo0, hi0 = int(p5_lo), int(p5_hi)
        if hi0 < 0 or lo0 >= len(seq):
            return "窗口超出染色体末端边界"
        lo, hi = max(0, lo0), min(len(seq) - 1, hi0)
        if hi < lo:
            return "窗口无效或被邻基因挤空"
        sub = seq[lo:hi + 1]
        n_frac = 100.0 * sub.count("N") / max(1, len(sub))
        gc_all = 100.0 * (sub.count("G") + sub.count("C")) / max(1, len(sub) - sub.count("N"))
        cnt = dict(total=0, n=0, gc=0, tm=0, poly=0, adj=0)
        for L in range(cfg["len"][0], cfg["len"][1] + 1):
            for p5 in range(lo, hi + 1):
                c = mk5(seq, p5, L, forward, struct=False)
                if not c:
                    cnt["n"] += 1; continue
                cnt["total"] += 1
                if not (cfg["gc"][0] <= c["gc"] <= cfg["gc"][1]):
                    cnt["gc"] += 1; continue
                if not (cfg["tm"][0] <= c["tm"] <= cfg["tm"][1]):
                    cnt["tm"] += 1; continue
                if not poly_ok(c["seq"], cfg):
                    cnt["poly"] += 1; continue
                if check:
                    rej, _, _ = check(c["p0"], c["p1"])
                    if rej:
                        cnt["adj"] += 1
        if cnt["total"] == 0:
            if n_frac >= 50:
                return "窗口内含 %.0f%% N 缺口" % n_frac
            return "窗口有效序列过短或含 N（N 占 %.0f%%）" % n_frac
        dom_k, dom_v = max((("gc", cnt["gc"]), ("tm", cnt["tm"]),
                            ("poly", cnt["poly"]), ("adj", cnt["adj"])), key=lambda kv: kv[1])
        if dom_v < cnt["total"] * 0.5:
            return "多种约束叠加淘汰（GC %d / Tm %d / 连续碱基 %d / 邻基因 %d）" % (
                cnt["gc"], cnt["tm"], cnt["poly"], cnt["adj"])
        if dom_k == "gc":
            dir_s = "过低" if gc_all < cfg["gc"][0] else "过高"
            return "窗口 GC %.1f%%（%s，要求 %.0f–%.0f%%；%d/%d 候选因此淘汰）" % (
                gc_all, dir_s, cfg["gc"][0], cfg["gc"][1], dom_v, cnt["total"])
        if dom_k == "tm":
            return "Tm 超出 %.0f–%.0f℃（%d/%d 候选因此淘汰）" % (
                cfg["tm"][0], cfg["tm"][1], dom_v, cnt["total"])
        if dom_k == "poly":
            return "低复杂度/连续同碱基过多（%d/%d 候选因此淘汰）" % (dom_v, cnt["total"])
        if dom_k == "adj":
            return "均被邻基因非 UTR 主体占满（%d/%d 候选因此淘汰）" % (dom_v, cnt["total"])
        return "窗口内无满足约束的候选"

    def _collect_fail_info(stage, side=None, nearest=None, diag=""):
        ov_list, lnc_blockers = [], []
        for _, x, z in hits("gene", chrom, G["start"] - cfg["margin_tiers"][-1],
                            G["end"] + cfg["margin_tiers"][-1], exclude=gid):
            eff = _effective_gene(_GENES.get(z), ignore_set)
            if not eff:
                continue
            ov_bp = min(G["end"], eff["end"]) - max(G["start"], eff["start"]) + 1
            if ov_bp > 0:
                ov_list.append(dict(gene=z, ov_bp=ov_bp, start=eff["start"], end=eff["end"],
                                    strand=eff["strand"], is_lnc=bool(eff.get("all_lnc"))))
                if eff.get("has_lnc"):
                    lnc_blockers.append(z)
        ov_list.sort(key=lambda d: -d["ov_bp"])
        blocked_span = None
        if side in ("up", "dn"):
            mm = cfg["margin_tiers"][-1]
            ins = cfg["inside_max"]
            if (side == "up" and strand == "+") or (side == "dn" and strand == "-"):
                blocked_span = [max(1, G["start"] - mm), min(G["end"], G["start"] + ins)]
            else:
                blocked_span = [max(G["start"], G["end"] - ins), G["end"] + mm]
        elif stage == "5F/6R":
            blocked_span = [G["start"], G["end"]]
        return dict(stage=stage, side=side, nearest_free=nearest, diag=diag,
                    margin_limit=cfg["margin_tiers"][-1], inside_max=cfg["inside_max"],
                    overlaps=ov_list, lnc_blockers=sorted(set(lnc_blockers)),
                    blocked_span=blocked_span)

    def _ov_note(ov_list):
        if not ov_list: return ""
        o = ov_list[0]
        tag = "（lncRNA）" if o.get("is_lnc") else ""
        return "；目标基因与 %s%s 重叠 %d bp" % (o["gene"], tag, o["ov_bp"])

    # ===== 2R（基因 5' 外，硬避邻基因 CDS/主体，软避邻基因 UTR；逐级放宽距离）=====
    p2r = []; m_used = None
    for mm in cfg["margin_tiers"]:
        p2r = pool(seq, gstart-mm, gstart+cfg["inside_max"], False, cfg,
                   keep=cfg["top_k"], check=lambda l, r: check_span(l, r, True, "up"))
        if p2r: m_used = mm; break
    if not p2r:
        q = nearest_free_far("up")
        fi = _collect_fail_info("2R", side="up", nearest=q)
        d = ("约 −%d bp" % q) if q is not None else "15 kb 内无"
        raise DesignError("2R 无候选：上游 %d bp 内（含基因内）均被邻基因非 UTR 主体占满，最近空位%s%s。"
                          % (cfg["margin_tiers"][-1], d, _ov_note(fi["overlaps"])), fi)
    R["margin2_tier"] = m_used

    R2min = min(c["p5"] for c in p2r); R2max = max(c["p5"] for c in p2r)
    p1f = pool(seq, R2min-cfg["p1"][1]+1, R2max-cfg["p1"][0]+1, True, cfg,
               keep=cfg["top_k_pair"], check=check_span)
    if not p1f:
        diag = _diagnose_pool(R2min-cfg["p1"][1]+1, R2max-cfg["p1"][0]+1, True, check_span)
        raise DesignError("1F 无候选：%s。" % diag, _collect_fail_info("1F", side="up", diag=diag))
    best = None
    for x in p2r:
        for y in p1f:
            prod = amp(y, x)
            if not (cfg["p1"][0] <= prod <= cfg["p1"][1]): continue
            pen, h = pair_penalty(y, x, cfg)
            if best is None or pen < best[0]: best = (pen, y, x, prod, h)
    if best is None:
        raise DesignError("1F/2R 无可行组合：候选引物无法满足 P1 产物长度（%d–%d bp）。"
                          % (cfg["p1"][0], cfg["p1"][1]), _collect_fail_info("1F/2R", side="up"))
    _, f1, r2, R["p1_len"], R["het12"] = best
    r2b, n2 = pick_specific([r2] + [c for c in p2r if c is not r2], genome, cfg, gid)
    if r2b is not None and cfg["p1"][0] <= amp(f1, r2b) <= cfg["p1"][1]:
        r2 = r2b; R["p1_len"] = amp(f1, r2)
    else:
        r2["spec"] = spec_count(r2["seq"], genome)
    R["primers"]["1F"] = f1; R["primers"]["2R"] = r2

    # ===== 3F / 4R =====
    p3f = []; m3 = None
    for mm in cfg["margin_tiers"]:
        p3f = pool(seq, gend-cfg["inside_max"], gend+mm, True, cfg,
                   keep=cfg["top_k"], check=lambda l, r: check_span(l, r, True, "dn"))
        if p3f: m3 = mm; break
    if not p3f:
        q = nearest_free_far("dn")
        fi = _collect_fail_info("3F", side="dn", nearest=q)
        d = ("约 +%d bp" % q) if q is not None else "15 kb 内无"
        raise DesignError("3F 无候选：下游 %d bp 内（含基因内）均被邻基因非 UTR 主体占满，最近空位%s%s。"
                          % (cfg["margin_tiers"][-1], d, _ov_note(fi["overlaps"])), fi)
    R["margin3_tier"] = m3

    F3min = min(c["p5"] for c in p3f); F3max = max(c["p5"] for c in p3f)
    p4r = pool(seq, F3min+cfg["p2"][0]-1, F3max+cfg["p2"][1]-1, False, cfg,
               keep=cfg["top_k_pair"], check=check_span)
    if not p4r:
        diag = _diagnose_pool(F3min+cfg["p2"][0]-1, F3max+cfg["p2"][1]-1, False, check_span)
        raise DesignError("4R 无候选：%s。" % diag, _collect_fail_info("4R", side="dn", diag=diag))
    best = None
    for x in p3f:
        for y in p4r:
            prod = amp(x, y)
            if not (cfg["p2"][0] <= prod <= cfg["p2"][1]): continue
            pen, h = pair_penalty(x, y, cfg)
            if best is None or pen < best[0]: best = (pen, x, y, prod, h)
    if best is None:
        raise DesignError("3F/4R 无可行组合：候选引物无法满足 P2 产物长度（%d–%d bp）。"
                          % (cfg["p2"][0], cfg["p2"][1]), _collect_fail_info("3F/4R", side="dn"))
    _, f3, r4, R["p2_len"], R["het34"] = best
    f3b, n3 = pick_specific([f3] + [c for c in p3f if c is not f3], genome, cfg, gid)
    if f3b is not None and cfg["p2"][0] <= amp(f3b, r4) <= cfg["p2"][1]:
        f3 = f3b; R["p2_len"] = amp(f3, r4)
    else:
        f3["spec"] = spec_count(f3["seq"], genome)
    R["primers"]["3F"] = f3; R["primers"]["4R"] = r4

    # ===== 5F / 6R（基因内）=====
    lo, hi = cfg["p56"]
    hi = min(hi, n-120); lo = min(lo, max(60, n//2))
    if hi < 200:
        raise DesignError("基因过短（%d bp），放不下内部检测引物 5F/6R。" % n,
                          _collect_fail_info("5F/6R"))
    p5f = pool(seq, gstart+40, gend-hi-20, True, cfg, keep=cfg["top_k_pair"], check=check_span)
    p6r = pool(seq, gstart+lo+40, gend-30, False, cfg, keep=cfg["top_k_pair"], check=check_span)
    if not p5f or not p6r:
        diag = (_diagnose_pool(gstart+40, gend-hi-20, True, check_span) if not p5f
                else _diagnose_pool(gstart+lo+40, gend-30, False, check_span))
        raise DesignError("5F/6R 无候选：%s。" % diag, _collect_fail_info("5F/6R", diag=diag))
    best = None
    for x in p5f[:36]:
        for y in p6r[:36]:
            prod = amp(x, y)
            if not (lo <= prod <= hi): continue
            pen, h = pair_penalty(x, y, cfg)
            if best is None or pen < best[0]: best = (pen, x, y, prod, h)
    if best is None:
        # 邻基因部分重叠时，前 36 条高分候选易扎堆在同一个干净小岛上，兜底扫全部候选池
        for x in p5f:
            for y in p6r:
                prod = amp(x, y)
                if not (lo <= prod <= hi): continue
                pen, h = pair_penalty(x, y, cfg)
                if best is None or pen < best[0]: best = (pen, x, y, prod, h)
    if best is None:
        raise DesignError("5F/6R 无可行组合：候选引物无法满足内部产物长度（%d–%d bp）。" % (lo, hi),
                          _collect_fail_info("5F/6R"))
    _, f5, r6, R["p56_len"], R["het56"] = best
    R["primers"]["5F"] = f5; R["primers"]["6R"] = r6

    # ===== 7F / 8R =====
    p7 = pool(seq, f1["p5"]-cfg["gap7"][1], f1["p5"]-cfg["gap7"][0], True, cfg,
              keep=cfg["top_k"], check=check_span)
    p8 = pool(seq, r4["p5"]+cfg["gap8"][0], r4["p5"]+cfg["gap8"][1], False, cfg,
              keep=cfg["top_k"], check=check_span)
    if not p7 or not p8:
        diag = (_diagnose_pool(f1["p5"]-cfg["gap7"][1], f1["p5"]-cfg["gap7"][0], True, check_span) if not p7
                else _diagnose_pool(r4["p5"]+cfg["gap8"][0], r4["p5"]+cfg["gap8"][1], False, check_span))
        raise DesignError("7F/8R 无候选：%s。" % diag, _collect_fail_info("7F/8R", diag=diag))
    best = None
    for x in p7:
        for y in p8:
            pen, h = pair_penalty(x, y, cfg)
            if best is None or pen < best[0]: best = (pen, x, y, 0, h)
    _, f7, r8 = best[:3]
    R["primers"]["7F"] = f7; R["primers"]["8R"] = r8
    R["p78_len"] = amp(f7, r8)

    # ===== 接头 =====
    tail_2r, tail_3f = marker_tails(cfg, marker)
    R["tails"] = (tail_2r, tail_3f)
    r2["seq_full"] = tail_2r + r2["seq"]; r2["tail"] = tail_2r
    f3["seq_full"] = tail_3f + f3["seq"]; f3["tail"] = tail_3f
    R["tail"] = dict(
        dTm_2R=tm(r2["seq_full"])-r2["tm"], dTm_3F=tm(f3["seq_full"])-f3["tm"],
        hp_2R=dhairpin(r2["seq_full"]), hp_3F=dhairpin(f3["seq_full"]),
        hd_2R=dhomodim(r2["seq_full"]), hd_3F=dhomodim(f3["seq_full"]))

    # ===== 交叉二聚体 =====
    names = ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"]
    R["cross"] = []
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            A = R["primers"][names[i]]; B = R["primers"][names[j]]
            R["cross"].append(dict(a=names[i], b=names[j],
                                   dg=dhetero(A["seq"], B["seq"]),
                                   td=thetero(A["seq"], B["seq"]),
                                   run3=three_prime_run(A["seq"], B["seq"])))

    # ===== 位置/注释 =====
    for k, c in R["primers"].items():
        c["chrom"] = chrom
        g1 = gpos(c["p0"], a, b, strand); g2 = gpos(c["p0"]+c["L"]-1, a, b, strand)
        c["g_start"], c["g_end"] = min(g1, g2), max(g1, g2)
        if "spec" not in c:
            c["spec"] = spec_count(c["seq"], genome)
        ovs = adj_overlaps(chrom, c["g_start"], c["g_end"], gid, ignore_tx=ignore_set)
        c["utr"] = any(o["utr_bp"] > 0 for o in ovs)
        c["adj_utr_bp"] = max((o["utr_bp"] for o in ovs), default=0)
        c["adj_utr_depth"] = max((o["utr_depth"] for o in ovs), default=0)
        c["adj_utr_len"] = max((o["utr_len"] for o in ovs if o["utr_depth"] == c["adj_utr_depth"]), default=0)
        if ovs:
            c["other_gene"] = ovs[0]["gene"]
            c["other_kind"] = ovs[0]["kind"]
            c["other_bp"] = ovs[0]["ov_bp"]
            c["other_non_utr_bp"] = ovs[0]["non_utr_bp"]
        else:
            c["other_gene"] = None
            c["other_kind"] = ""
            c["other_bp"] = 0
            c["other_non_utr_bp"] = 0

    # 距离统一口径：正数 = 引物与基因边界之间隔了几个碱基（两侧同一定义），
    # 负数 = 伸进基因内部多少个 bp（此时 keep = -margin 即 5'/3' 端保留的碱基数）。
    # 正负链一律换算成「转录方向的上游 / 下游」，避免负链上下颠倒。
    def d5(c):
        if strand == "+": return R["start"] - 1 - c["g_end"]
        return c["g_start"] - 1 - R["end"]
    def d3(c):
        if strand == "+": return c["g_start"] - 1 - R["end"]
        return R["start"] - 1 - c["g_end"]

    R["margin_2R"] = d5(r2)
    R["margin_3F"] = d3(f3)
    R["keep_2R"] = max(0, -R["margin_2R"])
    R["keep_3F"] = max(0, -R["margin_3F"])
    R["wt_len"] = R["p78_len"]
    R["ko_len"] = amp(f7, r2) + cfg["insert_len"] + amp(f3, r8)
    R["delta_len"] = R["ko_len"] - R["wt_len"]

    # 供模式图使用：本基因 + 上下游邻居（限 5 kb 内）
    R["neighbors"] = neighbors(chrom, R["start"], R["end"], gid, window=5000,
                               ignore_tx=ignore_set, target_gene=G)
    R["poly_info"] = polycistron_info(gid, G, R["neighbors"])
    return R


def warnings_of(R, cfg):
    w = []
    poly = R.get("poly_info") or {}
    if poly.get("has_poly"):
        w.append(poly["summary"])
    lnc = R.get("lnc_info") or {}
    if lnc.get("all_lnc"):
        w.append("本基因全部转录本均标注为 lncRNA，建议先在 %s 核实功能注释。" % WHEATSCAB_URL)
    elif any(not x.get("ignored") for x in lnc.get("self_lnc", [])):
        cnt = sum(1 for x in lnc.get("self_lnc", []) if not x.get("ignored"))
        w.append("本基因含 %d 条 lncRNA 异构体（未忽略），可前往 %s 核实是否影响边界。" % (cnt, WHEATSCAB_URL))

    d = R["delta_len"]
    if abs(d) < 300:
        w.append(f"KO/WT 仅差 {d:+d} bp（按插入 {cfg['insert_len']} bp 估算），请以 5F–6R 无带为主判据。")
    if R.get("keep_2R", 0) > 0 or R.get("keep_3F", 0) > 0:
        w.append("2R/3F 伸入目标基因内部：5′端保留 %d bp、3′端保留 %d bp，请核实是否含关键结构域。"
                 % (R.get("keep_2R", 0), R.get("keep_3F", 0)))
    if R.get("margin2_tier", 250) > 250:
        w.append(f"2R 外推至 {R['margin2_tier']} bp 档以避开邻基因，多删上游区段需确认。")
    if R.get("margin3_tier", 250) > 250:
        w.append(f"3F 外推至 {R['margin3_tier']} bp 档以避开邻基因，多删下游区段需确认。")

    need_nb_warn = (
        R.get("keep_2R", 0) > 0 or R.get("keep_3F", 0) > 0 or
        R.get("margin2_tier", 250) > 250 or R.get("margin3_tier", 250) > 250 or
        any(n.get("gap", 99999) <= cfg.get("neighbor_warn_gap", 500)
            for n in (R.get("neighbors") or []) if not n.get("me") and not n.get("ignored"))
    )
    for k in ("1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"):
        c = R["primers"].get(k)
        if not c:
            continue
        is_bound = k in ("2R", "3F")
        if c.get("other_gene"):
            kd = {"CDS": "CDS", "exon": "外显子", "UTR": "UTR", "intron": "内含子"}.get(c.get("other_kind"), "")
            if is_bound:
                # 只有 2R/3F（敲除边界）涉及其它基因/UTR 才报「深入」提示并触发邻基因效应警告
                need_nb_warn = True
                if c.get("other_non_utr_bp", 0) > 0:
                    w.append(f"{k} 压在邻基因 {c['other_gene']} 的{kd}（重叠 {c.get('other_bp', 0)} bp，★需重点确认）")
                elif c.get("utr"):
                    w.append(f"{k} 涉及邻基因 {c['other_gene']} 的 UTR（重叠 {c.get('adj_utr_bp', 0)} bp，深入约 {c.get('adj_utr_depth', 0)} bp）")
            elif c.get("other_non_utr_bp", 0) > 0:
                w.append(f"{k} 落在邻基因 {c['other_gene']} 的{kd}（外侧扩增引物，不影响敲除边界）")
        elif is_bound and c.get("utr"):
            need_nb_warn = True
            w.append(f"{k} 落在邻基因 UTR 内（深入约 {c.get('adj_utr_depth', 0)} bp）")
        if c.get("spec", 1) > 1:
            w.append(f"{k} 全基因组 ≤2 错配命中 {c['spec']} 处，特异性存疑")
        if c["hp"] <= -3.0: w.append(f"{k} 发夹 ΔG={c['hp']:.2f} 偏强")
        if c["hd"] <= -8.0: w.append(f"{k} 自二聚 ΔG={c['hd']:.2f} 偏强，建议 PAGE 纯化")
    if need_nb_warn:
        w.append(NEIGHBOR_WARN)
    for c in R["cross"]:
        if c["run3"] >= 4: w.append(f"{c['a']}/{c['b']} 3′端互补 {c['run3']} nt，须分开配管或重设")
    if R["wt_len"] > 5000:
        w.append(f"7F–8R WT 产物 {R['wt_len']} bp，需长片段高保真酶并延长延伸时间")
    return w


# 引物表列定义：CSV / Excel / 页面「复制全部引物序列」共用同一份，避免各处口径漂移
ROW_COLS = ["引物", "序列", "基因特异区", "接头", "标记盒", "长度", "方向",
            "染色体", "起始", "终止", "Tm", "GC", "发夹", "自二聚", "命中", "UTR", "跨基因"]
PROD_COLS = ["片段/产物", "长度(bp)"]

def rows(R):
    """序列 = 合成用全长（2R/3F 含所选标记盒的 5′ 同源臂）；基因特异区 = 去臂序列，供 BLAST 复核。
    2R/3F 两条腿都列出来，任何一处抄错都是整管引物报废，所以不做取舍、只做标注。
    「标记盒」列重复写一遍盒名：单独抄某一行去下单时也能看出用的是 HTK 还是 G418。"""
    out = []
    for k in ("1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"):
        c = R["primers"][k]
        tail = c.get("tail", "")
        is_bound = k in ("2R", "3F")
        cross_str = ""
        if c.get("other_gene"):
            if c.get("other_non_utr_bp", 0) > 0:
                cross_str = "%s/%s(%dbp)" % (c["other_gene"], c.get("other_kind", ""), c.get("other_bp", 0))
            elif is_bound and c.get("utr"):
                cross_str = "%s/UTR(深%dbp)" % (c["other_gene"], c.get("adj_utr_depth", 0))
            else:
                cross_str = c["other_gene"] + "/" + c.get("other_kind", "")
        utr_str = (("是(深%d)" % c.get("adj_utr_depth", 0)) if is_bound else "是") if c.get("utr") else ""
        out.append(dict(
            引物=k, 序列=c.get("seq_full", c["seq"]), 基因特异区=c["seq"],
            接头=("%s (%d nt)" % (tail, len(tail))) if tail else "",
            标记盒=R.get("marker", ""),
            长度=c["L"], 方向="+" if c["forward"] else "-",
            染色体=c["chrom"], 起始=c["g_start"], 终止=c["g_end"],
            Tm=round(c["tm"], 1), GC=round(c["gc"], 1),
            发夹=round(c["hp"], 2), 自二聚=round(c["hd"], 2),
            命中=c.get("spec", ""), UTR=utr_str,
            跨基因=cross_str))
    return out


def products(R):
    """产物表：长度 + 距基因距离（正数=离基因几个碱基，负数=伸入基因几个 bp）"""
    return [("P1 1F-2R", R["p1_len"]), ("P2 3F-4R", R["p2_len"]),
            ("5F-6R", R["p56_len"]), ("7F-8R WT", R["wt_len"])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="+")
    args = ap.parse_args()
    cfg, genome, genes = load_all()
    print("后端=%s(%s) 基因数=%d 索引=%s" % (BACKEND, BACKEND_VER, len(genes), cfg["_index"]))
    for gid in args.genes:
        g = resolve(gid, genes)
        if not g:
            print("!! 未找到基因", gid); continue
        R = design(genome, genes[g], cfg, gid=g)
        print("\n" + "=" * 94)
        print(f"{g}  {R['seqid']}:{R['start']}-{R['end']}({R['strand']})  基因 {R['gene_len']} bp")
        print(f"产物: P1={R['p1_len']} P2={R['p2_len']} 5F-6R={R['p56_len']} "
              f"7F-8R WT={R['wt_len']} KO≈{R['ko_len']} Δ={R['delta_len']:+d} "
              f"| 2R 距基因 {R['margin_2R']} bp, 3F 距基因 {R['margin_3F']} bp")
        for k in ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"]:
            c = R["primers"][k]
            print(f"{k:3s} {c.get('seq_full', c['seq']):30s} {c['chrom']}:{c['g_start']}-{c['g_end']:>9} "
                  f"Tm={c['tm']:5.1f} GC={c['gc']:5.1f} 命中={c.get('spec','?')}"
                  f"{' UTR' if c.get('utr') else ''}")
        for x in warnings_of(R, cfg):
            print("  ⚠", x)


if __name__ == "__main__":
    main()
