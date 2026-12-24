#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mut_primer.py —— 重叠延伸回补点突变引物设计（7F–Mut-R / Mut-F–8R）  v1.7

原理：
  * 从 GFF3 的 CDS 外显子拼接（负链先反向互补）建立「CDS 第 N 位碱基 ↔ 基因组坐标」
    一对一映射，并自动翻译密码子与氨基酸变化。
  * 扩增模板为基因组 DNA（而非 cDNA），因此 Mut-F / Mut-R 翼区严格沿基因组真实 DNA
    序列延伸（自然包含内含子）；若紧挨外显子–内含子剪接边界，自动给出提示。
  * 采用**等长重叠（完全反向互补）**：Mut-F 为转录方向 5′→3′，Mut-R = rc(Mut-F)。
  * 支持一次输入多个单点突变（如 125C>G, 300C>T 或简写 125G），各自独立输出一对
    MutN-F / MutN-R；自动复用或计算 7F / 8R，并给出 7F–Mut-R、Mut-F–8R 与全长估算。
"""

import csv
import html
import os
import re

import engine

CODON_TABLE = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "*",   "TAG": "*",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "*",   "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}

MUT_COLS = [
    "基因", "转录本", "引物", "突变", "蛋白变化", "序列", "突变标注",
    "长度", "重叠长度", "结合WT_Tm", "全长Tm", "配对ΔTm", "建议Ta", "GC%",
    "发夹", "自二聚", "方向", "染色体", "起始", "终止", "预期片段(bp)", "提示",
]


def list_cds_transcripts(G):
    """列出该基因所有含 CDS 的非 lncRNA 转录本，按 CDS 总长度降序排列。"""
    tx_info = G.get("tx_info") or {}
    out = []
    for tid in G.get("tx", []):
        info = tx_info.get(tid)
        if not info or info.get("ttype", "").lower() == "lncrna":
            continue
        cds = info.get("cds") or []
        if not cds:
            continue
        cds_len = sum(e - s + 1 for s, e in cds)
        out.append(dict(tx=tid, cds_len=cds_len, n_exons=len(cds)))
    out.sort(key=lambda x: (-x["cds_len"], x["tx"]))
    return out


def build_cds_map(genome, G, tid):
    """构建 CDS 序列与「1-based CDS 位点 → 1-based 基因组坐标」映射。"""
    info = (G.get("tx_info") or {}).get(tid)
    if not info or not info.get("cds"):
        raise ValueError("转录本 %s 没有 CDS 注释" % tid)
    strand = G["strand"]
    chrom = G["seqid"]
    ch = genome[chrom]
    segs = sorted(info["cds"], reverse=(strand == "-"))
    seq_parts, coords = [], []
    for s, e in segs:
        if strand == "-":
            seq_parts.append(engine.rc(ch[s - 1:e]))
            coords.extend(range(e, s - 1, -1))
        else:
            seq_parts.append(ch[s - 1:e])
            coords.extend(range(s, e + 1))
    cds_seq = "".join(seq_parts).upper()
    return dict(
        tx=tid, chrom=chrom, strand=strand, segs=segs,
        cds_seq=cds_seq, cds_len=len(cds_seq), coords=coords,
        is_atg=cds_seq.startswith("ATG"),
        mod3_ok=(len(cds_seq) % 3 == 0),
        has_stop=cds_seq[-3:] in ("TAA", "TAG", "TGA") if len(cds_seq) >= 3 else False,
    )


def parse_mutations(raw):
    """解析单点突变列表，支持：
      * 125C>G / c.125C>G / 125C->G / 125C→G（带 WT 碱基校验）
      * 125G / c.125G（简写，自动读取参考基因组 WT 碱基）
    """
    tokens = [x.strip() for x in re.split(r"[\s,;，；]+", str(raw or "")) if x.strip()]
    if not tokens:
        raise ValueError("请先输入 CDS 点突变位点（例如：125C>G 或 125G）")
    out = []
    for tok in tokens:
        t = tok.strip()
        if t.lower().startswith("c."):
            t = t[2:]
        m1 = re.match(r"^(\d+)([ACGTacgt])\s*(?:>|->|→|/)\s*([ACGTacgt])$", t)
        if m1:
            out.append(dict(raw=tok, pos=int(m1.group(1)),
                            wt=m1.group(2).upper(), mut=m1.group(3).upper()))
            continue
        m2 = re.match(r"^(\d+)([ACGTacgt])$", t)
        if m2:
            out.append(dict(raw=tok, pos=int(m2.group(1)),
                            wt=None, mut=m2.group(2).upper()))
            continue
        raise ValueError("无法识别突变格式「%s」（支持 125C>G 或简写 125G，当前版本仅支持单点突变）" % tok)
    return out


def _aa_change(cds_seq, pos, mut_base):
    c_idx = (pos - 1) // 3
    offset = (pos - 1) % 3
    c_start = c_idx * 3
    if c_start + 3 > len(cds_seq):
        return dict(codon_pos=c_idx + 1, wt_codon="", mut_codon="",
                    wt_aa="", mut_aa="", label="（CDS 末尾不完整密码子）", kind="partial")
    wt_c = cds_seq[c_start:c_start + 3]
    mut_c = wt_c[:offset] + mut_base + wt_c[offset + 1:]
    wt_aa = CODON_TABLE.get(wt_c, "?")
    mut_aa = CODON_TABLE.get(mut_c, "?")
    if wt_aa == mut_aa:
        kind = "synonymous"
        lbl = "p.%s%d=（%s→%s，同义突变）" % (wt_aa, c_idx + 1, wt_c, mut_c)
    elif mut_aa == "*":
        kind = "nonsense"
        lbl = "p.%s%d*（%s→%s，无义/终止）" % (wt_aa, c_idx + 1, wt_c, mut_c)
    elif wt_aa == "*":
        kind = "stop_loss"
        lbl = "p.*%d%s（%s→%s，终止密码子丢失）" % (c_idx + 1, mut_aa, wt_c, mut_c)
    else:
        kind = "missense"
        lbl = "p.%s%d%s（%s→%s）" % (wt_aa, c_idx + 1, mut_aa, wt_c, mut_c)
    return dict(codon_pos=c_idx + 1, wt_codon=wt_c, mut_codon=mut_c,
                wt_aa=wt_aa, mut_aa=mut_aa, label=lbl, kind=kind)


def _highlight(seq, idx):
    return seq[:idx].lower() + "[" + seq[idx].upper() + "]" + seq[idx + 1:].lower()


def _splice_dist(segs, g_pos):
    for s, e in segs:
        if s <= g_pos <= e:
            return min(g_pos - s, e - g_pos)
    return 999


def _pick_overlap_pair(ch, g_pos, strand, mut_base, target_tm_f=60.0, target_tm_r=60.0):
    """围绕基因组坐标 g_pos（1-based）沿转录方向选出等长反向互补的 Mut-F / Mut-R。

    关键：用 engine.thetero() 直接计算**含 1 处错配的野生型模板退火 Tm**（tm_wt_f / tm_wt_r），
    并使其贴近对应配对引物 8R / 7F 的 Tm（默认 60 ℃），从而让第一轮扩增退火温度保持接近；
    而第二轮起完全匹配的全长 Tm 会自然高出数度，利于融合延伸。
    """
    n_ch = len(ch)
    best = None
    # 突变位置居中，两侧完全匹配翼区各 10–21 bp（总长 21–43 nt）
    for fl_l in range(10, 22):
        for fl_r in range(10, 22):
            if abs(fl_l - fl_r) > 3:
                continue
            if strand == "+":
                gs = g_pos - fl_l
                ge = g_pos + fl_r
                if gs < 1 or ge > n_ch:
                    continue
                wt_win = ch[gs - 1:ge].upper()
            else:
                gs = g_pos - fl_r
                ge = g_pos + fl_l
                if gs < 1 or ge > n_ch:
                    continue
                wt_win = engine.rc(ch[gs - 1:ge]).upper()
            if "N" in wt_win:
                continue
            left = wt_win[:fl_l]
            right = wt_win[fl_l + 1:]
            seq_f = left + mut_base + right
            seq_r = engine.rc(seq_f)
            tm_f = engine.tm(seq_f)
            # 第一轮结合 WT 模板时的真实含错配退火 Tm
            tm_wt_f = engine.thetero(seq_f, engine.rc(wt_win))
            tm_wt_r = engine.thetero(seq_r, wt_win)
            gc = 100.0 * (seq_f.count("G") + seq_f.count("C")) / len(seq_f)
            hp = engine.dhairpin(seq_f)
            hd = engine.dhomodim(seq_f)
            # 目标：让 Mut-F↔WT 贴近 8R Tm、Mut-R↔WT 贴近 7F Tm（温和偏好略高 0.5–1.5 ℃）
            df = tm_wt_f - (target_tm_f + 0.5)
            dr = tm_wt_r - (target_tm_r + 0.5)
            sc = abs(df) * 2.8 + abs(dr) * 2.8
            # 若任一条含错配 Tm 低于配对引物 >1.5 ℃，适当加重罚分
            if tm_wt_f < target_tm_f - 1.5:
                sc += (target_tm_f - 1.5 - tm_wt_f) * 3.0
            if tm_wt_r < target_tm_r - 1.5:
                sc += (target_tm_r - 1.5 - tm_wt_r) * 3.0
            # 平衡两翼、偏好 >=11 bp、避免强发夹/二聚与 >=5 连续同碱基
            sc += abs(fl_l - fl_r) * 1.4
            sc += max(0.0, 11 - min(fl_l, fl_r)) * 5.0
            sc += max(0.0, -hp - 2.0) * 3.0 + max(0.0, -hd - 6.0) * 1.4
            if any(b * 5 in seq_f for b in "ACGT"):
                sc += 18.0
            for s_end in (seq_f, seq_r):
                if s_end[-1] in "GC":
                    sc -= 1.0
                if sum(x in "GC" for x in s_end[-5:]) >= 4:
                    sc += 4.5
            cand = dict(
                seq_f=seq_f, seq_r=seq_r,
                left_len=fl_l, right_len=fl_r,
                g_start=gs, g_end=ge, L=len(seq_f),
                tm_full=round(tm_f, 1),
                tm_wt_f=round(tm_wt_f, 1), tm_wt_r=round(tm_wt_r, 1),
                gc=round(gc, 1), hp=round(hp, 2), hd=round(hd, 2),
                sc=sc,
                mark_f=_highlight(seq_f, fl_l),
                mark_r=_highlight(seq_r, fl_r),
                mut_idx_f=fl_l + 1, mut_idx_r=fl_r + 1,
            )
            if best is None or cand["sc"] < best["sc"]:
                best = cand
    if not best:
        raise ValueError("突变位点附近序列含 N 或靠近染色体末端，无法设计等长重叠引物")
    return best


def _get_outer_78(genome, G, cfg, gid, outer_cache=None):
    """复用已有 7F/8R 或静默跑一次 engine.design() 获取；失败也不阻塞点突变设计。"""
    if outer_cache and "7F" in outer_cache and "8R" in outer_cache:
        return outer_cache["7F"], outer_cache["8R"], ""
    try:
        R = engine.design(genome, G, cfg, gid=gid, marker=cfg.get("marker", "HTK"))
        return R["primers"]["7F"], R["primers"]["8R"], ""
    except Exception as e:
        return None, None, "未能自动获取 7F/8R（%s），仅输出 Mut-F / Mut-R" % str(e).splitlines()[0][:60]


def design_mutations(genome, genes, cfg, gid_raw, muts_raw, tx=None, outer_78=None):
    """为单个基因的一组单点突变设计等长重叠 Mut-F / Mut-R 引物，并估算 7F–Mut-R / Mut-F–8R 长度。"""
    gid = engine.resolve(gid_raw, genes)
    if not gid:
        raise ValueError("未找到基因 %s（请检查编号，或改用 FGSG_ 编号）" % str(gid_raw).strip())
    G = genes[gid]
    tx_list = list_cds_transcripts(G)
    if not tx_list:
        raise ValueError("基因 %s 没有非 lncRNA 的 CDS 编码注释，无法按 CDS 位点设计" % gid)
    chosen_tx = tx if (tx and any(x["tx"] == tx for x in tx_list)) else tx_list[0]["tx"]
    cmap = build_cds_map(genome, G, chosen_tx)
    ch = genome[cmap["chrom"]]
    muts = parse_mutations(muts_raw)

    f7, r8, outer_note = _get_outer_78(genome, G, cfg, gid, outer_cache=outer_78)
    strand = cmap["strand"]
    global_notes = []
    if len(tx_list) > 1:
        global_notes.append("该基因有 %d 条 CDS 异构体，当前使用 %s（%d bp）" % (
            len(tx_list), chosen_tx, cmap["cds_len"]))
    if not cmap["is_atg"]:
        global_notes.append("提示：该转录本 CDS 不以 ATG 开头，请核实注释起始位置")
    if not cmap["mod3_ok"]:
        global_notes.append("提示：CDS 长度（%d bp）非 3 的倍数，蛋白翻译结果仅供参考" % cmap["cds_len"])
    if outer_note:
        global_notes.append(outer_note)

    items = []
    for idx, m in enumerate(muts, 1):
        pos = m["pos"]
        if pos < 1 or pos > cmap["cds_len"]:
            raise ValueError("突变位点 %d 超出 %s 的 CDS 长度范围（1–%d bp）" % (pos, chosen_tx, cmap["cds_len"]))
        wt_base = cmap["cds_seq"][pos - 1]
        if m["wt"] and m["wt"] != wt_base:
            raise ValueError("第 %d 位参考碱基校验失败：%s 实际为 %s（你输入了 %s>%s），请核对转录本或位点"
                             % (pos, chosen_tx, wt_base, m["wt"], m["mut"]))
        if m["mut"] == wt_base:
            raise ValueError("第 %d 位原本就是 %s，没有发生突变" % (pos, wt_base))
        g_pos = cmap["coords"][pos - 1]
        aa = _aa_change(cmap["cds_seq"], pos, m["mut"])
        tgt_f = round(r8["tm"], 1) if r8 else 60.0
        tgt_r = round(f7["tm"], 1) if f7 else 60.0
        pair = _pick_overlap_pair(ch, g_pos, strand, m["mut"],
                                  target_tm_f=tgt_f, target_tm_r=tgt_r)
        sd = _splice_dist(cmap["segs"], g_pos)
        notes = []
        if sd <= 5:
            notes.append("距外显子–内含子边界仅 %d bp，引物已按基因组 DNA（含内含子）设计，请留意剪接影响" % sd)
        if aa["kind"] == "nonsense":
            notes.append("产生提前终止密码子")
        if aa["kind"] == "synonymous":
            notes.append("同义突变（不改变氨基酸）")
        if pair["hp"] <= -4.0:
            notes.append("发夹 ΔG=%.2f 偏强，建议关注退火" % pair["hp"])
        if pair["hd"] <= -9.0:
            notes.append("自二聚 ΔG=%.2f 偏强，建议 PAGE 纯化" % pair["hd"])

        # 与 7F / 8R 的预计扩增产物长度与退火温差（精准到 1 bp）
        left_len = right_len = full_len = None
        dtm_left = dtm_right = ta_left = ta_right = None
        f7_info = r8_info = None
        if f7 and r8:
            if strand == "+":
                f7_5 = f7["g_start"]
                r8_5 = r8["g_end"]
                mf_5 = pair["g_start"]
                mr_5 = pair["g_end"]
            else:
                f7_5 = f7["g_end"]
                r8_5 = r8["g_start"]
                mf_5 = pair["g_end"]
                mr_5 = pair["g_start"]
            left_len = abs(mr_5 - f7_5) + 1
            right_len = abs(r8_5 - mf_5) + 1
            full_len = abs(r8_5 - f7_5) + 1
            dtm_left = round(pair["tm_wt_r"] - f7["tm"], 1)
            dtm_right = round(pair["tm_wt_f"] - r8["tm"], 1)
            ta_left = round(min(f7["tm"], pair["tm_wt_r"]) - 2.5, 1)
            ta_right = round(min(r8["tm"], pair["tm_wt_f"]) - 2.5, 1)
            if abs(dtm_left) > 4.0 or abs(dtm_right) > 4.0:
                notes.append("与 7F/8R 退火温差偏大（左 %+.1f℃ / 右 %+.1f℃），可按建议 Ta 分管或摸梯度" % (dtm_left, dtm_right))
            f7_info = dict(name="7F", seq=f7["seq"], tm=round(f7["tm"], 1),
                           g_start=f7["g_start"], g_end=f7["g_end"])
            r8_info = dict(name="8R", seq=r8["seq"], tm=round(r8["tm"], 1),
                           g_start=r8["g_start"], g_end=r8["g_end"])

        mut_tag = "c.%d%s>%s" % (pos, wt_base, m["mut"])
        name_f = "Mut%d-F" % idx if len(muts) > 1 else "Mut-F"
        name_r = "Mut%d-R" % idx if len(muts) > 1 else "Mut-R"
        items.append(dict(
            idx=idx, name_f=name_f, name_r=name_r,
            pos=pos, wt=wt_base, mut=m["mut"], mut_tag=mut_tag,
            g_pos=g_pos, aa=aa, splice_dist=sd,
            pair=pair,
            left_len=left_len, right_len=right_len, full_len=full_len,
            dtm_left=dtm_left, dtm_right=dtm_right,
            ta_left=ta_left, ta_right=ta_right,
            f7=f7_info, r8=r8_info,
            notes=notes,
        ))

    res = dict(
        gene=gid, tx=chosen_tx, tx_list=tx_list,
        chrom=cmap["chrom"], strand=strand,
        start=G["start"], end=G["end"],
        cds_len=cmap["cds_len"], segs=cmap["segs"],
        global_notes=global_notes,
        items=items,
        f7=dict(name="7F", seq=f7["seq"], tm=round(f7["tm"], 1),
                g_start=f7["g_start"], g_end=f7["g_end"]) if f7 else None,
        r8=dict(name="8R", seq=r8["seq"], tm=round(r8["tm"], 1),
                g_start=r8["g_start"], g_end=r8["g_end"]) if r8 else None,
    )
    res["svg"] = build_mut_svg(res)
    res["text"] = render_mut(res)
    return res


def _e(s):
    return html.escape(str(s), quote=True)


def _num(n):
    return "{:,}".format(int(round(n)))


def build_mut_svg(R, width=1000):
    """风格一致的重叠延伸点突变示意图 SVG（莫兰迪藏青配色）。"""
    W, H = 1000, 292
    X0, X1 = 72, 928
    Y = 148
    C_TGT, C_FWD, C_REV, C_MUT, C_AXIS, C_DIM = (
        "#2C4457", "#4A7F63", "#A9704A", "#9C4B4B", "#93A2AC", "#6B7C86")
    font = "'Helvetica Neue',Helvetica,Arial,'PingFang SC','Microsoft YaHei',sans-serif"

    xs = [R["start"], R["end"]]
    xe = [R["start"], R["end"]]
    if R.get("f7") and R.get("r8"):
        xs.extend([R["f7"]["g_start"], R["r8"]["g_start"]])
        xe.extend([R["f7"]["g_end"], R["r8"]["g_end"]])
    for it in R["items"]:
        xs.append(it["pair"]["g_start"])
        xe.append(it["pair"]["g_end"])
    lo, hi = min(xs), max(xe)
    pad = max(160, int((hi - lo) * 0.05))
    lo, hi = max(1, lo - pad), hi + pad
    span = float(hi - lo) or 1.0

    def X(v):
        return X0 + (v - lo) / span * (X1 - X0)

    o = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" '
         'role="img" font-family="%s"><rect width="%d" height="%d" fill="#FFFFFF"/>'
         % (W, H, width, int(H * width / float(W)), font, W, H)]
    add = o.append
    add('<title>%s 回补点突变模式图</title>' % _e(R["gene"]))
    add('<text x="%d" y="32" font-size="16.5" font-weight="700" fill="#1B2C34">%s · 点突变回补</text>'
        % (X0, _e(R["gene"])))
    add('<text x="%d" y="32" font-size="11" fill="%s" text-anchor="end">%s · %s:%s–%s (%s) · CDS %s bp</text>'
        % (X1, C_DIM, _e(R["tx"]), _e(R["chrom"]), _num(R["start"]), _num(R["end"]),
           "负链 −" if R["strand"] == "-" else "正链 +", _num(R["cds_len"])))

    # 基因组主轴
    add('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2.2"/>' % (X0, Y, X1, Y, C_AXIS))
    add('<text x="%d" y="%d" font-size="10.5" fill="#5C6B75">%s</text>' % (X0, Y + 32, _num(lo)))
    add('<text x="%d" y="%d" font-size="10.5" fill="#5C6B75" text-anchor="end">%s</text>' % (X1, Y + 32, _num(hi)))

    # 基因 CDS 外显子块（保留内含子间隙）
    gsx1, gsx2 = X(R["start"]), X(R["end"])
    add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="4" opacity=".45"/>'
        % (gsx1, Y, gsx2, Y, C_TGT))
    for s, e in R["segs"]:
        sx1, sx2 = X(s), X(e)
        add('<rect x="%.1f" y="%d" width="%.1f" height="22" rx="3" fill="%s"/>'
            % (sx1, Y - 11, max(3.0, sx2 - sx1), C_TGT))

    plus = R["strand"] == "+"
    def arrow(x, y, d, col, ln=22):
        xt = x + d * ln
        pts = "%.1f,%.1f %.1f,%.1f %.1f,%.1f" % (xt, y, xt - d * 7, y - 4.5, xt - d * 7, y + 4.5)
        add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2.6" stroke-linecap="round"/>'
            '<polygon points="%s" fill="%s"/>' % (x, y, xt - d * 3, y, col, pts, col))

    # 外侧 7F / 8R
    if R.get("f7") and R.get("r8"):
        x7 = X(R["f7"]["g_start"] if plus else R["f7"]["g_end"])
        x8 = X(R["r8"]["g_end"] if plus else R["r8"]["g_start"])
        d7 = 1 if plus else -1
        arrow(x7, 102, d7, C_FWD, 20)
        add('<text x="%.1f" y="90" font-size="11.5" font-weight="700" fill="%s" text-anchor="middle">7F</text>' % (x7, C_FWD))
        arrow(x8, 198, -d7, C_REV, 20)
        add('<text x="%.1f" y="218" font-size="11.5" font-weight="700" fill="%s" text-anchor="middle">8R</text>' % (x8, C_REV))

    # 突变位点与 Mut-F / Mut-R 等长重叠箭头
    d_fwd = 1 if plus else -1
    for i, it in enumerate(R["items"]):
        xm = X(it["g_pos"])
        add('<line x1="%.1f" y1="122" x2="%.1f" y2="176" stroke="%s" stroke-width="1.6" stroke-dasharray="3 2.5"/>'
            % (xm, xm, C_MUT))
        add('<circle cx="%.1f" cy="%d" r="5" fill="%s" stroke="#FFFFFF" stroke-width="1.8"/>' % (xm, Y, C_MUT))
        ly = 68 - (i % 2) * 14
        add('<text x="%.1f" y="%d" font-size="10.5" font-weight="700" fill="%s" text-anchor="middle" '
            'stroke="#FFFFFF" stroke-width="3" paint-order="stroke">%s</text>'
            % (xm, ly, C_MUT, _e(it["mut_tag"])))
        arrow(xm - d_fwd * 12, 102 + (i % 2) * 14, d_fwd, C_FWD, 22)
        arrow(xm + d_fwd * 12, 198 + (i % 2) * 14, -d_fwd, C_REV, 22)

    # 单点突变时直观画出两段重叠延伸产物长度条
    if len(R["items"]) == 1 and R.get("f7") and R.get("r8"):
        it0 = R["items"][0]
        x7 = X(R["f7"]["g_start"] if plus else R["f7"]["g_end"])
        x8 = X(R["r8"]["g_end"] if plus else R["r8"]["g_start"])
        xm = X(it0["g_pos"])
        add('<line x1="%.1f" y1="242" x2="%.1f" y2="242" stroke="%s" stroke-width="3" opacity=".75"/>'
            % (min(x7, xm), max(x7, xm), C_FWD))
        add('<text x="%.1f" y="258" font-size="10.5" fill="%s" text-anchor="middle">7F–%s ≈ %s bp</text>'
            % ((x7 + xm) / 2.0, C_FWD, _e(it0["name_r"]), _num(it0["left_len"])))
        add('<line x1="%.1f" y1="248" x2="%.1f" y2="248" stroke="%s" stroke-width="3" opacity=".75"/>'
            % (min(xm, x8), max(xm, x8), C_REV))
        add('<text x="%.1f" y="264" font-size="10.5" fill="%s" text-anchor="middle">%s–8R ≈ %s bp</text>'
            % ((xm + x8) / 2.0, C_REV, _e(it0["name_f"]), _num(it0["right_len"])))

    add('<text x="%d" y="282" font-size="10" fill="%s" text-anchor="end">'
        '深藏青方块 = CDS 外显子；红点 = 点突变位点；Mut-F / Mut-R 等长完全反向互补（基因组 DNA 模板）</text>'
        % (X1, C_DIM))
    add('</svg>')
    return "".join(o)


def render_mut(R):
    W = 96
    L = ["=" * W]
    L.append("【回补点突变 · 等长重叠】%s   转录本 %s" % (R["gene"], R["tx"]))
    L.append("%s:%d-%d(%s)   CDS 长 %d bp   共 %d 个单点突变" % (
        R["chrom"], R["start"], R["end"], R["strand"], R["cds_len"], len(R["items"])))
    L.append("=" * W)
    for n in R["global_notes"]:
        L.append("○ " + n)
    if R["global_notes"]:
        L.append("")
    if R.get("f7") and R.get("r8"):
        L.append("外侧参考引物（可直接复用 1F–8R 设计的 7F / 8R）：")
        L.append("   7F  %s   Tm %.1f℃   %s:%d-%d" % (
            R["f7"]["seq"], R["f7"]["tm"], R["chrom"], R["f7"]["g_start"], R["f7"]["g_end"]))
        L.append("   8R  %s   Tm %.1f℃   %s:%d-%d" % (
            R["r8"]["seq"], R["r8"]["tm"], R["chrom"], R["r8"]["g_start"], R["r8"]["g_end"]))
        L.append("")
    for it in R["items"]:
        p = it["pair"]
        L.append("── #%d  %s   %s   (基因组 %s:%d)" % (
            it["idx"], it["mut_tag"], it["aa"]["label"], R["chrom"], it["g_pos"]))
        L.append("   %-7s  %s   长 %d nt  重叠 %d nt  结合WT Tm %.1f℃  全长Tm %.1f℃  GC %.1f%%" % (
            it["name_f"], p["seq_f"], p["L"], p["L"], p["tm_wt_f"], p["tm_full"], p["gc"]))
        L.append("            标注：%s（第 %d 位突变）" % (p["mark_f"], p["mut_idx_f"]))
        L.append("   %-7s  %s   结合WT Tm %.1f℃  （Mut-F 完全反向互补）" % (
            it["name_r"], p["seq_r"], p["tm_wt_r"]))
        L.append("            标注：%s（第 %d 位突变）" % (p["mark_r"], p["mut_idx_r"]))
        L.append("   发夹 ΔG %.2f   自二聚 ΔG %.2f" % (p["hp"], p["hd"]))
        if it["left_len"] is not None:
            L.append("   预计产物：7F–%s = %d bp（ΔTm %+.1f℃, 建议Ta %.1f℃） | %s–8R = %d bp（ΔTm %+.1f℃, 建议Ta %.1f℃） | 融合全长 = %d bp" % (
                it["name_r"], it["left_len"], it["dtm_left"], it["ta_left"],
                it["name_f"], it["right_len"], it["dtm_right"], it["ta_right"], it["full_len"]))
        for n in it["notes"]:
            L.append("   ● " + n)
        L.append("")
    return "\n".join(L)


def mut_rows(R):
    out = []
    if R.get("f7") and R.get("r8"):
        for p in (R["f7"], R["r8"]):
            out.append([
                R["gene"], R["tx"], p["name"], "外侧参考", "", p["seq"], p["seq"],
                len(p["seq"]), "", p["tm"], p["tm"], "", "", "", "", "",
                "+" if p["name"] == "7F" else "-", R["chrom"], p["g_start"], p["g_end"],
                "", "复用 1F–8R 敲除设计",
            ])
    for it in R["items"]:
        p = it["pair"]
        note = "；".join(it["notes"])
        out.append([
            R["gene"], R["tx"], it["name_f"], it["mut_tag"], it["aa"]["label"],
            p["seq_f"], p["mark_f"], p["L"], p["L"], p["tm_wt_f"], p["tm_full"],
            it["dtm_right"] if it["dtm_right"] is not None else "",
            it["ta_right"] if it["ta_right"] is not None else "",
            p["gc"], p["hp"], p["hd"], "+" if R["strand"] == "+" else "-",
            R["chrom"], p["g_start"], p["g_end"],
            ("右半段 %d" % it["right_len"]) if it["right_len"] else "", note,
        ])
        out.append([
            R["gene"], R["tx"], it["name_r"], it["mut_tag"], it["aa"]["label"],
            p["seq_r"], p["mark_r"], p["L"], p["L"], p["tm_wt_r"], p["tm_full"],
            it["dtm_left"] if it["dtm_left"] is not None else "",
            it["ta_left"] if it["ta_left"] is not None else "",
            p["gc"], p["hp"], p["hd"], "-" if R["strand"] == "+" else "+",
            R["chrom"], p["g_start"], p["g_end"],
            ("左半段 %d" % it["left_len"]) if it["left_len"] else "", note,
        ])
    return out


def export_mut_csv(R, path):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(MUT_COLS)
        for row in mut_rows(R):
            w.writerow(row)


def export_mut_xlsx(R, path):
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill, Alignment
    except ImportError:
        alt = os.path.splitext(path)[0] + ".csv"
        export_mut_csv(R, alt)
        return alt
    wb = Workbook()
    ws = wb.active
    ws.title = "回补点突变引物"
    ws.append(MUT_COLS)
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="2C4457")
        c.alignment = Alignment(horizontal="center")
    for row in mut_rows(R):
        ws.append(row)
    for i, wd in enumerate([13, 14, 9, 12, 24, 42, 46, 7, 9, 10, 8, 9, 9, 7, 8, 8, 6, 7, 10, 10, 14, 36], 1):
        ws.column_dimensions[chr(64 + i)].width = wd
    ws.freeze_panes = "A2"
    wb.save(path)
    return path
