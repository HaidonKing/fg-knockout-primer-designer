#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
禾谷镰孢 基因敲除引物设计工具  v1.7
====================================
双击运行 → 输入基因号 → 输出 1F–8R 引物表 + 模式图 + 参数 + 风险提示

用法：
  1) 双击 `启动-Windows.bat` 或 `启动-Mac.command`
  2) 在输入框填基因号（支持 FG1G15140 / FG1G15140T0 / FGSG_02378，空格或逗号分隔多个）
  3) 先选筛选标记盒（HTK / G418），再点「生成引物」；若检测到 lncRNA 异构体/相邻转录本
     将弹窗引导核实（wheatscab.com）并可输入忽略的转录本 ID

本模块只负责「渲染 / 导出 / 命令行」。设计逻辑在 engine.py，
界面在 webui.py + page.html（v1.1 起已弃用 tkinter）。

命令行模式：
  python3 designer.py [--marker HTK|G418] [--ignore TX1,TX2] FG2G33560 FG1G15140
"""
import os, sys, csv, unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "pylibs"))

import engine

DATA_DIR = os.path.join(HERE, "data")
FA = os.path.join(DATA_DIR, "genome.fa.gz")
GFF = os.path.join(DATA_DIR, "ann.gff3.gz")

ORDER = ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"]


# ---------------------------------------------------------------- 核心
def build(gids, log=print, marker=None, ignore_tx=None):
    for f in (FA, GFF):
        if not os.path.exists(f):
            raise SystemExit("缺少数据文件：%s\n请确认 data 文件夹与 designer.py 在同一目录。" % f)
    log("正在载入基因组与注释（约 4 秒，只需一次）…")
    cfg, genome, genes = engine.load_all(HERE)
    log("载入完成：%d 条染色体，%d 个基因。" % (len(genome), len(genes)))
    # 命令行检测到未忽略的 lncRNA 时给简洁提示与查询链接
    lnc_hits = engine.inspect_lnc(genes, gids, ignore_tx=ignore_tx)
    if lnc_hits:
        log("ℹ 检测到 lncRNA 标记转录本/异构体，请核实：%s" % engine.WHEATSCAB_URL)
        for h in lnc_hits:
            ids = [x["tx"] for x in h["self_lnc"] if not x["ignored"]] + [
                "%s(%s)" % (x["tx"], x["relation"]) for x in h["adj_lnc"] if not x["ignored"]]
            if ids:
                log("   %s：%s（可用 --ignore 忽略）" % (h["gene"], "、".join(ids[:6])))
    # 设计与告警只此一处实现（engine.design_many），网页与命令行共用，避免两套口径
    results, misses = engine.design_many(genome, genes, cfg, gids, marker=marker, ignore_tx=ignore_tx)
    for R in results:
        if R.get("miss"):
            log("✗ 未找到基因 %s（请检查编号，或改用 FGSG_ 编号）" % R["gene"])
        elif R.get("failed"):
            log("  ✗ %s：%s" % (R["gene"], R["error"]))
        else:
            log("✓ %s 设计完成" % R["gene"])
    return results, cfg


def _verdict(R):
    hard = []
    if (R.get("poly_info") or {}).get("has_poly"):
        hard.append("疑似顺反子/融合注释，请先核实结构")
    if R.get("keep_2R", 0) or R.get("keep_3F", 0):
        hard.append("2R/3F 伸入基因内部（保留 %d / %d bp）" % (R.get("keep_2R", 0), R.get("keep_3F", 0)))
    t = max(R.get("margin2_tier", 250), R.get("margin3_tier", 250))
    if t > 250:
        hard.append("臂位放宽至 %d bp 档" % t)
    n_adj_utr = sum(1 for k in ("2R", "3F") if (R["primers"].get(k) or {}).get("utr"))
    if n_adj_utr:
        hard.append("%d 条边界引物（2R/3F）涉及邻基因 UTR" % n_adj_utr)
    n = sum(1 for c in R["primers"].values() if isinstance(c.get("spec"), int) and c["spec"] > 1)
    if n:
        hard.append("%d 条引物全基因组不止一处匹配" % n)
    if hard:
        return "需人工确认", hard
    return ("可用·请看一眼", []) if R.get("warnings") else ("可用", [])


def _bucket(ws):
    must, note = [], []
    must_keys = ("伸入", "★", "顺反子", "RT-qPCR", "邻基因效应", "涉及邻基因", "lncRNA")
    for w in ws:
        if any(k in w for k in must_keys):
            must.append(w)
        else:
            note.append(w)
    return must, note


def _render_fail(v):
    W = 78
    L = ["=" * W]
    pos = ""
    if v.get("seqid"):
        g_len = v.get("gene_len") or (v["end"] - v["start"] + 1)
        pos = "%s:%d-%d(%s)   基因长 %d bp" % (v["seqid"], v["start"], v["end"], v["strand"], g_len)
    L.append("【无法自动设计】%s" % v.get("gene", "?"))
    if pos:
        L.append(pos)
    L.append("=" * W)
    poly = v.get("poly_info") or {}
    if poly.get("has_poly"):
        L.append("结构提示：" + poly["summary"])
    if v.get("ignored_tx"):
        L.append("已忽略转录本：" + "、".join(v["ignored_tx"]))
    fi = v.get("fail_info") or {}
    stage = fi.get("stage", "")
    err = v.get("error", "")
    stage_lbl = {"2R": "2R 上游落点", "3F": "3F 下游落点", "1F": "1F 候选",
                 "4R": "4R 候选", "5F/6R": "内部 5F/6R", "7F/8R": "外侧 7F/8R"}.get(stage, "设计失败")
    L.append("卡点：%s" % stage_lbl)
    L.append("   " + err)
    diag = fi.get("diag") or ""
    if fi.get("lnc_blockers"):
        L.append("提示：阻挡区含 lncRNA（%s），请前往 %s 核实；确认无编码功能后可忽略该转录本重试。"
                 % ("、".join(fi["lnc_blockers"]), engine.WHEATSCAB_URL))
    elif fi.get("overlaps"):
        L.append("说明：目标基因与邻基因注释区间重叠（见上方模式图红框），敲除可能同时波及对方。")
    if "GC" in diag:
        L.append("建议：该区段 GC 含量极端（常见于端粒/亚端粒 AT 富集区），可适度放宽 config.json 的 gc/tm 或改人工设计")
    elif "Tm" in diag:
        L.append("建议：该区段 Tm 难以落入设定区间，可适度放宽 config.json 的 tm 或改人工设计")
    elif "N 缺口" in diag or "染色体末端" in diag:
        L.append("建议：受染色体末端或组装缺口限制，无法自动设计，需人工核查或更换靶点")
    else:
        L.append("建议：① 放宽 margin 档位（config.json）  ② 人工确认边界/忽略误标 lncRNA  ③ 更换靶点")
    L.append("")
    return "\n".join(L)


def _dw(s):
    """按显示宽度计（中日韩全角算 2）"""
    return sum(2 if unicodedata.east_asian_width(ch) in ("W", "F") else 1 for ch in str(s))


def _pad(s, n):
    s = str(s)
    return s + " " * max(0, n - _dw(s))


ROLE = {
    "1F": "P1 上游·正向", "2R": "P1 上游·反向",
    "3F": "P2 下游·正向", "4R": "P2 下游·反向",
    "5F": "基因内·正向", "6R": "基因内·反向",
    "7F": "最外·正向",   "8R": "最外·反向",
}


def _rel(R, c):
    """「位置」列。负链基因的转录 5′ 端在基因组坐标更大的一侧，因此必须先按链翻转，
    不能直接用 c["g_start"] - R["start"]（v1.3 及以前的 bug：负链整列上下颠倒）。
    数字口径 = 引物与基因之间隔了几个碱基；跨边界时改报伸入基因内部多少 bp。"""
    s, e = c["g_start"], c["g_end"]
    gs, ge = R["start"], R["end"]
    plus = R["strand"] == "+"
    if e < gs:                                  # 基因组坐标更小的一侧
        return ("上游 %d" if plus else "下游 %d") % (gs - 1 - e)
    if s > ge:                                  # 基因组坐标更大的一侧
        return ("下游 %d" if plus else "上游 %d") % (s - 1 - ge)
    if s >= gs and e <= ge:                     # 整条在基因内
        return "基因内 %d" % ((s - gs) if plus else (ge - e))
    depth = min(e, ge) - max(s, gs) + 1         # 跨边界：伸进基因多少 bp
    if s < gs:
        return ("上游·伸入%d" if plus else "下游·伸入%d") % depth
    return ("下游·伸入%d" if plus else "上游·伸入%d") % depth


def render(R):
    if R.get("miss"):
        return "【未找到】%s\n   %s\n" % (R["gene"], R.get("error", ""))
    if R.get("failed"):
        return _render_fail(R)
    verdict, hard = _verdict(R)
    W = 100
    L = ["=" * W]
    L.append("【%s】%s" % (verdict, R["gene"]))
    L.append("%s:%d-%d(%s)   基因长 %d bp   标记盒 %s" % (
        R["seqid"], R["start"], R["end"], R["strand"], R["gene_len"], R.get("marker", "")))
    L.append("=" * W)
    if (R.get("poly_info") or {}).get("has_poly"):
        L.append("● " + R["poly_info"]["summary"])
    if R.get("ignored_tx"):
        L.append("○ 已忽略转录本：" + "、".join(R["ignored_tx"]))
    if hard:
        L.append("重点核对：")
        for x in hard:
            L.append("   ● " + x)
    if (R.get("poly_info") or {}).get("has_poly") or R.get("ignored_tx") or hard:
        L.append("")

    # ---- 一、位置 ----
    L.append("一、位置（5'→3' 转录方向）")
    L.append("   上游   7F — 1F ══════════ 2R      2R 距基因%s %d bp" % (
        "外" if R["margin_2R"] >= 0 else "内", abs(R["margin_2R"])))
    L.append("   基因   ├──────── %d bp ────────┤%s" % (
        R["gene_len"], ("   保留 2R %d / 3F %d bp" % (R["keep_2R"], R["keep_3F"]))
        if (R["keep_2R"] or R["keep_3F"]) else "   2R/3F 均未伸入"))
    L.append("   下游   3F ══════════ 4R — 8R      3F 距基因%s %d bp" % (
        "外" if R["margin_3F"] >= 0 else "内", abs(R["margin_3F"])))
    L.append("   内部   5F ───── 6R                 转化子筛查（KO 应无带）")
    L.append("")

    # ---- 二、引物 ----
    L.append("二、引物（8 条基因特异区，5'→3'；2R/3F 下单全长见 Excel/CSV「序列」列）")
    L.append(_pad("名", 4) + _pad("作用", 14) + _pad("基因特异序列", 26) +
             _pad("位置", 14) + _pad("Tm", 6) + _pad("GC%", 6) + _pad("命中", 5) + "备注")
    for k in ORDER:
        c = R["primers"][k]
        tag = []
        if c.get("other_gene"):
            kk = {"CDS": "CDS", "exon": "外显子", "UTR": "UTR", "intron": "内含子"}.get(c.get("other_kind"), "")
            if k in ("2R", "3F") and c.get("other_non_utr_bp", 0) > 0:
                tag.append("落%s·%s(%dbp)" % (c["other_gene"], kk, c.get("other_bp", 0)))
            elif k in ("2R", "3F") and c.get("utr"):
                tag.append("邻%s·UTR深%dbp" % (c["other_gene"], c.get("adj_utr_depth", 0)))
            else:
                tag.append("邻%s·%s" % (c["other_gene"], kk))
        elif k in ("2R", "3F") and c.get("utr"):
            tag.append("UTR深%dbp" % c.get("adj_utr_depth", 0))
        L.append(_pad(k, 4) + _pad(ROLE[k], 14) +
                 _pad(c["seq"], 26) +
                 _pad(_rel(R, c), 14) +
                 _pad("%.1f" % c["tm"], 6) + _pad("%.1f" % c["gc"], 6) +
                 _pad(c.get("spec", ""), 5) + " ".join(tag))
    L.append("   5′ 接头：%s（2R +%d nt / 3F +%d nt）"
             % (R.get("marker", ""), len(R.get("tails", ("", ""))[0]),
                len(R.get("tails", ("", ""))[1])))
    L.append("")

    # ---- 三、产物 ----
    L.append("三、产物")
    L.append("   P1 1F–2R   %5d bp     P2 3F–4R   %5d bp     内部 5F–6R   %5d bp" % (
        R["p1_len"], R["p2_len"], R["p56_len"]))
    L.append("   外侧 7F–8R  WT %d bp   KO≈%d bp（Δ %+d bp）" % (
        R["wt_len"], R["ko_len"], R["delta_len"]))
    if R["wt_len"] > 3000:
        L.append("   ⚠ WT >3 kb：需长片段高保真酶，适当延长延伸时间")
    L.append("")

    # ---- 四、分装 ----
    L.append("四、分装（每管仅加一对引物）")
    cmap = {(c["a"], c["b"]): c for c in R["cross"]}
    danger = []
    for a, b in (("1F", "2R"), ("3F", "4R"), ("5F", "6R"), ("7F", "8R")):
        c = cmap.get((a, b)) or cmap.get((b, a))
        if not c:
            continue
        bad = (c["td"] >= 55) or (c["run3"] >= 4)
        if bad:
            danger.append(a + "+" + b)
        L.append("   %s + %s   ΔG %+.2f   Td %4.0f℃   %s" % (
            _pad(a, 3), _pad(b, 3), c["dg"], c["td"],
            "⚠ 分开加样" if bad else "✓ 正常"))
    w = sorted(R["cross"], key=lambda x: x["dg"])[:2]
    line = "   最差配对：" + "、".join("%s/%s %+.2f" % (c["a"], c["b"], c["dg"]) for c in w)
    if danger:
        line += "（%s 达警戒线，按上述 4 对分开配）" % "、".join(danger)
    else:
        line += "（均在安全线内）"
    L.append(line)
    L.append("")

    # ---- 五、风险 ----
    L.append("五、风险与提示")
    must, note = _bucket(R.get("warnings", []))
    if not (must or note):
        L.append("   ✓ 未发现超阈值项")
    for x in must:
        L.append("   ● " + x)
    for x in note:
        L.append("   ○ " + x)
    L.append("")

    return "\n".join(L)


def export_csv(results, path):
    """与 Excel 用同一份列定义（engine.ROW_COLS / PROD_COLS），一张矩形表，不再错列。
    引物行填前 17 列、产物行填末 2 列，其余留空——这样任何一格都对得上表头。"""
    cols = engine.ROW_COLS
    prods = engine.PROD_COLS
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["基因"] + cols + prods)
        blanks = [""] * len(cols)
        for R in results:
            if R.get("failed"):
                w.writerow([R["gene"]] + blanks + ["设计失败", R["error"]])
                continue
            for r in R["rows"]:
                w.writerow([R["gene"]] + [r[k] for k in cols] + ["", ""])
            for nm, ln in engine.products(R):
                w.writerow([R["gene"]] + blanks + [nm, ln])


def export_xlsx(results, path, cfg=None):
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill, Alignment
    except ImportError:
        alt = os.path.splitext(path)[0] + ".csv"
        export_csv(results, alt)
        return alt
    wb = Workbook(); ws = wb.active; ws.title = "引物"
    head = ["基因"] + engine.ROW_COLS
    ws.append(head)
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="4472C4")
        c.alignment = Alignment(horizontal="center")
    for R in results:
        if R.get("failed"): continue
        for r in R["rows"]:
            ws.append([R["gene"]] + [r[k] for k in engine.ROW_COLS])

    ws2 = wb.create_sheet("产物与风险")
    ws2.append(["基因", "P1 1F-2R", "P2 3F-4R", "5F-6R", "7F-8R(WT)",
                "2R距基因", "3F距基因", "风险提示"])
    for c in ws2[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="4472C4")
    for R in results:
        if R.get("failed"):
            ws2.append([R["gene"], "", "", "", "", "", "", R["error"]])
            continue
        ws2.append([R["gene"], R["p1_len"], R["p2_len"], R["p56_len"], R["wt_len"],
                    R["margin_2R"], R["margin_3F"], "；".join(R["warnings"])])

    # 第三张表：版本/后端/日期/基因组——写论文方法部分与报问题时都要对得上
    ws3 = wb.create_sheet("元信息")
    m = engine.meta(cfg)
    ws3.append(["项", "值"])
    for c in ws3[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="4472C4")
    mk = next((R.get("marker") for R in results if R.get("marker")), "")
    tails = next((R.get("tails") for R in results if R.get("tails")), ("", ""))
    ign_all = sorted({t for R in results for t in (R.get("ignored_tx") or [])})
    mk_line = ("%s（2R 5′ +%d nt、3F 5′ +%d nt）" % (mk, len(tails[0]), len(tails[1]))
               if mk else "未记录")
    for k, v in (("工具版本", m["version"]), ("Tm/二级结构后端", "%s %s" % (m["backend"], m["backend_ver"])),
                 ("设计日期", m["date"]), ("基因组", m["genome"]),
                 ("筛选标记盒", mk_line),
                 ("2R 5′ 同源臂", tails[0] or ""), ("3F 5′ 同源臂", tails[1] or ""),
                 ("已忽略转录本", "、".join(ign_all) if ign_all else "无"),
                 ("设计规则", m["rules"]),
                 ("参考数据库", engine.WHEATSCAB_URL),
                 ("提示", "两种后端 Tm 绝对值可差 0.5–1 ℃，方法部分请写明后端")):
        ws3.append([k, str(v)])
    ws3.column_dimensions["A"].width = 20
    ws3.column_dimensions["B"].width = 66

    for i, wd in enumerate([14, 6, 52, 52, 30, 9, 6, 6, 10, 11, 11, 8, 8, 9, 9, 10, 7, 22], 1):
        ws.column_dimensions[chr(64 + i) if i <= 26 else "A" + chr(64 + i - 26)].width = wd
    for i, wd in enumerate([14, 12, 12, 10, 13, 11, 11, 60], 1):
        ws2.column_dimensions[chr(64 + i)].width = wd
    ws.freeze_panes = "A2"; ws2.freeze_panes = "A2"
    wb.save(path)
    return path


USAGE = ("用法：python3 designer.py [--marker HTK|G418] [--ignore TX1,TX2] 基因号 [基因号 …]\n"
         "      --marker 不写时默认 HTK；--ignore 可忽略指定转录本/基因（如 lncRNA 异构体）\n"
         "图形界面请用「启动.command」/「启动.bat」。")


def parse_args(argv):
    """极简参数解析：--marker HTK / --marker=G418 / --ignore TX1,TX2，其余都当基因号。"""
    marker, ignore_tx, genes, i = None, [], [], 0
    while i < len(argv):
        a = argv[i]
        if a == "--marker" and i + 1 < len(argv):
            marker = argv[i + 1]; i += 2; continue
        if a.startswith("--marker="):
            marker = a.split("=", 1)[1]; i += 1; continue
        if a == "--ignore" and i + 1 < len(argv):
            ignore_tx.append(argv[i + 1]); i += 2; continue
        if a.startswith("--ignore="):
            ignore_tx.append(a.split("=", 1)[1]); i += 1; continue
        genes.append(a); i += 1
    return genes, marker, ",".join(ignore_tx) if ignore_tx else None


def main():
    argv = sys.argv[1:]
    if not argv:
        print(USAGE)
        return
    genes, marker, ignore_tx = parse_args(argv)
    if not genes:
        print(USAGE)
        return
    rs, cfg = build(genes, marker=marker, ignore_tx=ignore_tx)
    print("".join(render(R) for R in rs))
    if rs:
        mk = next((R.get("marker") for R in rs if R.get("marker")), "")
        p = os.path.join(os.getcwd(), "_".join(R["gene"] for R in rs)[:60] +
                         "_引物_%s.csv" % mk)
        export_csv(rs, p); print("已导出：" + p)


if __name__ == "__main__":
    main()
