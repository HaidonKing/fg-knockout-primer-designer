#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tests/test_golden.py —— 黄金测试（stdlib unittest，pytest 也能直接收集）

跑法（在「源码」目录下）：
  python3 -m unittest discover -s tests -v
  python3 tests/test_golden.py
  pytest tests/                     # 装了 pytest 也行

比对口径：
  * 引物序列 / 坐标 / 产物长度 / 距基因距离 —— 精确相等（这些一旦变了就是结果变了）
  * Tm —— 允许 ±1.5 ℃（primer3 与纯 Python thermo 后端绝对值本来就差 0.5-1 ℃）
  * 后端从 py3.8 换到 3.11 时 Tm 会漂，但序列不应变；若序列变了说明规则真的动了，
    这种变化必须先人工确认，再决定是否用 make_baseline.py 更新基线。
"""
import json
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(HERE)
for p in (SRC, os.path.join(SRC, "pylibs")):
    if p not in sys.path:
        sys.path.insert(0, p)

import boot   # noqa: F401
import designer
import engine
import mut_primer
import schematic

KEYS = ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"]
TM_TOL = 1.5
_CACHE = {}


def baseline():
    """按当前后端挑基线：primer3 与纯 Python 兜底的候选排序不完全一致，
    两者各有一份基线；当前后端没有基线文件时整组跳过（而不是报假错）。"""
    path = os.path.join(HERE, "baseline_%s.json" % engine.BACKEND_MODEL)
    if not os.path.exists(path):
        raise unittest.SkipTest("没有 %s 后端的基线，先跑 tests/make_baseline.py" %
                                engine.BACKEND_MODEL)
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    d.pop("_meta", None)
    return d


def loaded():
    """整个测试只载入一次基因组、只设计一遍"""
    if not _CACHE:
        cfg, genome, genes = engine.load_all(SRC)
        want = sorted(baseline())
        results, _miss = engine.design_many(genome, genes, cfg, want)
        _CACHE["cfg"] = cfg
        _CACHE["genome"] = genome
        _CACHE["by_gene"] = {R["gene"]: R for R in results}
        _CACHE["genes"] = genes
    return _CACHE


class TestGolden(unittest.TestCase):
    def test_all_baseline_genes_designed(self):
        base = baseline()
        got = loaded()["by_gene"]
        for gid, exp in base.items():
            self.assertIn(gid, got, "基线里的基因没有进结果")
            if exp.get("failed"):
                self.assertTrue(got[gid].get("failed"), "%s 以前设计失败，现在却成功了" % gid)
            else:
                self.assertFalse(got[gid].get("failed"),
                                 "%s 设计失败：%s" % (gid, got[gid].get("error")))

    def test_primer_sequences_and_coords(self):
        base = baseline()
        got = loaded()["by_gene"]
        for gid, exp in base.items():
            if exp.get("failed"):
                continue
            R = got[gid]
            for k in KEYS:
                e, a = exp["primers"][k], R["primers"][k]
                self.assertEqual(e["seq"], a["seq"], "%s %s 序列变了" % (gid, k))
                self.assertEqual(e["seq_full"], a.get("seq_full", a["seq"]),
                                 "%s %s 含接头全长变了" % (gid, k))
                self.assertEqual((e["g_start"], e["g_end"]), (a["g_start"], a["g_end"]),
                                 "%s %s 坐标变了" % (gid, k))
                self.assertAlmostEqual(e["tm"], a["tm"], delta=TM_TOL,
                                       msg="%s %s Tm 偏移超过 %.1f ℃" % (gid, k, TM_TOL))

    def test_amplicons_and_margins(self):
        base = baseline()
        got = loaded()["by_gene"]
        for gid, exp in base.items():
            if exp.get("failed"):
                continue
            R = got[gid]
            for f in ("p1_len", "p2_len", "p56_len", "p78_len",
                      "margin_2R", "margin_3F", "keep_2R", "keep_3F", "gene_len"):
                self.assertEqual(exp[f], R[f], "%s 的 %s 变了（%r → %r）" % (gid, f, exp[f], R[f]))

    def test_arm_lengths_in_rule(self):
        """黄金值本身也要满足规则，否则说明候选池/边界条件被改坏了"""
        cfg = loaded()["cfg"]
        for gid, R in loaded()["by_gene"].items():
            if R.get("failed"):
                continue
            self.assertTrue(cfg["p1"][0] <= R["p1_len"] <= cfg["p1"][1], "%s P1 越界" % gid)
            self.assertTrue(cfg["p2"][0] <= R["p2_len"] <= cfg["p2"][1], "%s P2 越界" % gid)
            # 基因太短时设计器会主动放宽 5F/6R 的下限（lo = min(lo, max(60, n//2))），
            # 所以这里按「实际生效的下限」断言，否则短基因会假报越界
            lo56 = min(cfg["p56"][0], max(60, R["gene_len"] // 2))
            self.assertTrue(lo56 <= R["p56_len"] <= cfg["p56"][1],
                            "%s 5F-6R 越界（%d，允许 %d-%d）"
                            % (gid, R["p56_len"], lo56, cfg["p56"][1]))
            for k in KEYS:
                c = R["primers"][k]
                self.assertTrue(cfg["len"][0] <= c["L"] <= cfg["len"][1],
                                "%s %s 长度越界" % (gid, k))
                self.assertTrue(cfg["gc"][0] <= c["gc"] <= cfg["gc"][1],
                                "%s %s GC 越界" % (gid, k))
                # 2R/3F 不许压在其他基因的非 UTR 主体（CDS/外显子/内含子）上（硬约束）；
                # 邻基因 UTR 按 v1.6 规则采用深入递增加权软避让
                if k in ("2R", "3F"):
                    self.assertFalse(c.get("other_non_utr_bp"),
                                     "%s %s 压在 %s 的非 UTR 主体上" % (gid, k, c.get("other_gene")))


class TestMarkerTails(unittest.TestCase):
    """v1.5：两套筛选标记盒（HTK / G418）。臂只贴到 2R、3F 的 5′ 端，不参与选点。"""

    GID = "FG2G33560"

    _PAIR = None

    def _pair(self):
        if TestMarkerTails._PAIR is None:      # 两种盒各设计一次，本类内共用
            c = loaded()
            cfg, genes, genome = c["cfg"], c["genes"], c["genome"]
            out = {}
            for mk in cfg["markers"]:
                out[mk] = engine.design(genome, genes[self.GID], cfg, self.GID, marker=mk)
            TestMarkerTails._PAIR = (cfg, out)
        return TestMarkerTails._PAIR

    def test_tails_prefix_only_2r_and_3f(self):
        cfg, res = self._pair()
        for mk, R in res.items():
            t2, t3 = engine.marker_tails(cfg, mk)
            self.assertEqual(R["marker"], mk)
            self.assertEqual(R["tails"], (t2, t3))
            self.assertEqual(R["primers"]["2R"]["seq_full"], t2 + R["primers"]["2R"]["seq"])
            self.assertEqual(R["primers"]["3F"]["seq_full"], t3 + R["primers"]["3F"]["seq"])
            for k in ("1F", "4R", "5F", "6R", "7F", "8R"):
                c = R["primers"][k]
                self.assertEqual(c.get("seq_full", c["seq"]), c["seq"], "%s 不该带臂" % k)
                self.assertFalse(c.get("tail"), "%s 不该记臂序列" % k)

    def test_switching_marker_does_not_move_primers(self):
        cfg, res = self._pair()
        a, b = res["HTK"], res["G418"]
        for k in KEYS:
            self.assertEqual(a["primers"][k]["seq"], b["primers"][k]["seq"],
                             "%s 的基因特异区换盒后不应变化" % k)
            self.assertEqual((a["primers"][k]["g_start"], a["primers"][k]["g_end"]),
                             (b["primers"][k]["g_start"], b["primers"][k]["g_end"]))
        for f in ("p1_len", "p2_len", "p56_len", "p78_len", "margin_2R", "margin_3F"):
            self.assertEqual(a[f], b[f], "%s 换盒后不应变化" % f)

    def test_unknown_marker_raises(self):
        cfg = loaded()["cfg"]
        for bad in ("NAT", "", None, "g418"):
            with self.assertRaises(ValueError):
                engine.marker_tails(cfg, bad)

    def test_marker_recorded_in_rows(self):
        for gid, R in loaded()["by_gene"].items():
            if R.get("failed"):
                continue
            for row in R["rows"]:
                self.assertIn(row["标记盒"], engine.CFG["markers"])


class TestPositionColumn(unittest.TestCase):
    """回归：负链基因的「位置」列曾经整列上下颠倒（v1.3 bug）"""

    def test_negative_strand_directions(self):
        got = loaded()["by_gene"]
        negs = [g for g, R in got.items() if not R.get("failed") and R["strand"] == "-"]
        self.assertTrue(negs, "基线里应当至少有一个负链基因")
        for gid in negs:
            R = got[gid]
            # 负链：2R 在转录上游，1F 在 2R 之外更远的上游；3F 在下游
            self.assertTrue(designer._rel(R, R["primers"]["2R"]).startswith("上游"),
                            "%s 2R 应在上游" % gid)
            self.assertTrue(designer._rel(R, R["primers"]["3F"]).startswith("下游"),
                            "%s 3F 应在下游" % gid)
            self.assertGreaterEqual(R["margin_2R"], 0)
            self.assertGreaterEqual(R["margin_3F"], 0)

    def test_rel_matches_margin(self):
        for gid, R in loaded()["by_gene"].items():
            if R.get("failed"):
                continue
            for k, m in (("2R", "margin_2R"), ("3F", "margin_3F")):
                rel = designer._rel(R, R["primers"][k])
                if R[m] >= 0:
                    self.assertTrue(rel.endswith(" %d" % R[m]),
                                    "%s %s 位置列(%s) 与 %s(%d) 不一致"
                                    % (gid, k, rel, m, R[m]))


class TestExports(unittest.TestCase):
    def test_rows_have_all_columns(self):
        for gid, R in loaded()["by_gene"].items():
            if R.get("failed"):
                continue
            for row in R["rows"]:
                self.assertEqual(set(row), set(engine.ROW_COLS), "%s 行字段不全" % gid)
                if row["接头"]:
                    self.assertEqual(len(row["序列"]),
                                     len(row["基因特异区"]) + len(row["接头"].split(" ")[0]),
                                     "%s 序列 != 特异区 + 接头" % gid)
                else:
                    self.assertEqual(len(row["序列"]), len(row["基因特异区"]),
                                     "%s 无接头时序列应与特异区等长" % gid)

    def test_csv_is_rectangular(self):
        import csv
        import tempfile
        rows = [R for R in loaded()["by_gene"].values() if not R.get("failed")]
        fd, path = tempfile.mkstemp(suffix=".csv")
        os.close(fd)
        try:
            designer.export_csv(rows, path)
            with open(path, encoding="utf-8-sig") as fh:
                grid = list(csv.reader(fh))
            n = len(grid[0])
            self.assertEqual(n, 1 + len(engine.ROW_COLS) + len(engine.PROD_COLS))
            for i, r in enumerate(grid[1:], 2):
                self.assertEqual(len(r), n, "第 %d 行列数不对（%d ≠ %d）" % (i, len(r), n))
        finally:
            os.remove(path)

    def test_xlsx_fallback_returns_real_path(self):
        """缺 openpyxl 时必须返回 .csv 的真实路径，否则网页会下载空文件"""
        import tempfile
        rows = [R for R in loaded()["by_gene"].values() if not R.get("failed")]
        fd, path = tempfile.mkstemp(suffix=".xlsx")
        os.close(fd)
        try:
            real = designer.export_xlsx(rows, path)
            self.assertTrue(os.path.exists(real) and os.path.getsize(real) > 0)
            self.assertIn(os.path.splitext(real)[1], (".xlsx", ".csv"))
        finally:
            for p in {path, os.path.splitext(path)[0] + ".csv"}:
                if os.path.exists(p):
                    os.remove(p)


class TestSchematic(unittest.TestCase):
    def test_svg_contains_everything(self):
        for gid, R in loaded()["by_gene"].items():
            if R.get("failed"):
                continue
            svg = schematic.build(R)
            self.assertTrue(svg.startswith("<svg"), "%s 不是 SVG" % gid)
            self.assertTrue(svg.endswith("</svg>"))
            self.assertIn("viewBox", svg)
            for k in KEYS:
                # 伸入基因内部的引物标签带 *（如 3F*），所以按正则匹配
                self.assertRegex(svg, r">%s\*?</text>" % k, "%s 图里缺 %s 标签" % (gid, k))
            self.assertIn(R["gene"], svg)
            # 邻居基因必须画进去（±5 kb 内）
            for n in R["neighbors"]:
                if n["gene"] != gid:
                    self.assertIn(n["gene"], svg, "%s 图里缺邻居 %s" % (gid, n["gene"]))

    def test_svg_escapes_gene_id(self):
        R = dict(loaded()["by_gene"]["FG2G33560"])
        R["gene"] = "<script>x</script>"
        svg = schematic.build(R)
        self.assertNotIn("<script", svg)
        self.assertIn("&lt;script&gt;", svg)

    def test_failed_svg_schematic(self):
        c = loaded()
        rs, _ = engine.design_many(c["genome"], c["genes"], c["cfg"], ["FG1G00990"], marker="HTK")
        R = rs[0]
        self.assertTrue(R.get("failed"))
        svg = schematic.build_failed(R)
        self.assertTrue(svg.startswith("<svg") and svg.endswith("</svg>"))
        self.assertIn("无法自动设计", svg)
        self.assertIn("FG1G00990", svg)
        self.assertIn("FG1G01000", svg)
        self.assertIn("最近空位", svg)


class TestV16Features(unittest.TestCase):
    def test_multi_reference_alias_resolved(self):
        genes = loaded()["genes"]
        # FG1G00010 同时合并了 FGSG_14030 和 FGSG_14029
        self.assertEqual(engine.resolve("FGSG_14030", genes), "FG1G00010")
        self.assertEqual(engine.resolve("FGSG_14029", genes), "FG1G00010")

    def test_polycistron_detected(self):
        genes = loaded()["genes"]
        p = engine.polycistron_info("FG1G00010", genes["FG1G00010"], [])
        self.assertTrue(p["has_poly"])
        self.assertIn("FGSG_14029", p["summary"])
        self.assertIn("FGSG_14030", p["summary"])

    def test_lnc_detection_and_ignore_unblocks_FG3G07700(self):
        c = loaded()
        hits = engine.inspect_lnc(c["genes"], ["FG3G07700"])
        self.assertTrue(hits)
        adj_txs = [x["tx"] for x in hits[0]["adj_lnc"]]
        self.assertIn("FG3G07710T0", adj_txs)
        # 忽略阻挡的 lncRNA 转录本后，FG3G07700 应可成功设计
        rs, _ = engine.design_many(c["genome"], c["genes"], c["cfg"],
                                   ["FG3G07700"], marker="HTK", ignore_tx="FG3G07710T0")
        R = rs[0]
        self.assertFalse(R.get("failed"), "忽略 FG3G07710T0 后仍失败：%s" % R.get("error"))
        self.assertIn("FG3G07710T0", R.get("ignored_tx", []))
        self.assertIn(engine.NEIGHBOR_WARN, R["warnings"])
        svg = schematic.build(R)
        self.assertIn("已忽略", svg)

    def test_utr_depth_increases_penalty(self):
        # 模拟一个有 200 bp 5′ UTR 的相邻基因（1000..1500, UTR=1000..1200）
        fake_g = dict(start=1000, end=1500, strand="+", utr=[(1000, 1200)], cds=[(1201, 1500)],
                      exon_sets=[[(1000, 1500)]], all_lnc=False)
        bp1, d1, _ = engine._utr_depth_in_gene(fake_g, 990, 1009)    # 浅触 10 bp
        bp2, d2, _ = engine._utr_depth_in_gene(fake_g, 1150, 1169)   # 深入 UTR 170 bp
        self.assertGreater(d2, d1)
        def pen(bp, d, L=20):
            return min(engine.CFG["p_utr_cap"],
                       engine.CFG["p_utr"] + engine.CFG["p_utr_frac"] * (bp / L) + engine.CFG["p_utr_depth"] * d)
        self.assertGreater(pen(bp2, d2), pen(bp1, d1))
        # 即使深入 UTR 很深，罚分也必须封顶且严格低于非 UTR 主体（CDS）罚分
        self.assertLess(pen(20, 5000, 20), engine.CFG["p_other"])

    def test_neighbor_warning_only_for_2r_3f_or_close(self):
        c = loaded()
        # FG2G33560 的 2R/3F 均在基因外且距邻基因 > 500 bp，4R/8R 在邻基因上不应触发「深入」或邻基因效应警告
        R = c["by_gene"]["FG2G33560"]
        self.assertFalse(any("深入" in w for w in R["warnings"]), "非 2R/3F 引物不应出现深入提示")
        # FG1G24370 的 3F 伸入基因且涉及邻基因 UTR，必须出现深入提示和邻基因效应警告
        R2 = c["by_gene"]["FG1G24370"]
        self.assertTrue(any("3F 涉及邻基因" in w and "深入" in w for w in R2["warnings"]))
        self.assertIn(engine.NEIGHBOR_WARN, R2["warnings"])

    def test_meta_respects_custom_cfg(self):
        cfg = dict(engine.CFG, len=(18, 25))
        m = engine.meta(cfg)
        self.assertEqual(m["version"], "1.7")
        self.assertIn("18-25", m["rules"])


class TestMutPrimer(unittest.TestCase):
    def test_four_examples_all_work(self):
        c = loaded()
        cases = [
            ("FG2G33560", "125C>G", 1, "missense"),
            ("FG1G15140", "250G", 1, "missense"),
            ("FG1G00280", "300C>T", 1, "synonymous"),
            ("FG2G33560", "125C>G, 300C>T", 2, None),
        ]
        for gid, muts, expect_n, expect_kind in cases:
            R = mut_primer.design_mutations(c["genome"], c["genes"], c["cfg"], gid, muts)
            self.assertEqual(len(R["items"]), expect_n, "%s %s 数量不对" % (gid, muts))
            self.assertTrue(R["svg"].startswith("<svg") and R["svg"].endswith("</svg>"))
            for it in R["items"]:
                p = it["pair"]
                # 等长完全反向互补校验
                self.assertEqual(p["seq_r"], engine.rc(p["seq_f"]))
                self.assertEqual(len(p["seq_f"]), p["L"])
                # 7F-Mut-R 与 Mut-F-8R 精确守恒
                self.assertIsNotNone(it["left_len"])
                self.assertEqual(it["left_len"] + it["right_len"] - p["L"], it["full_len"])
                # 含错配结合 WT 的 Tm 应贴近 7F/8R（容差考虑等长重叠正反链错配不对称性）
                self.assertLessEqual(abs(it["dtm_left"]), 5.0, "%s %s 左 ΔTm 偏大: %s" % (gid, muts, it["dtm_left"]))
                self.assertLessEqual(abs(it["dtm_right"]), 5.0, "%s %s 右 ΔTm 偏大: %s" % (gid, muts, it["dtm_right"]))
                if gid in ("FG1G15140", "FG1G00280"):
                    self.assertLessEqual(abs(it["dtm_left"]), 1.5)
                    self.assertLessEqual(abs(it["dtm_right"]), 1.5)
                self.assertIsNotNone(it["ta_left"])
                self.assertIsNotNone(it["ta_right"])
                if expect_kind:
                    self.assertEqual(it["aa"]["kind"], expect_kind)

    def test_wrong_wt_base_raises(self):
        c = loaded()
        with self.assertRaises(ValueError):
            mut_primer.design_mutations(c["genome"], c["genes"], c["cfg"], "FG2G33560", "125A>G")

    def test_same_base_raises(self):
        c = loaded()
        with self.assertRaises(ValueError):
            mut_primer.design_mutations(c["genome"], c["genes"], c["cfg"], "FG2G33560", "125C>C")

    def test_csv_export_rectangular(self):
        import csv
        import tempfile
        c = loaded()
        R = mut_primer.design_mutations(c["genome"], c["genes"], c["cfg"], "FG2G33560", "125C>G, 300C>T")
        fd, path = tempfile.mkstemp(suffix=".csv")
        os.close(fd)
        try:
            mut_primer.export_mut_csv(R, path)
            with open(path, encoding="utf-8-sig") as fh:
                grid = list(csv.reader(fh))
            n = len(mut_primer.MUT_COLS)
            self.assertEqual(len(grid[0]), n)
            for row in grid[1:]:
                self.assertEqual(len(row), n)
        finally:
            os.remove(path)


if __name__ == "__main__":
    unittest.main(verbosity=2)
