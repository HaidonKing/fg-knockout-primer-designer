#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tests/make_baseline.py —— 重算黄金测试基线

**只在确认 v1.4 的结果是对的之后才运行**。基线一旦重算，旧基线下能抓到的问题就再也看不见了。
新增靶基因时才应该用它追加，而不是在规则改动后无脑重跑。

用法：
  python3 tests/make_baseline.py            # 重算全部
  python3 tests/make_baseline.py FG2G33560  # 只重算/追加指定基因
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(HERE)
sys.path.insert(0, SRC)
sys.path.insert(0, os.path.join(SRC, "pylibs"))

import boot   # noqa: F401  （先选定后端，engine 依赖它）
import engine

# 已经下单的 6 组 + 两个回归用基因（正链 / 负链各一）
GENES = ["FG2G12520", "FG1G15140", "FG1G17720", "FG1G24370",
         "FG1G17270", "FG2G17820", "FG2G33560", "FG1G00280"]
# 基线按后端分开存：primer3 与纯 Python 兜底的打分不完全一致（实测选点会不同），
# 强行合成一份只会让两边都报假错。测试按当前后端自动挑对应文件。
BASE = os.path.join(HERE, "baseline_%s.json" % engine.BACKEND_MODEL)
KEYS = ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"]


def snapshot(R):
    return dict(
        primers={k: dict(seq=R["primers"][k]["seq"],
                         seq_full=R["primers"][k].get("seq_full", R["primers"][k]["seq"]),
                         g_start=R["primers"][k]["g_start"],
                         g_end=R["primers"][k]["g_end"],
                         tm=round(R["primers"][k]["tm"], 1))
                 for k in KEYS},
        p1_len=R["p1_len"], p2_len=R["p2_len"], p56_len=R["p56_len"], p78_len=R["p78_len"],
        margin_2R=R["margin_2R"], margin_3F=R["margin_3F"],
        keep_2R=R["keep_2R"], keep_3F=R["keep_3F"],
        gene_len=R["gene_len"], strand=R["strand"], seqid=R["seqid"],
        start=R["start"], end=R["end"])


def main():
    want = sys.argv[1:] or GENES
    cfg, genome, genes = engine.load_all(SRC)
    old = {}
    if os.path.exists(BASE):
        with open(BASE, encoding="utf-8") as fh:
            old = json.load(fh)
    data = dict(old)
    results, _miss = engine.design_many(genome, genes, cfg, want)
    for R in results:
        gid = R["gene"]
        if R.get("failed"):
            data[gid] = dict(failed=True, miss=bool(R.get("miss")), error=R.get("error", ""))
            print("✗ %s：%s" % (gid, R.get("error", "")[:80]))
        else:
            data[gid] = snapshot(R)
            print("✓ %s  P1=%d P2=%d 5F6R=%d 7F8R=%d" %
                  (gid, R["p1_len"], R["p2_len"], R["p56_len"], R["p78_len"]))
    data["_meta"] = dict(version=engine.VERSION, backend=engine.BACKEND_MODEL,
                         generated_by="tests/make_baseline.py",
                         backend_ver=engine.BACKEND_VER,
                         note="由 tests/make_baseline.py 生成；比对时序列/坐标/"
                              "产物长度按精确值，Tm 允许 ±1.5 ℃")
    with open(BASE, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, sort_keys=True)
    print("\n已写入 %s（后端 %s %s）" % (BASE, engine.BACKEND_MODEL, engine.BACKEND_VER))


if __name__ == "__main__":
    main()
