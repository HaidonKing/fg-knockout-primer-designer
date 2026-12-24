# 参考数据说明 / Reference Data

本目录包含工具运行与黄金回归测试所需的 *Fusarium graminearum* PH-1 参考基因组与注释文件：

| 文件 | 大小 | 说明 |
| --- | --- | --- |
| `genome.fa.gz` | ~11 MB | 6 条序列：`Chr1` (11,760,829 bp)、`Chr2` (8,998,191 bp)、`Chr3` (7,793,470 bp)、`Chr4` (9,395,113 bp)、`Mt` (95,638 bp)、`HG970330` (5,846 bp) |
| `ann.gff3.gz` | ~3.0 MB | GFF3 基因结构注释（含 CDS、UTR、`reference_id` 别名及 `transcript_type=lncRNA` 标记） |

## 数据来源

根据 `ann.gff3.gz` 文件头信息：

```text
#!strain Fusarium graminearum PH-1
#!release Northwest A&F Univeristy (NWAFU), Yangling
#!release-url http://fgbase.wheatscab.com
```

`genome.fa.gz` FASTA 标题同样标记为 `YL1` 版本（例如 `>Chr1 dna:chromosome chromosome:YL1:11760829`）。

> **提示**：当前 `engine.py` 中的展示常量 `GENOME_TAG` 仍写作 `"Fusarium_graminearum PH-1 (ASM24013v3, 6 contigs)"`。如论文方法学需要严格区分装配版本号，请以实际使用的参考基因组来源（`YL1` / `fgbase.wheatscab.com`）为准。

## 版权与使用说明

基因组与注释文件的知识产权与引用要求归原发布机构（西北农林科技大学 / `fgbase.wheatscab.com`）所有。在学术发表中使用相关数据时，请引用对应的原始文献与数据库。

如需替换其他版本或物种的基因组，只需保持以下文件名与格式即可（注意 `config.json` 与 `tests/baseline_*.json` 仅针对本套数据标定）：
- `data/genome.fa.gz`
- `data/ann.gff3.gz`
