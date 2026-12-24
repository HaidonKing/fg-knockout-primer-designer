# 禾谷镰孢基因敲除与回补点突变引物设计工具

<p align="center">
  <strong>Fusarium graminearum Knockout (1F–8R) & Complementation Point-Mutation Primer Designer</strong>
</p>

<p align="center">
  <img alt="Version" src="https://img.shields.io/badge/version-v1.7-2C4457" />
  <img alt="Python" src="https://img.shields.io/badge/python-3.9--3.13-4A7F63" />
  <img alt="License" src="https://img.shields.io/badge/license-MIT-blue" />
  <img alt="Platform" src="https://img.shields.io/badge/platform-macOS%20%7C%20Windows%20%7C%20Linux-lightgrey" />
</p>

<p align="center">
  <a href="./README.md">中文</a> · <a href="./README_EN.md">English</a> · <a href="./docs/USER_GUIDE.md">详细使用说明</a> · <a href="./CHANGELOG.md">更新日志</a>
</p>

面向禾谷镰孢（*Fusarium graminearum* PH-1）的一站式本地引物设计工具，涵盖 **split-marker 基因敲除引物（1F–8R）** 与 **重叠延伸回补点突变引物（Mut-F / Mut-R）**，支持本地网页界面与命令行批量设计、SVG/PNG 矢量模式图导出及 Excel/CSV 标准下单表导出。

![位置模式图示例](docs/images/schematic-example.png)

## 核心特性

### 1. 基因敲除引物设计（1F–8R）
- **标准 split-marker 布局**：自动设计上游同源臂 `1F/2R`（P1，800–1200 bp）、下游同源臂 `3F/4R`（P2，800–1200 bp）、基因内部检测 `5F/6R`（400–900 bp）及外侧跨接头确认 `7F/8R`。
- **双筛选标记盒切换**：内置 **HTK（潮霉素）** 与 **G418（遗传霉素）** 两套 5′ 同源臂接头。网页端强制先选盒再生成，仅在最后一步拼接接头，**不影响选点与打分**；同一基因换盒时 8 条基因特异区完全一致。
- **精细化邻基因与 UTR 避让**：
  - `2R/3F` 硬性避开邻基因 CDS/非 UTR 主体；
  - 对邻基因 UTR 按重叠占比与深入深度递增罚分（封顶低于 CDS）；
  - 空间不足时按 `250 → 600 → 1000 bp` 分档放宽，必要时允许伸入目标基因内部并标明保留碱基数；
  - 涉邻基因效应或紧邻（≤500 bp）时自动给出 RT-qPCR 与回补验证警示。
- **lncRNA 异构体引导与顺反子识别**：解析 GFF3 全部 `reference_id`、CDS 与 `transcript_type=lncRNA`，检测到未忽略的 lncRNA 时弹窗列出并附 [wheatscab.com](http://www.wheatscab.com) 链接，支持勾选或手动忽略指定转录本后重算；自动提示疑似顺反子/融合注释结构。
- **全基因组特异性扫描**：基于双链 **3′ 末 8-mer 精确种子 + 全程 ≤2 错配** 的本地快速扫描（下单前仍建议用 Primer-BLAST 复核）。
- **高质量内嵌 SVG 模式图**：纯 Python 字符串生成，无需 matplotlib。支持成功/失败两类风格一致的模式图，鼠标悬停查看引物详情，支持一键导出 **SVG** 与 **3× 分辨率 PNG**。

### 2. 回补点突变引物设计（Mut-F / Mut-R）
- 与 1F–8R 共享基因组数据，顶部 Tab 自由切换。
- 基于 GFF3 CDS 拼接（负链反向互补），默认选用最长非 lncRNA CDS 转录本并支持切换。
- 支持单点突变输入（如 `125C>G` 校验 WT 碱基，或 `125G` 简写，一次可输入多个各自独立输出）。
- 采用 **等长重叠（完全反向互补）** 设计，翼区严格沿基因组真实 DNA（含内含子）延伸；通过 `primer3` 直接计算含 1 处错配结合 WT 模板的 Tm，自动贴近 `7F/8R` 的 Tm 并给出建议退火温度 Ta。
- 自动复用或计算 `7F/8R`，估算 `7F–Mut-R` / `Mut-F–8R` / 融合全长产物长度，附示意图与独立 Excel/CSV 导出。

### 3. 双后端热力学引擎与零重型依赖
- **首选后端**：`primer3-py`（通过子进程探针隔离加载，防 C 扩展异常崩溃）。
- **兜底后端**：内置纯 Python SantaLucia 1998 最近邻热力学模型（`thermo.py`），无 `primer3` 时自动降级并在界面与元信息表中显著标注。
- 除 `primer3-py` 与 `openpyxl`（可选，缺失时自动退回 CSV 导出）外，无其他第三方依赖。

---

## 快速开始

### 环境要求
- **Python 3.9–3.13**（推荐，便于安装预编译 `primer3-py` wheel）
- 操作系统：macOS、Windows 或 Linux

### 安装

```bash
git clone https://github.com/HaidonKing/fg-knockout-primer-designer.git
cd fg-knockout-primer-designer

python3 -m venv .venv
# macOS / Linux
source .venv/bin/activate
# Windows (PowerShell)
# .venv\Scripts\Activate.ps1

pip install -r requirements.txt
```

也可以以可编辑模式安装命令行入口（`fg-primer-web` / `fg-primer-cli`）：

```bash
pip install -e ".[dev]"
```

### 方式一：本地网页界面（推荐）

```bash
python3 webui.py
```

或使用平台启动脚本：
- macOS：双击 [scripts/launch_mac.command](scripts/launch_mac.command)
- Windows：双击 [scripts/launch_windows.bat](scripts/launch_windows.bat)

程序会在 `127.0.0.1` 的随机空闲端口启动服务并自动打开浏览器：
1. 输入基因号（支持 `FG2G33560`、`FG1G15140T0`、`FGSG_02378` 等，支持空格/逗号/换行批量输入）。
2. 先选择筛选标记盒 **HTK** 或 **G418**，再点击「生成引物」。
3. 查看结果卡片顶部的模式图与五节文字报告（位置、引物、产物、分装、风险与提示）。
4. 使用「导出 Excel」「导出 CSV」「存 SVG」「存 PNG」或「复制全部引物序列」。
5. 使用完毕后点击页面右上角「退出程序」。

### 方式二：命令行模式

```bash
# 使用 HTK 标记盒（默认）
python3 designer.py FG2G33560 FG1G15140

# 指定 G418 标记盒并忽略指定 lncRNA 转录本
python3 designer.py --marker G418 --ignore FG3G07710T0 FG3G07700
```

导出文件位于当前工作目录下，命名格式为 `<基因号>_引物_<标记盒>.csv`。

---

## 导出表格口径

Excel 工作簿包含三张工作表：
1. **引物**：包含 **「序列」**（含 5′ 同源臂接头，**下单直接照此列抄写**）、**「基因特异区」**（不含接头，用于 Primer-BLAST 复核）、**「接头」**、**「标记盒」**、坐标、Tm、GC%、二级结构与命中数等完整字段。
2. **产物与风险**：P1 / P2 / 5F–6R / 7F–8R (WT) 产物长度、2R/3F 距基因边界距离及风险提示汇总。
3. **元信息**：工具版本、热力学后端与版本、设计日期、基因组标签、筛选标记盒及两条 5′ 臂完整序列、已忽略转录本与规则摘要，便于论文方法学撰写与订单复核。

CSV 导出与 Excel 使用同一份列定义，为规整矩形表。

---

## 自定义配置

将 [config.json.example](config.json.example) 复制为 `config.json` 后按需修改参数，重启程序即可生效（`config.json` 已被 `.gitignore` 忽略，不会被误提交）：

```bash
cp config.json.example config.json
```

常用可调项：
- 引物长度 `len`、GC 区间 `gc`、Tm 区间 `tm`、连续同碱基上限 `poly`
- 边界放宽档位 `margin_tiers`、同源臂长度 `p1` / `p2`、内部检测 `p56`、外侧距离 `gap7` / `gap8`
- 邻基因 UTR 软避让与伸入罚分权重（`p_utr`, `p_utr_frac`, `p_utr_depth`, `p_utr_cap`, `p_other`, `p_inside`）
- 筛选标记盒 `markers`：新增第三种抗性盒（如 NAT / bar）只需添加一行 `[2R 5′臂, 3F 5′臂]`

---

## 项目结构

```text
.
├── .github/                  # Issue / PR 模板与 GitHub Actions CI 工作流
├── data/                     # 参考基因组与 GFF3 注释数据（详见 data/README.md）
├── docs/                     # 详细使用说明与示例图片
├── scripts/                  # macOS / Windows 快捷启动脚本
├── tests/                    # 黄金回归测试与双后端基线（primer3 / thermo）
├── boot.py                   # 依赖引导与子进程隔离探针
├── config.json.example       # 可调阈值与筛选标记盒配置模板
├── designer.py               # 命令行入口、五节报告渲染与 CSV/Excel 导出
├── engine.py                 # 核心设计引擎（GFF3 解析、索引、避让、打分、特异性扫描）
├── mut_primer.py             # 回补点突变引物设计（Mut-F / Mut-R）与导出
├── page.html                 # 本地网页前端界面
├── pyproject.toml            # Python 项目元数据与打包配置
├── requirements.txt          # 运行时依赖
├── requirements-dev.txt      # 开发与测试依赖
├── schematic.py              # 纯 Python SVG 位置模式图与失败诊断图绘制
├── thermo.py                 # 纯 Python SantaLucia 1998 最近邻热力学兜底模型
└── webui.py                  # 本地 HTTP 服务（仅绑定 127.0.0.1）
```

---

## 运行测试

```bash
python3 -m unittest discover -s tests -v
# 或
pytest
```

测试完整运行约 30–40 秒，会按当前后端自动选择 `tests/baseline_primer3.json` 或 `tests/baseline_thermo.json`，校验：
- 8 个基线靶基因的引物序列、含接头全长、坐标、产物长度与边界距离（精确匹配）；
- Tm（允许 ±1.5 ℃）；
- HTK / G418 切换不改变选点、负链「位置」列方向回归、CSV/XLSX 导出格式；
- SVG 模式图与失败诊断图、lncRNA 忽略与顺反子识别、UTR 深入罚分；
- 4 组回补点突变真实用例与异常校验。

> **注意**：请勿在未核实变更原因前无脑重算基线文件（`tests/make_baseline.py`）。

---

## 数据来源与说明

`data/` 目录内置了禾谷镰孢 PH-1 参考基因组与注释文件，以便克隆后开箱即用和运行 CI 回归测试：
- `data/genome.fa.gz`（~11 MB，6 条序列：`Chr1`–`Chr4`, `Mt`, `HG970330`）
- `data/ann.gff3.gz`（~3.0 MB，GFF3 注释，头信息注明 `strain Fusarium graminearum PH-1`、`Northwest A&F University (NWAFU), Yangling`、`http://fgbase.wheatscab.com`）

详情与校验说明见 [data/README.md](data/README.md)。

---

## 重要提醒

- **关于两种计算后端**：`primer3` 与纯 Python `thermo.py` 的发夹/二聚 ΔG 计算存在差异，可能导致选点结果不同。**同一批实验基因请固定使用同一后端（推荐使用 `primer3`）**，并在论文方法学部分注明所用后端与工具版本。
- **下单前务必复核**：本工具内置的特异性扫描采用 8-mer 精确种子本地匹配，**不能替代 NCBI Primer-BLAST**。下单前请点击「复制全部引物序列」粘贴至 Primer-BLAST 复核特异性，并核对筛选标记盒载体同源臂序列。

---

## 许可证

本项目代码采用 [MIT License](LICENSE) 开源。内置基因组与注释数据的版权与引用归属见 [data/README.md](data/README.md)。
