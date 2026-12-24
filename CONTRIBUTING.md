# 贡献指南

感谢关注并欢迎为 **禾谷镰孢基因敲除与回补点突变引物设计工具** 提交 Issue 或 Pull Request！

## 开发环境搭建

建议使用 Python 3.9–3.13，并安装 `primer3-py` 以确保与官方基线结果一致：

```bash
git clone https://github.com/HaidonKing/fg-knockout-primer-designer.git
cd fg-knockout-primer-designer

python3 -m venv .venv
# macOS / Linux
source .venv/bin/activate
# Windows (PowerShell)
# .venv\Scripts\Activate.ps1

pip install -r requirements-dev.txt
```

## 运行测试

本项目采用标准库 `unittest` 编写黄金回归测试（也支持 `pytest` 直接运行）：

```bash
python3 -m unittest discover -s tests -v
# 或
pytest
```

测试完整运行约 30–40 秒（需要载入基因组并设计 8 个基线基因及 4 条点突变用例）。

### 关于双后端与黄金基线

- **首选后端**：`primer3`（`primer3-py` 2.4.0）→ 对应 `tests/baseline_primer3.json`
- **兜底后端**：`thermo`（纯 Python `thermo.py`）→ 对应 `tests/baseline_thermo.json`

由于两套算法的发夹/二聚体 ΔG 计算存在差异，候选排序可能不同。提交代码时请留意：

1. **不要**在未弄清变化原因前直接重算 `tests/baseline_*.json`。
2. 如确系规则有意调整，请先在 PR 中说明变更前后差异及生物学理由，确认无误后再运行：
   ```bash
   python3 tests/make_baseline.py
   ```
3. 提交 PR 前请确保运行的是 `primer3` 后端，或明确注明测试所用后端。

## 代码与文档规范

- 保持 **UTF-8** 编码与 **LF** 换行符（`.bat` / `.cmd` 使用 CRLF，已通过 `.editorconfig` 和 `.gitattributes` 约定）。
- 新增模块需保持与现有「零重型依赖」风格一致（避免引入 numpy / pandas / matplotlib 等大体积依赖，方便打包分发）。
- 网页模式图（`schematic.py`）继续采用纯字符串拼装 SVG，且所有外部文本必须经 `html.escape()` 转义。
- 若新增功能或修改规则，请同步更新 `README.md`、`CHANGELOG.md` 和 `docs/USER_GUIDE.md`。
- 请勿提交本地 `config.json`、日志（`startup_log.txt` / `启动日志.txt`）、导出 CSV/XLSX 或 macOS 生成的 `._*` 文件。

## 分支与提交建议

- 从 `main` 切出功能分支（如 `feat/add-nat-marker` 或 `fix/utr-penalty`）。
- 推荐使用 [Conventional Commits](https://www.conventionalcommits.org/) 风格编写 commit message：
  - `feat: add NAT selection marker support`
  - `fix: handle negative-strand coordinate display`
  - `docs: update README installation steps`
  - `test: add regression test for lncRNA ignore`
