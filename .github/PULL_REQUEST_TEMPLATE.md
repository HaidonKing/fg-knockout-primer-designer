## 变更说明

请简要说明本次 PR 的目的、背景以及主要改动内容。

## 变更类型

- [ ] Bug 修复（Bug fix）
- [ ] 新功能（New feature）
- [ ] 算法/规则调整（Rule/scoring change — **请注意是否影响已下单引物口径**）
- [ ] 文档更新（Documentation）
- [ ] 重构/性能优化（Refactor/Performance）
- [ ] 测试/CI（Tests/CI）

## 自检清单

- [ ] 已运行测试：`python -m unittest discover -s tests -v`（如有条件，在 `primer3` 后端下通过）
- [ ] 如果改动影响了引物选点结果，已在 PR 描述中说明原因，并确认是否需要更新 `tests/baseline_*.json`
- [ ] 未提交 `config.json`、`startup_log.txt`、`._*`、`.venv/`、构建产物等无关文件
- [ ] 相关文档（`README.md` / `CHANGELOG.md` / `docs/`）已同步更新（如适用）
