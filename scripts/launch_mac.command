#!/bin/bash
# macOS launcher for Fusarium graminearum Knockout Primer Designer
# If macOS blocks this script, right-click -> Open, or run:
#   chmod +x scripts/launch_mac.command
set -euo pipefail

cd "$(dirname "$0")/.."

PY=""
if [ -x ".venv/bin/python3" ]; then
  PY=".venv/bin/python3"
elif command -v python3 >/dev/null 2>&1; then
  PY="$(command -v python3)"
else
  echo "未找到 python3。请先安装 Python 3.9 或更高版本。"
  echo "https://www.python.org/downloads/"
  read -r -p "按回车键退出…" _
  exit 1
fi

echo "使用 Python：$PY  ($("$PY" -V 2>&1))"
"$PY" webui.py
read -r -p "程序已退出，按回车键关闭窗口…" _
