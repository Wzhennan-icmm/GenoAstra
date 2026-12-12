#!/bin/bash
# GenoAstra 图形界面（macOS）：双击启动，在浏览器中打开。使用期间保持这个窗口打开；关闭窗口即退出 GenoAstra。
PREFIX="@PREFIX@"
case "$PREFIX" in @*) PREFIX="$HOME/genoastra";; esac
if [ ! -x "$PREFIX/bin/mumsyn-gui" ]; then
  echo "没有找到 $PREFIX/bin/mumsyn-gui。请先运行 GenoAstra 源代码中的 gui/install.sh 安装。"
  read -r -p "按回车键关闭" _
  exit 1
fi
# login shell: the PATH of conda / Homebrew (MAFFT, IQ-TREE, BUSCO ...)
exec "${SHELL:-/bin/zsh}" -lic "exec '$PREFIX/bin/mumsyn-gui'"
