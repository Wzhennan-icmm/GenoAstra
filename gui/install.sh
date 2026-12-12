#!/usr/bin/env bash
# GenoAstra: compile and install, with the graphical interface (mumsyn-gui) and a launcher.
#
#   macOS               bash gui/install.sh            (GenoAstra.command on the Desktop)
#   Linux               bash gui/install.sh            (GenoAstra in the applications menu)
#   Windows 11          gui\windows\install.bat runs this script inside WSL2
#
# options:
#   --prefix DIR    installation folder (default ~/genoastra)
#   --gpu MODE      NVIDIA GPU: auto (default: if an NVIDIA GPU is found; in WSL the CUDA compiler is installed
#                   from NVIDIA's apt repository when needed), yes (always build the GPU version), no
#   --cuda          same as --gpu yes;  --no-gpu  same as --gpu no
#   --cuda-arch L   compute capabilities to compile for, e.g. 75,86 (default: those of the GPUs found)
#   --rosetta       Apple silicon Mac: x86-64 build run by Rosetta 2, with all the engines (minimap2, Winnowmap2)
#   --no-deps       do not install the compilers and libraries (apt-get, dnf, Homebrew ...) nor NCBI BLAST+
#   --deps-only     only install them (and the CUDA compiler for --gpu auto|yes), then stop (Windows setup: as root)
#   --no-launcher   no Desktop / menu launcher
#   --no-path       do not add PREFIX/bin to the PATH of the shell
#   -j N            parallel compilation jobs
set -e -o pipefail

say()  { printf '\033[36m%s\033[0m\n' "$*"; }
warn() { printf '\033[33m%s\033[0m\n' "$*" >&2; }
die()  { printf '\033[31m%s\033[0m\n' "$*" >&2; exit 1; }

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
src=$(cd "$here/.." && pwd)
prefix="$HOME/genoastra"; gpu=auto; cuda_arch=""; rosetta=no; deps=yes; launcher=yes; addpath=yes; depsonly=no
jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2)
while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) prefix="$2"; shift 2;;
    --prefix=*) prefix="${1#*=}"; shift;;
    --cuda) gpu=yes; shift;;
    --no-gpu) gpu=no; shift;;
    --gpu) gpu="$2"; shift 2;;
    --gpu=*) gpu="${1#*=}"; shift;;
    --cuda-arch) cuda_arch="$2"; shift 2;;
    --cuda-arch=*) cuda_arch="${1#*=}"; shift;;
    --rosetta) rosetta=yes; shift;;
    --no-deps) deps=no; shift;;
    --deps-only) depsonly=yes; shift;;
    --no-launcher) launcher=no; shift;;
    --no-path) addpath=no; shift;;
    -j|--jobs) jobs="$2"; shift 2;;
    -h|--help) sed -n '2,23p' "$0" | sed 's/^# \{0,1\}//'; exit 0;;
    *) die "未知参数：$1（gui/install.sh --help 查看用法）";;
  esac
done
[ -f "$src/configure" ] || die "找不到 $src/configure。请在解压后的 GenoAstra 源代码文件夹中运行 gui/install.sh"
case "$gpu" in auto|yes|no) ;; *) die "--gpu 的值应为 auto、yes 或 no";; esac
. "$here/gpu_setup.sh"
case "$prefix" in /*) ;; "~"*) prefix="$HOME${prefix#\~}";; *) prefix="$PWD/$prefix";; esac

os=$(uname -s); arch=$(uname -m); wsl=no
if [ "$os" = Linux ] && { grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null || [ -e /dev/dxg ]; }; then wsl=yes; fi
[ "$os" = Darwin ] && gpu=no     # no CUDA on macOS
sudo=""; [ "$(id -u)" -ne 0 ] && sudo="sudo"
run=""
if [ "$rosetta" = yes ]; then
  [ "$os" = Darwin ] && [ "$arch" = arm64 ] || die "--rosetta 只用于 Apple 芯片的 Mac"
  run="arch -x86_64"
fi

# ---------------------------------------------------------------- 1. compilers and libraries
step=1
if [ "$deps" = yes ]; then
  say "第 $step 步：安装编译工具和依赖"
  if [ "$os" = Darwin ]; then
    if ! xcode-select -p >/dev/null 2>&1; then
      say "需要先安装 Xcode 命令行工具：在弹出的窗口中选择「安装」，完成后重新运行这个脚本。"
      xcode-select --install || true
      exit 1
    fi
    if [ "$rosetta" = yes ] && ! arch -x86_64 /usr/bin/true 2>/dev/null; then
      say "安装 Rosetta 2"
      softwareupdate --install-rosetta --agree-to-license
    fi
    if ! command -v rsvg-convert >/dev/null 2>&1; then
      if command -v brew >/dev/null 2>&1; then
        brew install librsvg || warn "librsvg 安装失败：图只保存为 SVG（交互式点图不受影响）"
      else
        warn "没有 rsvg-convert：图只保存为 SVG（交互式点图不受影响）。安装 Homebrew 后运行 brew install librsvg 即可生成 PNG 和 PDF。"
      fi
    fi
  else
    if command -v apt-get >/dev/null 2>&1; then
      [ -n "$sudo" ] && say "（需要输入这个 Linux 用户的密码）"
      $sudo apt-get update
      $sudo apt-get install -y build-essential zlib1g-dev python3 perl librsvg2-bin python3-numpy ca-certificates curl
    elif command -v dnf >/dev/null 2>&1; then
      $sudo dnf install -y gcc-c++ make zlib-devel python3 perl librsvg2-tools python3-numpy
    elif command -v yum >/dev/null 2>&1; then
      $sudo yum install -y gcc-c++ make zlib-devel python3 perl librsvg2-tools
    elif command -v zypper >/dev/null 2>&1; then
      $sudo zypper install -y gcc-c++ make zlib-devel python3 perl rsvg-convert python3-numpy
    elif command -v pacman >/dev/null 2>&1; then
      $sudo pacman -S --needed --noconfirm base-devel zlib python perl librsvg python-numpy
    else
      warn "没有识别出软件包管理器。请自行安装：C++17 编译器（g++ 7 以上）、make、zlib 开发文件、python3、perl"
    fi
  fi
  # NCBI BLAST+ for the BLAST page of the interface (optional: a failure does not stop the installation)
  if ! command -v blastn >/dev/null 2>&1 || ! command -v makeblastdb >/dev/null 2>&1; then
    say "  安装 NCBI BLAST+（图形界面的 BLAST 页面使用）"
    if [ "$os" = Darwin ]; then
      if command -v brew >/dev/null 2>&1; then brew install blast || warn "BLAST+ 安装失败：BLAST 页面不能使用（之后可以运行 brew install blast）"
      else warn "没有 Homebrew：BLAST 页面需要 NCBI BLAST+（brew install blast，或 conda install -c bioconda blast）"; fi
    elif command -v apt-get >/dev/null 2>&1; then
      $sudo apt-get install -y ncbi-blast+ || warn "BLAST+ 安装失败：BLAST 页面不能使用（之后可以运行 sudo apt install ncbi-blast+）"
    elif command -v dnf >/dev/null 2>&1; then
      $sudo dnf install -y ncbi-blast+ || warn "BLAST+ 安装失败：BLAST 页面不能使用（之后可以运行 sudo dnf install ncbi-blast+）"
    else
      warn "BLAST 页面需要 NCBI BLAST+：请自行安装（例如 conda install -c bioconda blast）"
    fi
  fi
  step=$((step + 1))
fi
command -v python3 >/dev/null 2>&1 || die "没有找到 python3（图形界面和 mumsyn 需要 Python 3.6 以上）"
command -v make >/dev/null 2>&1 || die "没有找到 make：请安装编译工具（--no-deps 时需要自行安装）"

# ---------------------------------------------------------------- 2. NVIDIA GPU
cfg=(--prefix="$prefix")
if [ "$gpu" != no ]; then
  say "第 $step 步：检测 NVIDIA GPU"
  gpu_setup
  cfg+=("${gpu_cfg[@]}")
  [ -n "$gpu_note" ] && say "  $gpu_note"
  step=$((step + 1))
fi
if [ "$depsonly" = yes ]; then
  [ "$deps" = yes ] || die "--deps-only 与 --no-deps 不能同时使用"
  say "所需的程序已安装"
  exit 0
fi

# ---------------------------------------------------------------- 3. build
copy_src=
case "$src" in
  /mnt/[a-z]/*) copy_src="复制源代码到 Linux 文件系统（编译更快）";;     # sources on a Windows drive (WSL)
esac
case "$src" in   # configure refuses these characters in the path of the sources (& in "Soft&DB", spaces ...)
  *[\\\"\#\$\&\'\`\ \	]*) copy_src="源代码的路径中有 configure 不接受的字符（& # \$ ' \" 空格等）：复制到 ~/.cache/genoastra-src 编译";;
esac
if [ -n "$copy_src" ]; then
  say "$copy_src"
  copy="$HOME/.cache/genoastra-src"
  rm -rf "$copy"; mkdir -p "$copy"
  (cd "$src" && tar cf - .) | (cd "$copy" && tar xf -) || die "无法复制源代码到 $copy"
  src="$copy"
fi
# generated files newer than their sources: the build needs no autotools / yaggo
(cd "$src" && touch aclocal.m4 2>/dev/null; sleep 1; touch configure; find . -name Makefile.in -exec touch {} +
 touch config.h.in 2>/dev/null; find . -name '*_cmdline.hpp' -exec touch {} + ) || true

build="$HOME/.cache/genoastra-build"
say "第 $step 步：编译 GenoAstra（需要几分钟）"
build_all() {     # 1: configure failed, 2: make failed
  rm -rf "$build"; mkdir -p "$build"; cd "$build"
  $run bash "$src/configure" "$@" > configure.log 2>&1 || return 1
  grep -i "warning:.*minimap2" configure.log >&2 || true
  $run make -j"$jobs" > make.log 2>&1 || return 2
}
gpu_build_failed=no
if build_all "${cfg[@]}"; then :; else
  rc=$?
  if [ ${#gpu_cfg[@]} -gt 0 ]; then
    # The GPU version did not compile: install the CPU version (--gpu auto), keep the logs for the developers
    log="$HOME/.cache/genoastra-gpu-build.log"
    cat "$build/configure.log" "$build/make.log" > "$log" 2>/dev/null || true
    [ $rc = 2 ] && tail -15 "$build/make.log" >&2
    [ "$gpu" = yes ] && die "--gpu yes：GPU 版本编译失败，详见 $log（不加 --gpu yes 时会改为编译只用 CPU 的版本）"
    warn "GPU 版本编译失败（详见 $log），改为编译只用 CPU 的版本"
    gpu_build_failed=yes
    gpu_cfg=()
    cfg=(--prefix="$prefix")
    build_all "${cfg[@]}" || { tail -40 make.log configure.log 2>/dev/null; die "编译失败，详见 $build/make.log"; }
  elif [ $rc = 1 ]; then
    tail -30 configure.log; die "configure 失败，详见 $build/configure.log"
  else
    tail -40 make.log; die "编译失败，详见 $build/make.log"
  fi
fi
$run make install > install.log 2>&1 || { tail -20 install.log; die "安装失败，详见 $build/install.log"; }
step=$((step + 1))

"$prefix/bin/nucmer" --features >/dev/null || die "安装后 nucmer 无法运行"
[ -x "$prefix/bin/mumsyn-gui" ] || die "安装后没有找到 mumsyn-gui"

# GPU self-test: the alignment of two simulated genomes on the CPU and on the GPU must be identical
gpu_test=""
if [ ${#gpu_cfg[@]} -gt 0 ] && [ "$gpu_found" = yes ]; then
  say "第 $step 步：GPU 自检（比对两个模拟基因组，比较 CPU 和 GPU 的结果）"
  if gpu_test=$("$prefix/bin/mumsyn" gpu-test 2>&1); then
    say "  $(printf '%s\n' "$gpu_test" | sed -n 2p)"
    gpu_test=ok
  else
    warn "$(printf '%s\n' "$gpu_test" | sed -n '1,3p')"
    warn "  GPU 自检没有通过：比对仍可使用（GPU 出错时自动改用 CPU，结果不变）。请把上面的信息发给开发者。"
    gpu_test=failed
  fi
  step=$((step + 1))
fi

# ---------------------------------------------------------------- 4. launcher, PATH
if [ "$addpath" = yes ]; then
  case ":$PATH:" in
    *":$prefix/bin:"*) ;;
    *)
      if [ "$os" = Darwin ]; then rc="$HOME/.zprofile"; [ "$(basename "${SHELL:-zsh}")" = bash ] && rc="$HOME/.bash_profile"
      else rc="$HOME/.profile"; fi
      if ! grep -qs "# GenoAstra" "$rc"; then
        printf '\n# GenoAstra\nexport PATH="%s/bin:$PATH"\n' "$prefix" >> "$rc"
        say "已把 $prefix/bin 加入 PATH（$rc）"
      fi;;
  esac
fi
if [ "$launcher" = yes ]; then
  if [ "$os" = Darwin ]; then
    desk="$HOME/Desktop"; mkdir -p "$desk"
    sed "s|@PREFIX@|$prefix|g" "$here/macos/GenoAstra.command" > "$desk/GenoAstra.command"
    chmod +x "$desk/GenoAstra.command"
    say "已在桌面创建 GenoAstra.command"
  elif [ "$wsl" = no ]; then
    apps="${XDG_DATA_HOME:-$HOME/.local/share}/applications"; mkdir -p "$apps" "$prefix/share/genoastra"
    cp "$here/icons/genoastra.png" "$prefix/share/genoastra/genoastra.png"
    cat > "$apps/genoastra.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=GenoAstra
Comment=Genome alignment (graphical interface)
Comment[zh_CN]=基因组比对（图形界面）
Exec=$prefix/bin/mumsyn-gui
Icon=$prefix/share/genoastra/genoastra.png
Terminal=true
Categories=Science;Biology;
EOF
    say "已在应用程序菜单中添加 GenoAstra"
  fi
fi

engines=$("$prefix/bin/nucmer" --features | sed -n 's/^engines: //p')
case "$gpu_test" in
  ok)     gpu_sum="可以使用（$(printf '%s\n' "$gpu_list" | head -1 | awk -F', *' '{ print $1 }')，自检通过）";;
  failed) gpu_sum="自检没有通过，见上面的信息";;
  *)      if [ "$gpu_build_failed" = yes ]; then gpu_sum="GPU 版本编译失败，只使用 CPU（请把 $HOME/.cache/genoastra-gpu-build.log 发给开发者）"
          elif [ ${#gpu_cfg[@]} -gt 0 ]; then gpu_sum="已编译 GPU 版本"
          else gpu_sum="${gpu_note:-只使用 CPU}"; fi;;
esac
say ""
say "GenoAstra 安装完成：$prefix"
say "  比对引擎：$engines"
say "  GPU：$gpu_sum"
if command -v blastn >/dev/null 2>&1 && command -v makeblastdb >/dev/null 2>&1; then
  say "  BLAST+：$(blastn -version 2>/dev/null | head -1 | sed 's/^blastn: *//')（BLAST 页面可以使用）"
else
  say "  BLAST+：没有安装（BLAST 页面需要它：$([ "$os" = Darwin ] && echo "brew install blast" || echo "sudo apt install ncbi-blast+")）"
fi
if [ "$os" = Darwin ] && [ "$launcher" = yes ]; then
  say "  启动图形界面：双击桌面上的 GenoAstra.command（或在终端运行 $prefix/bin/mumsyn-gui）"
  [ "$arch" = arm64 ] && [ "$rosetta" = no ] && say "  需要 minimap2 / Winnowmap2 引擎时：bash gui/install.sh --rosetta"
elif [ "$wsl" = yes ]; then
  say "  启动图形界面：双击 Windows 桌面上的 GenoAstra"
elif [ "$launcher" = yes ]; then
  say "  启动图形界面：应用程序菜单中的 GenoAstra，或在终端运行 $prefix/bin/mumsyn-gui"
else
  say "  启动图形界面：在终端运行 $prefix/bin/mumsyn-gui"
fi
echo "GENOASTRA_PREFIX=$prefix"
