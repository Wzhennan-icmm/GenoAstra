<#
  GenoAstra 安装程序（Windows 11 / Windows 10 2004 以上）

  在 WSL2（Windows 的 Linux 子系统）中编译安装 GenoAstra，并在桌面和开始菜单创建「GenoAstra」快捷方式。
  双击同一文件夹中的 install.bat 运行；或在 PowerShell 中：
      powershell -ExecutionPolicy Bypass -File install-windows.ps1 [-Distro Ubuntu] [-Gpu Auto|On|Off] [-NoDeps]

  -Distro NAME   使用的 WSL 发行版（默认 Ubuntu；没有时自动安装）
  -Gpu Auto      有 NVIDIA 显卡时自动启用 GPU（默认）：检查驱动和 WSL 2，在 WSL 中安装 CUDA 编译器
                 （只装编译器和运行库，驱动用 Windows 的），按显卡编译，安装后自检
  -Gpu On / Off  总是编译 GPU 版本 / 只用 CPU（-Cuda 等于 -Gpu On，-NoGpu 等于 -Gpu Off）
  -NoDeps        不用 apt-get 安装编译工具
#>
param(
  [string]$Distro = "Ubuntu",
  [ValidateSet("Auto", "On", "Off")][string]$Gpu = "Auto",
  [switch]$Cuda,
  [switch]$NoGpu,
  [switch]$NoDeps
)
$ErrorActionPreference = "Stop"
$env:WSL_UTF8 = "1"
try { [Console]::OutputEncoding = [System.Text.Encoding]::UTF8 } catch {}

function Say([string]$m) { Write-Host $m -ForegroundColor Cyan }
function Done([int]$code) { Write-Host ""; Read-Host "按回车键关闭这个窗口" | Out-Null; exit $code }
function Fail([string]$m) { Write-Host $m -ForegroundColor Red; Done 1 }
if ($Cuda) { $Gpu = "On" }
if ($NoGpu) { $Gpu = "Off" }

# NVIDIA driver version from the Windows one: 32.0.15.7680 -> 576.80
function Get-NvDriver([string]$v) {
  $p = $v -split "\."
  if ($p.Count -lt 2) { return $v }
  $d = $p[$p.Count - 2] + $p[$p.Count - 1]
  if ($d.Length -lt 5) { return $v }
  $d = $d.Substring($d.Length - 5)
  return $d.Substring(0, 3) + "." + $d.Substring(3)
}

$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$src = (Resolve-Path (Join-Path $here "..\..")).Path
if (-not (Test-Path (Join-Path $src "configure"))) {
  Fail "找不到 GenoAstra 源代码（$src\configure）。请先完整解压 genoastra-*.tar.gz，再运行其中 gui\windows 文件夹里的 install.bat。"
}
if (-not (Get-Command wsl.exe -ErrorAction SilentlyContinue)) {
  Fail "没有找到 wsl.exe。需要 Windows 11，或 Windows 10 2004（内部版本 19041）以上。"
}

# wsl.exe writes warnings to its error output (for example "检测到 localhost 代理配置，但未镜像到 WSL"). Windows
# PowerShell turns those lines into errors, which would stop this script: wsl.exe is always run through these two
# functions, the warnings are collected and shown once.
$script:WslWarn = @()
function Invoke-Wsl {          # the output of wsl.exe, its warnings set aside
  $old = $ErrorActionPreference
  $ErrorActionPreference = "Continue"
  try {
    & wsl.exe @args 2>&1 | ForEach-Object {
      if ($_ -is [System.Management.Automation.ErrorRecord]) {
        $m = ($_.ToString() -replace "`0", "").Trim()
        if ($m -and ($script:WslWarn -notcontains $m)) { $script:WslWarn += $m }
      } else { $_ }
    }
  } finally { $ErrorActionPreference = $old }
}
function Invoke-WslLive {      # wsl.exe in this window (messages, passwords)
  $old = $ErrorActionPreference
  $ErrorActionPreference = "Continue"
  try { & wsl.exe @args } finally { $ErrorActionPreference = $old }
}

function Get-Distros {
  $out = Invoke-Wsl --list --quiet
  if ($LASTEXITCODE -ne 0 -or -not $out) { return @() }
  return @($out | ForEach-Object { ($_ -replace "`0", "").Trim() } | Where-Object { $_ })
}

# 1. WSL and the Linux distribution
$distros = Get-Distros
if ($distros -notcontains $Distro) {
  Say "第 1 步：安装 WSL 和 $Distro（需要管理员权限）"
  Say "在新打开的窗口中按提示设置 Linux 用户名和密码；如果要求重启计算机，请重启后再次运行这个安装程序。"
  try {
    Start-Process -FilePath "wsl.exe" -ArgumentList @("--install", "-d", $Distro) -Verb RunAs -Wait
  } catch {
    Fail "无法安装 WSL：$($_.Exception.Message)"
  }
  $distros = Get-Distros
  if ($distros -notcontains $Distro) {
    Say "WSL 的安装还没有完成。请重启计算机，从开始菜单打开「$Distro」设置用户名和密码，然后再次运行这个安装程序。"
    Done 0
  }
}
$v = (Invoke-Wsl --list --verbose | ForEach-Object { $_ -replace "`0", "" }) -match ("\s" + [regex]::Escape($Distro) + "\s")
$isWsl1 = [bool]($v -and ($v[0] -match "\s1\s*$"))

# NVIDIA GPU: the Windows driver serves WSL 2; the CUDA compiler is installed in Linux by install.sh
$nvidia = @()
if ($Gpu -ne "Off") {
  try { $nvidia = @(Get-CimInstance Win32_VideoController -ErrorAction Stop | Where-Object { $_.Name -match "NVIDIA" }) } catch { $nvidia = @() }
}
if ($nvidia.Count -gt 0) {
  foreach ($g in $nvidia) { Say ("检测到 NVIDIA 显卡：" + $g.Name + "（驱动 " + (Get-NvDriver $g.DriverVersion) + "）") }
  $drv = Get-NvDriver $nvidia[0].DriverVersion
  $old = $false
  try { $old = ([version]$drv -lt [version]"527.41") } catch { $old = $false }
  if ($old) {
    Say "提示：NVIDIA 驱动 $drv 较旧，GPU 计算需要 527.41 以上的驱动（建议安装最新驱动：https://www.nvidia.cn/drivers/）。更新驱动后重新运行这个安装程序即可启用 GPU。"
  }
  if ($isWsl1) {
    $ans = Read-Host "$Distro 运行在 WSL 1 上，GPU 需要 WSL 2。现在转换为 WSL 2 吗？（需要几分钟，文件保留）[Y/n]"
    if ($ans -notmatch "^[nN]") {
      Invoke-WslLive --set-version $Distro 2
      if ($LASTEXITCODE -eq 0) { $isWsl1 = $false } else { Say "转换没有完成，先安装只用 CPU 的版本。之后可以运行 wsl --set-version $Distro 2，再重新运行安装程序。" }
    }
  }
  if (-not $isWsl1) {
    $seen = (Invoke-Wsl -d $Distro -e sh -c 'test -e /usr/lib/wsl/lib/libcuda.so.1 && echo yes' | Out-String).Trim()
    if ($seen -ne "yes") {
      Say "WSL 中还看不到 GPU：更新 WSL（wsl --update，会关闭正在运行的 WSL 程序）"
      Invoke-WslLive --update
      Invoke-WslLive --shutdown
      $seen = (Invoke-Wsl -d $Distro -e sh -c 'test -e /usr/lib/wsl/lib/libcuda.so.1 && echo yes' | Out-String).Trim()
      if ($seen -ne "yes") {
        Say "WSL 中仍然看不到 GPU：请安装最新的 NVIDIA 驱动（https://www.nvidia.cn/drivers/），重启电脑后重新运行这个安装程序。现在先安装只用 CPU 的版本。"
      }
    }
  }
} elseif ($Gpu -eq "On") {
  Say "没有检测到 NVIDIA 显卡；按 -Gpu On 仍然编译 GPU 版本。"
}
if ($isWsl1) {
  Say "提示：$Distro 运行在 WSL 1 上。比对可以运行，但 GPU 需要 WSL 2：wsl --set-version $Distro 2"
}

# 2. compile and install inside WSL
Say "第 2 步：在 $Distro 中编译安装 GenoAstra（需要几分钟；安装编译工具和 CUDA 编译器时需要输入 Linux 用户的密码）"
$wsrc = (Invoke-Wsl -d $Distro -e wslpath -a "$src" | Out-String).Trim()
$lhome = (Invoke-Wsl -d $Distro -e sh -c 'echo $HOME' | Out-String).Trim()
if (-not $wsrc -or -not $lhome) {
  if ($script:WslWarn.Count -gt 0) { Write-Host ($script:WslWarn -join "`n") -ForegroundColor Yellow }
  Fail "无法在 $Distro 中运行命令。请从开始菜单打开「$Distro」确认它可以正常使用。"
}
if ($script:WslWarn.Count -gt 0) {
  Write-Host ("WSL 的提示：" + ($script:WslWarn -join "；")) -ForegroundColor Yellow
  if (($script:WslWarn -join " ") -match "localhost|代理|proxy") {
    Say "这条提示是说：Windows 设置了本机代理（例如代理软件监听 127.0.0.1），而 WSL 现在的网络模式（NAT）用不了它。它不影响安装：WSL 直接连接网络下载软件包。"
    Say "如果下面下载软件包很慢或失败，可以让 WSL 与 Windows 共用网络：在 $env:USERPROFILE\.wslconfig 中写入"
    Write-Host "    [wsl2]`n    networkingMode=mirrored`n    autoProxy=true"
    Say "保存后在 PowerShell 中运行 wsl --shutdown，再重新双击 install.bat。"
  }
}
$prefix = "$lhome/genoastra"
$a = @("-d", $Distro, "-e", "bash", "$wsrc/gui/install.sh", "--prefix", $prefix)
if ($Gpu -eq "On") { $a += @("--gpu", "yes") } elseif ($Gpu -eq "Off") { $a += @("--gpu", "no") } else { $a += @("--gpu", "auto") }
if ($NoDeps) { $a += "--no-deps" }
Invoke-WslLive @a
if ($LASTEXITCODE -ne 0) { Fail "GenoAstra 没有安装完成，请查看上面的错误信息。" }

# 3. launcher and shortcuts
Say "第 3 步：创建快捷方式"
$app = Join-Path $env:LOCALAPPDATA "GenoAstra"
New-Item -ItemType Directory -Force -Path $app | Out-Null
$bat = Join-Path $app "GenoAstra.bat"
$tpl = [System.IO.File]::ReadAllText((Join-Path $here "GenoAstra.bat"), [System.Text.Encoding]::UTF8)
$tpl = $tpl.Replace("@DISTRO@", $Distro).Replace("@PREFIX@", $prefix)
[System.IO.File]::WriteAllText($bat, $tpl, (New-Object System.Text.UTF8Encoding($false)))
$ico = Join-Path $app "genoastra.ico"
Copy-Item -Force (Join-Path $here "..\icons\genoastra.ico") $ico
$ws = New-Object -ComObject WScript.Shell
foreach ($dir in @([Environment]::GetFolderPath("Desktop"), [Environment]::GetFolderPath("Programs"))) {
  if (-not $dir) { continue }
  $lnk = $ws.CreateShortcut((Join-Path $dir "GenoAstra.lnk"))
  $lnk.TargetPath = $bat
  $lnk.WorkingDirectory = $app
  $lnk.IconLocation = "$ico,0"
  $lnk.Description = "GenoAstra 基因组比对（图形界面）"
  $lnk.Save()
}
# 4. the interface starts (its window would otherwise close on an error)
Say "第 4 步：检查图形界面能否启动"
Invoke-WslLive -d $Distro -e "$prefix/bin/mumsyn-gui" --check --login-env
if ($LASTEXITCODE -ne 0) { Fail "GenoAstra 已经安装，但是图形界面无法启动：请查看上面的信息（把它截图发给开发者可以帮助解决问题）。" }
Say ""
Say "安装完成。双击桌面上的「GenoAstra」启动图形界面：它会在浏览器中打开；使用期间请保持 GenoAstra 的命令行窗口打开。"
Done 0
