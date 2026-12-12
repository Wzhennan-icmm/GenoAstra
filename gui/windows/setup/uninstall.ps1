<#
  GenoAstra 卸载程序：Windows「设置 -> 应用」中的「卸载」运行它（%LOCALAPPDATA%\GenoAstra\uninstall.ps1）。
  删除 WSL 中的 ~/genoastra、编译用的临时文件和 ~/.profile 中的 PATH 设置，开始菜单和桌面上的快捷方式，
  「应用」中的登记，以及 %LOCALAPPDATA%\GenoAstra。比对结果、WSL 和其中安装的其他程序都保留。
  Windows PowerShell 5.1；这个文件必须以 UTF-8（带 BOM）保存。
#>
$ErrorActionPreference = "Stop"
Add-Type -AssemblyName System.Windows.Forms
[System.Windows.Forms.Application]::EnableVisualStyles()
$App = Split-Path -Parent $MyInvocation.MyCommand.Path
# The copy in the source tree must never uninstall or remove the user's working directory.
$ExpectedApp = Join-Path ([Environment]::GetFolderPath("LocalApplicationData")) "GenoAstra"
if ([System.IO.Path]::GetFullPath($App) -ne [System.IO.Path]::GetFullPath($ExpectedApp) -or
    ((Get-Item -LiteralPath $App -Force).Attributes -band [System.IO.FileAttributes]::ReparsePoint)) {
  throw "请使用 Windows 应用列表中的 GenoAstra 卸载项。"
}
$Wsl = Join-Path $env:SystemRoot "System32\wsl.exe"
$UninstKey = "HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\GenoAstra"
$Title = "卸载 GenoAstra"

function Quote-Arg([string]$a) {
  if ($a.Length -gt 0 -and $a -notmatch '[\s"]') { return $a }
  $sb = New-Object System.Text.StringBuilder
  [void]$sb.Append('"')
  $bs = 0
  foreach ($c in $a.ToCharArray()) {
    if ($c -eq [char]'\') { $bs++; continue }
    if ($c -eq [char]'"') {
      [void]$sb.Append([string]::new([char]'\', 2 * $bs + 1)); [void]$sb.Append('"'); $bs = 0; continue
    }
    if ($bs -gt 0) { [void]$sb.Append([string]::new([char]'\', $bs)); $bs = 0 }
    [void]$sb.Append($c)
  }
  if ($bs -gt 0) { [void]$sb.Append([string]::new([char]'\', 2 * $bs)) }
  [void]$sb.Append('"')
  return $sb.ToString()
}

$info = $null
try { $info = Get-Content -Raw -Encoding UTF8 -LiteralPath (Join-Path $App "install.json") | ConvertFrom-Json } catch { $info = $null }
$what = "开始菜单和桌面上的快捷方式"
if ($info) { $what = "$($info.distro) 中的 $($info.prefix)、" + $what }
$r = [System.Windows.Forms.MessageBox]::Show("要卸载 GenoAstra 吗？`r`n`r`n将删除：$what。`r`n`r`n保留：你的比对结果，以及 WSL 中安装的编译工具、NCBI BLAST+ 和 CUDA。", $Title, "YesNo", "Question")
if ($r -ne [System.Windows.Forms.DialogResult]::Yes) { exit 0 }

$problem = ""
if ($info -and $info.prefix -match '^/.+/genoastra$' -and $info.home -match '^/.+' -and $info.prefix -ceq ($info.home + '/genoastra') -and (Test-Path -LiteralPath $Wsl)) {
  # the arguments go through a quoted command line: Windows PowerShell 5.1 does not escape inner quotes
  $sh = 'set -e; test "$HOME" = "$2"; test "$HOME/genoastra" = "$1"; rm -rf -- "$1" "$2/.cache/genoastra-src" "$2/.cache/genoastra-build"; for f in "$2/.profile" "$2/.bashrc"; do if [ -f "$f" ]; then sed -i "/^# GenoAstra\$/{N;d}" "$f"; fi; done; true'
  $psi = New-Object System.Diagnostics.ProcessStartInfo
  $psi.FileName = $Wsl
  $psi.Arguments = ((@("-d", $info.distro, "-e", "sh", "-c", $sh, "sh", $info.prefix, $info.home) | ForEach-Object { Quote-Arg $_ }) -join " ")
  $psi.UseShellExecute = $false
  $psi.CreateNoWindow = $true
  try {
    $p = [System.Diagnostics.Process]::Start($psi)
    if (-not $p.WaitForExit(120000)) { $problem = "WSL 没有响应" } elseif ($p.ExitCode -ne 0) { $problem = "WSL 返回代码 " + $p.ExitCode }
  } catch { $problem = $_.Exception.Message }
}
foreach ($dir in @([Environment]::GetFolderPath("Desktop"), [Environment]::GetFolderPath("Programs"))) {
  if (-not $dir) { continue }
  $lnk = Join-Path $dir "GenoAstra.lnk"
  if (Test-Path -LiteralPath $lnk) { Remove-Item -Force -LiteralPath $lnk }
}
if (Test-Path $UninstKey) { Remove-Item -Path $UninstKey -Recurse -Force }
# Remove only files owned by the installer. Leave user files untouched.
foreach ($fileName in @("GenoAstra.exe", "GenoAstra.ini", "GenoAstra.bat", "genoastra.ico", "install.json", "install.log", "launch.log",
                         "setup/setup.ps1", "setup/uninstall.ps1", "setup/GenoAstra.exe", "setup/GenoAstra.bat", "setup/genoastra.ico",
                         "setup/install.log", "setup/setup-output.log", "uninstall.ps1")) {
  $filePath = Join-Path $App $fileName
  if ($fileName.StartsWith("setup/")) {
    $setupDir = Get-Item -LiteralPath (Join-Path $App "setup") -Force -ErrorAction SilentlyContinue
    if (-not $setupDir -or ($setupDir.Attributes -band [System.IO.FileAttributes]::ReparsePoint)) { continue }
  }
  if (Test-Path -LiteralPath $filePath -PathType Leaf) { Remove-Item -LiteralPath $filePath -Force -ErrorAction SilentlyContinue }
}
foreach ($folder in @((Join-Path $App "setup"), $App)) {
  try { [System.IO.Directory]::Delete($folder, $false) } catch { }  # only remove empty directories
}
$msg = "GenoAstra 已卸载。"
if ($problem) { $msg += "`r`n`r`n没能删除 WSL 中的文件（$problem）：可以在 Ubuntu 中运行 rm -rf ~/genoastra。" }
[void][System.Windows.Forms.MessageBox]::Show($msg, $Title, "OK", "Information")
