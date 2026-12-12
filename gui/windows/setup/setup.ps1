<#
  GenoAstra 安装向导（GenoAstra-Setup-VERSION.exe 启动它）

  一个普通的 Windows 安装向导：欢迎 -> 选项（WSL 中的 Linux 系统、NVIDIA GPU、桌面快捷方式）-> 安装（进度、
  详细信息）-> 完成（启动 GenoAstra）。GenoAstra 安装在 WSL 的 Linux 系统中（~/genoastra）：
    1. 源代码（附在 Setup.exe 的末尾）在 WSL 中解压到 ~/.cache/genoastra-src；
    2. 以 WSL 的 root 身份安装编译工具、NCBI BLAST+ 和 CUDA 编译器（gui/install.sh --deps-only：不需要输入密码）；
    3. 以用户身份编译安装（gui/install.sh --no-deps）；
    4. 在 %LOCALAPPDATA%\GenoAstra 中放入启动程序（GenoAstra.exe 和它的设置 GenoAstra.ini；GenoAstra.bat 备用）、图标和
       卸载程序，创建快捷方式，在「设置 -> 应用」中登记；
    5. 检查图形界面能否启动（mumsyn-gui --check：工具、GPU、Windows 的文件夹），有问题时显示它的信息。
  Linux 中的输出写入 %LOCALAPPDATA%\GenoAstra\setup\install.log，向导每 0.3 秒读取一次。

  Windows PowerShell 5.1；这个文件必须以 UTF-8（带 BOM）保存。
#>
param([string]$Package = "")
$ErrorActionPreference = "Stop"
$Version = "@VERSION@"
$env:WSL_UTF8 = "1"
try { [Console]::OutputEncoding = [System.Text.Encoding]::UTF8 } catch {}
Add-Type -AssemblyName System.Windows.Forms
Add-Type -AssemblyName System.Drawing
[System.Windows.Forms.Application]::EnableVisualStyles()

$Here = Split-Path -Parent $MyInvocation.MyCommand.Path        # %LOCALAPPDATA%\GenoAstra\setup
$App = Split-Path -Parent $Here                                 # %LOCALAPPDATA%\GenoAstra
$Wsl = Join-Path $env:SystemRoot "System32\wsl.exe"
$LogFile = Join-Path $Here "install.log"
$UninstKey = "HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\GenoAstra"
$Utf8 = New-Object System.Text.UTF8Encoding($false)
$Esc = [char]27

# ---------------------------------------------------------------- helpers
function Show-Error([string]$m) {
  [void][System.Windows.Forms.MessageBox]::Show($m, "GenoAstra 安装", "OK", "Error")
}
# a Windows command line argument (the rules of CommandLineToArgvW)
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
function Join-Args([string[]]$argv) { return (($argv | ForEach-Object { Quote-Arg $_ }) -join " ") }
# a program without a window; the arguments quoted here (Windows PowerShell 5.1 does not escape inner quotes)
function Start-Hidden([string]$exe, [string[]]$argv) {
  $psi = New-Object System.Diagnostics.ProcessStartInfo
  $psi.FileName = $exe
  $psi.Arguments = Join-Args $argv
  $psi.UseShellExecute = $false
  $psi.CreateNoWindow = $true
  $psi.EnvironmentVariables["WSL_UTF8"] = "1"
  return [System.Diagnostics.Process]::Start($psi)
}
# the output of wsl.exe for short commands without double quotes; its warnings (for example the localhost proxy) set
# aside: Windows PowerShell would turn them into errors
$script:WslWarn = @()
function Invoke-Wsl {
  $old = $ErrorActionPreference
  $ErrorActionPreference = "Continue"
  try {
    & $Wsl @args 2>&1 | ForEach-Object {
      if ($_ -is [System.Management.Automation.ErrorRecord]) {
        $m = ($_.ToString() -replace "`0", "").Trim()
        if ($m -and ($script:WslWarn -notcontains $m)) { $script:WslWarn += $m }
      } else { ($_ -replace "`0", "") }
    }
  } finally { $ErrorActionPreference = $old }
}
function Get-Distros {
  $out = @(Invoke-Wsl --list --quiet)
  if ($LASTEXITCODE -ne 0) { return @() }
  # the internal systems of Docker Desktop / Rancher Desktop cannot be used
  return @($out | ForEach-Object { $_.Trim() } | Where-Object { $_ -and ($_ -notmatch "^(docker-desktop|rancher-desktop)") })
}
function Get-WslVersion([string]$d) {         # 1 or 2
  $line = @(Invoke-Wsl --list --verbose) | Where-Object { $_ -match ("\s" + [regex]::Escape($d) + "\s") } | Select-Object -First 1
  if ($line -and ($line -match "\s1\s*$")) { return 1 }
  return 2
}
function Get-NvDriver([string]$v) {           # 32.0.15.7680 -> 576.80
  $p = $v -split "\."
  if ($p.Count -lt 2) { return $v }
  $d = $p[$p.Count - 2] + $p[$p.Count - 1]
  if ($d.Length -lt 5) { return $v }
  $d = $d.Substring($d.Length - 5)
  return $d.Substring(0, 3) + "." + $d.Substring(3)
}
# the log is also written by Linux (through WSL); when it is busy for a moment, try again
function Log([string]$m) {
  for ($try = 0; $try -lt 5; $try++) {
    try { [System.IO.File]::AppendAllText($LogFile, $m + "`n", $Utf8); return } catch { Start-Sleep -Milliseconds 100 }
  }
}
# where the sources are in this Setup.exe: trailer "MXSETUP1", offset, length (little-endian, 8 bytes each)
function Get-Payload([string]$exe) {
  if (-not $exe -or -not (Test-Path -LiteralPath $exe)) { return $null }
  $fs = [System.IO.File]::Open($exe, [System.IO.FileMode]::Open, [System.IO.FileAccess]::Read, [System.IO.FileShare]::ReadWrite)
  try {
    if ($fs.Length -lt 64) { return $null }
    [void]$fs.Seek(-24, [System.IO.SeekOrigin]::End)
    $b = New-Object byte[] 24
    [void]$fs.Read($b, 0, 24)
    if ([System.Text.Encoding]::ASCII.GetString($b, 0, 8) -ne "MXSETUP1") { return $null }
    $off = [BitConverter]::ToInt64($b, 8)
    $len = [BitConverter]::ToInt64($b, 16)
    if ($off -le 0 -or $len -le 0 -or $off + $len + 24 -ne $fs.Length) { return $null }
    return @{ offset = $off; length = $len }
  } finally { $fs.Dispose() }
}

$payload = Get-Payload $Package
if (-not $payload) {
  Show-Error "安装程序不完整（找不到其中的 GenoAstra 源代码）。请重新下载 GenoAstra-Setup-$Version.exe。"
  exit 2
}
if (-not (Test-Path -LiteralPath $Wsl)) {
  Show-Error "没有找到 WSL（Windows 的 Linux 子系统）。GenoAstra 需要 Windows 11，或 Windows 10 2004（内部版本 19041）以上。"
  exit 2
}
$previous = $null
try { $previous = Get-Content -Raw -Encoding UTF8 -LiteralPath (Join-Path $App "install.json") | ConvertFrom-Json } catch { $previous = $null }

# ---------------------------------------------------------------- the window
$font = New-Object System.Drawing.Font("Microsoft YaHei UI", 9)
$bold = New-Object System.Drawing.Font("Microsoft YaHei UI", 9, [System.Drawing.FontStyle]::Bold)
$big = New-Object System.Drawing.Font("Microsoft YaHei UI", 12, [System.Drawing.FontStyle]::Bold)
$form = New-Object System.Windows.Forms.Form
$form.Text = "GenoAstra $Version 安装"
$form.ClientSize = New-Object System.Drawing.Size(620, 450)
$form.FormBorderStyle = [System.Windows.Forms.FormBorderStyle]::FixedDialog
$form.MaximizeBox = $false
$form.StartPosition = [System.Windows.Forms.FormStartPosition]::CenterScreen
$form.Font = $font
$icoPath = Join-Path $Here "genoastra.ico"
try { $form.Icon = New-Object System.Drawing.Icon($icoPath) } catch {}

# a picture from the icon file: the smallest frame of at least $size pixels. The frames of genoastra.ico are PNG
# images, read as they are (System.Drawing.Icon.ToBitmap of .NET Framework draws PNG frames as noise)
$script:IconStream = $null
function Get-IconImage([string]$path, [int]$size) {
  $b = [System.IO.File]::ReadAllBytes($path)
  $n = [int][BitConverter]::ToUInt16($b, 4)
  $best = -1
  $bestW = 0
  for ($i = 0; $i -lt $n; $i++) {
    $w = [int]$b[6 + 16 * $i]
    if ($w -eq 0) { $w = 256 }
    if ($w -ge $size -and ($best -lt 0 -or $w -lt $bestW)) { $best = $i; $bestW = $w }
  }
  if ($best -lt 0) { return $null }
  $len = [BitConverter]::ToInt32($b, 6 + 16 * $best + 8)
  $off = [BitConverter]::ToInt32($b, 6 + 16 * $best + 12)
  if ($off + $len -gt $b.Length -or $b[$off] -ne 0x89 -or $b[$off + 1] -ne 0x50) { return $null }
  # the stream must stay open while the image is used
  $script:IconStream = New-Object System.IO.MemoryStream($b, $off, $len)
  return [System.Drawing.Image]::FromStream($script:IconStream)
}
function New-Label([int]$x, [int]$y, [int]$w, [int]$h, [string]$text) {
  $l = New-Object System.Windows.Forms.Label
  $l.Location = New-Object System.Drawing.Point($x, $y)
  $l.Size = New-Object System.Drawing.Size($w, $h)
  $l.Text = $text
  return $l
}
function New-Check([int]$x, [int]$y, [int]$w, [string]$text, [bool]$on) {
  $c = New-Object System.Windows.Forms.CheckBox
  $c.Location = New-Object System.Drawing.Point($x, $y)
  $c.Size = New-Object System.Drawing.Size($w, 24)
  $c.Text = $text
  $c.Checked = $on
  return $c
}
function New-Button([int]$x, [int]$y, [int]$w, [string]$text) {
  $b = New-Object System.Windows.Forms.Button
  $b.Location = New-Object System.Drawing.Point($x, $y)
  $b.Size = New-Object System.Drawing.Size($w, 30)
  $b.Text = $text
  return $b
}

$head = New-Object System.Windows.Forms.Panel
$head.Location = New-Object System.Drawing.Point(0, 0)
$head.Size = New-Object System.Drawing.Size(620, 72)
$head.BackColor = [System.Drawing.Color]::White
$hTitle = New-Label 22 14 480 22 ""
$hTitle.Font = $bold
$hText = New-Label 36 40 470 22 ""
$head.Controls.Add($hTitle)
$head.Controls.Add($hText)
try {
  $pic = New-Object System.Windows.Forms.PictureBox
  $pic.Location = New-Object System.Drawing.Point(552, 12)
  $pic.Size = New-Object System.Drawing.Size(48, 48)
  $pic.SizeMode = [System.Windows.Forms.PictureBoxSizeMode]::Zoom
  $pic.Image = Get-IconImage $icoPath 64
  if ($pic.Image) { $head.Controls.Add($pic) }
} catch {}
$form.Controls.Add($head)
$line1 = New-Label 0 72 620 1 ""
$line1.BorderStyle = [System.Windows.Forms.BorderStyle]::Fixed3D
$line1.Height = 2
$form.Controls.Add($line1)
$line2 = New-Label 0 396 620 1 ""
$line2.BorderStyle = [System.Windows.Forms.BorderStyle]::Fixed3D
$line2.Height = 2
$form.Controls.Add($line2)
$bBack = New-Button 318 407 90 "< 上一步"
$bNext = New-Button 412 407 90 "下一步 >"
$bCancel = New-Button 516 407 90 "取消"
$form.Controls.AddRange(@($bBack, $bNext, $bCancel))
$form.AcceptButton = $bNext

function New-Page {
  $p = New-Object System.Windows.Forms.Panel
  $p.Location = New-Object System.Drawing.Point(24, 88)
  $p.Size = New-Object System.Drawing.Size(574, 296)
  $p.Visible = $false
  $form.Controls.Add($p)
  return $p
}

# page 1: welcome
$pWelcome = New-Page
$t = New-Label 0 0 574 30 "欢迎安装 GenoAstra $Version"
$t.Font = $big
$pWelcome.Controls.Add($t)
$welcomeText = "GenoAstra 用于基因组比对、共线性分析和序列提取，带有图形界面。`r`n`r`n" +
  "它运行在 Windows 的 Linux 子系统（WSL）中。安装程序会自动完成全部设置：检查 WSL，安装需要的程序" +
  "（编译工具、NCBI BLAST+；有 NVIDIA 显卡时还有 CUDA 编译器），编译 GenoAstra，并在开始菜单和桌面创建快捷方式。" +
  "`r`n`r`n安装需要联网，通常需要 5 到 20 分钟。"
if ($previous) { $welcomeText += "`r`n`r`n已经安装了 GenoAstra " + $previous.version + "：这次安装会更新它，你的比对结果不受影响。" }
$pWelcome.Controls.Add((New-Label 0 44 574 220 $welcomeText))

# page 2: options
$pOpt = New-Page
$pOpt.Controls.Add((New-Label 0 2 150 22 "Linux 系统（WSL）："))
$cbDistro = New-Object System.Windows.Forms.ComboBox
$cbDistro.DropDownStyle = [System.Windows.Forms.ComboBoxStyle]::DropDownList
$cbDistro.Location = New-Object System.Drawing.Point(150, 0)
$cbDistro.Size = New-Object System.Drawing.Size(220, 24)
$pOpt.Controls.Add($cbDistro)
$lDistro = New-Label 150 28 424 40 ""
$lDistro.ForeColor = [System.Drawing.Color]::DimGray
$pOpt.Controls.Add($lDistro)
$pOpt.Controls.Add((New-Label 0 76 150 22 "NVIDIA 显卡："))
$lGpu = New-Label 150 76 424 40 ""
$pOpt.Controls.Add($lGpu)
$chkGpu = New-Check 150 116 424 "使用 GPU 加速比对（会在 WSL 中安装 CUDA 编译器，约 2 GB）" $true
$pOpt.Controls.Add($chkGpu)
$chkDesk = New-Check 0 156 574 "在桌面创建「GenoAstra」快捷方式" $true
$pOpt.Controls.Add($chkDesk)
$lWhere = New-Label 0 196 574 90 ""
$lWhere.ForeColor = [System.Drawing.Color]::DimGray
$pOpt.Controls.Add($lWhere)

# page 3: progress
$pRun = New-Page
$lStep = New-Label 0 0 574 22 "正在准备…"
$lStep.Font = $bold
$pRun.Controls.Add($lStep)
$bar = New-Object System.Windows.Forms.ProgressBar
$bar.Location = New-Object System.Drawing.Point(0, 30)
$bar.Size = New-Object System.Drawing.Size(574, 22)
$bar.Maximum = 1000
$pRun.Controls.Add($bar)
$lAct = New-Label 0 60 574 22 ""
$lAct.AutoEllipsis = $true
$lAct.ForeColor = [System.Drawing.Color]::DimGray
$pRun.Controls.Add($lAct)
$bDetails = New-Button 0 88 130 "显示详细信息"
$pRun.Controls.Add($bDetails)
$tLog = New-Object System.Windows.Forms.TextBox
$tLog.Multiline = $true
$tLog.ReadOnly = $true
$tLog.ScrollBars = [System.Windows.Forms.ScrollBars]::Vertical
$tLog.WordWrap = $true
$tLog.Location = New-Object System.Drawing.Point(0, 124)
$tLog.Size = New-Object System.Drawing.Size(574, 170)
$tLog.Font = New-Object System.Drawing.Font("Consolas", 8.5)
$tLog.BackColor = [System.Drawing.Color]::White
$tLog.Visible = $false
$pRun.Controls.Add($tLog)
$bDetails.Add_Click({
  $tLog.Visible = -not $tLog.Visible
  if ($tLog.Visible) { $bDetails.Text = "隐藏详细信息"; $tLog.SelectionStart = $tLog.TextLength; $tLog.ScrollToCaret() } else { $bDetails.Text = "显示详细信息" }
})

# page 4: finish
$pEnd = New-Page
$lEnd = New-Label 0 0 574 30 ""
$lEnd.Font = $big
$pEnd.Controls.Add($lEnd)
$lEndText = New-Label 0 44 574 120 ""
$pEnd.Controls.Add($lEndText)
$chkLaunch = New-Check 0 170 574 "现在启动 GenoAstra" $true
$pEnd.Controls.Add($chkLaunch)
$tTail = New-Object System.Windows.Forms.TextBox
$tTail.Multiline = $true
$tTail.ReadOnly = $true
$tTail.ScrollBars = [System.Windows.Forms.ScrollBars]::Vertical
$tTail.Location = New-Object System.Drawing.Point(0, 130)
$tTail.Size = New-Object System.Drawing.Size(574, 120)
$tTail.Font = New-Object System.Drawing.Font("Consolas", 8.5)
$tTail.Visible = $false
$pEnd.Controls.Add($tTail)
$bOpenLog = New-Button 0 260 160 "打开完整的安装日志"
$bOpenLog.Visible = $false
$bOpenLog.Add_Click({ Start-Process -FilePath "notepad.exe" -ArgumentList (Quote-Arg $LogFile) })
$pEnd.Controls.Add($bOpenLog)

# ---------------------------------------------------------------- pages
$script:Page = ""
$script:Busy = $false
function Show-Page([string]$name) {
  $script:Page = $name
  foreach ($p in @($pWelcome, $pOpt, $pRun, $pEnd)) { $p.Visible = $false }
  $bBack.Visible = $true; $bCancel.Visible = $true; $bNext.Enabled = $true; $bBack.Enabled = $true; $bCancel.Enabled = $true
  switch ($name) {
    "welcome" {
      $hTitle.Text = "GenoAstra 安装向导"; $hText.Text = "基因组比对和共线性分析（图形界面）"
      $bBack.Enabled = $false; $bNext.Text = "下一步 >"; $pWelcome.Visible = $true
    }
    "options" {
      $hTitle.Text = "安装选项"; $hText.Text = "选择 Linux 系统和 GPU"
      $bNext.Text = "安装"; $pOpt.Visible = $true
    }
    "run" {
      $hTitle.Text = "正在安装"; $hText.Text = "请保持网络连接；可以最小化这个窗口"
      $bBack.Enabled = $false; $bNext.Enabled = $false; $pRun.Visible = $true
    }
    "end" {
      $bBack.Visible = $false; $bCancel.Visible = $false; $bNext.Text = "完成"; $pEnd.Visible = $true
    }
  }
}

$script:Distros = @()
$script:Nvidia = @()
function Fill-Options {
  $form.Cursor = [System.Windows.Forms.Cursors]::WaitCursor
  try {
    $script:Distros = @(Get-Distros)
    $cbDistro.Items.Clear()
    foreach ($d in $script:Distros) { [void]$cbDistro.Items.Add($d) }
    if ($script:Distros.Count -eq 0) {
      [void]$cbDistro.Items.Add("Ubuntu（将安装）")
      $cbDistro.SelectedIndex = 0
      $cbDistro.Enabled = $false
      $lDistro.Text = "还没有 WSL 的 Linux 系统。点「安装」先安装 WSL 和 Ubuntu（需要管理员权限，可能需要重启电脑）。"
    } else {
      $want = "Ubuntu"
      if ($previous -and $previous.distro) { $want = $previous.distro }
      $i = [Array]::IndexOf($script:Distros, $want)
      if ($i -lt 0) { $i = [Array]::IndexOf($script:Distros, "Ubuntu") }
      for ($k = 0; $i -lt 0 -and $k -lt $script:Distros.Count; $k++) { if ($script:Distros[$k] -like "Ubuntu*") { $i = $k } }
      if ($i -lt 0) { $i = 0 }
      $cbDistro.SelectedIndex = $i
      $cbDistro.Enabled = $true
    }
    $script:Nvidia = @()
    try { $script:Nvidia = @(Get-CimInstance Win32_VideoController -ErrorAction Stop | Where-Object { $_.Name -match "NVIDIA" }) } catch { $script:Nvidia = @() }
    if ($script:Nvidia.Count -gt 0) {
      $g = $script:Nvidia[0]
      $drv = Get-NvDriver $g.DriverVersion
      $lGpu.Text = $g.Name + "（驱动 " + $drv + "）"
      $old = $false
      try { $old = ([version]$drv -lt [version]"527.41") } catch { $old = $false }
      if ($old) { $lGpu.Text += "`r`n驱动较旧：GPU 需要 527.41 以上的驱动（https://www.nvidia.cn/drivers/）" }
      $chkGpu.Enabled = $true
      $chkGpu.Checked = -not $old
    } else {
      $lGpu.Text = "没有检测到：只使用 CPU"
      $chkGpu.Checked = $false
      $chkGpu.Enabled = $false
    }
    Update-DistroText
  } finally { $form.Cursor = [System.Windows.Forms.Cursors]::Default }
}
function Update-DistroText {
  if ($script:Distros.Count -eq 0) { $lWhere.Text = ""; return }
  $d = [string]$cbDistro.SelectedItem
  $v = Get-WslVersion $d
  $lDistro.Text = "WSL $v" + $(if ($v -eq 1 -and $script:Nvidia.Count -gt 0) { "：使用 GPU 时会转换为 WSL 2（需要几分钟，文件保留）" } else { "" })
  $lWhere.Text = "GenoAstra 将安装在 $d 的 ~/genoastra 中。需要输入 Linux 密码的步骤会以 WSL 的管理员身份自动完成。" +
    "`r`n`r`n需要下载编译工具和 NCBI BLAST+（约 300 MB）" + $(if ($chkGpu.Checked) { "，以及 CUDA 编译器（约 2 GB）" } else { "" }) + "。"
}
$cbDistro.Add_SelectedIndexChanged({ if ($script:Distros.Count -gt 0) { Update-DistroText } })
$chkGpu.Add_CheckedChanged({ Update-DistroText })

# WSL without a Linux system: install them (administrator), then the user runs Setup again
function Install-Wsl {
  $r = [System.Windows.Forms.MessageBox]::Show("现在安装 WSL 和 Ubuntu 吗？`r`n`r`n需要管理员权限；在打开的窗口中按提示设置 Linux 用户名和密码。如果要求重启电脑，请重启。完成后再次运行 GenoAstra 安装程序。", "GenoAstra 安装", "OKCancel", "Question")
  if ($r -ne [System.Windows.Forms.DialogResult]::OK) { return }
  try {
    Start-Process -FilePath $Wsl -ArgumentList "--install -d Ubuntu" -Verb RunAs -Wait
  } catch {
    Show-Error ("无法安装 WSL：" + $_.Exception.Message)
    return
  }
  [void][System.Windows.Forms.MessageBox]::Show("WSL 和 Ubuntu 的安装已经开始。设置好 Linux 用户名和密码（需要时先重启电脑）后，请再次运行 GenoAstra 安装程序。", "GenoAstra 安装", "OK", "Information")
  $script:Closing = $true
  $form.Close()
}

# ---------------------------------------------------------------- installation: a list of steps, run one by one
$script:Tasks = New-Object System.Collections.ArrayList
$script:Index = 0
$script:Proc = $null
$script:DoneWeight = 0
$script:TotalWeight = 0
$script:LogPos = 0
$script:Dec = [System.Text.Encoding]::UTF8.GetDecoder()
$script:LastLine = ""
$script:Ok = $false
function Add-Task([string]$label, [int]$weight, [double]$tau, [string]$kind, $data, $skip) {
  [void]$script:Tasks.Add(@{ label = $label; weight = $weight; tau = $tau; kind = $kind; data = $data; skip = $skip })
  $script:TotalWeight += $weight
}

function Read-Log {
  if (-not (Test-Path -LiteralPath $LogFile)) { return }
  $fs = $null
  try {
    $fs = [System.IO.File]::Open($LogFile, [System.IO.FileMode]::Open, [System.IO.FileAccess]::Read, ([System.IO.FileShare]::ReadWrite -bor [System.IO.FileShare]::Delete))
  } catch { return }          # in use by WSL at this moment: read it at the next tick
  $text = ""
  try {
    if ($fs.Length -le $script:LogPos) { return }
    [void]$fs.Seek($script:LogPos, [System.IO.SeekOrigin]::Begin)
    $n = [int][Math]::Min($fs.Length - $script:LogPos, 1048576)
    $buf = New-Object byte[] $n
    $got = $fs.Read($buf, 0, $n)
    $script:LogPos += $got
    # bytes of a character cut at the end of the last read are kept by the decoder: room for them
    $chars = New-Object char[] ([System.Text.Encoding]::UTF8.GetMaxCharCount($got + 4))
    $k = $script:Dec.GetChars($buf, 0, $got, $chars, 0)
    $text = [string]::new($chars, 0, $k)
  } finally { $fs.Dispose() }
  $text = [regex]::Replace($text, "$Esc\[[0-9;?]*[A-Za-z]", "")
  $text = $text.Replace("`r`n", "`n").Replace("`r", "`n")
  if (-not $text) { return }
  if ($tLog.TextLength -gt 600000) { $tLog.Text = $tLog.Text.Substring($tLog.TextLength - 300000) }
  $tLog.AppendText($text.Replace("`n", "`r`n"))
  $lines = @($text.Split("`n") | Where-Object { $_.Trim() })
  if ($lines.Count -gt 0) {
    $script:LastLine = $lines[$lines.Count - 1].Trim()
    $lAct.Text = $script:LastLine
  }
}
function Set-Progress {
  $part = 0.0
  if ($script:Proc -and $script:Index -lt $script:Tasks.Count) {
    $tk = $script:Tasks[$script:Index]
    $s = ((Get-Date) - $script:TaskStart).TotalSeconds
    $part = $tk.weight * (1.0 - [Math]::Exp(-$s / $tk.tau)) * 0.95
  }
  $v = [int](1000.0 * ($script:DoneWeight + $part) / [Math]::Max(1, $script:TotalWeight))
  $bar.Value = [Math]::Max(0, [Math]::Min(1000, $v))
}
function Step-Install {
  Read-Log
  if ($script:Proc) {
    Set-Progress
    if (-not $script:Proc.HasExited) { return }
    $code = $script:Proc.ExitCode
    $script:Proc.Dispose()
    $script:Proc = $null
    Read-Log
    $tk = $script:Tasks[$script:Index]
    if ($code -ne 0 -and -not $tk.anycode) {
      if ($tk.fail) { Finish-Install $false ($tk.fail + "（代码 $code）。") }
      else { Finish-Install $false ("「" + $tk.label + "」没有完成（代码 $code）。") }
      return
    }
    $script:DoneWeight += $tk.weight
    $script:Index++
  }
  while ($script:Index -lt $script:Tasks.Count) {
    $tk = $script:Tasks[$script:Index]
    if ($tk.skip -and (& $tk.skip)) { $script:DoneWeight += $tk.weight; $script:Index++; continue }
    $lStep.Text = $tk.label + "…"
    Log ("== " + $tk.label)
    if ($tk.kind -eq "ps") {
      & $tk.data
      $script:DoneWeight += $tk.weight
      $script:Index++
      Set-Progress
      return
    }
    $script:TaskStart = Get-Date
    $script:Proc = Start-Hidden $tk.data[0] ($tk.data[1..($tk.data.Count - 1)])
    return
  }
  Finish-Install $true ""
}

$timer = New-Object System.Windows.Forms.Timer
$timer.Interval = 300
$timer.Add_Tick({
  if ($script:Busy) { return }
  $script:Busy = $true
  try { Step-Install }
  catch { Finish-Install $false ("安装程序出错：" + $_.Exception.Message) }
  finally { $script:Busy = $false }
})

function Start-Install {
  $d = [string]$cbDistro.SelectedItem
  $gpu = $chkGpu.Enabled -and $chkGpu.Checked
  $head1 = "GenoAstra $Version 安装日志  " + (Get-Date).ToString("yyyy-MM-dd HH:mm:ss") + "`n" +
    "Windows " + [Environment]::OSVersion.Version + "；WSL：$d；GPU：" + $(if ($script:Nvidia.Count -gt 0) { $script:Nvidia[0].Name } else { "无" }) + "；安装程序：$Package`n"
  try { [System.IO.File]::WriteAllText($LogFile, $head1, $Utf8) }
  catch {
    $script:LogFile = Join-Path $Here ("install-" + (Get-Date).ToString("yyyyMMdd-HHmmss") + ".log")
    [System.IO.File]::WriteAllText($script:LogFile, $head1, $Utf8)
  }
  $form.Cursor = [System.Windows.Forms.Cursors]::WaitCursor
  try {
    $lhome = (@(Invoke-Wsl -d $d -e sh -c 'echo $HOME') -join "").Trim()
    $wlog = (@(Invoke-Wsl -d $d -e wslpath -a $LogFile) -join "").Trim()
    $wpkg = (@(Invoke-Wsl -d $d -e wslpath -a $Package) -join "").Trim()
  } finally { $form.Cursor = [System.Windows.Forms.Cursors]::Default }
  if (-not $lhome.StartsWith("/") -or -not $wlog.StartsWith("/") -or -not $wpkg.StartsWith("/")) {
    $w = ""
    if ($script:WslWarn.Count -gt 0) { $w = "`r`n`r`nWSL 的提示：" + ($script:WslWarn -join "；") }
    Show-Error ("无法在 $d 中运行命令。请从开始菜单打开「$d」，确认它可以正常使用（第一次使用时需要设置 Linux 用户名和密码）。" + $w)
    return
  }
  $script:Distro = $d
  $script:LinuxHome = $lhome
  # %LOCALAPPDATA%\GenoAstra seen from WSL (the log is in its setup folder): launch.log of the launcher
  $script:WslApp = $wlog.Substring(0, $wlog.LastIndexOf("/"))
  $script:WslApp = $script:WslApp.Substring(0, [Math]::Max(1, $script:WslApp.LastIndexOf("/")))
  $script:Prefix = "$lhome/genoastra"
  $src = "$lhome/.cache/genoastra-src"
  $mode = "no"
  if ($gpu) { $mode = "auto" }
  foreach ($w in $script:WslWarn) { Log ("WSL 的提示：" + $w) }
  if (($script:WslWarn -join " ") -match "localhost|代理|proxy") {
    Log "（Windows 设置了本机代理，WSL 的 NAT 网络模式用不了它：WSL 直接联网下载。下载失败时可以在 %USERPROFILE%\.wslconfig 中设置 [wsl2] networkingMode=mirrored 和 autoProxy=true，运行 wsl --shutdown 后重新安装。）"
  }
  $script:Tasks.Clear(); $script:Index = 0; $script:DoneWeight = 0; $script:TotalWeight = 0
  if ($gpu -and (Get-WslVersion $d) -eq 1) {
    Add-Task "把 $d 转换为 WSL 2" 6 120 "wsl" @($Wsl, "--set-version", $d, "2") $null
  }
  if ($gpu) {
    $script:NeedUpdate = $false
    Add-Task "更新 WSL（让 Linux 能使用显卡）" 3 60 "wsl" @($Wsl, "--update") {
      $seen = (@(Invoke-Wsl -d $script:Distro -e sh -c 'test -e /usr/lib/wsl/lib/libcuda.so.1 && echo yes') -join "").Trim()
      $script:NeedUpdate = ($seen -ne "yes")
      return (-not $script:NeedUpdate)
    }
    $script:Tasks[$script:Tasks.Count - 1].anycode = $true
    Add-Task "重新启动 WSL" 1 10 "wsl" @($Wsl, "--shutdown") { return (-not $script:NeedUpdate) }
    $script:Tasks[$script:Tasks.Count - 1].anycode = $true
  }
  $unpack = 'set -e -o pipefail; exec >>"$1" 2>&1; d="$HOME/.cache/genoastra-src"; echo "解压 GenoAstra 源代码到 $d"; rm -rf "$d"; mkdir -p "$d"; dd if="$2" bs=4M iflag=skip_bytes,count_bytes skip="$3" count="$4" status=none | tar -xzf - -C "$d" --strip-components=1; test -f "$d/configure"; echo "源代码已解压"'
  Add-Task "解压源代码" 4 15 "wsl" @($Wsl, "-d", $d, "-e", "bash", "-c", $unpack, "bash", $wlog, $wpkg, [string]$payload.offset, [string]$payload.length) $null
  $deps = 'exec >>"$1" 2>&1; export DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=a; bash "$2/gui/install.sh" --deps-only --gpu "$3"'
  $depsLabel = "安装需要的程序（编译工具、NCBI BLAST+" + $(if ($gpu) { "、CUDA 编译器" } else { "" }) + "）"
  Add-Task $depsLabel 36 120 "wsl" @($Wsl, "-d", $d, "-u", "root", "-e", "bash", "-c", $deps, "bash", $wlog, $src, $mode) $null
  $build = 'exec >>"$1" 2>&1; bash "$2/gui/install.sh" --no-deps --prefix "$3" --gpu "$4"'
  Add-Task "编译安装 GenoAstra" 52 150 "wsl" @($Wsl, "-d", $d, "-e", "bash", "-c", $build, "bash", $wlog, $src, $script:Prefix, $mode) $null
  Add-Task "创建快捷方式" 2 5 "ps" { Install-Shortcuts } $null
  # the interface starts (the window of GenoAstra would otherwise close on an error the user cannot read)
  $check = 'exec >>"$1" 2>&1; echo "检查图形界面能否启动"; "$2/bin/mumsyn-gui" --check --login-env --log "$3"'
  Add-Task "检查 GenoAstra 能否启动" 2 20 "wsl" @($Wsl, "-d", $d, "-e", "bash", "-c", $check, "bash", $wlog, $script:Prefix, ($script:WslApp + "/launch.log")) $null
  $script:Tasks[$script:Tasks.Count - 1].fail = "GenoAstra 已经安装，但是图形界面无法启动"
  $tLog.Clear(); $script:LogPos = 0; $script:Dec = [System.Text.Encoding]::UTF8.GetDecoder()
  $bar.Value = 0
  Show-Page "run"
  $script:Installing = $true
  $timer.Start()
}

function Install-Shortcuts {
  New-Item -ItemType Directory -Force -Path $App | Out-Null
  # the launcher GenoAstra.exe and its settings; GenoAstra.bat as the other way to start
  $ini = "distro=" + $script:Distro + "`r`nprefix=" + $script:Prefix + "`r`nlog=" + $script:WslApp + "/launch.log`r`n"
  [System.IO.File]::WriteAllText((Join-Path $App "GenoAstra.ini"), $ini, $Utf8)
  $tpl = [System.IO.File]::ReadAllText((Join-Path $Here "GenoAstra.bat"), [System.Text.Encoding]::UTF8)
  $tpl = $tpl.Replace("@DISTRO@", $script:Distro).Replace("@PREFIX@", $script:Prefix)
  $bat = Join-Path $App "GenoAstra.bat"
  [System.IO.File]::WriteAllText($bat, $tpl, $Utf8)
  $exe = Join-Path $App "GenoAstra.exe"
  try { Copy-Item -Force -LiteralPath (Join-Path $Here "GenoAstra.exe") -Destination $exe } catch { Log ("无法复制 GenoAstra.exe：" + $_.Exception.Message) }
  $script:Launcher = $exe
  if (-not (Test-Path -LiteralPath $exe)) {          # removed by an antivirus program, for example
    Log "GenoAstra.exe 不可用：快捷方式改为启动 GenoAstra.bat"
    $script:Launcher = $bat
  }
  $ico = Join-Path $App "genoastra.ico"
  Copy-Item -Force -LiteralPath $icoPath -Destination $ico
  Copy-Item -Force -LiteralPath (Join-Path $Here "uninstall.ps1") -Destination (Join-Path $App "uninstall.ps1")
  $info = @{ version = $Version; distro = $script:Distro; prefix = $script:Prefix; home = $script:LinuxHome; installed = (Get-Date).ToString("yyyy-MM-dd HH:mm") }
  [System.IO.File]::WriteAllText((Join-Path $App "install.json"), ($info | ConvertTo-Json), $Utf8)
  $ws = New-Object -ComObject WScript.Shell
  $dirs = @([Environment]::GetFolderPath("Programs"))
  if ($chkDesk.Checked) { $dirs += [Environment]::GetFolderPath("Desktop") }
  else {
    $old = Join-Path ([Environment]::GetFolderPath("Desktop")) "GenoAstra.lnk"
    if (Test-Path -LiteralPath $old) { Remove-Item -Force -LiteralPath $old }
  }
  foreach ($dir in $dirs) {
    if (-not $dir) { continue }
    $lnk = $ws.CreateShortcut((Join-Path $dir "GenoAstra.lnk"))
    $lnk.TargetPath = $script:Launcher
    $lnk.WorkingDirectory = $App
    $lnk.IconLocation = "$ico,0"
    $lnk.Description = "GenoAstra 基因组比对（图形界面）"
    $lnk.Save()
  }
  if (-not (Test-Path $UninstKey)) { New-Item -Path $UninstKey -Force | Out-Null }
  $ps = Join-Path $env:SystemRoot "System32\WindowsPowerShell\v1.0\powershell.exe"
  $vals = @{
    DisplayName = "GenoAstra $Version"; DisplayVersion = $Version; Publisher = "GenoAstra"; DisplayIcon = $ico
    InstallLocation = $App; Comments = "基因组比对和共线性分析（在 WSL 的 $($script:Distro) 中：$($script:Prefix)）"
    UninstallString = (Quote-Arg $ps) + " -NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File " + (Quote-Arg (Join-Path $App "uninstall.ps1"))
    InstallDate = (Get-Date).ToString("yyyyMMdd")
  }
  foreach ($k in $vals.Keys) { New-ItemProperty -Path $UninstKey -Name $k -Value $vals[$k] -PropertyType String -Force | Out-Null }
  foreach ($k in @("NoModify", "NoRepair")) { New-ItemProperty -Path $UninstKey -Name $k -Value 1 -PropertyType DWord -Force | Out-Null }
  New-ItemProperty -Path $UninstKey -Name "EstimatedSize" -Value 150000 -PropertyType DWord -Force | Out-Null
  Log ("已创建快捷方式（开始菜单" + $(if ($chkDesk.Checked) { "、桌面" } else { "" }) + "），已在「设置 -> 应用」中登记")
}

function Finish-Install([bool]$ok, [string]$why) {
  $timer.Stop()
  $script:Installing = $false
  $script:Ok = $ok
  if ($script:Proc) { try { if (-not $script:Proc.HasExited) { $script:Proc.Kill() } } catch {} ; $script:Proc = $null }
  try { Read-Log } catch {}
  $all = $tLog.Text
  try { Copy-Item -Force -LiteralPath $LogFile -Destination (Join-Path $App "install.log") } catch {}
  Show-Page "end"
  if ($ok) {
    $bar.Value = 1000
    $hTitle.Text = "安装完成"; $hText.Text = "GenoAstra $Version"
    $lEnd.Text = "GenoAstra 已安装"
    $sum = @()
    foreach ($key in @("比对引擎", "GPU", "BLAST+")) {
      $m = [regex]::Match($all, "(?m)^\s*" + [regex]::Escape($key) + "：(.*)$")
      if ($m.Success) { $sum += ($key + "：" + $m.Groups[1].Value.Trim()) }
    }
    $lEndText.Text = "双击桌面或开始菜单中的「GenoAstra」启动：图形界面在浏览器中打开，使用时请保持 GenoAstra 的窗口打开。" +
      "`r`n`r`n" + ($sum -join "`r`n") + $(if ($previous) { "`r`n`r`n如果旧版本的 GenoAstra 正在运行，请关闭它的窗口后重新打开。" } else { "" }) +
      "`r`n`r`n卸载：Windows「设置 -> 应用 -> 已安装的应用」中的 GenoAstra。"
    $chkLaunch.Visible = $true
    $chkLaunch.Top = 190
    $tTail.Visible = $false; $bOpenLog.Visible = $false
  } else {
    $hTitle.Text = "安装没有完成"; $hText.Text = "GenoAstra $Version"
    $lEnd.Text = "安装没有完成"
    $hint = ""
    if ($all -match "Could not resolve|Temporary failure resolving|Failed to fetch|Connection timed out|Unable to connect|无法解析|连接超时") {
      $hint = "看起来是网络问题：WSL 无法下载软件包。请检查网络；如果 Windows 使用代理，可以在 %USERPROFILE%\.wslconfig 中写入 [wsl2] networkingMode=mirrored 和 autoProxy=true，运行 wsl --shutdown 后重新安装。"
    }
    $lEndText.Text = $why + " 下面是最后的信息；把完整的安装日志发给开发者可以帮助解决问题。" + $(if ($hint) { "`r`n" + $hint } else { "" })
    $lEndText.Height = 80
    $lines = @($all -split "`r`n" | Where-Object { $_.Trim() })
    $tTail.Text = (($lines | Select-Object -Last 12) -join "`r`n")
    $tTail.Top = 128
    $tTail.Visible = $true; $bOpenLog.Visible = $true
    $chkLaunch.Visible = $false
  }
}

# ---------------------------------------------------------------- buttons
$bNext.Add_Click({
  try { Next-Page } catch { $form.Cursor = [System.Windows.Forms.Cursors]::Default; Show-Error ("安装程序出错：" + $_.Exception.Message) }
})
function Next-Page {
  switch ($script:Page) {
    "welcome" { Show-Page "options"; $form.Refresh(); Fill-Options }
    "options" {
      if ($script:Distros.Count -eq 0) { Install-Wsl } else { Start-Install }
    }
    "end" {
      if ($script:Ok -and $chkLaunch.Checked) {
        try { Start-Process -FilePath $script:Launcher -WorkingDirectory $App } catch { Show-Error $_.Exception.Message }
      }
      $script:Closing = $true
      $form.Close()
    }
  }
}
$bBack.Add_Click({ if ($script:Page -eq "options") { Show-Page "welcome" } })
$bCancel.Add_Click({ $form.Close() })
$form.Add_FormClosing({
  param($sender, $e)
  if ($script:Closing) { return }
  if ($script:Installing) {
    $r = [System.Windows.Forms.MessageBox]::Show("停止安装吗？已经下载的程序会保留，下次安装时更快。", "GenoAstra 安装", "YesNo", "Question")
    if ($r -ne [System.Windows.Forms.DialogResult]::Yes) { $e.Cancel = $true; return }
    $timer.Stop()
    if ($script:Proc) { try { $script:Proc.Kill() } catch {} }
    $script:Installing = $false
  }
})

$script:Closing = $false
$script:Installing = $false
Show-Page "welcome"
[void]$form.ShowDialog()
