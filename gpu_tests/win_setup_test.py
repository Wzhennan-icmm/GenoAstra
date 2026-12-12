#!/usr/bin/env python3
"""Test of the Windows installer (gui/windows/setup) on Linux, without Windows:

  1. static checks of setup.ps1 and uninstall.ps1 for Windows PowerShell 5.1: UTF-8 with BOM, brackets balanced,
     no PowerShell 7 syntax (&&, ||, ??, ?., ternary), no assignment to read-only automatic variables ($HOME ...),
     no "+" in the arguments of a command (argument mode: "a" + $b passes "+" as an argument), every Verb-Noun
     command defined or a known cmdlet, every variable read somewhere assigned (typos), no double quotes in the
     literal arguments of Invoke-Wsl (Windows PowerShell 5.1 does not escape them for native programs);
  2. the bash commands of setup.ps1 and uninstall.ps1, run here: unpacking the sources from the .exe, installing the
     dependencies (as root) and building (as the user), removing the installation;
  3. install.sh --deps-only (a fake apt-get): the dependencies only, as root, no build;
  4. GenoAstra-Setup.exe built by build-setup.py (needs clang, lld-link, llvm-rc, llvm-dlltool): a Windows GUI
     program for x64, importing only the functions of stub.c, with its icon, manifest and version, the installer
     files compiled in unchanged (the launcher GenoAstra.exe among them), the sources appended with their trailer;
  5. the launcher: GenoAstra.bat (plain ASCII, no block that cmd.exe could misread, the window kept open on an
     error); the text functions of launcher.c compiled on Linux (LAUNCHER_TEST) and checked: the command line
     against the rules Windows uses to split it (random arguments with spaces, quotes, backslashes, Chinese), UTF-8,
     the settings file; GenoAstra.exe: a console program for x64 importing only the functions of launcher.c.

    win_setup_test.py SOURCE_DIR WORK_DIR
"""
import os
import re
import shutil
import struct
import subprocess
import sys
import tarfile

SRC, W = [os.path.abspath(x) for x in sys.argv[1:3]]
SETUP = os.path.join(SRC, "gui", "windows", "setup")
os.makedirs(W, exist_ok=True)
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


# ---------------------------------------------------------------- 1. PowerShell 5.1, static checks
def mask(code):
    """the code with the strings and comments blanked (same length; strings -> S), and the single-quoted literals"""
    out, lits, i, n = [], [], 0, len(code)

    def dq(i):              # a double-quoted string from code[i] == '"'; $( ... ) parsed as code
        j = i + 1
        while j < n:
            c = code[j]
            if c == "`":
                j += 2
                continue
            if c == '"':
                if j + 1 < n and code[j + 1] == '"':
                    j += 2
                    continue
                return j + 1
            if c == "$" and j + 1 < n and code[j + 1] == "(":
                j = sub(j + 2)
                continue
            j += 1
        raise ValueError("unterminated string at %d" % i)

    def sub(j):             # code of a $( ... ) until its ')'
        depth = 1
        while j < n:
            c = code[j]
            if c == "'":
                j = code.index("'", j + 1) + 1
                while j < n and code[j] == "'":
                    j = code.index("'", j + 1) + 1
                continue
            if c == '"':
                j = dq(j)
                continue
            if c == "(":
                depth += 1
            elif c == ")":
                depth -= 1
                if depth == 0:
                    return j + 1
            j += 1
        raise ValueError("unterminated $( at %d" % j)

    while i < n:
        c = code[i]
        if code.startswith("<#", i):
            j = code.index("#>", i) + 2
            out.append("".join("\n" if ch == "\n" else " " for ch in code[i:j]))
            i = j
        elif c == "#":
            j = code.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif c == "'":
            j = i + 1
            while True:
                j = code.index("'", j)
                if j + 1 < n and code[j + 1] == "'":
                    j += 2
                    continue
                break
            lits.append(code[i + 1:j].replace("''", "'"))
            out.append("'" + "S" * (j - i - 1) + "'")
            i = j + 1
        elif c == '"':
            j = dq(i)
            out.append('"' + "".join("\n" if ch == "\n" else "S" for ch in code[i + 1:j - 1]) + '"')
            i = j
        elif c == "`" and i + 1 < n:
            out.append("  ")
            i += 2
        else:
            out.append(c)
            i += 1
    return "".join(out), lits


CMDLETS = set("""Add-Type Split-Path Join-Path New-Object Test-Path Get-Content ConvertFrom-Json ConvertTo-Json
Get-CimInstance Where-Object ForEach-Object Select-Object Start-Process Copy-Item Remove-Item New-Item New-ItemProperty
Get-Date Out-Null Get-ChildItem Out-String Write-Host Read-Host Get-Command Start-Sleep Resolve-Path""".split())
AUTO = set("""_ args true false null this input matches myinvocation psscriptroot pscommandpath env error lastexitcode
host home pid pwd psversiontable executioncontext pshome shellid psitem foreach sender eventargs""".split())
READONLY = ("home", "host", "pid", "pshome", "shellid", "true", "false", "null", "executioncontext", "psversiontable",
            "error", "input", "args", "this", "myinvocation")


def lint(path):
    raw = open(path, "rb").read()
    problems = []
    if not raw.startswith(b"\xef\xbb\xbf"):
        problems.append("no UTF-8 BOM (Windows PowerShell 5.1 would read the Chinese text in the ANSI code page)")
    code = raw.decode("utf-8-sig")
    try:
        m, lits = mask(code)
    except ValueError as e:
        return ["cannot read: %s" % e]
    stack, pairs = [], {")": "(", "]": "[", "}": "{"}
    for k, c in enumerate(m):
        if c in "([{":
            stack.append((c, k))
        elif c in ")]}":
            if not stack or stack[-1][0] != pairs[c]:
                problems.append("unbalanced %s at line %d" % (c, m.count("\n", 0, k) + 1))
                break
            stack.pop()
    if stack:
        problems.append("unclosed %s at line %d" % (stack[-1][0], m.count("\n", 0, stack[-1][1]) + 1))
    for pat, what in ((r"&&|\|\|", "&& or || (PowerShell 7)"), (r"\?\?", "?? (PowerShell 7)"), (r"\?\.", "?. (PowerShell 7)"),
                      (r"\s\?\s", "ternary ? : (PowerShell 7)")):
        for x in re.finditer(pat, m):
            problems.append("%s at line %d" % (what, m.count("\n", 0, x.start()) + 1))
    for x in re.finditer(r"\$(?:script:|global:)?(\w+)\s*(?:=(?!=)|\+=|-=)", m):
        if x.group(1).lower() in READONLY:
            problems.append("assignment to the automatic variable $%s at line %d" % (x.group(1), m.count("\n", 0, x.start()) + 1))
    funcs = set(re.findall(r"(?im)^\s*function\s+([\w-]+)", m))
    for x in re.finditer(r"(?<![\w$.:-])([A-Z][a-z]+-[A-Z][A-Za-z]+)\b", m):
        if x.group(1) not in funcs and x.group(1) not in CMDLETS:
            problems.append("unknown command %s at line %d" % (x.group(1), m.count("\n", 0, x.start()) + 1))
    # "+" among the arguments of a command (a function of the script called in argument mode)
    for x in re.finditer(r"(?m)(?:^|[;{(|]|\bthen\b)\s*(%s)\b([^;|}\n]*)" % "|".join(re.escape(f) for f in funcs), m):
        args, depth = x.group(2), 0
        for k, c in enumerate(args):
            if c in "([{":
                depth += 1
            elif c in ")]}":
                depth -= 1
                if depth < 0:
                    break
            elif c == "+" and depth == 0 and (k == 0 or args[k - 1] in " \t") and (k + 1 < len(args) and args[k + 1] in " \t"):
                problems.append("'+' in the arguments of %s at line %d (put the expression in parentheses)" % (
                    x.group(1), m.count("\n", 0, x.start()) + 1))
                break
    # variables: every one read is assigned somewhere (parameters, foreach, assignments)
    assigned = set(a.lower() for a in re.findall(r"\$(?:script:)?(\w+)\s*(?:=(?!=)|\+=|-=|\+\+)", m))
    assigned |= set(a.lower() for a in re.findall(r"foreach\s*\(\s*\$(\w+)\s+in\b", m))
    for x in re.finditer(r"(?is)(?:\bparam\s*\(|\bfunction\s+[\w-]+\s*\()", m):   # the parameters, (nested) included
        depth, k = 1, x.end()
        while k < len(m) and depth:
            depth += {"(": 1, ")": -1}.get(m[k], 0)
            k += 1
        assigned |= set(a.lower() for a in re.findall(r"\$(\w+)", m[x.end():k]))
    for x in re.finditer(r"\$(?:script:)?(\w+)", m):
        v = x.group(1).lower()
        if v not in assigned and v not in AUTO and not m[x.start() - 4:x.start()].endswith("env:"):
            problems.append("variable $%s read but never assigned (line %d)" % (x.group(1), m.count("\n", 0, x.start()) + 1))
    # .NET Framework 4.x (Windows PowerShell 5.1), not .NET Core: members that do not exist there or behave otherwise
    decs = set(re.findall(r"\$(?:script:)?(\w+)\s*=[^\n]*\.GetDecoder\(\)", m))
    for x in re.finditer(r"\$(?:script:)?(\w+)\.(\w+)\(", m):
        if x.group(1) in decs and x.group(2) not in ("GetChars", "GetCharCount", "Reset", "Convert"):
            problems.append("System.Text.Decoder has no method %s (line %d)" % (x.group(2), m.count("\n", 0, x.start()) + 1))
    for x in re.finditer(r"\.Split\(\s*([\"']S{2,}[\"'])\s*\)", m):
        lit = code[x.start(1) + 1:x.end(1) - 1]
        if len(re.sub(r"`.", "x", lit) if code[x.start(1)] == '"' else lit) < 2:      # "`n": one character
            continue
        problems.append(".Split with a string of several characters splits at each of them in .NET Framework (line %d)" % (m.count("\n", 0, x.start()) + 1))
    for x in re.finditer(r"\.ToBitmap\(\)", m):
        problems.append("Icon.ToBitmap() of .NET Framework draws the PNG frames of genoastra.ico as noise (line %d)" % (m.count("\n", 0, x.start()) + 1))
    for x in re.finditer(r"Invoke-Wsl\b[^\n]*", m):
        line = code[x.start():x.end()]
        for lit in re.findall(r"'((?:[^']|'')*)'", line):
            if '"' in lit:
                problems.append("double quotes in an argument of Invoke-Wsl (line %d): %s" % (m.count("\n", 0, x.start()) + 1, lit))
    return sorted(set(problems), key=problems.index)


for f in (os.path.join(SETUP, "setup.ps1"), os.path.join(SETUP, "uninstall.ps1"), os.path.join(SRC, "gui", "windows", "install-windows.ps1")):
    p = lint(f)
    check(not p, "%s: Windows PowerShell 5.1 checks%s" % (os.path.basename(f), (": " + "; ".join(p[:6])) if p else ""))
# the checker catches what it should
bad = os.path.join(W, "bad.ps1")
with open(bad, "w", encoding="utf-8") as fh:
    fh.write('function Show-It([string]$a) { $a }\n$script:Home = 1\nShow-It "x" + $y\nif ($a) { 1 } && 2\n'
             'Show-Thing\n$z = $undefinedVar\nInvoke-Wsl -e sh -c \'echo "$x"\'\n$d = [Text.Encoding]::UTF8.GetDecoder()\n'
             '$n = $d.GetMaxCharCount(3)\n$p = "a, b".Split(", ")\n$i = (New-Object System.Drawing.Icon("x.ico")).ToBitmap()\n$q = ("a"\n')
p = " | ".join(lint(bad))
check(all(k in p for k in ("no UTF-8 BOM", "unclosed (", "&& or ||", "automatic variable $Home", "'+' in the arguments of Show-It",
                           "unknown command Show-Thing", "$undefinedVar read", "double quotes in an argument of Invoke-Wsl",
                           "Decoder has no method GetMaxCharCount", ".Split with a string of several", "Icon.ToBitmap()")),
      "the checker finds BOM, brackets, PowerShell 7 syntax, $HOME, '+' arguments, unknown commands, typos, quotes, "
      ".NET Core only members (Decoder.GetMaxCharCount, Split(string)), Icon.ToBitmap")

# ---------------------------------------------------------------- 2. the bash commands of the scripts
ps = open(os.path.join(SETUP, "setup.ps1"), encoding="utf-8-sig").read()
un = open(os.path.join(SETUP, "uninstall.ps1"), encoding="utf-8-sig").read()


def ps_literal(text, var):
    m = re.search(r"\$%s = '((?:[^']|'')*)'" % var, text)
    return m.group(1).replace("''", "'") if m else None


unpack, deps, build, ush = ps_literal(ps, "unpack"), ps_literal(ps, "deps"), ps_literal(ps, "build"), ps_literal(un, "sh")
pcheck = ps_literal(ps, "check")
check(all((unpack, deps, build, ush, pcheck)), "the bash commands found in setup.ps1 ($unpack, $deps, $build, $check) and uninstall.ps1 ($sh)")
home = os.path.join(W, "home")
shutil.rmtree(home, ignore_errors=True)
os.makedirs(home)
# a small "source tarball" and a fake Setup.exe: stub bytes, tarball, trailer
tree = os.path.join(W, "fake-src", "genoastra-9.9")
os.makedirs(os.path.join(tree, "gui"), exist_ok=True)
with open(os.path.join(tree, "configure"), "w") as fh:
    fh.write("#!/bin/sh\n")
with open(os.path.join(tree, "gui", "install.sh"), "w") as fh:
    fh.write('echo "install.sh as $(id -un): $*"; echo "  比对引擎：mummer"; [ -z "$FAIL" ]\n')
tgz = os.path.join(W, "fake.tar.gz")
with tarfile.open(tgz, "w:gz") as t:
    t.add(os.path.join(W, "fake-src", "genoastra-9.9"), arcname="genoastra-9.9")
stub = b"MZ" + bytes(range(256)) * 40
exe = os.path.join(W, "Fake Setup & co.exe")
data = open(tgz, "rb").read()
with open(exe, "wb") as fh:
    fh.write(stub + data + b"MXSETUP1" + struct.pack("<qq", len(stub), len(data)))
log = os.path.join(W, "install.log")
if os.path.exists(log):
    os.remove(log)
env = dict(os.environ, HOME=home)
r = subprocess.run(["bash", "-c", unpack, "bash", log, exe, str(len(stub)), str(len(data))], env=env)
srcd = os.path.join(home, ".cache", "genoastra-src")
check(r.returncode == 0 and os.path.isfile(os.path.join(srcd, "configure")) and os.path.isfile(os.path.join(srcd, "gui", "install.sh")) and
      "源代码已解压" in open(log, encoding="utf-8").read(), "unpack: the sources taken out of the .exe (a path with spaces and &), into ~/.cache/genoastra-src, logged")
r = subprocess.run(["bash", "-c", deps, "bash", log, srcd, "auto"], env=env)
r2 = subprocess.run(["bash", "-c", build, "bash", log, srcd, home + "/genoastra", "no"], env=env)
lg = open(log, encoding="utf-8").read()
check(r.returncode == 0 and r2.returncode == 0 and "--deps-only --gpu auto" in lg and ("--no-deps --prefix %s/genoastra --gpu no" % home) in lg,
      "dependencies (install.sh --deps-only --gpu MODE) and build (install.sh --no-deps --prefix PREFIX --gpu MODE), output in the log")
r = subprocess.run(["bash", "-c", build, "bash", log, srcd, home + "/genoastra", "no"], env=dict(env, FAIL="1"))
check(r.returncode != 0, "a failing step: its exit code reaches the installer")
# the last step: mumsyn-gui --check (the interface can start), its messages in the log, its exit code
fpre = os.path.join(W, "fake prefix")
os.makedirs(os.path.join(fpre, "bin"), exist_ok=True)
with open(os.path.join(fpre, "bin", "mumsyn-gui"), "w") as fh:
    fh.write('#!/bin/sh\necho "mumsyn-gui $*"; [ -z "$FAIL" ] && echo "检查通过" || { echo "无法启动"; exit 3; }\n')
os.chmod(os.path.join(fpre, "bin", "mumsyn-gui"), 0o755)
r = subprocess.run(["bash", "-c", pcheck, "bash", log, fpre, "/mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log"], env=env)
r2 = subprocess.run(["bash", "-c", pcheck, "bash", log, fpre, "/x/launch.log"], env=dict(env, FAIL="1"))
lg = open(log, encoding="utf-8").read()
check(r.returncode == 0 and r2.returncode == 3 and "mumsyn-gui --check --login-env --log /mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log" in lg
      and "检查通过" in lg and "无法启动" in lg, "the check of the start (mumsyn-gui --check --login-env --log LOG): messages in the log, exit code")
m = re.search(r'\$ini = "distro=" \+ \$script:Distro \+ "`r`nprefix=" \+ \$script:Prefix \+ "`r`nlog=" \+ \$script:WslApp \+ "/launch.log`r`n"', ps)
check(m is not None and "$lnk.TargetPath = $script:Launcher" in ps and 'Join-Path $App "GenoAstra.ini"' in ps and
      "Start-Process -FilePath $script:Launcher" in ps, "setup.ps1: GenoAstra.ini (distro, prefix, log), the shortcuts and the last page start the launcher")
# uninstall: the installation, the build files and the PATH line removed; the rest kept
pre = os.path.join(home, "genoastra")
os.makedirs(os.path.join(pre, "bin"), exist_ok=True)
os.makedirs(os.path.join(home, ".cache", "genoastra-build"), exist_ok=True)
os.makedirs(os.path.join(home, "results"), exist_ok=True)
with open(os.path.join(home, ".profile"), "w") as fh:
    fh.write('export A=1\n\n# GenoAstra\nexport PATH="%s/bin:$PATH"\nexport B=2\n' % pre)
r = subprocess.run(["sh", "-c", ush, "sh", pre, home], env=env)
check(r.returncode == 0 and not os.path.exists(pre) and not os.path.exists(srcd) and not os.path.exists(os.path.join(home, ".cache", "genoastra-build")) and
      os.path.isdir(os.path.join(home, "results")) and open(os.path.join(home, ".profile")).read() == "export A=1\n\nexport B=2\n",
      "uninstall: ~/genoastra, the build files and the PATH lines removed; results and other settings kept")
check(re.search(r"\$info\.prefix -match '\^/\.\+/genoastra\$'", un) is not None, "uninstall: only a prefix ending in /genoastra is removed")

# ---------------------------------------------------------------- 3. install.sh --deps-only
fake = os.path.join(W, "fakebin")
os.makedirs(fake, exist_ok=True)
calls = os.path.join(W, "apt.log")
for t in ("apt-get", "sudo", "dnf"):
    with open(os.path.join(fake, t), "w") as fh:
        fh.write('#!/bin/sh\necho "%s $*" >> "%s"\n' % (t, calls))
    os.chmod(os.path.join(fake, t), 0o755)
if os.path.exists(calls):
    os.remove(calls)
inst = os.path.join(SRC, "gui", "install.sh")
r = subprocess.run(["bash", inst, "--deps-only", "--gpu", "no"], env=dict(os.environ, PATH=fake + os.pathsep + "/usr/bin:/bin"),
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
c = open(calls).read() if os.path.exists(calls) else ""
root = os.getuid() == 0
check(r.returncode == 0 and "所需的程序已安装" in r.stdout and "编译 GenoAstra" not in r.stdout and "apt-get install -y build-essential" in c and
      "ncbi-blast+" in c and (not root or "sudo" not in c), "install.sh --deps-only: compilers, libraries, NCBI BLAST+; no build%s" % ("; as root without sudo" if root else ""))
r = subprocess.run(["bash", inst, "--deps-only", "--no-deps"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
check(r.returncode != 0 and "--deps-only 与 --no-deps 不能同时使用" in r.stdout, "install.sh --deps-only --no-deps refused")

# ---------------------------------------------------------------- 4. GenoAstra-Setup.exe
need = [t for t in ("clang", "lld-link", "llvm-rc", "llvm-dlltool", "llvm-readobj") if not shutil.which(t)]
if need:
    print("skip GenoAstra-Setup.exe: no %s" % ", ".join(need))
else:
    out = os.path.join(W, "GenoAstra-Setup-9.9.exe")
    r = subprocess.run([sys.executable, os.path.join(SETUP, "build-setup.py"), "--tarball", tgz, "--version", "9.9-test", "--out", out],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    check(r.returncode == 0 and os.path.isfile(out), "build-setup.py: GenoAstra-Setup.exe built with clang and lld-link%s" % ("" if r.returncode == 0 else ": " + r.stdout[-300:]))
    if r.returncode == 0:
        b = open(out, "rb").read()
        hd = subprocess.run(["llvm-readobj", "--file-headers", "--coff-imports", "--coff-resources", out], stdout=subprocess.PIPE,
                            universal_newlines=True).stdout
        imports = re.findall(r"Symbol: (\w+)", hd)
        check("IMAGE_FILE_MACHINE_AMD64" in hd and "IMAGE_SUBSYSTEM_WINDOWS_GUI" in hd and "DYNAMIC_BASE" in hd and "NX_COMPAT" in hd,
              "a Windows GUI program for x64 (no console window), ASLR and DEP")
        check(sorted(imports) == sorted(["CloseHandle", "CreateDirectoryW", "CreateFileW", "CreateProcessW", "ExitProcess", "GetEnvironmentVariableW",
                                          "GetModuleFileNameW", "GetSystemDirectoryW", "WriteFile", "WaitForSingleObject", "GetExitCodeProcess",
                                          "MessageBoxW"]) and
              "KERNEL32.dll" in hd and "USER32.dll" in hd, "imports: only the functions of stub.c, no C runtime")
        check(all(k in hd for k in ("Type: ICON", "Type: GROUP_ICON", "Type: VERSIONINFO", "MANIFEST")), "resources: icon, manifest, version")
        off, ln = struct.unpack("<qq", b[-16:])
        check(b[-24:-16] == b"MXSETUP1" and off + ln + 24 == len(b) and b[off:off + ln] == data, "the sources appended, with their trailer")
        body = b[:off]
        emb = {"setup.ps1": b"\xef\xbb\xbf" + ps.replace("@VERSION@", "9.9-test").replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-8"),
               "uninstall.ps1": b"\xef\xbb\xbf" + un.replace("@VERSION@", "9.9-test").replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-8"),
               "GenoAstra.bat": open(os.path.join(SRC, "gui", "windows", "GenoAstra.bat"), "rb").read(),
               "genoastra.ico": open(os.path.join(SRC, "gui", "icons", "genoastra.ico"), "rb").read()}
        lexe = os.path.join(W, "GenoAstra.exe")
        r = subprocess.run([sys.executable, os.path.join(SETUP, "build-setup.py"), "--launcher-only", "--version", "9.9-test", "--out", lexe],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if r.returncode == 0:
            emb["GenoAstra.exe"] = open(lexe, "rb").read()
        check(r.returncode == 0 and all(v in body for v in emb.values()) and all(k.encode("utf-16-le") in body for k in emb),
              "setup.ps1 (version filled in, BOM, CR LF), uninstall.ps1, the launcher GenoAstra.exe (the same bytes as built alone), "
              "GenoAstra.bat and the icon compiled in, with their names")
        check("powershell.exe".encode("utf-16-le") in body and "-ExecutionPolicy Bypass -STA -WindowStyle Hidden -File".encode("utf-16-le") in body
              and "LOCALAPPDATA".encode("utf-16-le") in body and "\\setup-output.log".encode("utf-16-le") in body,
              "starts the wizard: Windows PowerShell, %LOCALAPPDATA%\\GenoAstra\\setup\\setup.ps1 -Package <the .exe>, its output in setup-output.log")
        check(len(re.findall(r"(?m)^\s*exit 2\s*$", ps)) == 2 and not re.search(r"(?m)^\s*exit [13-9]", ps),
              "the wizard exits with 2 after the errors it shows itself (the .exe reports other exit codes)")
        unp = os.path.join(W, "home2")
        shutil.rmtree(unp, ignore_errors=True)
        os.makedirs(unp)
        r = subprocess.run(["bash", "-c", unpack, "bash", os.path.join(W, "install2.log"), out, str(off), str(ln)], env=dict(os.environ, HOME=unp))
        check(r.returncode == 0 and os.path.isfile(os.path.join(unp, ".cache", "genoastra-src", "gui", "install.sh")),
              "the sources unpacked from the real .exe with the command of setup.ps1")

# ---------------------------------------------------------------- 5. the launcher
bat = open(os.path.join(SRC, "gui", "windows", "GenoAstra.bat"), "rb").read()
bl = bat.decode("latin-1").split("\r\n")
cmdl = [l for l in bl if "wsl.exe" in l]
check(all(c < 128 for c in bat) and b"\n" not in bat.replace(b"\r\n", b"") and bl[0] == "@echo off" and
      not any(l.rstrip().endswith("(") or l.lstrip().startswith(")") for l in bl) and b"chcp" not in bat.lower() and
      len(cmdl) == 1 and cmdl[0].endswith("|| goto failed") and '-d @DISTRO@ -e "@PREFIX@/bin/mumsyn-gui" --login-env' in cmdl[0] and
      ":failed" in bl and "pause" in bl,
      "GenoAstra.bat: plain ASCII with CR LF, no ( ) block, no chcp; wsl.exe -d DISTRO -e PREFIX/bin/mumsyn-gui --login-env; "
      "on an error the window waits (pause)")

LT = r"""
#define LAUNCHER_TEST
#include "%s"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned char bin[65536], ob[65536];
static WCHAR w[32768], w2[32768], w3[8192], w4[8192], cmdl[32768];
static int unhex(const char *h, unsigned char *o) {
  int n = 0;
  while (h[0] && h[1] && h[0] != '\t' && h[0] != '\n') { sscanf(h, "%%2hhx", &o[n++]); h += 2; }
  o[n] = 0;
  return n;
}
static void phex(const unsigned char *b, int n) { int i; for (i = 0; i < n; i++) printf("%%02x", b[i]); }
static const char *field(const char *l, int k) { while (k-- > 0) { l = strchr(l, '\t'); if (!l) return ""; l++; } return l; }
static void wfield(const char *l, int k, WCHAR *o, int cap) {
  int n;
  if (field(l, k)[0] == 'x') { o[0] = 0; return; }      /* x: an empty text */
  n = unhex(field(l, k), bin);
  from_utf8(bin, n, o, cap);
}
int main(void) {
  static char l[262144];
  while (fgets(l, sizeof l, stdin)) {
    int n, k;
    if (l[0] == 'Q') {                /* Q <args...>: the command line made by add_arg */
      cmdl[0] = 0;
      for (k = 1; *field(l, k); k++) { wfield(l, k, w, 32768); if (!add_arg(cmdl, 32768, w)) { printf("FULL\n"); goto next; } }
      n = to_utf8(cmdl, ob, sizeof ob); phex(ob, n); printf("\n");
    } else if (l[0] == 'U') {         /* U <bytes>: from_utf8 then to_utf8 */
      n = unhex(field(l, 1), bin);
      k = from_utf8(bin, n, w, 32768);
      if (k < 0) { printf("FULL\n"); goto next; }
      n = to_utf8(w, ob, sizeof ob); printf("%%d ", k); phex(ob, n); printf("\n");
    } else if (l[0] == 'I') {         /* I <file> <key> */
      wfield(l, 1, w, 32768);
      n = unhex(field(l, 2), bin);
      if (ini_get(w, (const char *)bin, w2, 300)) { n = to_utf8(w2, ob, sizeof ob); printf("1 "); phex(ob, n); printf("\n"); }
      else printf("0\n");
    } else if (l[0] == 'B') {         /* B <wsl> <distro> <prefix> <log> */
      wfield(l, 1, w, 32768); wfield(l, 2, w2, 32768); wfield(l, 3, w3, 8192); wfield(l, 4, w4, 8192);
      if (!build_cmd(cmdl, 32768, w, w2, w3, w4)) { printf("FULL\n"); goto next; }
      n = to_utf8(cmdl, ob, sizeof ob); phex(ob, n); printf("\n");
    } else if (l[0] == 'N') {         /* N <number> <width> */
      unsigned long long v = strtoull(field(l, 1), 0, 10);
      w[0] = 0; wnum(w, 32768, v, atoi(field(l, 2)));
      n = to_utf8(w, ob, sizeof ob); phex(ob, n); printf("\n");
    } else if (l[0] == 'C') {         /* C <cap>: add_arg / wcat refuse what does not fit */
      int cap = atoi(field(l, 1));
      cmdl[0] = 0;
      int a1 = add_arg(cmdl, cap, u"abc");
      int a2 = add_arg(cmdl, cap, u"d e");      /* in this order (the order of printf arguments is not fixed) */
      printf("%%d %%d\n", a1, a2);
    }
  next:
    fflush(stdout);
  }
  return 0;
}
"""


def win_split(s):
    """the arguments of a Windows command line after the program name (CommandLineToArgvW, msvcrt since 2008)"""
    args, i, n = [], 0, len(s)
    while True:
        while i < n and s[i] in " \t":
            i += 1
        if i >= n:
            return args
        arg, inq = [], False
        while i < n:
            c = s[i]
            if c == "\\":
                j = i
                while j < n and s[j] == "\\":
                    j += 1
                if j < n and s[j] == '"':
                    arg.append("\\" * ((j - i) // 2))
                    if (j - i) % 2:
                        arg.append('"')
                        j += 1
                    i = j
                else:
                    arg.append("\\" * (j - i))
                    i = j
                continue
            if c == '"':
                if inq and i + 1 < n and s[i + 1] == '"':
                    arg.append('"')
                    i += 2
                    continue
                inq = not inq
                i += 1
                continue
            if c in " \t" and not inq:
                break
            arg.append(c)
            i += 1
        args.append("".join(arg))


cc = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
if not cc:
    print("skip the text functions of launcher.c: no C compiler")
else:
    import random
    tdir = os.path.join(W, "launcher-test")
    os.makedirs(tdir, exist_ok=True)
    with open(os.path.join(tdir, "t.c"), "w", encoding="utf-8") as fh:
        fh.write(LT % os.path.join(SETUP, "launcher.c").replace("\\", "/"))
    r = subprocess.run([cc, "-std=c11", "-O1", "-Wall", "-Werror", "-o", os.path.join(tdir, "t"), os.path.join(tdir, "t.c")],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    check(r.returncode == 0, "launcher.c compiled on Linux (LAUNCHER_TEST)%s" % ("" if r.returncode == 0 else ": " + r.stdout[-400:]))
    if r.returncode == 0:
        hx = lambda t: t.encode("utf-8").hex()
        rnd = random.Random(7)
        alpha = ["a", "Z", "0", " ", "  ", "\t", '"', '""', "\\", "\\\\", '\\"', "/", "-", "&", "%", "^", "张", "三", "😀", "=", "'", "(", ")"]
        cases = [[""], ["simple"], ["two words"], ['a"b'], ["end\\"], ["end\\\\"], ['\\"'], ["C:\\Program Files\\x\\"], ['"quoted"'], ["", ""],
                 ["/mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log"], ["--log", "x y\\", "z"]]
        for _ in range(400):
            cases.append(["".join(rnd.choice(alpha) for _ in range(rnd.randrange(0, 9))) for _ in range(rnd.randrange(1, 5))])
        ucases = ["", "abc", "张三 GenoAstra", "😀 emoji 𝔸", "\u00e9\u0800\uffff\U0010ffff", "a\r\nb"]
        for _ in range(200):
            ucases.append("".join(chr(rnd.choice([rnd.randrange(32, 127), rnd.randrange(0x80, 0x800), rnd.randrange(0x800, 0xd800),
                                                  rnd.randrange(0xe000, 0x10000), rnd.randrange(0x10000, 0x110000)])) for _ in range(rnd.randrange(0, 12))))
        bad = [b"\xff", b"\xe4\xb8", b"a\x80b", b"\xc0\x80", b"\xed\xa0\x80", b"\xf4\x90\x80\x80", b"\xe5\xbc\xa0\xe4"]
        ini = "\ufeffdistro = Ubuntu-22.04 \r\nprefix=/home/zhang/genoastra\r\n# comment=x\r\ndistrox=no\r\nLOG=/mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log\r\nempty=\r\nab=c=d\r\n"
        icases = [("distro", "Ubuntu-22.04"), ("prefix", "/home/zhang/genoastra"), ("log", "/mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log"),
                  ("empty", ""), ("ab", "c=d"), ("missing", None), ("comment", None)]
        bcases = [("C:\\WINDOWS\\system32\\wsl.exe", "Ubuntu", "/home/zhang/genoastra", "/mnt/c/Users/zhang/AppData/Local/GenoAstra/launch.log"),
                  ("C:\\Windows\\System32\\wsl.exe", "Ubuntu-24.04", "/home/u/genoastra/", ""),
                  ("C:\\Windows\\System32\\wsl.exe", "Ubuntu", "/home/u v/genoastra", "/mnt/c/Users/张 三/AppData/Local/GenoAstra/launch.log")]
        lines = []
        for c in cases:                     # an empty argument: x (an empty field ends the list)
            lines.append("Q\t" + "\t".join([hx("prog")] + [hx(a) if a else "x" for a in c]))
        qn = len(lines)
        lines += ["U\t" + hx(u) for u in ucases] + ["U\t" + b.hex() for b in bad]
        lines += ["I\t%s\t%s" % (hx(ini), k.encode().hex()) for k, _ in icases]
        lines += ["B\t" + "\t".join(hx(x) if x else "" for x in bc) for bc in bcases]
        lines += ["N\t5\t2", "N\t2026\t4", "N\t0\t1", "N\t4294967295\t1", "N\t123\t0"]
        lines += ["C\t8", "C\t12", "C\t4", "C\t3"]
        r = subprocess.run([os.path.join(tdir, "t")], input="\n".join(lines) + "\n", stdout=subprocess.PIPE, universal_newlines=True)
        out = r.stdout.split("\n")
        k = 0
        qok = True
        for c in cases:
            got = bytes.fromhex(out[k]).decode("utf-8") if out[k] != "FULL" else None
            want = list(c)
            if got is None or not got.startswith("prog") or win_split(got)[1:] != want:
                qok = False
                print("     command line of %r: %r -> %r" % (want, got, got and win_split(got)))
                break
            k += 1
        check(qok, "the command line (add_arg): %d lists of arguments (spaces, tabs, quotes, backslashes, Chinese, emoji) "
                   "split by the rules of Windows give the arguments back" % len(cases))
        uok = True
        for u in ucases:
            n, h = out[k].split(" ", 1) if " " in out[k] else (out[k], "")
            if int(n) != len(u.encode("utf-16-le")) // 2 or bytes.fromhex(h).decode("utf-8") != u:
                uok = False
                print("     utf-8 of %r: %r" % (u, out[k]))
            k += 1
        bok = True
        for b in bad:
            n, h = out[k].split(" ", 1) if " " in out[k] else (out[k], "")
            t = bytes.fromhex(h).decode("utf-8")
            if "\ufffd" not in t:
                bok = False
            k += 1
        check(uok and bok, "UTF-8 <-> UTF-16: %d texts (Chinese, emoji, the last code points) kept; invalid bytes -> U+FFFD" % len(ucases))
        iok = True
        for key, want in icases:
            got = None if out[k] == "0" else bytes.fromhex(out[k].split(" ", 1)[1] if " " in out[k] else "").decode("utf-8")
            if got != want:
                iok = False
                print("     ini %s: %r, expected %r" % (key, got, want))
            k += 1
        check(iok, "GenoAstra.ini: byte order mark, CR LF, blanks, case of the keys, comments, a key that only starts the same, "
                   "'=' in a value, missing keys")
        bok = True
        for wsl_, distro_, prefix_, log_ in bcases:
            got = bytes.fromhex(out[k]).decode("utf-8") if out[k] != "FULL" else ""
            want = ["-d", distro_, "-e", prefix_.rstrip("/") + "/bin/mumsyn-gui", "--login-env"] + (["--log", log_] if log_ else [])
            if not got.startswith(wsl_ + " ") or win_split(got)[1:] != want:
                bok = False
                print("     command line: %r" % got)
            k += 1
        check(bok, "the command of the launcher: WSL -d DISTRO -e PREFIX/bin/mumsyn-gui --login-env [--log LOG] (a path with spaces, Chinese)")
        nums = [bytes.fromhex(out[k + i]).decode() for i in range(5)]
        k += 5
        caps = out[k:k + 4]
        check(nums == ["05", "2026", "0", "4294967295", "123"] and caps == ["1 0", "1 1", "1 0", "0 0"],
              "numbers of the log (zero-padded dates, exit codes); text that does not fit is refused")

if need:
    print("skip GenoAstra.exe: no %s" % ", ".join(need))
else:
    lexe = os.path.join(W, "GenoAstra.exe")
    r = subprocess.run([sys.executable, os.path.join(SETUP, "build-setup.py"), "--launcher-only", "--version", "9.9-test", "--out", lexe],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    check(r.returncode == 0, "build-setup.py --launcher-only: GenoAstra.exe%s" % ("" if r.returncode == 0 else ": " + r.stdout[-300:]))
    if r.returncode == 0:
        hd = subprocess.run(["llvm-readobj", "--file-headers", "--coff-imports", "--coff-resources", lexe], stdout=subprocess.PIPE,
                            universal_newlines=True).stdout
        imports = re.findall(r"Symbol: (\w+)", hd)
        check("IMAGE_FILE_MACHINE_AMD64" in hd and "IMAGE_SUBSYSTEM_WINDOWS_CUI" in hd and "DYNAMIC_BASE" in hd and "NX_COMPAT" in hd,
              "GenoAstra.exe: a console program for x64 (its window shows the messages of the interface), ASLR and DEP")
        check(sorted(imports) == sorted(["CloseHandle", "CreateFileW", "CreateProcessW", "ExitProcess", "FlushConsoleInputBuffer", "GetConsoleMode",
                                          "GetEnvironmentVariableW", "GetExitCodeProcess", "GetLastError", "GetLocalTime", "GetModuleFileNameW",
                                          "GetStdHandle", "GetSystemDirectoryW", "GetTickCount64", "ReadConsoleInputW", "ReadFile",
                                          "SetConsoleCtrlHandler", "SetConsoleMode", "SetConsoleOutputCP", "SetConsoleTitleW", "Sleep",
                                          "WaitForSingleObject", "WriteConsoleW", "WriteFile"]) and "KERNEL32.dll" in hd and "USER32" not in hd,
              "GenoAstra.exe imports only the functions of launcher.c (kernel32), no C runtime")
        check(all(k in hd for k in ("Type: ICON", "Type: GROUP_ICON", "Type: VERSIONINFO", "MANIFEST")), "GenoAstra.exe: icon, manifest, version")
        lb = open(lexe, "rb").read()
        check(all(t.encode("utf-16-le") in lb for t in ("\\GenoAstra.ini", "\\launch.log", "\\wsl.exe", "/bin/mumsyn-gui", "--login-env",
                                                         "按任意键关闭这个窗口", "GenoAstra 没有正常启动（代码 ")),
              "GenoAstra.exe: its settings and log next to it, wsl.exe, the messages in Chinese")

print("%d failure(s)" % fails if fails else "all Windows installer checks passed")
sys.exit(1 if fails else 0)
