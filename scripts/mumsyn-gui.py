#!/usr/bin/env python3
"""mumsyn-gui: graphical interface of GenoAstra

Starts a small web server on this computer (127.0.0.1 only) and opens the
interface in the web browser. The genomes are chosen with a file browser,
the alignments (two genomes, or several genomes: synteny, species tree,
BUSCO, genome-specific sequence) run in the background with their live log,
and the results (report, interactive dot plots, PDF) open in the browser.
Nothing is sent over the network.

  Windows 11  the GenoAstra shortcut (GenoAstra.exe or GenoAstra.bat) starts it inside WSL2 (Linux) and opens
              the browser of Windows
  macOS       GenoAstra.command, or mumsyn-gui in a terminal
  Linux       mumsyn-gui
  a server    mumsyn-gui --server (no browser there): it shows the ssh command that brings the interface to
              the browser of your computer; --background keeps it running after you log out, --stop ends it

The viewer (查看结果) opens alignment files and genomes that stay on the computer running the interface:
mumsyn-gui [--server] out.delta ref.fa qry.fa (or a folder) opens them in it.

usage: mumsyn-gui [--server [--background] | --stop] [--port 8765] [--no-browser] [--workdir DIR] [FILE ...]
"""
import argparse
import base64
import gzip
import json
import mimetypes
import os
import re
import secrets
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
import traceback
import urllib.parse
import urllib.request
import webbrowser
import zlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

VERSION = "@VERSION@"
if VERSION.startswith("@"):
    _configure = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "configure.ac")
    if os.path.isfile(_configure):
        with open(_configure, encoding="utf-8") as _src:
            _match = re.search(r"AC_INIT\(\[[^\]]+\],\s*\[([^\]]+)\]", _src.read())
        if _match:
            VERSION = _match.group(1)
BIN_DIR = "@BIN_DIR@"
LIB_DIR = "@LIB_DIR@"
FASTA_EXT = (".fa", ".fasta", ".fna", ".fas", ".fsa", ".mfa", ".seq", ".fa.gz", ".fasta.gz", ".fna.gz", ".fas.gz",
             ".fsa.gz", ".mfa.gz")
ALN_EXT = (".delta", ".paf", ".paf.gz", ".sam", ".sam.gz", ".bam", ".maf", ".maf.gz", ".m8", ".blast", ".blast6",
           ".blastn", ".outfmt6", ".blast.gz")
KIND_EXT = {"fasta": FASTA_EXT, "gff": (".gff3", ".gff", ".gtf", ".gff3.gz", ".gff.gz", ".gtf.gz"), "aln": ALN_EXT,
            "repeats": (".out", ".gff3", ".gff", ".bed", ".out.gz", ".gff3.gz", ".bed.gz"),
            "delta": (".delta",), "paf": (".paf", ".paf.gz")}
ALIGNERS = ["mummer", "minimap2", "winnowmap2", "lastz"]


def log(msg):
    sys.stderr.write("mumsyn-gui: %s\n" % msg)
    sys.stderr.flush()


# ---------------------------------------------------------------------------
# Platform and tools
# ---------------------------------------------------------------------------
def detect_platform():
    forced = os.environ.get("MUMSYN_GUI_PLATFORM")      # tests: the WSL code paths on Linux
    if forced in ("wsl", "linux", "macos"):
        return forced
    if os.name == "nt":
        return "windows"
    if sys.platform == "darwin":
        return "macos"
    try:
        with open("/proc/sys/kernel/osrelease") as f:
            if "microsoft" in f.read().lower():
                return "wsl"
    except OSError:
        pass
    return "linux"


PLATFORM = detect_platform()
PLATFORM_LABEL = {"wsl": "Windows (WSL2)", "macos": "macOS", "linux": "Linux", "windows": "Windows"}[PLATFORM]


def find_tool(name):
    here = os.path.dirname(os.path.realpath(__file__))
    cands = []
    if not BIN_DIR.startswith("@"):
        cands.append(os.path.join(BIN_DIR, name))
    cands += [os.path.join(here, name), os.path.join(here, "..", name), os.path.join(here, "..", "bin", name)]
    for c in cands:
        if os.path.isfile(c) and os.access(c, os.X_OK):
            return os.path.realpath(c) if not os.path.islink(c) else os.path.abspath(c)
    return shutil.which(name)


def run_quiet(argv, timeout=20, cwd=None):
    """(exit code, output) of a short command; the output never fails to decode (a Windows program run from WSL
    writes in the code page of Windows, GBK on Chinese Windows)"""
    try:
        r = subprocess.run(argv, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=timeout, cwd=cwd)
        return r.returncode, r.stdout.decode("utf-8", "replace")
    except (OSError, subprocess.SubprocessError) as e:
        return -1, str(e)


WIN_EXE = {"cmd.exe": "/mnt/c/Windows/System32/cmd.exe", "explorer.exe": "/mnt/c/Windows/explorer.exe",
           "powershell.exe": "/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe",
           "curl.exe": "/mnt/c/Windows/System32/curl.exe"}


def win_exe(name):
    """a Windows program, from WSL (also when the Windows PATH is not appended to the PATH of WSL)"""
    w = shutil.which(name)
    if w:
        return w
    p = WIN_EXE.get(name)
    return p if p and os.path.isfile(p) else name


def windows_folders():
    """the Windows user folders seen from WSL (/mnt/c/Users/NAME/...): {home, Documents, Desktop, Downloads}"""
    if PLATFORM != "wsl":
        return {}
    cwd = "/mnt/c" if os.path.isdir("/mnt/c") else None     # no 'UNC paths are not supported' warning
    res = {}
    # the paths as Base64 of their UTF-8 bytes: plain ASCII whatever the code page of Windows (GBK, UTF-8...)
    # and whatever the characters of the names (a Chinese user name, OneDrive\桌面...)
    lines = []
    try:
        r = subprocess.run([win_exe("powershell.exe"), "-NoProfile", "-NonInteractive", "-Command",
                            "$ErrorActionPreference = 'SilentlyContinue'; "
                            "$dl = (New-Object -ComObject Shell.Application).NameSpace('shell:Downloads').Self.Path; "
                            "foreach ($p in @($env:USERPROFILE, [Environment]::GetFolderPath('MyDocuments'), "
                            "[Environment]::GetFolderPath('Desktop'), $dl)) { if ($p) { "
                            "[Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes([string]$p)) } else { '-' } }"],
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=20,
                           cwd=cwd)
        for l in r.stdout.decode("ascii", "replace").split():
            try:
                lines.append(base64.b64decode(l, validate=True).decode("utf-8", "replace") if l != "-" else "")
            except ValueError:
                lines.append("")
    except (OSError, subprocess.SubprocessError):
        lines = []
    if not any(lines):
        try:        # cmd /u: the output of its own commands in UTF-16
            r = subprocess.run([win_exe("cmd.exe"), "/u", "/c", "echo %USERPROFILE%"], stdin=subprocess.DEVNULL,
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=10, cwd=cwd)
            out = r.stdout.decode("utf-16-le", "replace").strip() if r.returncode == 0 else ""
            lines = [out.splitlines()[-1].strip()] if out else []
        except (OSError, subprocess.SubprocessError):
            lines = []
    for key, w in zip(("home", "Documents", "Desktop", "Downloads"), lines):
        p = win_to_posix(w) if re.match(r"^[A-Za-z]:\\", w) else None
        if p and os.path.isdir(p):
            res[key] = p
    if "home" in res:
        for key in ("Documents", "Desktop", "Downloads"):
            if key not in res and os.path.isdir(os.path.join(res["home"], key)):
                res[key] = os.path.join(res["home"], key)
    return res


def win_to_posix(p):
    """C:\\Users\\a\\x.fa -> /mnt/c/Users/a/x.fa (WSL)"""
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", p)
    if not m:
        return p
    return "/mnt/%s/%s" % (m.group(1).lower(), m.group(2).replace("\\", "/"))


def posix_to_win(p):
    m = re.match(r"^/mnt/([a-z])(/.*)?$", p)
    if not m:
        return None
    return "%s:%s" % (m.group(1).upper(), (m.group(2) or "\\").replace("/", "\\"))


def norm_path(p):
    """a path typed or pasted in the interface: Windows paths under WSL, ~, quotes"""
    p = (p or "").strip().strip('"').strip("'")
    if PLATFORM == "wsl" and re.match(r"^[A-Za-z]:[\\/]", p):
        p = win_to_posix(p)
    p = os.path.expanduser(p)
    return os.path.abspath(p) if p else p


def display_path(p):
    if PLATFORM == "wsl":
        w = posix_to_win(p)
        if w:
            return w
    return p


EXT_TOOLS = (("mafft", ["mafft"]), ("iqtree", ["iqtree3", "iqtree2", "iqtree"]), ("astral", ["astral4", "astral", "wastral"]),
             ("bpp", ["bpp"]), ("busco", ["busco"]), ("miniprot", ["miniprot"]), ("nvidia-smi", ["nvidia-smi"]),
             ("blastn", ["blastn"]), ("makeblastdb", ["makeblastdb"]))


def parse_gpu_info(text):
    """nucmer --gpu-info -> {cuda, runtime, driver, wsl, error, devices: [{id, name, cc, memory_mib, free_mib, sms,
    kernel_timeout, memory_pools, kernels}]} (as mumsyn gpu-test)"""
    res = {"cuda": False, "runtime": None, "driver": None, "wsl": False, "error": None, "devices": []}
    for line in text.splitlines():
        k, _, v = line.partition(":")
        v = v.strip()
        if k == "gpu":
            res["cuda"] = v == "cuda"
        elif k == "cuda-runtime":
            res["runtime"] = v
        elif k == "cuda-driver":
            res["driver"] = None if v == "none" else v
        elif k == "wsl":
            res["wsl"] = v == "yes"
        elif k == "error":
            res["error"] = v
        elif re.match(r"^GPU\d+$", k):
            f = [x.strip() for x in v.split("|")]
            d = {"id": int(k[3:]), "name": f[0]}
            for x in f[1:]:
                key, _, val = x.partition(" ")
                try:
                    if key == "cc":
                        d["cc"] = val
                    elif key == "memory":
                        d["memory_mib"] = int(val.split()[0])
                    elif key == "free":
                        d["free_mib"] = int(val.split()[0])
                    elif key == "SMs":
                        d["sms"] = int(val)
                    elif key == "kernel-timeout":
                        d["kernel_timeout"] = val == "yes"
                    elif key == "memory-pools":
                        d["memory_pools"] = val == "yes"
                    elif key == "kernels":
                        d["kernels"] = val
                except ValueError:
                    pass
            res["devices"].append(d)
    return res


class GpuTest(object):
    """mumsyn gpu-test in the background (button 检测 GPU of the environment page); the last result is kept in
    STATE/gpu_test.json"""

    def __init__(self, state_dir, env):
        self.env = env
        self.file = os.path.join(state_dir, "gpu_test.json")
        self.lock = threading.Lock()
        self.running, self.started, self.result = False, None, None
        try:
            with open(self.file) as f:
                self.result = json.load(f)
        except (OSError, ValueError):
            pass

    def status(self):
        with self.lock:
            return {"running": self.running, "started": self.started, "result": self.result}

    def start(self, emulate=False):
        mumsyn = self.env.tools.get("mumsyn")
        if not mumsyn:
            raise ValueError("找不到 mumsyn，请先安装 GenoAstra")
        if not emulate and not self.env.cuda:
            raise ValueError("这个 GenoAstra 安装时没有启用 GPU")
        with self.lock:
            if not self.running:
                self.running, self.started = True, time.time()
                threading.Thread(target=self.run, args=([mumsyn, "gpu-test", "--json"] + (["--emulate"] if emulate else []),),
                                 daemon=True).start()
        return self.status()

    def run(self, cmd):
        try:
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
                               timeout=3600, env=self.env.run_env())
            lines = r.stdout.strip().splitlines()
            res = json.loads(lines[-1]) if lines else {"ok": False, "status": "error",
                                                       "message": r.stderr.strip()[-600:] or "没有输出"}
        except (OSError, ValueError, subprocess.SubprocessError) as e:
            res = {"ok": False, "status": "error", "message": str(e)}
        res["finished"] = time.time()
        with self.lock:
            self.result, self.running = res, False
        try:
            with open(self.file + ".part", "w") as f:
                json.dump(res, f)
            os.replace(self.file + ".part", self.file)
        except OSError:
            pass


class Settings(object):
    """settings of the interface, kept in STATE/settings.json: results folder, more folders of programs (PATH)"""

    def __init__(self, state_dir):
        self.file = os.path.join(state_dir, "settings.json")
        self.data = {"workdir": None, "path_extra": []}
        try:
            with open(self.file) as f:
                self.data.update(json.load(f))
        except (OSError, ValueError):
            pass

    def save(self):
        tmp = self.file + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.data, f, ensure_ascii=False, indent=1)
        os.replace(tmp, self.file)

    def path(self):
        extra = [norm_path(p) for p in self.data.get("path_extra") or [] if p]
        return os.pathsep.join(extra + [os.environ.get("PATH", "")])


class Env(object):
    """what this computer offers: engines, GPU, tools"""

    def __init__(self, workdir=None, settings=None):
        self.settings = settings
        self.tools = dict((t, find_tool(t)) for t in ("nucmer", "mumsyn", "delta-filter", "show-coords"))
        self.find_ext()
        self.engines, self.cuda, self.versions = ["mummer"], False, {}
        if self.tools["nucmer"]:
            rc, out = run_quiet([self.tools["nucmer"], "--features"])
            if rc == 0:
                for line in out.splitlines():
                    k, _, v = line.partition(":")
                    if k == "engines":
                        self.engines = v.split()
                    elif k == "gpu":
                        self.cuda = v.strip() == "cuda"
                    elif k.strip():
                        self.versions[k.strip()] = v.strip()
            rc, out = run_quiet([self.tools["nucmer"], "--version"])
            self.version = out.strip().splitlines()[-1] if rc == 0 and out.strip() else VERSION
        else:
            self.version = VERSION
        self.gpus = []
        if self.ext.get("nvidia-smi"):
            rc, out = run_quiet([self.ext["nvidia-smi"], "-L"])
            if rc == 0:
                self.gpus = [l.strip() for l in out.splitlines() if l.startswith("GPU")]
        # What CUDA sees (nucmer --gpu-info): versions, devices, kernels compiled for them
        self.gpu = {"cuda": False, "devices": [], "error": None, "runtime": None, "driver": None, "wsl": False}
        if self.cuda and self.tools["nucmer"]:
            rc, out = run_quiet([self.tools["nucmer"], "--gpu-info"], timeout=120)
            if rc == 0:
                self.gpu = parse_gpu_info(out)
            else:
                self.gpu.update(cuda=True, error=out.strip()[-300:] or "nucmer --gpu-info 失败")
        self.cpus = os.cpu_count() or 2
        self.mem = mem_bytes()
        self.win = windows_folders()
        self.winhome = self.win.get("home")
        home = os.path.expanduser("~")
        self.default_workdir = os.path.normpath(os.path.join(self.win.get("Documents") or self.winhome or home,
                                                             "GenoAstra"))
        self.workdir = os.path.normpath(workdir or (settings and settings.data.get("workdir")) or self.default_workdir)

    def find_ext(self):
        path = self.settings.path() if self.settings else None
        self.ext = dict((k, next((w for w in (shutil.which(n, path=path) for n in names) if w), None))
                        for k, names in EXT_TOOLS)
        if not self.ext.get("nvidia-smi") and os.access("/usr/lib/wsl/lib/nvidia-smi", os.X_OK):
            self.ext["nvidia-smi"] = "/usr/lib/wsl/lib/nvidia-smi"     # WSL 2: the Windows driver

    def run_env(self):
        """environment of the jobs"""
        e = dict(os.environ)
        if self.settings:
            e["PATH"] = self.settings.path()
        return e

    def places(self):
        home = os.path.expanduser("~")
        res = []
        if self.winhome:
            for key, lab in (("home", "Windows 用户文件夹"), ("Desktop", "桌面"), ("Documents", "文档"),
                             ("Downloads", "下载")):
                if self.win.get(key):
                    res.append({"label": lab, "path": self.win[key]})
            for d in sorted(os.listdir("/mnt")) if os.path.isdir("/mnt") else []:
                if re.match(r"^[a-z]$", d) and os.path.isdir("/mnt/" + d):
                    res.append({"label": "%s: 盘" % d.upper(), "path": "/mnt/" + d})
            res.append({"label": "Linux 主目录", "path": home})
        else:
            res.append({"label": "主目录", "path": home})
            for sub, lab in (("Desktop", "桌面"), ("Documents", "文档"), ("Downloads", "下载")):
                if os.path.isdir(os.path.join(home, sub)):
                    res.append({"label": lab, "path": os.path.join(home, sub)})
            if PLATFORM == "macos" and os.path.isdir("/Volumes"):
                for d in sorted(os.listdir("/Volumes")):
                    res.append({"label": d, "path": "/Volumes/" + d})
            res.append({"label": "/", "path": "/"})
        if os.path.isdir(self.workdir):
            res.insert(0, {"label": "GenoAstra 结果", "path": self.workdir})
        return res

    def info(self):
        return {"version": self.version, "gui_version": VERSION, "platform": PLATFORM, "platform_label": PLATFORM_LABEL,
                "python": sys.version.split()[0], "cpus": self.cpus, "mem": self.mem, "engines": self.engines,
                "aligners": [a for a in ALIGNERS if a in self.engines], "cuda": self.cuda, "gpus": self.gpus,
                "gpu": self.gpu,
                "tools": self.tools, "ext": self.ext, "versions": self.versions, "workdir": self.workdir,
                "workdir_display": display_path(self.workdir), "default_workdir": self.default_workdir,
                "places": self.places(), "home": os.path.expanduser("~"),
                "start": self.win.get("Documents") or self.winhome or os.path.expanduser("~"),
                "path_extra": (self.settings.data.get("path_extra") if self.settings else []) or [],
                "machine": os.uname().machine if hasattr(os, "uname") else ""}


def mem_bytes():
    try:
        if PLATFORM == "macos":
            rc, out = run_quiet(["sysctl", "-n", "hw.memsize"])
            return int(out.strip()) if rc == 0 else 0
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError):
        pass
    return 0


def open_in_os(path):
    """open a folder or a file with the application of the system"""
    if PLATFORM == "macos":
        argv = ["open", path]
    elif PLATFORM == "wsl":
        w = posix_to_win(path)
        if w is None:
            rc, out = run_quiet(["wslpath", "-w", path])
            w = out.strip() if rc == 0 else None
        if w is None:
            raise RuntimeError("no Windows path for %s" % path)
        argv = [win_exe("explorer.exe"), w] if os.path.isdir(path) else [win_exe("cmd.exe"), "/c", "start", "", w]
    elif PLATFORM == "windows":
        os.startfile(path)
        return
    else:
        argv = ["xdg-open", path]
    subprocess.Popen(argv, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True,
                     cwd="/mnt/c" if PLATFORM == "wsl" and os.path.isdir("/mnt/c") else None)


def open_browser(url):
    """open url in the browser; True when the system has been asked to. Under WSL the browser of Windows: the
    Windows program that opens it is waited for (started through WSL interop, it may be stopped together with its
    WSL window when this program ends right after)"""
    if PLATFORM == "wsl":
        cwd = "/mnt/c" if os.path.isdir("/mnt/c") else None
        tries = [[win_exe("cmd.exe"), "/c", "start", "", url.replace("&", "^&")], [win_exe("explorer.exe"), url]]
        if shutil.which("wslview"):
            tries.append(["wslview", url])
        for argv in tries:
            try:
                r = subprocess.run(argv, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, cwd=cwd, timeout=30)
            except (OSError, subprocess.SubprocessError):
                continue
            if r.returncode == 0 or os.path.basename(argv[0]).lower() == "explorer.exe":   # explorer: exit code 1
                return True
        return False
    try:
        return bool(webbrowser.open(url))
    except Exception:
        return False


def windows_reach(url):
    """can the browser of Windows reach url (WSL 2 forwards 127.0.0.1 of Windows to WSL)? True, False, or None
    when it cannot be checked (no curl.exe in Windows)"""
    curl = win_exe("curl.exe")
    if PLATFORM != "wsl" or not os.path.isfile(curl):
        return None
    rc, out = run_quiet([curl, "-s", "-o", "NUL", "-w", "%{http_code}", "--noproxy", "*", "--max-time", "5", url], 15,
                        cwd="/mnt/c" if os.path.isdir("/mnt/c") else None)
    if rc not in (0, 7, 28, 52, 56):        # curl.exe did not run (interop off...): not known
        return None
    return out.strip().endswith("200")


def server_alive(url, timeout=5):
    """the interface answers at url (from WSL / this computer; no proxy)"""
    try:
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(url, timeout=timeout) as r:
            return r.status == 200
    except Exception:
        return False


# ---------------------------------------------------------------------------
# Start: messages in the window, a log of the starts (the Windows launcher shows where it is)
# ---------------------------------------------------------------------------
class StartError(Exception):
    """a start that cannot go on, explained to the user"""


LAUNCH_LOG = [None]


TOKEN_RE = re.compile(r"(token=)[A-Za-z0-9_-]+")


def launch_log(msg):
    path = LAUNCH_LOG[0]
    msg = TOKEN_RE.sub(r"\1…", str(msg)).strip("\n")         # the access token stays out of the files
    if not path or not msg.strip():
        return
    try:
        if os.path.getsize(path) > 512 * 1024:
            os.replace(path, path + ".old")
    except OSError:
        pass
    try:
        with open(path, "a", encoding="utf-8", errors="replace") as f:
            for line in msg.rstrip().splitlines():
                f.write("[%s] mumsyn-gui: %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), line))
    except OSError:
        pass


def say(msg, err=False):
    """a message in the window (and the log)"""
    try:
        print(msg, file=sys.stderr if err else sys.stdout, flush=True)
    except (OSError, ValueError):
        pass
    launch_log(msg)


LOGIN_ENV_SKIP = {"PWD", "OLDPWD", "SHLVL", "_", "PS1", "PS2", "PS4", "PROMPT_COMMAND", "TERM", "COLUMNS", "LINES",
                  "WSL_INTEROP", "WSLENV", "WSL_DISTRO_NAME", "SHELL", "HISTFILE", "HISTSIZE", "HISTFILESIZE",
                  "HISTCONTROL", "LS_COLORS"}


def login_env(timeout=15):
    """the environment of an interactive login shell of the user (bash -lic): conda, programs in ~/.local/bin, ...
    -> (dict or None, error). Run apart (own session, no terminal, a time limit): a slow or broken ~/.bashrc
    cannot stop the interface from starting"""
    mark = b"\0MXLOGINENV\0"
    try:
        p = subprocess.Popen(["bash", "-lic", "printf '\\0MXLOGINENV\\0'; env -0"], stdin=subprocess.DEVNULL,
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, start_new_session=True)
    except OSError as e:
        return None, str(e)
    try:
        out, _ = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except OSError:
            pass
        try:
            p.communicate(timeout=3)
        except subprocess.TimeoutExpired:
            pass
        return None, "bash -lic: no answer in %d s" % timeout
    if mark not in out:
        return None, "bash -lic: exit code %s" % p.returncode
    env = {}
    for item in out.split(mark, 1)[1].split(b"\0"):
        k, sep, v = item.partition(b"=")
        k = k.decode("utf-8", "replace")
        if sep and re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", k):
            env[k] = v.decode("utf-8", "replace")
    return env, None


def apply_login_env(env):
    """the variables of the login shell for the programs started by the interface; PATH: those of the login
    shell first, then the others"""
    n = 0
    for k, v in env.items():
        if k in LOGIN_ENV_SKIP or k.startswith("BASH_FUNC_"):
            continue
        if k == "PATH":
            have = os.environ.get("PATH", "").split(os.pathsep)
            new = [d for d in v.split(os.pathsep) if d]
            v = os.pathsep.join(new + [d for d in have if d and d not in new])
        if os.environ.get(k) != v:
            os.environ[k] = v
            n += 1
    return n


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------
def file_kind(name):
    n = name.lower()
    if n.endswith(ALN_EXT):
        return "aln"
    for k in ("fasta", "gff", "delta", "paf"):
        if n.endswith(KIND_EXT[k]):
            return k
    if n.endswith((".out", ".out.gz", ".bed", ".bed.gz")):
        return "repeats"
    return "other"


def list_dir(path, show_hidden=False):
    path = norm_path(path) or os.path.expanduser("~")
    select = None
    if os.path.isfile(path):
        path, select = os.path.dirname(path), os.path.basename(path)
    if not os.path.isdir(path):
        raise ValueError("文件夹不存在: %s" % display_path(path))
    entries = []
    try:
        names = os.listdir(path)
    except PermissionError:
        raise ValueError("没有权限读取: %s" % display_path(path))
    for n in names:
        if n.startswith(".") and not show_hidden:
            continue
        p = os.path.join(path, n)
        try:
            st = os.stat(p)
        except OSError:
            continue
        d = os.path.isdir(p)
        entries.append({"name": n, "path": p, "dir": d, "size": 0 if d else st.st_size, "mtime": int(st.st_mtime),
                        "kind": "dir" if d else file_kind(n)})
    entries.sort(key=lambda e: (not e["dir"], e["name"].lower()))
    parent = os.path.dirname(path.rstrip("/")) or "/"
    return {"path": path, "display": display_path(path), "parent": parent if parent != path else None,
            "entries": entries, "select": select}


class Inspector(object):
    """number of sequences and length of FASTA files, in the background"""

    def __init__(self):
        self.lock = threading.Lock()
        self.res = {}

    def get(self, path):
        path = norm_path(path)
        try:
            st = os.stat(path)
        except OSError:
            return {"status": "error", "error": "文件不存在: %s" % display_path(path)}
        if not os.path.isfile(path):
            return {"status": "error", "error": "不是文件: %s" % display_path(path)}
        key = (path, st.st_size, int(st.st_mtime))
        with self.lock:
            r = self.res.get(key)
            if r is None:
                r = self.res[key] = {"status": "pending", "size": st.st_size}
                threading.Thread(target=self.scan, args=(key,), daemon=True).start()
            return dict(r)

    def scan(self, key):
        """sequences of a FASTA file: number, total length, the MAX_SEQS longest (in natural order of the names)"""
        path = key[0]
        names, lens, bad, cur, crlf = [], [], False, -1, False
        try:
            with open(path, "rb") as f:
                gz = f.read(2) == b"\x1f\x8b"
            op = gzip.open if gz else open
            with op(path, "rb") as f:
                first = True
                for line in f:
                    if first and line.strip():
                        first = False
                        if not line.startswith(b">"):
                            bad = True
                            break
                    if not crlf and line.endswith(b"\r\n"):
                        crlf = True
                    if line.startswith(b">"):
                        h = line[1:].split(None, 1)
                        names.append(h[0].decode("utf-8", "replace") if h else "?")
                        lens.append(0)
                        cur += 1
                    elif cur >= 0:
                        lens[cur] += len(line.rstrip())
            if bad or not names:
                r = {"status": "error", "error": "不是 FASTA 文件（第一行应以 > 开头）"}
            else:
                order = sorted(range(len(lens)), key=lambda k: -lens[k])
                top = sorted(order[:MAX_SEQS], key=lambda k: natural_key(names[k]))
                r = {"status": "done", "n": len(names), "total": sum(lens), "gz": gz, "crlf": crlf,
                     "seqs": [[names[k], lens[k]] for k in top],
                     "others": [len(order) - len(top), sum(lens[k] for k in order[MAX_SEQS:])]}
        except (OSError, EOFError, ValueError, zlib.error) as e:
            r = {"status": "error", "error": "读取失败: %s" % e}
        r["size"] = key[1]
        with self.lock:
            self.res[key] = r


MAX_SEQS = 300


def natural_key(s):
    return [(0, int(t), "") if t.isdigit() else (1, 0, t.lower()) for t in re.split(r"(\d+)", s) if t]


class AlnInspector(object):
    """format, genome names and numbers of an alignment file (mumsyn import --inspect), in the background"""

    def __init__(self, env):
        self.env = env
        self.lock = threading.Lock()
        self.res = {}

    def get(self, path):
        path = norm_path(path)
        try:
            st = os.stat(path)
        except OSError:
            return {"status": "error", "error": "文件不存在: %s" % display_path(path)}
        key = (path, st.st_size, int(st.st_mtime))
        with self.lock:
            r = self.res.get(key)
            if r is None:
                r = self.res[key] = {"status": "pending"}
                threading.Thread(target=self.scan, args=(key,), daemon=True).start()
            return dict(r)

    def scan(self, key):
        r = {"status": "error", "error": "找不到 mumsyn"}
        if self.env.tools.get("mumsyn"):
            try:
                p = subprocess.run([self.env.tools["mumsyn"], "import", "--inspect", key[0]], stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE, universal_newlines=True, timeout=3600, env=self.env.run_env())
                d = json.loads(p.stdout)[0] if p.returncode == 0 and p.stdout.strip() else None
                if d is None:
                    r = {"status": "error", "error": (p.stderr.strip().splitlines() or ["读取失败"])[-1]}
                elif d.get("error"):
                    r = {"status": "error", "error": "无法读取：%s" % d["error"]}
                else:
                    r = dict(d, status="done")
            except (OSError, ValueError, subprocess.SubprocessError) as e:
                r = {"status": "error", "error": str(e)}
        with self.lock:
            self.res[key] = r


class SeqIndex(object):
    """FASTA files read for the interactive dot plots (sequence extraction): one index per file, with the length
    of every sequence and the byte offset of every CP-th base, kept in memory and in STATE/fai; gzip files are
    decompressed once into STATE/fai."""
    CP = 1 << 20

    def __init__(self, state_dir):
        self.dir = os.path.join(state_dir, "fai")
        self.lock = threading.Lock()
        self.locks = {}
        self.mem = {}

    def _key(self, path):
        import hashlib
        return hashlib.sha1(path.encode("utf-8", "surrogateescape")).hexdigest()[:20]

    def get(self, path):
        """(plain FASTA path, {name: [length, [byte offsets]]}) of a FASTA file (gzip or not)"""
        st = os.stat(path)
        sig = [st.st_size, int(st.st_mtime)]
        with self.lock:
            lk = self.locks.setdefault(path, threading.Lock())
            m = self.mem.get(path)
            if m and m[0] == sig:
                return m[1], m[2]
        with lk:
            m = self.mem.get(path)
            if m and m[0] == sig:
                return m[1], m[2]
            os.makedirs(self.dir, exist_ok=True)
            key = self._key(path)
            jf = os.path.join(self.dir, key + ".json")
            plain = path
            with open(path, "rb") as f:
                gz = f.read(2) == b"\x1f\x8b"
            if gz:
                plain = os.path.join(self.dir, key + ".fa")
            idx = None if gz else self.from_fai(path, st)
            try:
                if idx is None:
                    with open(jf) as f:
                        d = json.load(f)
                    if d.get("path") == path and d.get("sig") == sig and os.path.isfile(plain):
                        idx = d["seqs"]
            except (OSError, ValueError, KeyError):
                idx = None
            if idx is None:
                if gz:
                    with gzip.open(path, "rb") as fi, open(plain + ".part", "wb") as fo:
                        shutil.copyfileobj(fi, fo, 1 << 22)
                    os.replace(plain + ".part", plain)
                idx = self.build(plain)
                with open(jf + ".part", "w") as f:
                    json.dump({"path": path, "sig": sig, "seqs": idx}, f)
                os.replace(jf + ".part", jf)
            self.mem[path] = (sig, plain, idx)
            return plain, idx

    def from_fai(self, path, st):
        """the index of samtools faidx (FASTA.fai, not older than the FASTA file): no pass over a large genome"""
        fai, CP = path + ".fai", self.CP
        try:
            if os.path.getmtime(fai) < st.st_mtime:
                return None
            idx, rows = {}, []
            with open(fai, encoding="utf-8", errors="replace") as f:
                for line in f:
                    t = line.rstrip("\r\n").split("\t")
                    if len(t) < 5:
                        return None
                    name, ln, off, lb, lw = t[0], int(t[1]), int(t[2]), int(t[3]), int(t[4])
                    if ln < 0 or off < 1 or (ln and (lb <= 0 or lw < lb)):
                        return None
                    if ln and off + (ln - 1) // lb * lw + (ln - 1) % lb >= st.st_size:
                        return None
                    idx[name] = [ln, [off + (p // lb) * lw + p % lb for p in range(0, ln, CP)]]
                    rows.append((name, off))
            if not rows:
                return None
            with open(path, "rb") as f:             # the .fai is the one of this file: the header lines are there
                for name, off in (rows[0], rows[-1]):
                    f.seek(max(0, off - len(name.encode("utf-8")) - 4096))
                    head = f.read(off - f.tell())
                    line = head[head.rfind(b"\n", 0, len(head) - 1) + 1:] if b"\n" in head[:-1] else head
                    if not line.startswith(b">") or (line[1:].split() or [b""])[0].decode("utf-8", "replace") != name:
                        return None
            return idx
        except (OSError, ValueError):
            return None

    def names(self, path):
        """the sequences of a FASTA file and their lengths, in the order of the file"""
        _, idx = self.get(path)
        names = list(idx.keys())
        return names, [idx[k][0] for k in names]

    def build(self, path):
        idx, cur, off, CP = {}, None, 0, self.CP
        with open(path, "rb") as f:
            for line in f:
                n = len(line)
                if line.startswith(b">"):
                    h = line[1:].split(None, 1)
                    name = h[0].decode("utf-8", "replace") if h else ""
                    cur = idx[name] = [0, []]
                elif cur is not None:
                    L = len(line.rstrip(b"\r\n"))
                    if L:
                        nx = -(-cur[0] // CP) * CP
                        while nx < cur[0] + L:
                            cur[1].append(off + (nx - cur[0]))
                            nx += CP
                        cur[0] += L
                off += n
        return idx

    def fetch(self, path, name, start, end):
        """bases start..end (1-based, inclusive) of a sequence"""
        plain, idx = self.get(path)
        if name not in idx:
            raise ValueError("序列 %s 不在 %s 中" % (name, os.path.basename(path)))
        ln, cps = idx[name]
        start, end = max(1, start), min(ln, end)
        if end < start:
            return b""
        ci = (start - 1) // self.CP
        skip, need, out = start - 1 - ci * self.CP, end - start + 1, bytearray()
        with open(plain, "rb") as f:
            f.seek(cps[ci])
            while len(out) < need:
                chunk = f.read(min(max(1 << 16, int((skip + need - len(out)) * 1.03) + 4096), 1 << 24))
                if not chunk:
                    break
                chunk = chunk.replace(b"\n", b"").replace(b"\r", b"")
                if skip:
                    k = min(skip, len(chunk))
                    chunk, skip = chunk[k:], skip - k
                if b">" in chunk:
                    chunk = chunk[:chunk.index(b">")]
                    out += chunk[:need - len(out)]
                    break
                out += chunk[:need - len(out)]
        return bytes(out)


# ---------------------------------------------------------------------------
# Syntenic regions of a finished job (page 共线性区域)
# ---------------------------------------------------------------------------
_MUMSYN = {}
_MUMSYN_LOCK = threading.Lock()


def mumsyn_module(env):
    """the mumsyn script loaded as a module (region search, run records), once"""
    with _MUMSYN_LOCK:
        path = env.tools.get("mumsyn")
        if not path:
            raise ValueError("找不到 mumsyn，请先安装 GenoAstra")
        if path not in _MUMSYN:
            import importlib.machinery
            import importlib.util
            loader = importlib.machinery.SourceFileLoader("mumsyn_lib", path)
            mod = importlib.util.module_from_spec(importlib.util.spec_from_loader("mumsyn_lib", loader))
            loader.exec_module(mod)
            _MUMSYN[path] = mod
        return _MUMSYN[path]


_DOTSRC, _DOTSRC_LOCK = {}, threading.Lock()


def dot_source(env, path):
    """the alignments of a delta file for the window queries of the dot plot pages (mumsyn DotSource), the last
    files kept in memory"""
    st = os.stat(path)
    with _DOTSRC_LOCK:
        c = _DOTSRC.get(path)
        if c and c[0] == (st.st_mtime_ns, st.st_size):
            _DOTSRC[path] = _DOTSRC.pop(path)
            return c[1]
    src = mumsyn_module(env).DotSource(path)
    with _DOTSRC_LOCK:
        _DOTSRC[path] = ((st.st_mtime_ns, st.st_size), src)
        while len(_DOTSRC) > 3:
            _DOTSRC.pop(next(iter(_DOTSRC)))
    return src


class Synteny(object):
    """genomes, alignments and synteny blocks of a finished job; the counterparts of a region in the other
    genomes and their sequences. The functions are the ones of mumsyn (mumsyn extract), loaded as a module; the
    alignments of the pairs stay in memory, indexed, for the last jobs looked at (their indels are read when an
    alignment is first used)."""
    KEEP = 4
    MAX_BASES = 500 * 1000 * 1000
    MAX_BATCH = 20000                           # regions of a batch
    MAX_BATCH_BASES = 1000 * 1000 * 1000
    ZIP_MAX = 500 * 1024 * 1024                 # a batch folder is zipped up to this size
    ROWS = 2000                                 # rows of the batch summary sent to the page

    def __init__(self, app):
        self.app = app
        self.lock = threading.Lock()
        self.mod = None
        self.runs = []                          # [(key, signature, run)], the most recent last
        self.batches = {}                       # job id -> the last batch extraction of its results

    def module(self):
        with self.lock:
            if self.mod is None:
                mod = mumsyn_module(self.app.env)
                if not hasattr(mod, "project_region"):
                    raise ValueError("这个版本的 mumsyn 不能查找对应区域，请重新安装 GenoAstra")
                self.mod = mod
            return self.mod

    def run(self, j, method=None):
        if j.get("status") != "done":
            raise ValueError("任务还没有完成")
        mod = self.module()
        out = j["outdir"]
        if j["kind"] == "pair":
            pre = os.path.join(out, j["name"])
            main = pre + ".filter.delta" if os.path.isfile(pre + ".filter.delta") else pre + ".delta"
        else:
            main = os.path.join(out, "mumsyn.json")
        if not os.path.isfile(main):
            raise ValueError("没有找到这个任务的比对结果（%s）" % display_path(main))
        st = os.stat(main)
        sig = (main, st.st_mtime, st.st_size)
        key = (j["id"], method or "")
        with self.lock:
            for k, s, r in self.runs:
                if k == key and s == sig:
                    return r
        r = self.load_pair(j, main, mod) if j["kind"] == "pair" else self.load_run(j, mod, method)
        with self.lock:
            self.runs = [t for t in self.runs if t[0] != key][-(self.KEEP - 1):] + [(key, sig, r)]
        return r

    @staticmethod
    def fasta_of(*paths):
        for p in paths:
            if p and os.path.isfile(p):
                return p
        return None

    def load_run(self, j, mod, method):
        """results of nucmer --multi / mumsyn run / mumsyn import: mumsyn.json, pairs/, plots/"""
        out = j["outdir"]
        with open(os.path.join(out, "mumsyn.json")) as f:
            top = json.load(f)
        methods = top.get("methods") or []
        rdir, m, state = out, None, top
        if methods:
            m = method if method in methods else methods[0]
            rdir = os.path.join(out, m)
            with open(os.path.join(rdir, "mumsyn.json")) as f:
                state = json.load(f)
        pairs = mod.run_pairs(rdir, state)
        genomes = [{"name": g["name"], "label": g["name"], "fasta": self.fasta_of(g.get("path"), g.get("aln_path")),
                    "seqs": [[s, int(n)] for s, n in g["seqs"]]} for g in state["genomes"]]
        blocks, dots = {}, {}
        for a, b in pairs:
            rows = []
            f = mod.pair_prefix(rdir, a, b) + ".blocks.tsv"
            if os.path.isfile(f):
                with open(f) as fh:
                    for line in fh:
                        if line.startswith("#") or not line.strip():
                            continue
                        t = line.rstrip("\n").split("\t")
                        rows.append([t[0], int(t[1]), int(t[2]), t[3], int(t[4]), int(t[5]), t[6],
                                     int(t[8]) if len(t) > 8 else int(t[2]) - int(t[1]) + 1,
                                     float(t[9]) if len(t) > 9 else None])
            blocks[(a, b)] = rows
            rel = os.path.join(m or "", "plots", "dotplot_%s__%s.html" % (a, b)).lstrip("/")
            if os.path.isfile(os.path.join(out, rel)):
                dots[(a, b)] = rel
        return {"kind": j["kind"], "method": m, "methods": methods, "genomes": genomes, "pairs": pairs,
                "blocks": blocks, "dots": dots, "maps": {}, "lock": threading.Lock()}

    def load_pair(self, j, delta, mod):
        """a two-genome job: its delta file; synteny blocks chained as in mumsyn"""
        ref = qry = None
        for stp in j.get("steps") or []:
            if os.path.basename(str(stp["argv"][0])) == "nucmer" and len(stp["argv"]) >= 3:
                ref, qry = stp["argv"][-2], stp["argv"][-1]
        labels = [base_name(ref) if ref else "ref", base_name(qry) if qry else "qry"]
        names = labels if labels[0] != labels[1] else [labels[0] + "_1", labels[1] + "_2"]
        pm = mod.PairMap(delta)
        genomes = []
        for k, fa in ((0, ref), (1, qry)):
            seqs = sorted(pm.lens[k].items(), key=lambda t: mod.natural_key(t[0]))
            genomes.append({"name": names[k], "label": labels[k], "fasta": self.fasta_of(fa),
                            "seqs": [[s, n] for s, n in seqs]})
        la, lb = sum(pm.lens[0].values()), sum(pm.lens[1].values())
        mg, mb = mod.auto_block_params(la, lb)
        rows = [[b["r"], b["rs"], b["re"], b["q"], b["qs"], b["qe"], b["strand"], b["aligned"], b["idy"]]
                for b in mod.build_blocks(mod.parse_delta(delta), mg, mb)]
        pair = (names[0], names[1])
        dots = {}
        if os.path.isfile(os.path.join(j["outdir"], j["name"] + ".dotplot.html")):
            dots[pair] = j["name"] + ".dotplot.html"
        return {"kind": "pair", "method": None, "methods": [], "genomes": genomes, "pairs": {pair: delta},
                "blocks": {pair: rows}, "dots": dots, "maps": {delta: pm}, "lock": threading.Lock()}

    def summary(self, j, method=None):
        r = self.run(j, method)
        return {"job": j["id"], "title": j["title"], "kind": r["kind"], "method": r["method"], "methods": r["methods"],
                "genomes": [{"name": g["name"], "label": g["label"], "fasta": bool(g["fasta"]),
                             "fasta_display": display_path(g["fasta"]) if g["fasta"] else None, "seqs": g["seqs"]}
                            for g in r["genomes"]],
                "pairs": [list(p) for p in r["pairs"]],
                "blocks": dict(("%s__%s" % p, rows) for p, rows in r["blocks"].items()),
                "dots": dict(("%s__%s" % p, rel) for p, rel in r["dots"].items()),
                "files": "/files/%s/%s/" % (j["id"], j["key"]),
                "outdir": j["outdir"], "extracted": os.path.join(j["outdir"], "extracted")}

    def _region(self, r, x):
        """a region of the request, checked: (genome, seq, start, end)"""
        lens = dict((g["name"], dict(g["seqs"])) for g in r["genomes"])
        g, seq = str(x.get("genome") or ""), str(x.get("seq") or "")
        if g not in lens:
            raise ValueError("没有这个基因组：%s" % g)
        if seq not in lens[g]:
            raise ValueError("基因组 %s 中没有序列 %s" % (g, seq))
        ln = lens[g][seq]
        s = int_opt(x.get("start") or 1, "起点", 1)
        e = int_opt(x.get("end") or max(s, ln), "终点", 1)
        s, e = min(s, e), max(s, e)
        if s > ln:
            raise ValueError("%s %s 只有 %s bp" % (g, seq, format(ln, ",")))
        return g, seq, s, min(e, ln)

    def project(self, j, b):
        r = self.run(j, b.get("method"))
        mod = self.mod
        names = [g["name"] for g in r["genomes"]]
        if b.get("block"):
            pk = str(b["block"].get("pair") or "")
            pair = next((p for p in r["pairs"] if "%s__%s" % p == pk), None)
            if pair is None:
                raise ValueError("没有这对基因组：%s" % pk)
            rows = r["blocks"].get(pair) or []
            k = int_opt(b["block"].get("index"), "区块编号", 1)
            if k > len(rows):
                raise ValueError("没有这个共线性区块（%s 共 %d 个）" % (pk.replace("__", " – "), len(rows)))
            t = rows[k - 1]
            sources = mod.block_sources(pair[0], pair[1], t[:7] + [0] + t[7:9])
        else:
            g, seq, s, e = self._region(r, b.get("region") or {})
            sources = [{"genome": g, "seq": seq, "start": s, "end": e, "strand": "+"}]
        mf = float(b.get("min_frac") if b.get("min_frac") is not None else 0.1)
        with r["lock"]:
            regs, unreached = mod.project_region(r["pairs"], names, sources, max(0.0, min(1.0, mf)), r["maps"])
        aligned = set()
        for p in r["pairs"]:
            aligned.update(p)
        return {"sources": sources, "regions": regs, "unreached": unreached,
                "not_aligned": [n for n in unreached if n not in aligned]}

    def links(self, j, b):
        """alignments between the windows of adjacent rows of the zoomed view: [[row, top start, top end,
        bottom start, bottom end, identity]], the top start facing the bottom start"""
        r = self.run(j, b.get("method"))
        rows = [self._region(r, x) if x else None for x in (b.get("rows") or [])[:50]]
        res = []
        with r["lock"]:
            for i in range(len(rows) - 1):
                A, B = rows[i], rows[i + 1]
                if A is None or B is None:
                    continue
                for (p, q), f in r["pairs"].items():
                    if (p, q) == (A[0], B[0]):
                        ra, rb, swap = A, B, False
                    elif (p, q) == (B[0], A[0]):
                        ra, rb, swap = B, A, True
                    else:
                        continue
                    if f not in r["maps"]:
                        r["maps"][f] = self.mod.PairMap(f)
                    for rs, re_, qs, qe, strand, idy in r["maps"][f].links(ra[1:], rb[1:]):
                        res.append([i, qs, qe, rs, re_, idy] if swap else [i, rs, re_, qs, qe, idy])
        cap = 20000
        truncated = len(res) > cap
        if truncated:
            res.sort(key=lambda t: -abs(t[2] - t[1]))
            res = res[:cap]
        return {"links": res, "truncated": truncated}

    def extract(self, j, b):
        """the sequences of the regions -> OUTDIR/extracted/NAME.fa"""
        r = self.run(j, b.get("method"))
        mod = self.mod
        regs = b.get("regions") or []
        if not regs:
            raise ValueError("没有选择要提取的区域")
        if len(regs) > 1000:
            raise ValueError("一次最多提取 1000 个区域")
        flank = int_opt(b.get("flank") or 0, "两侧延伸长度", 0, 10 ** 8)
        orient = b.get("orient", True) is not False
        gby = dict((g["name"], g) for g in r["genomes"])
        over = b.get("fasta") or {}
        recs, total = [], 0
        for x in regs:
            g, seq, s, e = self._region(r, x)
            fa = norm_path(over[g]) if over.get(g) else gby[g]["fasta"]
            if not fa:
                raise ValueError("基因组 %s 没有 FASTA 文件：请先为它选择 FASTA 文件" % g)
            if not os.path.isfile(fa):
                raise ValueError("找不到 %s 的 FASTA 文件：%s" % (g, display_path(fa)))
            idx = self.app.seqs.get(fa)[1]
            if seq not in idx:
                raise ValueError("序列 %s 不在 %s 中（基因组 %s）" % (seq, os.path.basename(fa), g))
            ln = idx[seq][0]
            s0, e0 = max(1, s - flank), min(ln, e + flank)
            if e0 < s0:
                raise ValueError("%s %s:%d-%d 超出序列范围（%s bp）" % (g, seq, s, e, format(ln, ",")))
            total += e0 - s0 + 1
            if total > self.MAX_BASES:
                raise ValueError("一次最多提取 500 Mb；更长的区域请用命令 mumsyn extract")
            via = x.get("via") if isinstance(x.get("via"), list) else []
            num = lambda v: float(v) if isinstance(v, (int, float)) else None
            info = {"genome": g, "seq": seq, "strand": "-" if x.get("strand") == "-" else "+",
                    "role": x.get("role") if x.get("role") in ("source", "main", "other") else "region",
                    "coverage": num(x.get("coverage")), "identity": num(x.get("identity")),
                    "via": [str(v) for v in via if v in gby]}
            recs.append((info, fa, s0, e0))
        name = safe_name(b.get("name") or "region", "region")
        d = os.path.join(j["outdir"], "extracted")
        os.makedirs(d, exist_ok=True)
        dest, k = os.path.join(d, name + ".fa"), 1
        while os.path.exists(dest):
            k += 1
            dest = os.path.join(d, "%s_%d.fa" % (name, k))
        cap, prev, plen = 65536, [], 0
        try:
            with open(dest + ".part", "w") as f:
                for info, fa, s0, e0 in recs:
                    sq = self.app.seqs.fetch(fa, info["seq"], s0, e0).decode("ascii", "replace")
                    rc = orient and info["strand"] == "-"
                    if rc:
                        sq = mod.revcomp(sq)
                    text = ">" + mod.region_header(info, (s0, e0), rc) + "\n" + \
                        "".join(sq[i:i + 60] + "\n" for i in range(0, len(sq), 60))
                    f.write(text)
                    if plen < cap:
                        prev.append(text[:cap - plen])
                        plen += len(prev[-1])
            os.replace(dest + ".part", dest)
        except BaseException:
            try:
                os.remove(dest + ".part")
            except OSError:
                pass
            raise
        return {"path": dest, "display": display_path(dest), "rel": os.path.relpath(dest, j["outdir"]),
                "name": os.path.basename(dest), "count": len(recs), "bases": total, "size": os.path.getsize(dest),
                "preview": "".join(prev), "truncated": plen >= cap and os.path.getsize(dest) > plen}


    # ------------------------------------------------------------ batch extraction (panel 批量提取)
    def batch(self, j, b):
        """starts the batch extraction of the regions of a list (text and / or a BED, GFF3, GTF or list file) in
        the background -> OUTDIR/extracted/NAME (mumsyn extract --regions)"""
        r = self.run(j, b.get("method"))
        mod = self.mod
        if not hasattr(mod, "batch_extract"):
            raise ValueError("这个版本的 mumsyn 不能批量提取，请重新安装 GenoAstra")
        with self.lock:
            cur = self.batches.get(j["id"])
            if cur and cur["running"]:
                raise ValueError("正在批量提取这个结果中的区间，请等它完成")
        gby = dict((g["name"], g) for g in r["genomes"])
        names = [g["name"] for g in r["genomes"]]
        src = str(b.get("genome") or "")
        if src not in gby:
            raise ValueError("没有这个基因组：%s" % src)
        over = b.get("fasta") if isinstance(b.get("fasta"), dict) else {}
        fasta = dict((n, norm_path(over[n]) if over.get(n) else gby[n]["fasta"]) for n in names)
        if not fasta[src] or not os.path.isfile(fasta[src]):
            raise ValueError("基因组 %s 没有 FASTA 文件：请先为它选择 FASTA 文件" % src)
        text = b.get("text") or ""
        if not isinstance(text, str):
            raise ValueError("区间应为文本")
        lines, base, path = text.splitlines(), "regions", None
        if b.get("file"):
            path = norm_path(b["file"])
            if not os.path.isfile(path):
                raise ValueError("找不到区间文件：%s" % display_path(path))
            base = re.sub(r"\.(bed|gff3|gff|gtf|txt|tsv|list)$", "", base_name(path), flags=re.I) or "regions"
        if not path and not any(x.strip() for x in lines):
            raise ValueError("没有区间：每行写一个区间，或者选择 BED / GFF3 文件")
        feats = [x.strip() for x in str(b.get("feature") or "gene").split(",") if x.strip()]
        lens = dict((g["name"], dict(g["seqs"])) for g in r["genomes"])
        try:
            regions = mod.parse_region_lines(lines, lens.get, src, feats, allow_empty=bool(path))
        except ValueError as e:
            raise ValueError("区间有误：" + zh_region_error(str(e)))
        if path:
            try:
                with (mod.open_list(path) if hasattr(mod, "open_list") else mod.open_text(path)) as f:
                    regions.extend(mod.parse_region_lines(f, lens.get, src, feats, allow_empty=bool(regions)))
            except ValueError as e:
                raise ValueError("文件 %s 中的区间有误：%s" % (os.path.basename(path), zh_region_error(str(e))))
            except (OSError, EOFError, zlib.error) as e:
                raise ValueError("无法读取区间文件 %s：%s" % (display_path(path), e))
        if len(regions) > self.MAX_BATCH:
            raise ValueError("一次最多提取 %s 个区间（这里有 %s 个）；更多的区间请用命令 mumsyn extract --regions"
                             % (format(self.MAX_BATCH, ","), format(len(regions), ",")))
        mc = b.get("min_cov") if b.get("min_cov") not in (None, "") else 0
        try:
            mc = float(mc)
        except (TypeError, ValueError):
            raise ValueError("最低比对覆盖应为数字: %s" % mc)
        if not 0 <= mc <= 100:
            raise ValueError("最低比对覆盖应在 0 到 100 之间")
        opts = {"min_frac": float(b.get("min_frac") if b.get("min_frac") is not None else 0.1),
                "min_cov": mc, "flank": int_opt(b.get("flank") or 0, "两侧延伸长度", 0, 10 ** 8),
                "orient": b.get("orient", True) is not False, "all_hits": bool(b.get("all_hits")),
                "aligned": bool(b.get("aligned")), "by_genome": bool(b.get("by_genome")),
                "genome_ids": bool(b.get("genome_ids")), "max_bases": self.MAX_BATCH_BASES}
        dest = mod.batch_dest(j["outdir"], str(b.get("name") or "").strip() or base)
        st = {"running": True, "phase": "project", "done": 0, "total": len(regions), "regions": len(regions),
              "started": time.time(), "finished": None, "cancel": False, "error": None, "missing": [],
              "result": None, "rel": os.path.relpath(dest, j["outdir"]), "display": display_path(dest),
              "method": r["method"], "source": src}
        with self.lock:
            self.batches[j["id"]] = st
        threading.Thread(target=self._batch, args=(j, r, mod, names, regions, dest, lens, fasta, opts, st),
                         daemon=True).start()
        return self.batch_public(st)

    def _batch(self, j, r, mod, names, regions, dest, lens, fasta, opts, st):
        def fetch(g, rq):
            out = {}
            for seq, L in rq.items():
                for s0, e0, key in L:
                    out[key] = self.app.seqs.fetch(fasta[g], seq, s0, e0).decode("ascii", "replace")
            return out

        def has_fasta(g):
            return bool(fasta.get(g)) and os.path.isfile(fasta[g])

        def progress(phase, done, total):
            st.update(phase=phase, done=done, total=total)
        try:
            res = mod.batch_extract(r["pairs"], names, regions, dest, lens, fetch, has_fasta, opts, maps={},
                                    progress=progress, cancel=lambda: st["cancel"])
            st["phase"] = "zip"
            size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(dest) for f in fs)
            zrel, zsize = None, None
            if size <= self.ZIP_MAX:
                import zipfile
                z = dest + ".zip"
                with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
                    for d, _, fs in sorted(os.walk(dest)):
                        for f in sorted(fs):
                            p = os.path.join(d, f)
                            zf.write(p, os.path.relpath(p, os.path.dirname(dest)))
                os.replace(z + ".part", z)
                zrel, zsize = os.path.relpath(z, j["outdir"]), os.path.getsize(z)
            rel = st["rel"]
            res.update(rel=rel, display=display_path(dest), zip=zrel, zip_size=zsize, size=size, genomes=names,
                       tsv=rel + "/regions.tsv", more=max(0, len(res["rows"]) - self.ROWS),
                       aligned=opts["aligned"], dir=dest)
            res["rows"] = res["rows"][:self.ROWS]
            res["by_genome"] = [rel + "/" + x for x in res["files"]["by_genome"]]
            st["result"] = res
        except Exception as e:      # the message is shown on the page
            if isinstance(e, getattr(mod, "MissingFasta", ())):
                st["missing"] = e.genomes
                st["error"] = "%s 没有 FASTA 文件：先为%s选择 FASTA 文件" % ("、".join(e.genomes),
                                                                      "它们" if len(e.genomes) > 1 else "它")
            elif st["cancel"]:
                st["error"] = "已取消"
            else:
                st["error"] = zh_region_error(str(e)) or e.__class__.__name__
            shutil.rmtree(dest, ignore_errors=True)
        finally:
            st["running"], st["finished"] = False, time.time()

    @staticmethod
    def batch_public(st):
        return dict((k, v) for k, v in st.items() if k != "cancel")

    def batch_status(self, j):
        with self.lock:
            st = self.batches.get(j["id"])
        return self.batch_public(st) if st else {"running": False, "result": None, "error": None}

    def batch_cancel(self, j, b=None):
        with self.lock:
            st = self.batches.get(j["id"])
        if st and st["running"]:
            st["cancel"] = True
        return {"ok": bool(st and st["running"])}


# ---------------------------------------------------------------------------
# BLAST (page BLAST): DNA / RNA sequences against the genomes of a finished job
# ---------------------------------------------------------------------------
class Blast(object):
    """blastn (NCBI BLAST+) of DNA or RNA sequences against the genomes of a finished job, in the background: the
    functions of mumsyn blast (loaded with the synteny functions); results in OUTDIR/blast/NAME, the BLAST databases
    in OUTDIR/blastdb (made once per genome)"""
    MAX_QUERIES = 5000
    MAX_QUERY_BASES = 50 * 1000 * 1000
    INSTALL = {"wsl": "在 Ubuntu（WSL）中运行 sudo apt install ncbi-blast+，或者重新运行 install.bat",
               "linux": "运行 sudo apt install ncbi-blast+（Fedora：sudo dnf install ncbi-blast+），或者重新运行 gui/install.sh",
               "macos": "运行 brew install blast，或者重新运行安装脚本"}

    def __init__(self, app):
        self.app = app
        self.lock = threading.Lock()
        self.tasks = {}                         # job id -> the last BLAST search of its genomes
        self.version = {}

    def tools(self):
        e = self.app.env.ext
        return {"blastn": e.get("blastn"), "makeblastdb": e.get("makeblastdb")}

    def info(self):
        t = self.tools()
        v = None
        if t["blastn"]:
            if t["blastn"] not in self.version:
                mod = self.app.synteny.module()
                self.version[t["blastn"]] = mod.blast_version(t["blastn"]) if hasattr(mod, "blast_version") else None
            v = self.version[t["blastn"]]
        return {"blastn": t["blastn"], "makeblastdb": t["makeblastdb"], "version": v,
                "install": self.INSTALL.get(PLATFORM, self.INSTALL["linux"])}

    def start(self, j, b):
        syn = self.app.synteny
        r = syn.run(j, None)
        mod = syn.mod
        if not hasattr(mod, "blast_search"):
            raise ValueError("这个版本的 mumsyn 不能运行 BLAST，请重新安装 GenoAstra")
        tools = self.tools()
        miss = [k for k in ("blastn", "makeblastdb") if not tools[k]]
        if miss:
            raise ValueError("没有找到 BLAST+（%s）：%s" % ("、".join(miss), self.info()["install"]))
        with self.lock:
            cur = self.tasks.get(j["id"])
            if cur and cur["running"]:
                raise ValueError("这个结果的基因组正在运行 BLAST，请等它完成")
        gby = dict((g["name"], g) for g in r["genomes"])
        names = [g["name"] for g in r["genomes"]]
        want = b.get("genomes") if isinstance(b.get("genomes"), list) else names
        for g in want:
            if g not in gby:
                raise ValueError("没有这个基因组：%s" % g)
        want = [g for g in names if g in want]
        if not want:
            raise ValueError("请至少选择一个基因组")
        over = b.get("fasta") if isinstance(b.get("fasta"), dict) else {}
        fasta = dict((g, norm_path(over[g]) if over.get(g) else gby[g]["fasta"]) for g in want)
        nofa = [g for g in want if not fasta[g] or not os.path.isfile(fasta[g])]
        if nofa:
            raise ValueError("%s 没有 FASTA 文件：先为%s选择 FASTA 文件，或者不勾选" % ("、".join(nofa), "它们" if len(nofa) > 1 else "它"))
        text = b.get("text") or ""
        if not isinstance(text, str):
            raise ValueError("查询序列应为文本")
        base = "blast"
        if b.get("file"):
            p = norm_path(b["file"])
            if not os.path.isfile(p):
                raise ValueError("找不到序列文件：%s" % display_path(p))
            if os.path.getsize(p) > 4 * self.MAX_QUERY_BASES:
                raise ValueError("序列文件太大（%s）" % display_path(p))
            try:
                with mod.open_list(p) as f:
                    text = text.rstrip("\n") + "\n" + f.read()
            except (OSError, EOFError, zlib.error) as e:
                raise ValueError("无法读取序列文件 %s：%s" % (display_path(p), e))
            base = re.sub(r"\.(fa|fasta|fna|fas|fsa|txt|seq)$", "", base_name(p), flags=re.I) or "blast"
        if not text.strip():
            raise ValueError("没有查询序列：粘贴 DNA 或 RNA 序列，或者从 FASTA 文件读取")
        try:
            queries = mod.parse_queries(text, self.MAX_QUERIES)
        except ValueError as e:
            raise ValueError("查询序列有误：" + zh_blast_error(str(e)))
        total = sum(len(q[2]) for q in queries)
        if total > self.MAX_QUERY_BASES:
            raise ValueError("查询序列共 %s bp，一次最多 %s bp" % (format(total, ","), format(self.MAX_QUERY_BASES, ",")))
        task = b.get("task") or "megablast"
        if task not in mod.BLAST_TASKS:
            raise ValueError("未知的程序：%s" % task)
        try:
            ev = float(b.get("evalue") if b.get("evalue") not in (None, "") else 1e-5)
        except (TypeError, ValueError):
            raise ValueError("E 值上限应为数字，例如 1e-5")
        if not ev > 0:
            raise ValueError("E 值上限应大于 0")
        try:
            mi = float(b.get("min_identity") or 0)
        except (TypeError, ValueError):
            raise ValueError("最低 identity 应为数字")
        if not 0 <= mi <= 100:
            raise ValueError("最低 identity 应在 0 到 100 之间")
        opts = {"task": task, "evalue": ev, "min_identity": mi, "dust": b.get("dust", True) is not False,
                "max_hits": int_opt(b.get("max_hits") if b.get("max_hits") not in (None, "") else 50, "每个基因组的位置数", 1, 10000),
                "threads": int_opt(b.get("threads") or self.app.env.cpus, "线程数", 1, 1024)}
        dest = mod.blast_dest(j["outdir"], str(b.get("name") or "").strip() or base)
        st = {"running": True, "phase": "db", "done": 0, "total": len(want), "genome": want[0], "started": time.time(),
              "finished": None, "cancel": False, "error": None, "result": None, "queries": len(queries),
              "rel": os.path.relpath(dest, j["outdir"]), "display": display_path(dest), "proc": None}
        with self.lock:
            self.tasks[j["id"]] = st
        threading.Thread(target=self._run, args=(j, mod, [(g, fasta[g]) for g in want], queries, dest, tools, opts, st),
                         daemon=True).start()
        return self.public(st)

    def _run(self, j, mod, genomes, queries, dest, tools, opts, st):
        def progress(phase, done, total, g):
            st.update(phase=phase, done=done, total=total, genome=g)
        try:
            res = mod.blast_search(genomes, queries, dest, os.path.join(j["outdir"], "blastdb"), tools, opts, progress,
                                   cancel=lambda: st["cancel"], state=st)
            st["result"] = dict(res, rel=st["rel"])
        except Exception as e:      # the message is shown on the page
            st["error"] = "已取消" if st["cancel"] else (zh_blast_error(str(e)) or e.__class__.__name__)
            shutil.rmtree(dest, ignore_errors=True)
        finally:
            st["running"], st["finished"], st["proc"] = False, time.time(), None

    @staticmethod
    def public(st):
        return dict((k, v) for k, v in st.items() if k not in ("cancel", "proc"))

    def searches(self, j):
        """the BLAST searches already made with the genomes of this job: OUTDIR/blast/*/summary.json"""
        d, res = os.path.join(j["outdir"], "blast"), []
        try:
            names = os.listdir(d)
        except OSError:
            names = []
        for n in names:
            try:
                with open(os.path.join(d, n, "summary.json")) as f:
                    sm = json.load(f)
            except (OSError, ValueError):
                continue
            if os.path.isfile(os.path.join(d, n, "hits.json")):
                res.append(dict(sm, name=n, rel="blast/" + n))
        res.sort(key=lambda x: -(x.get("created") or 0))
        return res

    def status(self, j):
        with self.lock:
            st = self.tasks.get(j["id"])
        d = self.public(st) if st else {"running": False, "result": None, "error": None}
        d["searches"] = self.searches(j)
        d["blast"] = self.info()
        return d

    def cancel(self, j, b=None):
        with self.lock:
            st = self.tasks.get(j["id"])
        if not st or not st["running"]:
            return {"ok": False}
        st["cancel"] = True
        p = st.get("proc")
        if p is not None and p.poll() is None:
            try:
                p.terminate()
            except OSError:
                pass
        return {"ok": True}


def zh_blast_error(msg):
    """the messages of mumsyn's BLAST functions (parse_queries, blast_search) in Chinese"""
    rules = ((r"^no sequence$", "没有序列"),
             (r"([^\s;]+): empty sequence", r"\1：序列为空"),
             (r"([^\s;]+): looks like a protein \(blastn needs DNA or RNA\)", r"\1：看起来是蛋白质序列（blastn 需要 DNA 或 RNA 序列）"),
             (r"([^\s;]+): characters that are not nucleotides: ([^;]+)", r"\1：含有不是核苷酸的字符 \2"),
             (r"([^\s;]+): (\d+) bases, too short \(at least 10\)", r"\1：只有 \2 个碱基，太短（至少 10 个）"),
             (r"\.\.\. (\d+) more", r"……还有 \1 条"),
             (r"(\d+) sequences, at most (\d+)", r"共 \1 条序列，一次最多 \2 条"),
             (r"makeblastdb failed for ([^\s:]+): ", r"为 \1 建立 BLAST 数据库失败："),
             (r"blastn failed for ([^\s:]+): ", r"blastn 搜索 \1 失败："),
             (r"; ", "；"))
    for a, c in rules:
        msg = re.sub(a, c, msg)
    return msg


def zh_region_error(msg):
    """the messages of mumsyn's region list (parse_region_lines, batch_extract) in Chinese"""
    rules = ((r"line (\d+): ", r"第 \1 行："),
             (r"no sequence (.+?) in its FASTA file", r"FASTA 文件中没有序列 \1"),
             (r"no sequence ([^\s;]+) in ([^\s;]+)", r"基因组 \2 中没有序列 \1"),
             (r"sequences of ([^\s;]+): ", r"\1 的序列："),
             (r"empty interval", "区间为空（终点在起点之前）"),
             (r"([^\s;]+): after the end of ([^\s;]+) \((\d+) bp\)", r"\1 超出了 \2 的末端（\3 bp）"),
             (r"([^\s;]+): outside of ([^\s;]+) \((\d+) bp\)", r"\1 超出了 \2 的范围（\3 bp）"),
             (r"bad range ([^\s;]+) \(START-END\)", r"无法识别的范围 \1（应为 起点-终点）"),
             (r"no genome ([^\s;]+)", r"没有基因组 \1"),
             (r"\.\.\. (\d+) more lines?", r"……还有 \1 行有误"),
             (r"no (\S+) feature \(types of the file: (.*)\)", r"文件中没有 \1 类型的特征（文件中的类型：\2）"),
             (r"^no region$", "没有区间"),
             (r"([\d,]+) bp to extract, more than ([\d,]+)", r"要提取 \1 bp，超过了 \2 bp 的上限；请减少区间，或者用命令 mumsyn extract --regions"),
             (r"; ", "；"))
    for a, b in rules:
        msg = re.sub(a, b, msg)
    return msg


# ---------------------------------------------------------------------------
# Jobs
# ---------------------------------------------------------------------------
def safe_name(s, default="run"):
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", (s or "").strip()).strip("._")
    return s[:60] or default


def opt_args(s):
    """extra options typed by the user"""
    try:
        return shlex.split(s or "")
    except ValueError as e:
        raise ValueError("其他参数无法解析: %s" % e)


def plot_args(p, multi=False):
    """Karyotype settings for mumsyn import or the nucmer --multi wrapper."""
    extra = opt_args(p.get("extra"))
    palette = p.get("ribbon_palette", "classic")
    if palette not in ("classic", "estuary", "meadow", "dusk", "clay", "accessible"):
        raise ValueError("未知的桑基图配色")
    mode = p.get("ribbon_mode", "strand")
    if mode not in ("strand", "label"):
        raise ValueError("未知的桑基图着色模式")
    options = [] if palette == "classic" else ["--ribbon-palette", palette]
    if mode == "label":
        options.extend(["--color-by", "label"])
    if not options or not multi:
        return options + extra
    # nucmer uses the last --plot-opts value. Keep explicit plotter overrides last.
    option = " ".join(options)
    for i in range(len(extra) - 1, -1, -1):
        arg = extra[i]
        if arg == "--plot-opts":
            if i + 1 == len(extra):
                raise ValueError("--plot-opts 缺少参数")
            extra[i + 1] = option + " " + extra[i + 1]
            return extra
        if arg.startswith("--plot-opts="):
            extra[i] = "--plot-opts=" + option + " " + arg.split("=", 1)[1]
            return extra
    return ["--plot-opts", option] + extra


def need_file(p, what):
    p = norm_path(p)
    if not p or not os.path.isfile(p):
        raise ValueError("%s不存在: %s" % (what, display_path(p) if p else "（未选择）"))
    return p


def int_opt(v, what, lo=0, hi=None):
    try:
        x = int(float(v))
    except (TypeError, ValueError):
        raise ValueError("%s应为整数: %s" % (what, v))
    if x < lo or (hi is not None and x > hi):
        raise ValueError("%s超出范围: %s" % (what, v))
    return x


def out_dir(p, env, name):
    """the output folder: 'outdir' as given, or PARENT/NAME (PARENT: 'parent' or the results folder; NAME_2,
    NAME_3, ... if NAME is not empty)"""
    if p.get("outdir"):
        return norm_path(p["outdir"]), name
    parent = norm_path(p.get("parent")) if p.get("parent") else env.workdir
    base, k = name, 1
    while True:
        d = os.path.join(parent, name)
        if not os.path.exists(d) or (os.path.isdir(d) and not os.listdir(d)):
            return d, name
        k += 1
        name = "%s_%d" % (base, k)


def has_crlf(path):
    """Windows line ends (CR LF) in the first 64 kb of a FASTA file (gzip or not)"""
    try:
        with open(path, "rb") as f:
            gz = f.read(2) == b"\x1f\x8b"
        with (gzip.open if gz else open)(path, "rb") as f:
            return b"\r\n" in f.read(65536)
    except (OSError, EOFError, zlib.error):
        return False


def lf_inputs(paths, outdir):
    """input files with Windows line ends -> (paths to use, conversion steps): OUTDIR/input/NAME.fa"""
    res, steps = [], []
    for p in paths:
        if not has_crlf(p):
            res.append(p)
            continue
        dest = os.path.join(outdir, "input", base_name(p) + ".fa")
        k = 2
        while dest in res:
            dest = os.path.join(outdir, "input", "%s_%d.fa" % (base_name(p), k))
            k += 1
        res.append(dest)
        steps.append({"internal": "lf", "src": p, "dest": dest, "argv": ["(convert)", p, dest],
                      "label": "转换 Windows 换行符：%s" % os.path.basename(p)})
    return res, steps


def build_pair(p, env):
    """two genomes: nucmer, delta-filter, show-coords, dot plot"""
    ref = need_file(p.get("ref"), "参考基因组")
    qry = need_file(p.get("qry"), "查询基因组")
    name = safe_name(p.get("name") or "%s_vs_%s" % (base_name(ref), base_name(qry)))
    outdir, name = out_dir(p, env, name)
    aligner = p.get("aligner") or "mummer"
    if aligner not in env.engines:
        raise ValueError("这个版本没有 %s 引擎（可用: %s）" % (aligner, ", ".join(env.engines)))
    pre = os.path.join(outdir, name)
    (ref, qry), conv = lf_inputs([ref, qry], outdir)
    nuc = [env.tools["nucmer"], "-t", str(int_opt(p.get("threads") or env.cpus, "线程数", 1, 1024)), "-p", pre]
    if aligner != "mummer":
        nuc += ["--aligner", aligner]
        pr = p.get("lastz_preset") if aligner == "lastz" else p.get("preset")
        if pr:
            nuc += ["--preset", pr]
        if aligner == "lastz" and p.get("lastz_repeat") is True:
            nuc += ["--lastz-repeat", "auto"]
    else:
        if p.get("match") == "maxmatch":
            nuc.append("--maxmatch")
        elif p.get("match") == "mum":
            nuc.append("--mum")
        if p.get("minmatch"):
            nuc += ["-l", str(int_opt(p["minmatch"], "最短精确匹配", 1))]
        if p.get("mincluster"):
            nuc += ["-c", str(int_opt(p["mincluster"], "最短聚类", 1))]
    if p.get("gpu"):
        if not env.cuda:
            raise ValueError("这个版本编译时没有启用 CUDA，不能使用 GPU")
        nuc.append("--gpu")
    nuc += opt_args(p.get("extra")) + [ref, qry]
    steps = conv + [{"argv": nuc, "label": "比对（nucmer）"}]
    delta = pre + ".delta"
    if p.get("filter", True):
        steps.append({"argv": [env.tools["delta-filter"], "-1", delta], "stdout": pre + ".filter.delta",
                      "label": "一对一过滤（delta-filter -1）"})
        delta = pre + ".filter.delta"
    if env.tools.get("show-coords"):
        steps.append({"argv": [env.tools["show-coords"], "-rclT", delta], "stdout": pre + ".coords.tsv",
                      "label": "比对坐标表（show-coords）"})
    dot = [env.tools["mumsyn"], "dotplot", delta, "-p", pre + ".dotplot", "--ref-name", base_name(ref),
           "--qry-name", base_name(qry), "--dot-color", p.get("dot_color") or "identity"]
    if p.get("dot_min_len"):
        dot += ["--dot-min-len", str(int_opt(p["dot_min_len"], "点图最短比对", 0))]
    if p.get("dot_layout"):
        dot += ["--dot-layout", "auto"]
    steps.append({"argv": dot, "label": "点图（mumsyn dotplot）"})
    return {"kind": "pair", "title": "%s vs %s" % (base_name(ref), base_name(qry)), "outdir": outdir, "name": name,
            "steps": steps, "inputs": [s["src"] for s in conv] or [ref, qry]}


def build_multi(p, env):
    """several genomes: nucmer --multi (synteny, report, options)"""
    gs = p.get("genomes") or []
    if len(gs) < 2:
        raise ValueError("多基因组比对至少需要 2 个基因组")
    names, args = set(), []
    for g in gs:
        path = need_file(g.get("path"), "基因组")
        nm = safe_name(g.get("name") or base_name(path), "genome")
        if nm in names:
            raise ValueError("基因组名称重复: %s" % nm)
        names.add(nm)
        args.append("%s=%s" % (nm, path))
    name = safe_name(p.get("name") or "synteny_%d_genomes" % len(gs))
    outdir, name = out_dir(p, env, name)
    al = [a for a in (p.get("aligners") or ["mummer"]) if a]
    for a in al:
        if a not in env.engines:
            raise ValueError("这个版本没有 %s 引擎（可用: %s）" % (a, ", ".join(env.engines)))
    cmd = [env.tools["nucmer"], "--multi", "-p", outdir, "-t", str(int_opt(p.get("threads") or env.cpus, "线程数", 1, 1024)),
           "--aligner", ",".join(al)]
    for a in al:                                   # the preset of each engine chosen
        pr = p.get("lastz_preset") if a == "lastz" else (p.get("preset") if a != "mummer" else None)
        if pr:
            cmd += ["--%s-preset" % a, pr]
    if "lastz" in al and p.get("lastz_repeat") is True:
        cmd += ["--lastz-repeat", "auto"]
    if p.get("pairs") and p["pairs"] != "all":
        cmd += ["--pairs", p["pairs"]]
    if p.get("filter") and p["filter"] != "1":
        cmd += ["--filter", p["filter"]]
    if p.get("gpu"):
        if not env.cuda:
            raise ValueError("这个版本编译时没有启用 CUDA，不能使用 GPU")
        cmd.append("--gpu")
    if p.get("loci"):
        n = int_opt(p["loci"], "随机位点数", 0)
        if n:
            if len(gs) < 3:
                raise ValueError("构建物种树至少需要 3 个基因组")
            cmd += ["--loci", str(n), "--locus-len", str(int_opt(p.get("locus_len") or 1000, "位点长度", 50))]
            if p.get("strict_loci"):
                cmd.append("--strict-loci")
            gap = int_opt(p.get("locus_min_gap") or 0, "位点间距", 0)
            if gap:
                cmd += ["--locus-min-gap", str(gap)]
            if p.get("tree_methods"):
                cmd += ["--tree-methods", ",".join(p["tree_methods"])]
    if p.get("busco_lineage"):
        cmd += ["--busco-lineage", p["busco_lineage"].strip()]
        if p.get("busco_offline"):
            cmd.append("--busco-offline")
        if p.get("busco_download_path"):
            cmd += ["--busco-download-path", norm_path(p["busco_download_path"])]
    if p.get("gff"):
        d = norm_path(p["gff"])
        if not os.path.exists(d):
            raise ValueError("基因注释文件夹不存在: %s" % display_path(d))
        cmd += ["--gff", d]
    if p.get("repeats"):
        d = "softmask" if p["repeats"] == "softmask" else norm_path(p["repeats"])
        if d != "softmask" and not os.path.exists(d):
            raise ValueError("重复注释文件夹不存在: %s" % display_path(d))
        cmd += ["--repeats", d]
    if p.get("unique"):
        cmd.append("--unique")
    if p.get("dot_color") and p["dot_color"] != "identity":
        cmd += ["--dotplot-opts", "--dot-color %s" % p["dot_color"]]
    paths, conv = lf_inputs([a.split("=", 1)[1] for a in args], outdir)
    args = ["%s=%s" % (a.split("=", 1)[0], q) for a, q in zip(args, paths)]
    cmd += plot_args(p, multi=True) + args
    return {"kind": "multi", "title": "%d 个基因组：%s" % (len(gs), ", ".join(a.split("=", 1)[0] for a in args)),
            "outdir": outdir,
            "name": name, "steps": conv + [{"argv": cmd, "label": "多基因组比对与共线性分析（nucmer --multi）"}],
            "inputs": [a.split("=", 1)[1] for a in args]}


def upload_name(s):
    s = os.path.basename((s or "").replace("\\", "/"))
    s = re.sub(r"[^\w.-]+", "_", s, flags=re.UNICODE).lstrip(".")
    return s[:120] or "genome.fa"


def split_ext(name):
    m = re.match(r"^(.*?)((\.[A-Za-z0-9]{1,6})?(\.gz)?)$", name)
    return (m.group(1), m.group(2)) if m and m.group(1) else (name, "")


def build_import(p, env):
    """alignment files of other programs: mumsyn import (synteny plots, dot plots, report)"""
    fs = p.get("files") or []
    if not fs:
        raise ValueError("请添加至少一个比对文件")
    items, names = [], []
    for f in fs:
        path = need_file(f.get("path"), "比对文件")
        r, q = (f.get("ref") or "").strip(), (f.get("qry") or "").strip()
        if r or q:
            for x in (r, q):
                if not re.match(r"^[A-Za-z0-9_.-]+$", x):
                    raise ValueError("基因组名称只能使用字母、数字和 _ . -：%s（%s）" % (x or "（空）", os.path.basename(path)))
            if r == q:
                raise ValueError("%s：参考和查询基因组的名称相同（%s）" % (os.path.basename(path), r))
            items.append("%s:%s=%s" % (r, q, path))
        else:
            items.append(path)
        for x in f.get("names") or [r, q]:
            if x and x not in names:
                names.append(x)
    name = safe_name(p.get("name") or "import_" + "_".join(names[:4]))
    outdir, name = out_dir(p, env, name)
    cmd = [env.tools["mumsyn"], "import", "-o", outdir, "--filter", p.get("filter") or "1"]
    if p.get("min_identity"):
        cmd += ["--min-identity", str(float(p["min_identity"]))]
    if p.get("min_aln_len"):
        cmd += ["--min-aln-len", str(int_opt(p["min_aln_len"], "最短比对长度", 0))]
    for g in p.get("genomes") or []:
        if g.get("fasta"):
            fa = need_file(g["fasta"], "%s 的 FASTA 文件" % g.get("name"))
            cmd += ["--genome", "%s=%s" % (g["name"], fa)]
    order = [x for x in (p.get("order") or []) if x]
    if order:
        cmd += ["--order", ",".join(order)]
    if p.get("dot_color") and p["dot_color"] != "identity":
        cmd += ["--dot-color", p["dot_color"]]
    cmd += plot_args(p) + items
    title = ("导入：%s" % " vs ".join(names)) if len(names) == 2 else "导入 %d 个基因组：%s" % (len(names), ", ".join(names))
    return {"kind": "import", "title": title, "outdir": outdir, "name": name,
            "steps": [{"argv": cmd, "label": "读取比对文件，画共线性图（mumsyn import）"}],
            "inputs": [f["path"] for f in fs] + [g["fasta"] for g in p.get("genomes") or [] if g.get("fasta")]}


def base_name(path):
    b = os.path.basename(path)
    b = re.sub(r"\.gz$", "", b, flags=re.I)
    b = re.sub(r"\.(fa|fasta|fna|fas|fsa|mfa|seq)$", "", b, flags=re.I)
    return safe_name(b, "genome")


class Jobs(object):
    """queue of jobs, run one after the other; state kept in STATE/jobs.json"""

    def __init__(self, state_dir, env):
        self.dir, self.env = state_dir, env
        os.makedirs(os.path.join(state_dir, "logs"), exist_ok=True)
        self.lock = threading.Lock()
        self.cond = threading.Condition(self.lock)
        self.jobs = []
        self.proc, self.current = None, None
        try:
            with open(os.path.join(state_dir, "jobs.json")) as f:
                self.jobs = json.load(f)
        except (OSError, ValueError):
            self.jobs = []
        for j in self.jobs:
            if j["status"] in ("queued", "running"):
                j["status"], j["error"] = "interrupted", "图形界面关闭时任务被中断"
            j.setdefault("key", secrets.token_urlsafe(12))
        threading.Thread(target=self.worker, daemon=True).start()

    def save(self):
        tmp = os.path.join(self.dir, "jobs.json.tmp")
        with open(tmp, "w") as f:
            json.dump([dict((k, v) for k, v in j.items() if k not in ("cancel", "stopping")) for j in self.jobs], f,
                      ensure_ascii=False, indent=1)
        os.replace(tmp, os.path.join(self.dir, "jobs.json"))

    def submit(self, spec):
        with self.lock:
            jid = time.strftime("%Y%m%d-%H%M%S") + "-" + secrets.token_hex(2)
            j = dict(spec, id=jid, status="queued", created=time.time(), started=None, ended=None, rc=None, step=0,
                     error=None, log=os.path.join(self.dir, "logs", jid + ".log"), key=secrets.token_urlsafe(12))
            self.jobs.append(j)
            self.save()
            self.cond.notify_all()
            return j

    def get(self, jid):
        for j in self.jobs:
            if j["id"] == jid:
                return j
        return None

    def cancel(self, jid):
        with self.lock:
            j = self.get(jid)
            if not j:
                return False
            if j["status"] == "queued":
                j["status"], j["ended"] = "cancelled", time.time()
                self.save()
            elif j["status"] == "running" and self.current is j:
                j["cancel"] = True
                if self.proc and self.proc.poll() is None:
                    try:
                        os.killpg(self.proc.pid, signal.SIGTERM)
                    except OSError:
                        pass
                    threading.Timer(8.0, self.kill_hard, args=(self.proc,)).start()
            return True

    def stop_all(self):
        """the interface is closed: stop the running job (the queued ones are kept as interrupted)"""
        with self.lock:
            for j in self.jobs:
                if j["status"] in ("queued", "running"):
                    j["status"], j["error"], j["ended"] = "interrupted", "图形界面关闭时任务被中断", time.time()
                    j["stopping"] = True
            proc = self.proc
            self.save()
        if proc and proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(5)
            except (OSError, subprocess.TimeoutExpired):
                self.kill_hard(proc)

    def kill_hard(self, proc):
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass

    def rerun(self, jid):
        with self.lock:
            j = self.get(jid)
            if not j or j["status"] in ("queued", "running"):
                return None
            spec = dict((k, j[k]) for k in ("kind", "title", "outdir", "name", "steps", "inputs"))
        return self.submit(spec)

    def remove(self, jid):
        with self.lock:
            j = self.get(jid)
            if not j or j["status"] in ("queued", "running"):
                return False
            self.jobs.remove(j)
            self.save()
            try:
                os.remove(j["log"])
            except OSError:
                pass
            return True

    def worker(self):
        while True:
            with self.lock:
                j = next((x for x in self.jobs if x["status"] == "queued"), None)
                if j is None:
                    self.cond.wait(2.0)
                    continue
                j["status"], j["started"] = "running", time.time()
                self.current = j
                self.save()
            self.run(j)
            with self.lock:
                self.current, self.proc = None, None
                self.save()

    def run(self, j):
        try:
            os.makedirs(j["outdir"], exist_ok=True)
        except OSError as e:
            j["status"], j["error"], j["ended"] = "failed", "无法创建输出文件夹: %s" % e, time.time()
            return
        man = None
        if j["kind"] == "pair":                 # the other jobs run mumsyn, which keeps its own run records
            try:
                mod = mumsyn_module(self.env)
                if hasattr(mod, "RunManifest"):
                    man = mod.RunManifest(j["outdir"], "mumsyn-gui pair", [mod.file_record(x) for x in j.get("inputs", [])
                                                                          if os.path.isfile(x)],
                                          {"title": j["title"], "commands": self.public(j)["commands"]})
                    man.mod = mod
            except Exception as e:              # the records are optional
                man = None
                with open(j["log"], "a") as lf:
                    lf.write("（没有运行记录：%s）\n" % e)
        try:
            self.run_steps(j, man)
        finally:
            if man is not None:
                try:
                    man.finish({"done": "done", "cancelled": "cancelled"}.get(j.get("status"), "failed"))
                except Exception:
                    pass

    def run_steps(self, j, man):
        def started(p):
            with self.lock:
                self.proc = p
        with open(j["log"], "a") as lf:
            lf.write("GenoAstra %s · %s\n输出文件夹: %s\n\n" % (self.env.version, j["title"], display_path(j["outdir"])))
            for k, st in enumerate(j["steps"]):
                j["step"] = k + 1
                lf.write("== 第 %d/%d 步：%s\n$ %s%s\n" % (k + 1, len(j["steps"]), st["label"],
                                                       " ".join(shlex.quote(a) for a in st["argv"]),
                                                       " > " + shlex.quote(st["stdout"]) if st.get("stdout") else ""))
                lf.flush()
                if st.get("internal") == "lf":
                    rc = convert_lf(st["src"], st["dest"], lf)
                    lf.write("\n")
                    if rc != 0:
                        j["status"], j["rc"], j["ended"] = "failed", rc, time.time()
                        j["error"] = "第 %d 步（%s）失败" % (k + 1, st["label"])
                        lf.write("== 失败：%s\n" % j["error"])
                        return
                    continue
                out = open(st["stdout"], "w") if st.get("stdout") else lf
                try:
                    if man is not None:
                        rc, rec = man.mod.run_tracked(st["argv"], st["label"], stdout=out, stderr=lf, cwd=j["outdir"],
                                                      start_new_session=True, env=self.env.run_env(), on_start=started)
                        man.step(rec)
                    else:
                        with self.lock:
                            self.proc = subprocess.Popen(st["argv"], stdout=out, stderr=lf, cwd=j["outdir"],
                                                         start_new_session=True, env=self.env.run_env())
                        rc = self.proc.wait()
                except OSError as e:
                    rc = -1
                    lf.write("无法运行: %s\n" % e)
                finally:
                    if out is not lf:
                        out.close()
                lf.write("\n")
                lf.flush()
                if j.get("stopping"):                   # the interface was closed
                    lf.write("== 图形界面关闭，任务被中断\n")
                    return
                if j.get("cancel"):
                    j["status"], j["rc"], j["ended"] = "cancelled", rc, time.time()
                    lf.write("== 已取消\n")
                    return
                if rc != 0:
                    j["status"], j["rc"], j["ended"] = "failed", rc, time.time()
                    j["error"] = "第 %d 步（%s）失败，返回值 %d" % (k + 1, st["label"], rc)
                    lf.write("== 失败：%s\n" % j["error"])
                    return
            j["status"], j["rc"], j["ended"] = "done", 0, time.time()
            lf.write("== 完成，用时 %s\n" % fmt_secs(j["ended"] - j["started"]))

    def public(self, j, full=False):
        d = dict((k, v) for k, v in j.items() if k not in ("steps", "log", "cancel", "key", "stopping"))
        d["outdir_display"] = display_path(j["outdir"])
        d["files"] = "/files/%s/%s/" % (j["id"], j["key"])
        d["commands"] = [" ".join(shlex.quote(a) for a in st["argv"]) + (" > " + shlex.quote(st["stdout"])
                                                                          if st.get("stdout") else "")
                         for st in j["steps"]]
        d["nsteps"] = len(j["steps"])
        d["labels"] = [st["label"] for st in j["steps"]]
        if full:
            d["results"], d["preview"] = results_of(j)
            d["viewer"] = viewer_files(j) if j["status"] == "done" else []
        return d


def convert_lf(src, dest, log):
    """copy of a FASTA file with LF line ends (gzip input: plain copy)"""
    try:
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        with open(src, "rb") as f:
            gz = f.read(2) == b"\x1f\x8b"
        with (gzip.open if gz else open)(src, "rb") as f, open(dest + ".part", "wb") as o:
            for line in f:
                o.write(line.rstrip(b"\r\n") + b"\n")
        os.replace(dest + ".part", dest)
        log.write("%s -> %s\n" % (src, dest))
        return 0
    except (OSError, EOFError, zlib.error) as e:
        log.write("转换失败: %s\n" % e)
        return 1


def fmt_secs(s):
    s = int(s)
    return "%d 小时 %d 分" % (s // 3600, s % 3600 // 60) if s >= 3600 else ("%d 分 %d 秒" % (s // 60, s % 60)
                                                                          if s >= 60 else "%d 秒" % s)


FIG_LABEL = {"karyotype": "共线性图", "matrix": "共线性覆盖度矩阵", "dotplot_grid": "全部点图（网格）",
             "unique_composition": "共有与特有序列的组成", "unique_genes": "共有与特有的基因",
             "unique_map": "特有序列在染色体上的分布", "unique_repeats": "特有或扩增的重复序列家族",
             "busco_synteny": "共线性区块中的 BUSCO 基因", "busco_matrix": "共线 BUSCO 基因矩阵",
             "species_tree": "物种树", "bpp_species_tree": "物种树（BPP）"}


def fig_label(stem):
    if stem.startswith("dotplot_") and "__" in stem:
        return "点图 " + stem[len("dotplot_"):].replace("__", " vs ")
    return FIG_LABEL.get(stem, stem.replace("_", " "))


def results_of(j):
    """the result files of a job worth showing: [{label, rel, kind, size, group}], and a PNG to preview"""
    out, res, preview = j["outdir"], [], [None]

    def add(rel, label, group=""):
        p = os.path.join(out, rel)
        if os.path.isfile(p):
            res.append({"label": label, "rel": rel, "kind": rel.rsplit(".", 1)[-1].lower(), "size": os.path.getsize(p),
                        "group": group})
            return True
        return False
    if j["kind"] == "pair":
        n = j["name"]
        for ext, lab in ((".dotplot.html", "交互式点图"), (".dotplot.pdf", "点图 PDF"),
                         (".dotplot.png", "点图 PNG"), (".dotplot.svg", "点图 SVG"), (".coords.tsv", "比对坐标表"),
                         (".filter.delta", "一对一过滤后的比对（delta）"), (".delta", "全部比对（delta）")):
            add(n + ext, lab)
        add("run_steps.tsv", "各步骤的用时和内存")
        add("run_manifest.json", "运行记录（输入校验值、程序版本）")
        if os.path.isfile(os.path.join(out, n + ".dotplot.png")):
            preview[0] = n + ".dotplot.png"
        return res, preview[0]
    tops = [d for d in sorted(os.listdir(out)) if os.path.isfile(os.path.join(out, d, "report.html"))] \
        if os.path.isdir(out) else []
    methods = [d for d in tops if d != "diff"]
    add("report.html", "报告" if not methods else "总报告：各比对引擎的比较")
    add("diff/report.html", "各比对引擎结果的差异")
    add("summary.tsv", "两两比对汇总表")
    add("methods.tsv", "各比对引擎的统计")
    for base in [""] + methods:
        grp = base
        if base:
            add(os.path.join(base, "report.html"), "%s 的报告" % base, grp)
        pl = os.path.join(out, base, "plots")
        if os.path.isdir(pl):
            files = sorted(os.listdir(pl))
            if preview[0] is None and "karyotype.png" in files:
                preview[0] = os.path.join(base, "plots", "karyotype.png")
            for f in files:
                if f.endswith(".html"):
                    add(os.path.join(base, "plots", f), "交互式" + fig_label(f[:-5]), grp)
            for f in files:
                if f.endswith(".pdf"):
                    add(os.path.join(base, "plots", f), fig_label(f[:-4]) + "（PDF）", grp)
        ph = os.path.join(out, base, "phylo")
        if os.path.isdir(ph):
            for root, _, fs in os.walk(ph):
                for f in sorted(fs):
                    if f.endswith(".pdf") or f.endswith(".treefile") or f.endswith(".tre"):
                        rel = os.path.relpath(os.path.join(root, f), out)
                        add(rel, ("物种树文件 " if not f.endswith(".pdf") else "") + fig_label(f.rsplit(".", 1)[0]) +
                            ("（PDF）" if f.endswith(".pdf") else ""), grp)
        add(os.path.join(base, "summary.tsv"), "两两比对汇总表", grp) if base else None
        for rel, lab in (("unique/composition.tsv", "共有与特有序列的组成表"), ("unique/genes.tsv", "基因分类表")):
            add(os.path.join(base, rel), lab, grp)
    add("run_steps.tsv", "各步骤的用时和内存")
    add("run_manifest.json", "运行记录（输入校验值、程序版本）")
    return res, preview[0]


def viewer_files(j):
    """the alignment files and the genomes of a job, opened together in the viewer (查看结果)"""
    out, files = j["outdir"], []
    if j["kind"] == "pair":
        n = os.path.join(out, j["name"])
        files += [p for p in (n + ".filter.delta", n + ".delta") if os.path.isfile(p)][:1]
    elif j["kind"] == "multi" and os.path.isdir(out):
        tops = [""] + [d for d in sorted(os.listdir(out)) if os.path.isdir(os.path.join(out, d, "pairs"))]
        for base in tops:
            pd = os.path.join(out, base, "pairs")
            names = sorted(os.listdir(pd)) if os.path.isdir(pd) else []
            dl = [f for f in names if f.endswith(".filter.delta")] or [f for f in names if f.endswith(".delta")]
            files += [os.path.join(pd, f) for f in dl + [f for f in names if f.endswith((".paf", ".paf.gz"))]]
    elif j["kind"] == "import":
        files += [p for p in j.get("inputs") or [] if not p.lower().endswith(FASTA_EXT)]
    if not files:
        return []
    files = files[:60] + [p for p in j.get("inputs") or [] if p.lower().endswith(FASTA_EXT)]
    seen = set()
    return [p for p in files if os.path.isfile(p) and not (p in seen or seen.add(p))]


VIEW_TYPES = {".html": "text/html; charset=utf-8", ".htm": "text/html; charset=utf-8", ".svg": "image/svg+xml",
              ".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg", ".gif": "image/gif",
              ".webp": "image/webp", ".pdf": "application/pdf"}


def stat_path(p):
    path = norm_path(p)
    if not path or not os.path.exists(path):
        raise ValueError("文件不存在：%s" % display_path(path or p))
    st = os.stat(path)
    d = os.path.isdir(path)
    return {"path": path, "name": os.path.basename(path.rstrip("/")) or path, "display": display_path(path), "dir": d,
            "size": 0 if d else st.st_size, "mtime": int(st.st_mtime), "kind": "dir" if d else file_kind(path)}


def is_compressed(path):
    """gzip, bgzip, BAM, zstd, xz, bzip2: sent as they are"""
    try:
        with open(path, "rb") as f:
            head = f.read(6)
    except OSError:
        return True
    return head[:2] == b"\x1f\x8b" or head[:4] == b"\x28\xb5\x2f\xfd" or head[:6] == b"\xfd7zXZ\x00" or head[:3] == b"BZh"


# ---------------------------------------------------------------------------
# Web server
# ---------------------------------------------------------------------------
def ui_page_path():
    here = os.path.dirname(os.path.realpath(__file__))
    for c in ([os.path.join(LIB_DIR, "mumsyn_gui.html")] if not LIB_DIR.startswith("@") else []) + \
            [os.path.join(here, "mumsyn_gui.html"), os.path.join(here, "scripts", "mumsyn_gui.html"),
             os.path.join(here, "..", "lib", "genoastra", "mumsyn_gui.html"),
             os.path.join(here, "..", "lib", "mummer", "mumsyn_gui.html")]:
        if os.path.isfile(c):
            return c
    return None


def viewer_page_path():
    """genoastra-viewer.html (built by make from scripts/viewer*.html|js and the dot plot page)"""
    here = os.path.dirname(os.path.realpath(__file__))
    roots = ([LIB_DIR] if not LIB_DIR.startswith("@") else []) + [
        here, os.path.join(here, ".."), os.path.join(here, "..", "lib", "genoastra"),
        os.path.join(here, "..", "lib", "mummer")]
    # Accept the original asset name for installations updated in place.
    for filename in ("genoastra-viewer.html", "mummer-x-viewer.html"):
        for root in roots:
            c = os.path.join(root, filename)
            if os.path.isfile(c):
                return c
    return None


class App(object):
    def __init__(self, args):
        self.token = args.token or secrets.token_urlsafe(18)
        state = os.path.expanduser(args.state_dir)
        private_dir(state)
        self.settings = Settings(state)
        self.env = Env(norm_path(args.workdir) if args.workdir else None, self.settings)
        self.jobs = Jobs(state, self.env)
        self.inspector = Inspector()
        self.aln_inspector = AlnInspector(self.env)
        self.seqs = SeqIndex(state)
        self.synteny = Synteny(self)
        self.blast = Blast(self)
        self.gpu_test = GpuTest(state, self.env)
        self.page_path = ui_page_path()
        if self.page_path is None:
            raise StartError("找不到界面文件 mumsyn_gui.html：安装不完整，请重新安装 GenoAstra")
        self._page = (None, None)
        self._viewer = (None, None)
        self.port, self.server = None, None
        self.loopback = args.host in ("127.0.0.1", "localhost", "::1")
        cwd = os.getcwd() if PLATFORM != "wsl" else ""
        self.start_dir = cwd if cwd and cwd != "/" and os.path.isdir(cwd) else self.env.workdir

    def viewer_page(self):
        """the viewer (查看结果): genoastra-viewer.html, told that the files are on this computer (window.MX_SERVER:
        it lists folders and reads files through the interface)"""
        path = viewer_page_path()
        if path:
            key = (path, os.path.getmtime(path))
            if self._viewer[0] != key:
                with open(path, encoding="utf-8") as f:
                    self._viewer = (key, f.read())
        elif self._viewer[0] != "built":          # a source checkout: built from scripts/
            here = os.path.dirname(os.path.realpath(__file__))
            src = next((d for d in (here, os.path.join(here, "scripts")) if os.path.isfile(os.path.join(d, "build_viewer.py"))), None)
            if not src:
                raise ValueError("找不到查看器 genoastra-viewer.html：安装不完整，请重新安装 GenoAstra（make 时需要 python3）")
            import importlib.util
            spec = importlib.util.spec_from_file_location("mx_build_viewer", os.path.join(src, "build_viewer.py"))
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            self._viewer = ("built", mod.build(VERSION))
        cfg = {"version": VERSION, "host": socket.gethostname(), "home": os.path.expanduser("~"), "start": self.start_dir,
               "workdir": self.env.workdir, "places": self.env.places(), "platform": PLATFORM}
        tag = "<script>window.MX_SERVER = %s;</script>" % json.dumps(cfg, ensure_ascii=False).replace("</", "<\\/")
        return self._viewer[1].replace("<head>", "<head>" + tag, 1).encode("utf-8")

    def page(self):
        """the interface page (read again when the file changes)"""
        mt = os.path.getmtime(self.page_path)
        if self._page[0] != mt:
            with open(self.page_path, encoding="utf-8") as f:
                self._page = (mt, f.read().encode("utf-8"))
        return self._page[1]


def make_handler(app):
    class Handler(BaseHTTPRequestHandler):
        server_version = "mumsyn-gui"

        def log_message(self, fmt, *a):
            pass

        def send_json(self, obj, code=200):
            body = json.dumps(obj, ensure_ascii=False).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def fail(self, code, msg):
            self.send_json({"error": msg}, code)

        def host_ok(self):
            """the page must be asked for by its address on this computer (no DNS rebinding)"""
            if not app.loopback:
                return True
            host = (self.headers.get("Host") or "").strip().lower()
            host = host[1:host.index("]")] if host.startswith("[") and "]" in host else host.split(":")[0]
            return host in ("127.0.0.1", "localhost", "::1")

        def authorized(self, q):
            if not self.host_ok():
                return False
            cookies = dict(c.strip().split("=", 1) for c in (self.headers.get("Cookie") or "").split(";") if "=" in c)
            tok = self.headers.get("X-Token") or (q.get("token") or [None])[0] or cookies.get("mxg_token")
            return bool(tok) and secrets.compare_digest(tok, app.token)

        def body(self):
            n = int(self.headers.get("Content-Length") or 0)
            if n > 10 * 1024 * 1024:
                raise ValueError("请求太大")
            raw = self.rfile.read(n) if n else b"{}"
            return json.loads(raw.decode("utf-8") or "{}")

        def do_GET(self):
            u = urllib.parse.urlsplit(self.path)
            q = urllib.parse.parse_qs(u.query)
            m = re.match(r"^/files/([\w-]+)/([\w-]+)/_mxg/(info|seq)$", u.path)
            if m:                                       # sequences for the dot plot pages of a job
                if not self.host_ok():
                    return self.fail(403, "forbidden")
                return self.seq_request(m.group(1), m.group(2), m.group(3), q)
            m = re.match(r"^/files/([\w-]+)/([\w-]+)/(.+)$", u.path)
            if m:
                if not self.host_ok():
                    return self.fail(403, "forbidden")
                return self.send_file(m.group(1), m.group(2), urllib.parse.unquote(m.group(3)))
            if not self.authorized(q):
                return self.fail(403, "请从启动图形界面时打开的链接进入（含访问令牌）")
            try:
                if u.path in ("/", "/index.html", "/viewer", "/viewer/"):
                    body = app.viewer_page() if u.path.startswith("/viewer") else app.page()
                    self.send_response(200)
                    self.send_header("Content-Type", "text/html; charset=utf-8")
                    self.send_header("Cache-Control", "no-store")
                    self.send_header("Set-Cookie", "mxg_token=%s; Path=/; HttpOnly; SameSite=Strict" % app.token)
                    self.send_header("Content-Length", str(len(body)))
                    self.end_headers()
                    return self.wfile.write(body)
                if u.path == "/api/info":
                    return self.send_json(dict(app.env.info(), gpu_test=app.gpu_test.status()))
                if u.path == "/api/gpu_test":
                    return self.send_json(app.gpu_test.status())
                if u.path == "/api/ls":
                    return self.send_json(list_dir((q.get("path") or [""])[0], (q.get("hidden") or [""])[0] == "1"))
                if u.path == "/api/inspect":
                    return self.send_json(app.inspector.get((q.get("path") or [""])[0]))
                if u.path == "/api/inspect_aln":
                    return self.send_json(app.aln_inspector.get((q.get("path") or [""])[0]))
                if u.path == "/api/stat":
                    return self.send_json(stat_path((q.get("path") or [""])[0]))
                if u.path == "/api/raw":
                    return self.send_raw(q)
                if u.path == "/api/fasta":
                    path = norm_path((q.get("path") or [""])[0])
                    if not path or not os.path.isfile(path):
                        raise ValueError("文件不存在：%s" % display_path(path))
                    try:
                        names, lens = app.seqs.names(path)
                    except (EOFError, zlib.error) as e:
                        raise ValueError("无法读取 %s：%s" % (os.path.basename(path), e))
                    if not names:
                        raise ValueError("%s 中没有序列：不是 FASTA 文件" % os.path.basename(path))
                    return self.send_json({"path": path, "name": os.path.basename(path), "size": os.path.getsize(path),
                                           "names": names, "lens": lens})
                if u.path == "/api/seq":
                    return self.send_seq(q)
                if u.path == "/api/jobs":
                    with app.jobs.lock:
                        return self.send_json([app.jobs.public(j) for j in reversed(app.jobs.jobs)])
                m = re.match(r"^/api/jobs/([\w-]+)/synteny$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    return self.send_json(app.synteny.summary(j, (q.get("method") or [None])[0]))
                m = re.match(r"^/api/jobs/([\w-]+)/batch$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    return self.send_json(app.synteny.batch_status(j))
                m = re.match(r"^/api/jobs/([\w-]+)/blast$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    return self.send_json(app.blast.status(j))
                m = re.match(r"^/api/jobs/([\w-]+)(/log)?$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    if m.group(2):
                        off = int((q.get("offset") or ["0"])[0])
                        text, size = "", 0
                        try:
                            with open(j["log"], "rb") as f:
                                f.seek(0, 2)
                                size = f.tell()
                                if off > size:
                                    off = 0
                                f.seek(off)
                                text = f.read(min(size - off, 2 * 1024 * 1024)).decode("utf-8", "replace")
                                size = off + len(text.encode("utf-8"))
                        except OSError:
                            pass
                        return self.send_json({"text": text, "offset": size, "status": j["status"], "step": j["step"]})
                    return self.send_json(app.jobs.public(j, True))
                return self.fail(404, "not found")
            except (ValueError, OSError, KeyError) as e:
                return self.fail(400, str(e))

        def send_raw(self, q):
            """a file of this computer for the viewer: bytes off..off+len (gzip on the way when the file is text,
            for an SSH tunnel), or the whole file to look at (view=1: pages in a sandbox) or to save (dl=1)"""
            path = norm_path((q.get("path") or [""])[0])
            if not path or not os.path.isfile(path):
                raise ValueError("文件不存在：%s" % display_path(path))
            size, name = os.path.getsize(path), os.path.basename(path)
            view, dl = (q.get("view") or [""])[0] == "1", (q.get("dl") or [""])[0] == "1"
            off = int((q.get("off") or ["0"])[0])
            n = int((q.get("len") or [str(size)])[0])
            if off < 0 or n < 0:
                raise ValueError("参数错误")
            off = min(off, size)
            n = min(n, size - off)
            ext = os.path.splitext(name)[1].lower()
            gz = not view and not dl and n > 16384 and "gzip" in (self.headers.get("Accept-Encoding") or "") \
                and not is_compressed(path)
            f = open(path, "rb")
            try:
                f.seek(off)
                self.send_response(200)
                if view:
                    self.send_header("Content-Type", VIEW_TYPES.get(ext, "text/plain; charset=utf-8"))
                    if ext in (".html", ".htm", ".svg", ".xhtml"):
                        self.send_header("Content-Security-Policy", "sandbox allow-scripts allow-downloads allow-popups "
                                                                    "allow-popups-to-escape-sandbox allow-modals")
                else:
                    self.send_header("Content-Type", "application/octet-stream")
                if dl:
                    self.send_header("Content-Disposition", "attachment; filename*=UTF-8''%s" % urllib.parse.quote(name))
                self.send_header("Cache-Control", "no-store")
                self.send_header("X-Content-Type-Options", "nosniff")
                self.send_header("X-File-Size", str(size))
                if gz:                              # the end of the body is the end of the connection
                    self.send_header("Content-Encoding", "gzip")
                    self.send_header("Connection", "close")
                    self.close_connection = True
                    self.end_headers()
                    c, left = zlib.compressobj(1, zlib.DEFLATED, 31), n
                    while left > 0:
                        b = f.read(min(left, 1 << 20))
                        if not b:
                            break
                        left -= len(b)
                        self.wfile.write(c.compress(b))
                    self.wfile.write(c.flush())
                    return
                self.send_header("Content-Length", str(n))
                self.end_headers()
                left = n
                while left > 0:
                    b = f.read(min(left, 1 << 20))
                    if not b:
                        break
                    left -= len(b)
                    self.wfile.write(b)
            except (BrokenPipeError, ConnectionResetError):
                pass
            finally:
                f.close()

        def send_seq(self, q):
            """bases start..end of a sequence of a FASTA file (the viewer: extraction, base alignment)"""
            path = norm_path((q.get("path") or [""])[0])
            name = (q.get("name") or [""])[0]
            start, end = int((q.get("start") or ["0"])[0]), int((q.get("end") or ["0"])[0])
            if not path or not os.path.isfile(path):
                raise ValueError("文件不存在：%s" % display_path(path))
            if end - start + 1 > 200 * 1000 * 1000:
                raise ValueError("一次最多读取 200 Mb")
            try:
                body = app.seqs.fetch(path, name, start, end)
            except (EOFError, zlib.error) as e:
                raise ValueError("无法读取 %s：%s" % (os.path.basename(path), e))
            self.send_response(200)
            self.send_header("Content-Type", "text/plain; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def send_text(self, code, body, ctype="text/plain; charset=utf-8"):
            """answers to the dot plot pages: sandboxed (origin null), so open to any origin; the job key is
            in the address"""
            if isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("Access-Control-Allow-Origin", "*")
            self.end_headers()
            self.wfile.write(body)

        def seq_request(self, jid, key, what, q):
            j = app.jobs.get(jid)
            if not j or not j.get("key") or not secrets.compare_digest(key, j["key"]):
                return self.send_text(404, "没有这个任务")
            if what == "info":
                return self.send_text(200, json.dumps({"ok": True, "server": "mumsyn-gui", "version": VERSION,
                                                       "dotwin": True}), "application/json")
            try:
                path = os.path.realpath((q.get("path") or [""])[0])
                name = (q.get("name") or [""])[0]
                start, end = int((q.get("start") or ["0"])[0]), int((q.get("end") or ["0"])[0])
            except ValueError:
                return self.send_text(400, "参数错误")
            root = os.path.realpath(j["outdir"])
            allowed = set(os.path.realpath(p) for p in j.get("inputs") or [])
            if path not in allowed and not path.startswith(root + os.sep):
                return self.send_text(403, "这个任务没有使用这个文件：%s" % os.path.basename(path))
            if not os.path.isfile(path):
                return self.send_text(404, "文件不存在：%s" % display_path(path))
            if end - start + 1 > 200 * 1000 * 1000:
                return self.send_text(400, "一次最多读取 200 Mb")
            try:
                return self.send_text(200, app.seqs.fetch(path, name, start, end))
            except (ValueError, OSError, EOFError, zlib.error) as e:
                return self.send_text(400, str(e))

        def dotwin_request(self, jid, key):
            """the alignments of a window of a dot plot page of a job (the page holds only some of them)"""
            j = app.jobs.get(jid)
            if not j or not j.get("key") or not secrets.compare_digest(key, j["key"]):
                return self.send_text(404, "没有这个任务")
            try:
                b = self.body()
                root = os.path.realpath(j["outdir"])
                p = os.path.realpath(os.path.join(root, str(b.get("path") or "")))
                if not p.startswith(root + os.sep) or not p.endswith(".delta") or not os.path.isfile(p):
                    return self.send_text(404, "文件不存在：%s" % os.path.basename(p))
                rg = lambda k: [(str(x[0]), int(x[1]), int(x[2])) for x in (b.get(k) or [])][:100000]
                res = dot_source(app.env, p).query(rg("x"), rg("y"), bool(b.get("swap")), float(b.get("min_len") or 0),
                                                   float(b.get("min_idy") or 0))
                return self.send_text(200, json.dumps(res, separators=(",", ":")), "application/json")
            except (ValueError, TypeError, IndexError, OSError) as e:
                return self.send_text(400, str(e))

        def send_file(self, jid, key, rel):
            j = app.jobs.get(jid)
            if not j or not j.get("key") or not secrets.compare_digest(key, j["key"]):
                return self.fail(404, "没有这个任务")
            root = os.path.realpath(j["outdir"])
            p = os.path.realpath(os.path.join(root, rel))
            if not (p == root or p.startswith(root + os.sep)) or not os.path.isfile(p):
                return self.fail(404, "文件不存在")
            ctype = mimetypes.guess_type(p)[0] or "application/octet-stream"
            if p.endswith((".tsv", ".delta", ".txt", ".log", ".nwk", ".treefile")):
                ctype = "text/plain; charset=utf-8"
            size = os.path.getsize(p)
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(size))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            if p.endswith((".html", ".htm", ".svg", ".xhtml")):
                # result pages run in a sandbox: their scripts (dot plot viewer) can not use the interface
                self.send_header("Content-Security-Policy", "sandbox allow-scripts allow-downloads allow-popups "
                                                            "allow-popups-to-escape-sandbox allow-modals")
            self.end_headers()
            with open(p, "rb") as f:
                shutil.copyfileobj(f, self.wfile, 1 << 20)

        def upload(self, q):
            """a genome dropped on the page: copied to WORKDIR/genomes (the browser does not give its path)"""
            name = upload_name((q.get("name") or [""])[0])
            n = int(self.headers.get("Content-Length") or -1)
            size = int((q.get("size") or [n])[0])
            if n < 0:
                raise ValueError("缺少文件长度")
            d = os.path.join(app.env.workdir, "alignments" if (q.get("dir") or [""])[0] == "alignments" else "genomes")
            os.makedirs(d, exist_ok=True)
            dest = os.path.join(d, name)
            if (q.get("check") or [""])[0] == "1":        # body: the first bytes of the file
                head = self.rfile.read(n) if n else b""
                k = 1
                while os.path.exists(dest):
                    if os.path.isfile(dest) and os.path.getsize(dest) == size:
                        with open(dest, "rb") as f:
                            if f.read(len(head)) == head:
                                return self.send_json({"path": dest, "display": display_path(dest), "reused": True})
                    k += 1
                    stem, ext = split_ext(name)
                    dest = os.path.join(d, "%s_%d%s" % (stem, k, ext))
                return self.send_json({"path": None})
            stem, ext = split_ext(name)
            k = 1
            while os.path.exists(dest):
                k += 1
                dest = os.path.join(d, "%s_%d%s" % (stem, k, ext))
            part = dest + ".part"
            left = n
            try:
                with open(part, "wb") as f:
                    while left > 0:
                        chunk = self.rfile.read(min(left, 1 << 20))
                        if not chunk:
                            raise ValueError("文件传输中断")
                        f.write(chunk)
                        left -= len(chunk)
                os.replace(part, dest)
            except BaseException:
                try:
                    os.remove(part)
                except OSError:
                    pass
                raise
            return self.send_json({"path": dest, "display": display_path(dest), "reused": False})

        def do_POST(self):
            u = urllib.parse.urlsplit(self.path)
            q = urllib.parse.parse_qs(u.query)
            m = re.match(r"^/files/([\w-]+)/([\w-]+)/_mxg/dotwin$", u.path)
            if m:                                       # alignments of a window of a dot plot page of a job
                if not self.host_ok():
                    return self.fail(403, "forbidden")
                return self.dotwin_request(m.group(1), m.group(2))
            if not self.authorized(q):
                return self.fail(403, "访问令牌无效")
            try:
                if u.path == "/api/upload":
                    return self.upload(q)
                b = self.body()
                if u.path == "/api/run":
                    kind = b.get("kind")
                    if kind == "pair":
                        spec = build_pair(b, app.env)
                    elif kind == "multi":
                        spec = build_multi(b, app.env)
                    elif kind == "import":
                        spec = build_import(b, app.env)
                    else:
                        raise ValueError("未知的任务类型")
                    for t in ("nucmer", "mumsyn"):
                        if not app.env.tools.get(t):
                            raise ValueError("找不到 %s，请先安装 GenoAstra" % t)
                    if b.get("check"):
                        return self.send_json({"ok": True, "outdir": spec["outdir"],
                                               "outdir_display": display_path(spec["outdir"]),
                                               "commands": [" ".join(shlex.quote(a) for a in s["argv"]) +
                                                            (" > " + shlex.quote(s["stdout"]) if s.get("stdout") else "")
                                                            for s in spec["steps"]]})
                    j = app.jobs.submit(spec)
                    return self.send_json({"id": j["id"]})
                m = re.match(r"^/api/jobs/([\w-]+)/(project|links|extract|batch|batch_cancel)$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    return self.send_json(getattr(app.synteny, m.group(2))(j, b))
                m = re.match(r"^/api/jobs/([\w-]+)/blast(_cancel)?$", u.path)
                if m:
                    j = app.jobs.get(m.group(1))
                    if not j:
                        return self.fail(404, "没有这个任务")
                    return self.send_json(app.blast.cancel(j) if m.group(2) else app.blast.start(j, b))
                m = re.match(r"^/api/jobs/([\w-]+)/(cancel|remove|rerun)$", u.path)
                if m:
                    if m.group(2) == "rerun":
                        j = app.jobs.rerun(m.group(1))
                        return self.send_json({"ok": bool(j), "id": j and j["id"]})
                    ok = app.jobs.cancel(m.group(1)) if m.group(2) == "cancel" else app.jobs.remove(m.group(1))
                    return self.send_json({"ok": ok})
                if u.path == "/api/open":
                    p = norm_path(b.get("path"))
                    if not os.path.exists(p):
                        raise ValueError("不存在: %s" % display_path(p))
                    open_in_os(p)
                    return self.send_json({"ok": True})
                if u.path == "/api/settings":
                    d = app.settings.data
                    if "workdir" in b:
                        w = norm_path(b["workdir"]) if b["workdir"] else None
                        if w:
                            os.makedirs(w, exist_ok=True)
                        d["workdir"] = w
                        app.env.workdir = w or app.env.default_workdir
                    if "path_extra" in b:
                        d["path_extra"] = [x.strip() for x in b["path_extra"] if x and x.strip()]
                        app.env.find_ext()
                    app.settings.save()
                    return self.send_json(dict(app.env.info(), gpu_test=app.gpu_test.status()))
                if u.path == "/api/gpu_test":
                    return self.send_json(app.gpu_test.start(bool(b.get("emulate"))))
                if u.path == "/api/quit":
                    self.send_json({"ok": True})
                    threading.Thread(target=app.server.shutdown, daemon=True).start()
                    return
                if u.path == "/api/mkdir":
                    p = norm_path(b.get("path"))
                    os.makedirs(p, exist_ok=True)
                    return self.send_json({"ok": True, "path": p})
                return self.fail(404, "not found")
            except (ValueError, RuntimeError, OSError, KeyError, TypeError, AttributeError) as e:
                return self.fail(400, str(e))
    return Handler


def main(argv=None):
    for st in (sys.stdout, sys.stderr):         # a character the window cannot show never stops the interface
        try:
            st.reconfigure(errors="replace")
        except (AttributeError, ValueError, OSError):
            pass
    ap = argparse.ArgumentParser(prog="mumsyn-gui", description=__doc__.split("\n\n")[0])
    ap.add_argument("--port", type=int, default=8765, help="port of the local web server (default 8765, or the next free one)")
    ap.add_argument("--host", default="127.0.0.1", help="address (default 127.0.0.1: this computer only)")
    ap.add_argument("--no-browser", action="store_true", help="do not open the browser")
    ap.add_argument("--workdir", help="default folder of the results (default: Documents/GenoAstra, or ~/GenoAstra)")
    ap.add_argument("--token", help=argparse.SUPPRESS)
    ap.add_argument("--state-dir", default="~/.genoastra-gui", help="jobs and logs (default ~/.genoastra-gui)")
    ap.add_argument("--login-env", action="store_true",
                    help="use the environment of a login shell (bash -lic) for the programs (Windows launcher)")
    ap.add_argument("--log", help="log of the starts (default STATE_DIR/launch.log)")
    ap.add_argument("--version", action="version", version="mumsyn-gui (GenoAstra %s)" % VERSION)
    ap.add_argument("--check", action="store_true",
                    help="check that the interface can start (tools, GPU, folders), without starting it")
    ap.add_argument("--server", action="store_true",
                    help="on a server reached with ssh: no browser there; shows the ssh command that brings the "
                         "interface to the browser of your computer")
    ap.add_argument("--background", action="store_true",
                    help="with --server: keep running after you log out (log: STATE_DIR/server.log)")
    ap.add_argument("--stop", action="store_true", help="stop the interface (the one running in the background)")
    ap.add_argument("files", nargs="*", metavar="FILE",
                    help="alignment files (delta, PAF, SAM, BAM, BLAST tabular), FASTA files or a folder to open in "
                         "the viewer (查看结果)")
    args = ap.parse_args(argv)
    if PLATFORM == "windows":
        raise SystemExit("mumsyn-gui: on Windows, start GenoAstra (it runs the interface inside WSL2)")
    state = os.path.expanduser(args.state_dir)
    LAUNCH_LOG[0] = os.path.expanduser(args.log) if args.log else os.path.join(state, "launch.log")
    if args.background:
        args.server = True
    if args.server:
        args.no_browser = True
    files = []
    for f in args.files:
        path = os.path.abspath(os.path.expanduser(f))
        if not os.path.exists(path):
            return start_failed("文件不存在：%s" % f)
        files.append(path)
    args.files = files
    try:
        if args.stop:
            return stop_running(state)
        if args.background and not os.environ.get("MUMSYN_GUI_CHILD"):
            return start_background(args, list(sys.argv[1:] if argv is None else argv), state)
        return serve(args, state)
    except KeyboardInterrupt:
        return 0
    except StartError as e:
        return start_failed(str(e))
    except SystemExit as e:
        if isinstance(e.code, str):
            return start_failed(re.sub(r"^mumsyn-gui: ", "", e.code))
        raise
    except Exception as e:
        return start_failed("%s: %s" % (type(e).__name__, e), traceback.format_exc())


def start_failed(msg, details=None):
    say("", True)
    say("GenoAstra 图形界面无法启动：%s" % msg, True)
    if details:
        say(details.rstrip(), True)
    if LAUNCH_LOG[0]:
        say("（启动记录：%s）" % (display_path(LAUNCH_LOG[0]) if os.path.isabs(LAUNCH_LOG[0]) else LAUNCH_LOG[0]), True)
    return 1


def private_dir(path):
    """the state folder: for this user only (the access token, the keys of the jobs, logs), also on a server
    shared with other users"""
    os.makedirs(path, mode=0o700, exist_ok=True)
    try:
        st = os.stat(path)
        if st.st_uid == os.getuid() and st.st_mode & 0o077:
            os.chmod(path, 0o700)
    except (OSError, AttributeError):
        pass


def read_json(path):
    try:
        with open(path) as f:
            d = json.load(f)
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def lock_state(state):
    """the lock of the state folder (one interface per user): the open file, or None when another program holds
    it"""
    lock = open(os.path.join(state, "server.lock"), "a+")
    try:
        import fcntl
    except ImportError:
        return lock
    try:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        return lock
    except OSError:
        lock.close()
        return None


def lock_holder(path):
    """the process holding the flock of path (/proc/locks), or None"""
    try:
        st = os.stat(path)
        key = "%02x:%02x:%d" % (os.major(st.st_dev), os.minor(st.st_dev), st.st_ino)
        with open("/proc/locks") as f:
            for line in f:
                parts = line.split()                # 1: FLOCK  ADVISORY  WRITE 1234 00:2f:5678 0 EOF
                if len(parts) >= 6 and parts[1] == "FLOCK" and parts[5] == key and parts[4].isdigit():
                    return int(parts[4])
    except (OSError, ValueError):
        pass
    return None


def is_gui(pid):
    try:
        with open("/proc/%d/cmdline" % pid, "rb") as f:
            return b"mumsyn-gui" in f.read()
    except (OSError, TypeError, ValueError):
        return False


def stop_stale(pid, wait=8):
    """stop an interface of this user that holds the lock but does not answer"""
    if not is_gui(pid):
        return False
    for sig, secs in ((signal.SIGTERM, wait), (signal.SIGKILL, 3)):
        try:
            os.kill(pid, sig)
        except OSError:
            return True
        end = time.time() + secs
        while time.time() < end:
            if not os.path.exists("/proc/%d" % pid):
                return True
            time.sleep(0.2)
    return not os.path.exists("/proc/%d" % pid)


def open_when_ready(url):
    """open the browser once Windows reaches the interface (WSL 2 starts forwarding a new port after a moment)"""
    ok = None
    end = time.time() + 15
    while PLATFORM == "wsl" and time.time() < end:
        ok = windows_reach(url)
        if ok is not False:
            break
        time.sleep(0.5)
    if ok is None:
        time.sleep(0.6)
    if open_browser(url):
        launch_log("browser opened")
    else:
        say("无法自动打开浏览器：请把上面的链接复制到浏览器的地址栏中打开。")
    if ok is False:
        say("注意：Windows 上的浏览器可能连接不到 GenoAstra（%s）。如果浏览器显示“无法访问此网站”：\n"
            "  · 端口 %s 可能被 Windows 上的其他程序占用：关闭这个窗口，过一会儿再打开 GenoAstra；\n"
            "  · 在 %%USERPROFILE%%\\.wslconfig 的 [wsl2] 下写入 localhostForwarding=true（或 networkingMode=mirrored），"
            "在 PowerShell 中运行 wsl --shutdown，然后重新打开 GenoAstra。"
            % (url.split("?")[0], urllib.parse.urlsplit(url).port))


def other_interface(args, state):
    """another interface holds the lock of the state folder. It answers: open it in the browser (-> None). It is
    starting (a second double click): wait for it. It does not answer: stop it and take its place (-> the lock)"""
    lockfile, jsonfile = os.path.join(state, "server.lock"), os.path.join(state, "server.json")
    end = time.time() + float(os.environ.get("MUMSYN_GUI_WAIT") or 150)   # the start of an interface: GPU, tools
    said, info, holder = False, {}, None
    while True:
        lock = lock_state(state)
        if lock is not None:
            return lock                             # the other one has just ended
        holder = lock_holder(lockfile)
        try:
            with open(jsonfile) as f:
                info = json.load(f)
            age = time.time() - os.path.getmtime(jsonfile)
        except (OSError, ValueError):
            info, age = {}, 0
        url = info.get("url") if isinstance(info, dict) else None
        if url and server_alive(url):
            if args.server:
                say("GenoAstra 图形界面已经在运行（进程 %s）。" % info.get("pid"))
                server_help(url, args)
                return None
            say("GenoAstra 图形界面已经在运行：%s" % url)
            target = viewer_url(url, args.files) if args.files else url
            if args.files:
                say("查看结果：%s" % target)
            if not args.no_browser:
                if open_browser(target):
                    say("已在浏览器中打开。")
                else:
                    say("无法自动打开浏览器：请把上面的链接复制到浏览器的地址栏中打开。")
            return None
        # server.json written by the process holding the lock, some time ago, and no answer: it hangs
        pid = info.get("pid") if isinstance(info, dict) else None
        if url and age > 20 and pid and (holder == pid or (holder is None and is_gui(pid))):
            break
        if time.time() > end:
            break
        if not said:
            say("另一个 GenoAstra 图形界面正在启动，等待它……")
            said = True
        time.sleep(1)
    say("上次启动的 GenoAstra 没有响应，正在关闭它……")
    launch_log("no answer from the interface holding the lock: holder %s, %s" % (holder, info))
    stop_stale(holder or (info.get("pid") if isinstance(info, dict) else None))
    end = time.time() + 10
    while time.time() < end:
        lock = lock_state(state)
        if lock is not None:
            return lock
        time.sleep(0.5)
    raise StartError("另一个 GenoAstra 图形界面占用着 %s，无法关闭它。请在 Windows 的 PowerShell 中运行 "
                     "wsl --shutdown（重新启动 WSL），然后再打开 GenoAstra。" % state)


def viewer_url(url, files, netloc=None):
    """the viewer of the interface at url, opening files (folders: the folder shown)"""
    u = urllib.parse.urlsplit(url)
    params = [("token", (urllib.parse.parse_qs(u.query).get("token") or [""])[0])]
    params += [("dir" if os.path.isdir(f) else "open", f) for f in files]
    return urllib.parse.urlunsplit((u.scheme, netloc or u.netloc, "/viewer",
                                    urllib.parse.urlencode(params, safe="/", quote_via=urllib.parse.quote), ""))


def ssh_target():
    """user@address of this server as the ssh client of this session reached it (or its name)"""
    user = os.environ.get("USER") or os.environ.get("LOGNAME") or "user"
    sc = (os.environ.get("SSH_CONNECTION") or "").split()
    host = sc[2] if len(sc) == 4 else ""
    if not host or host.startswith("127.") or host == "::1":
        host = socket.getfqdn()
        if not host or host.startswith("localhost"):
            host = socket.gethostname()
    return "%s@%s" % (user, host)


def lan_addresses():
    """addresses of this computer in its networks (--host 0.0.0.0)"""
    res = []
    try:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        s.connect(("10.255.255.255", 1))            # no packet: the address of the default route
        res.append(s.getsockname()[0])
        s.close()
    except OSError:
        pass
    try:
        for a in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            if not a[4][0].startswith("127.") and a[4][0] not in res:
                res.append(a[4][0])
    except OSError:
        pass
    return res or [socket.getfqdn()]


def server_help(url, args):
    """how to reach the interface of this server from the user's computer: an ssh tunnel to its port (or the
    address in the network with --host 0.0.0.0)"""
    u = urllib.parse.urlsplit(url)
    port, files = u.port, args.files

    def links(netloc):
        say("    %s" % urllib.parse.urlunsplit((u.scheme, netloc, "/", u.query, "")))
        say("    查看结果：%s" % viewer_url(url, files, netloc))
    if args.host in ("127.0.0.1", "localhost", "::1"):
        say("")
        say("在你自己的电脑上打开一个终端（Windows：PowerShell；macOS、Linux：终端），运行下面的命令，并让它一直运行：")
        say("")
        say("    ssh -N -L %d:127.0.0.1:%d %s" % (port, port, ssh_target()))
        say("")
        say("然后在电脑的浏览器中打开：")
        say("")
        links("localhost:%d" % port)
        say("")
        say("（%s 是这台服务器的地址：如果你平时用别的名字、端口或跳板机登录它，按平时的 ssh 写法改，例如 "
            "ssh -N -L %d:127.0.0.1:%d -p 2222 user@login.example.org。电脑上的 %d 端口被占用时，把第一个 %d 换成别的"
            "数字，浏览器地址中的端口也一样。）" % (ssh_target(), port, port, port, port))
    else:
        say("")
        say("在同一网络中的电脑上用浏览器打开：")
        for a in lan_addresses():
            say("")
            links("%s:%d" % (a, port))
        say("")
        say("注意：这个连接不加密，同一网络中的其他人可能看到访问令牌（token）。在不受信任的网络中，请不加 --host 启动，"
            "通过 ssh 连接。")


def start_background(args, argv, state):
    """mumsyn-gui --server --background: the interface in a process of its own, in a new session (it goes on
    when the user logs out); this one waits until it answers, shows how to reach it and ends"""
    private_dir(state)
    jsonfile = os.path.join(state, "server.json")
    info = read_json(jsonfile)
    if info.get("url") and server_alive(info["url"]):
        say("GenoAstra 图形界面已经在运行（进程 %s）。" % info.get("pid"))
        server_help(info["url"], args)
        return 0
    child = [a for a in argv if a != "--background"]
    if "--server" not in child:
        child.insert(0, "--server")
    logf = os.path.join(state, "server.log")
    fd = os.open(logf, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    try:
        p = subprocess.Popen([sys.executable, os.path.realpath(__file__)] + child, stdin=subprocess.DEVNULL,
                             stdout=fd, stderr=subprocess.STDOUT, start_new_session=True, close_fds=True,
                             env=dict(os.environ, MUMSYN_GUI_CHILD="1"))
    finally:
        os.close(fd)
    say("正在后台启动 GenoAstra 图形界面……")
    end = time.time() + float(os.environ.get("MUMSYN_GUI_WAIT") or 150)
    while time.time() < end:
        rc = p.poll()
        info = read_json(jsonfile)
        if info.get("url") and (info.get("pid") == p.pid or rc == 0) and server_alive(info["url"]):
            say("GenoAstra 图形界面在后台运行（进程 %s，日志 %s）。" % (info.get("pid"), display_path(logf)))
            server_help(info["url"], args)
            say("")
            say("（退出登录后它也继续运行；停止它：mumsyn-gui --stop）")
            return 0
        if rc is not None and rc != 0:
            break
        time.sleep(0.4)
    tail = ""
    try:
        with open(logf, encoding="utf-8", errors="replace") as f:
            tail = "".join(f.readlines()[-12:])
    except OSError:
        pass
    if p.poll() is None:
        stop_stale(p.pid)
    return start_failed("后台的图形界面没有启动（日志 %s）" % display_path(logf), TOKEN_RE.sub(r"\1…", tail))


def stop_running(state):
    """mumsyn-gui --stop: the interface of this user ends (its running jobs too)"""
    info = read_json(os.path.join(state, "server.json"))
    holder = lock_holder(os.path.join(state, "server.lock"))
    pid = info.get("pid") if is_gui(info.get("pid")) else holder if is_gui(holder) else None
    if not pid:
        say("没有正在运行的 GenoAstra 图形界面。")
        return 0
    say("正在停止 GenoAstra 图形界面（进程 %d）……" % pid)
    if stop_stale(pid, wait=20):
        say("已停止。")
        return 0
    say("无法停止进程 %d。" % pid, True)
    return 1


def serve(args, state):
    say("正在启动 GenoAstra %s 图形界面……" % VERSION)
    launch_log("platform %s, python %s, user %s, argv %s" % (PLATFORM, sys.version.split()[0],
                                                              os.environ.get("USER") or os.getuid(), sys.argv[1:]))
    try:
        private_dir(state)
    except OSError as e:
        raise StartError("无法创建文件夹 %s（%s）" % (state, e.strerror or e))
    if args.check:              # the installer: everything the start does, without the web server
        if args.login_env:
            env, err = login_env()
            if env is not None:
                apply_login_env(env)
        app = App(args)
        e = app.env
        names = [d.get("name") or "?" for d in e.gpu.get("devices") or []]
        gpu = ("CUDA" + ("（%s）" % "、".join(names) if names else "")) if e.cuda else "只使用 CPU"
        say("检查通过：GenoAstra 图形界面可以启动（比对引擎：%s；GPU：%s；结果文件夹：%s）" % (
            " ".join(e.engines), gpu, display_path(e.workdir)))
        return 0
    # one interface per user (state folder): a second start opens the running one
    lock = lock_state(state)
    if lock is None:
        lock = other_interface(args, state)
        if lock is None:
            return 0
    if args.login_env:
        env, err = login_env()
        if env is None:
            launch_log("login environment not used: %s" % err)
        else:
            launch_log("login environment: %d variables" % apply_login_env(env))
    app = App(args)
    srv = None
    for port in range(args.port, args.port + 20):
        try:
            srv = ThreadingHTTPServer((args.host, port), make_handler(app))
            break
        except OSError:
            continue
    if srv is None:
        raise StartError("端口 %d 到 %d 都被占用了：关闭其他程序，或用 --port 指定别的端口" % (args.port, args.port + 19))
    srv.daemon_threads = True
    app.port, app.server = srv.server_address[1], srv

    def on_signal(sig, frame):                  # window closed (SIGHUP), kill: stop cleanly
        threading.Thread(target=srv.shutdown, daemon=True).start()
    for sg in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sg, on_signal)
    url = "http://%s:%d/?token=%s" % ("127.0.0.1" if args.host in ("127.0.0.1", "0.0.0.0") else args.host, app.port,
                                     app.token)
    info = os.path.join(state, "server.json")
    fd = os.open(info + ".tmp", os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        json.dump({"url": url, "pid": os.getpid(), "port": app.port}, f)
    os.replace(info + ".tmp", info)
    if args.server:
        say("GenoAstra %s 图形界面已在 %s 上启动（端口 %d）。" % (VERSION, socket.gethostname(), app.port))
        server_help(url, args)
        if not os.environ.get("MUMSYN_GUI_CHILD"):
            say("（按 Ctrl+C 退出。退出登录后也要它继续运行：mumsyn-gui --server --background）")
    else:
        target = viewer_url(url, args.files) if args.files else url
        say("GenoAstra 图形界面已启动：%s" % url)
        if args.files:
            say("查看结果：%s" % target)
        say("（浏览器会自动打开上面的链接；使用时请保持这个窗口打开，关闭它或按 Ctrl+C 退出）")
        if not args.no_browser:
            threading.Thread(target=open_when_ready, args=(target,), daemon=True).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()
        app.jobs.stop_all()
        try:
            os.remove(info)
        except OSError:
            pass
        say("\nGenoAstra 图形界面已退出")
        lock.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
