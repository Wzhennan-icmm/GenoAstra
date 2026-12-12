#!/usr/bin/env python3
"""Test of the start of the graphical interface under WSL (the Windows shortcut GenoAstra), on Linux.

mumsyn-gui runs as under WSL (MUMSYN_GUI_PLATFORM=wsl) with fake Windows programs (cmd.exe, explorer.exe,
powershell.exe, curl.exe) that record how they are called:

  * the Windows folders read whatever the code page of Windows and the characters of the names (a Chinese user
    name, OneDrive\\桌面): PowerShell answers in Base64; the answer of an older PowerShell in GBK, and no PowerShell
    at all, no longer stop the start (before: UnicodeDecodeError, the window of GenoAstra closed at once);
  * the environment of the login shell of the user (--login-env): a ~/.bashrc writing text, hanging or failing
    does not stop the start;
  * the start: the browser of Windows opened once Windows reaches the interface (curl.exe), and waited for; a
    second start opens the running interface; a start while another one is starting waits for it; an interface
    holding the lock without answering is stopped and replaced; a program that is not GenoAstra holding the lock:
    a message (wsl --shutdown); Windows not reaching the interface: a message;
  * the errors of a start explained in Chinese, in the window and in the log (--log); --check (the installer).

    wsl_launch_test.py BUILD_DIR WORK_DIR
"""
import base64
import fcntl
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
import urllib.request

B, W = [os.path.abspath(x) for x in sys.argv[1:3]]
GUI = os.path.join(B, "mumsyn-gui")
shutil.rmtree(W, ignore_errors=True)
os.makedirs(W)
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    sys.stdout.flush()
    if not cond:
        fails += 1


# ---------------------------------------------------------------- fake Windows programs
FW = os.path.join(W, "fakewin")
os.makedirs(FW)
with open(os.path.join(FW, "fakewin.py"), "w", encoding="utf-8") as f:
    f.write(r'''#!/usr/bin/env python3
import base64, os, sys, urllib.request
name = os.path.basename(sys.argv[0])
with open(os.environ["FAKEWIN_LOG"], "a", encoding="utf-8") as f:
    f.write("%s\t%s\n" % (name, "\t".join(sys.argv[1:])))
home = os.environ.get("FAKEWIN_HOME", "C:\\Users\\张三")
paths = [home, home + "\\OneDrive\\文档", home + "\\OneDrive\\桌面", home + "\\Downloads"]
if name == "powershell.exe":
    mode = os.environ.get("FAKEWIN_PS", "base64")
    if mode == "fail":
        sys.exit(1)
    for p in paths:
        if mode == "raw":               # an answer in the code page of Chinese Windows (GBK)
            sys.stdout.buffer.write((p + "\r\n").encode("gbk"))
        else:
            sys.stdout.write(base64.b64encode(p.encode("utf-8")).decode() + "\r\n")
elif name == "cmd.exe":
    if os.environ.get("FAKEWIN_CMD") == "fail":
        sys.exit(1)
    if "/u" in sys.argv:                # cmd /u /c echo %USERPROFILE%: UTF-16
        sys.stdout.buffer.write((home + "\r\n").encode("utf-16-le"))
elif name == "curl.exe":
    if os.environ.get("FAKEWIN_CURL") == "fail":
        sys.stdout.write("000")
        sys.exit(7)
    try:
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(sys.argv[-1], timeout=5) as r:
            sys.stdout.write(str(r.status))
    except Exception:
        sys.stdout.write("000")
        sys.exit(7)
''')
os.chmod(os.path.join(FW, "fakewin.py"), 0o755)
for n in ("cmd.exe", "explorer.exe", "powershell.exe", "curl.exe"):
    os.symlink("fakewin.py", os.path.join(FW, n))


def free_port():
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    p = s.getsockname()[1]
    s.close()
    return p


def new_home(name, bashrc=None):
    """a home folder; ~/.profile like the one of Ubuntu: a login shell of bash reads ~/.bashrc through it"""
    h = os.path.join(W, name)
    os.makedirs(h)
    with open(os.path.join(h, ".profile"), "w") as f:
        f.write('if [ -n "$BASH_VERSION" ]; then\n    if [ -f "$HOME/.bashrc" ]; then\n        . "$HOME/.bashrc"\n    fi\nfi\n')
    if bashrc is not None:
        with open(os.path.join(h, ".bashrc"), "w") as f:
            f.write(bashrc)
    return h


def genv(home, **kw):
    e = dict(os.environ, HOME=home, MUMSYN_GUI_PLATFORM="wsl", PATH=FW + ":/usr/bin:/bin", FAKEWIN_LOG=os.path.join(home, "fakewin.log"))
    for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "no_proxy", "NO_PROXY", "BASH_ENV", "ENV"):
        e.pop(k, None)
    e.update(kw)
    return e


def calls(home):
    try:
        return [l.rstrip("\n").split("\t") for l in open(os.path.join(home, "fakewin.log"), encoding="utf-8")]
    except OSError:
        return []


class Run(object):
    """mumsyn-gui in the background; its output collected"""

    def __init__(self, args, env):
        self.p = subprocess.Popen([GUI] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        self.out = []
        self.t = threading.Thread(target=self.read, daemon=True)
        self.t.start()

    def read(self):
        for l in iter(self.p.stdout.readline, b""):
            self.out.append(l.decode("utf-8", "replace"))

    def text(self):
        return "".join(self.out)

    def wait_for(self, s, secs=60):
        end = time.time() + secs
        while time.time() < end:
            if s in self.text():
                return True
            if self.p.poll() is not None:
                time.sleep(0.2)
                return s in self.text()
            time.sleep(0.1)
        return False

    def finish(self, secs=60):
        try:
            rc = self.p.wait(secs)
        except subprocess.TimeoutExpired:
            self.stop()
            rc = None
        self.t.join(5)
        return rc

    def stop(self):
        if self.p.poll() is None:
            try:
                os.killpg(self.p.pid, signal.SIGTERM)
            except OSError:
                pass
            try:
                self.p.wait(20)
            except subprocess.TimeoutExpired:
                os.killpg(self.p.pid, signal.SIGKILL)
                self.p.wait()
        self.t.join(5)
        return self.p.returncode


def url_of(text):
    for l in text.splitlines():
        if "http://127.0.0.1:" in l:
            return l[l.index("http://"):].strip()
    return None


def get(url):
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    with opener.open(url, timeout=10) as r:
        return r.status, r.read()


# ---------------------------------------------------------------- 1. the functions, in this process
os.environ["MUMSYN_GUI_PLATFORM"] = "wsl"
import importlib.machinery                                        # noqa: E402
import importlib.util                                             # noqa: E402
spec = importlib.util.spec_from_loader("mumsyn_gui_mod", importlib.machinery.SourceFileLoader("mumsyn_gui_mod", GUI))
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)
check(G.PLATFORM == "wsl", "mumsyn-gui loaded as under WSL (MUMSYN_GUI_PLATFORM=wsl)")
c_drive = os.path.join(W, "c")
for d in ("Users/张三/OneDrive/文档", "Users/张三/OneDrive/桌面", "Users/张三/Downloads", "Users/张三/Documents"):
    os.makedirs(os.path.join(c_drive, d))
real_w2p = G.win_to_posix
G.win_to_posix = lambda p: c_drive + "/" + p[3:].replace("\\", "/") if p[:3].upper() == "C:\\" else real_w2p(p)
h0 = new_home("h-functions")
saved = dict(os.environ)
os.environ.update(PATH=FW + ":/usr/bin:/bin", FAKEWIN_LOG=os.path.join(h0, "fakewin.log"))
try:
    os.environ["FAKEWIN_PS"] = "base64"
    r = G.windows_folders()
    u = os.path.join(c_drive, "Users", "张三")
    check(r == {"home": u, "Documents": u + "/OneDrive/文档", "Desktop": u + "/OneDrive/桌面", "Downloads": u + "/Downloads"},
          "Windows folders with Chinese names (user 张三, OneDrive\\文档, OneDrive\\桌面) read from PowerShell (Base64 of UTF-8)")
    ps = [c for c in calls(h0) if c[0] == "powershell.exe"]
    check(ps and "ToBase64String" in ps[-1][-1] and '"' not in ps[-1][-1], "the PowerShell command: Base64 answer, no double quotes")
    os.environ["FAKEWIN_PS"] = "raw"
    try:
        r = G.windows_folders()
        ok = r.get("home") == u and r.get("Documents") == u + "/Documents"
    except Exception as e:
        ok, r = False, e
    check(ok, "an answer in GBK (the old command; the start crashed with UnicodeDecodeError): no error, the user folder from "
              "cmd /u (UTF-16), the others under it (%s)" % (r,))
    os.environ.update(FAKEWIN_PS="fail", FAKEWIN_CMD="fail")
    try:
        r = G.windows_folders()
        ok = r == {}
    except Exception as e:
        ok, r = False, e
    check(ok, "no PowerShell and no cmd.exe: no Windows folders, no error")
    os.environ.pop("FAKEWIN_CMD")
    gbk = os.path.join(W, "gbk-tool")
    with open(gbk, "wb") as f:
        f.write(b"#!/bin/sh\nprintf '\\325\\305\\310\\375 ok'\n")
    os.chmod(gbk, 0o755)
    try:
        rc, out = G.run_quiet([gbk])
        ok = rc == 0 and out.endswith(" ok")
    except Exception as e:
        ok = False
    check(ok, "run_quiet: the output of a Windows program in GBK never stops the interface")
    # open_browser: waited for; explorer.exe when cmd.exe fails
    os.environ["FAKEWIN_CMD"] = "fail"
    t0 = len(calls(h0))
    ok = G.open_browser("http://127.0.0.1:1/?token=a&b")
    cs = [c[0] for c in calls(h0)[t0:]]
    check(ok and cs == ["cmd.exe", "explorer.exe"], "open_browser: cmd.exe start, then explorer.exe (%s)" % cs)
    os.environ.pop("FAKEWIN_CMD")
    t0 = len(calls(h0))
    ok = G.open_browser("http://127.0.0.1:1/?token=a&b")
    c = calls(h0)[t0:]
    check(ok and c == [["cmd.exe", "/c", "start", "", "http://127.0.0.1:1/?token=a^&b"]],
          "open_browser: cmd.exe /c start \"\" URL (& escaped for cmd)")
    os.environ["PATH"] = "/usr/bin:/bin"
    saved_win = dict(G.WIN_EXE)
    G.WIN_EXE.clear()
    check(G.open_browser("http://127.0.0.1:1/") is False and G.windows_reach("http://127.0.0.1:1/") is None,
          "no Windows programs (WSL interop off): open_browser says so (the link is shown instead), the reach is not known")
    G.WIN_EXE.update(saved_win)
    os.environ["PATH"] = FW + ":/usr/bin:/bin"
    # the login environment
    lh = new_home("h-login", 'echo "Welcome to the shell"\nexport PATH="$HOME/tools:$PATH"\nexport MX_FROM_BASHRC="a b=c"\n')
    os.environ["HOME"] = lh
    env, err = G.login_env(timeout=20)
    check(env is not None and env.get("PATH", "").startswith(lh + "/tools:") and env.get("MX_FROM_BASHRC") == "a b=c",
          "login environment (bash -lic): PATH and the variables of ~/.bashrc, whatever it writes (%s)" % err)
    before = os.environ["PATH"]
    n = G.apply_login_env(env)
    p = os.environ["PATH"].split(":")
    check(n >= 2 and p[0] == lh + "/tools" and all(d in p for d in before.split(":")) and os.environ.get("MX_FROM_BASHRC") == "a b=c" and
          os.environ.get("PWD") == saved.get("PWD") and "SHLVL" not in env or os.environ.get("SHLVL") == saved.get("SHLVL"),
          "applied: PATH of the login shell first, the other folders kept; PWD, SHLVL... not taken")
    os.environ["PATH"] = before
    os.environ.pop("MX_FROM_BASHRC", None)
    sh = new_home("h-hang", "sleep 60\n")
    os.environ["HOME"] = sh
    t = time.time()
    env, err = G.login_env(timeout=2)
    dt = time.time() - t
    left = subprocess.run(["pgrep", "-f", "sleep 60"], stdout=subprocess.PIPE).stdout.strip()
    check(env is None and "no answer" in (err or "") and dt < 8 and not left, "a ~/.bashrc that hangs: given up after the time limit, "
                                                                                "nothing left running (%.1f s)" % dt)
    fh = new_home("h-exit", "exit 3\n")
    os.environ["HOME"] = fh
    env, err = G.login_env(timeout=10)
    check(env is None and err, "a ~/.bashrc that exits: no login environment (%s)" % err)
finally:
    os.environ.clear()
    os.environ.update(saved)
    G.win_to_posix = real_w2p

# ---------------------------------------------------------------- 2. the start, as the Windows launcher does it
h1 = new_home("h-start", 'export PATH="$HOME/tools:$PATH"\necho "bashrc says hello"\n')
os.makedirs(os.path.join(h1, "tools"))
with open(os.path.join(h1, "tools", "mafft"), "w") as f:
    f.write("#!/bin/sh\necho mafft\n")
os.chmod(os.path.join(h1, "tools", "mafft"), 0o755)
port = free_port()
log1 = os.path.join(h1, "launch.log")
e1 = genv(h1)
r1 = Run(["--port", str(port), "--login-env", "--log", log1], e1)
ok = r1.wait_for("图形界面已启动", 90)
url = url_of(r1.text()) if ok else None
check(ok and url and r1.text().startswith("正在启动 GenoAstra"), "start: a first message at once, then the link of the interface")
time.sleep(3)
cs = calls(h1)
names = [c[0] for c in cs]
check("curl.exe" in names and "cmd.exe" in names and names.index("curl.exe") < len(names) - 1 - names[::-1].index("cmd.exe") and
      cs[-1] == ["cmd.exe", "/c", "start", "", url], "the browser of Windows opened (cmd.exe start) once Windows reaches the interface (curl.exe)")
st, body = get(url)
info = json.loads(get(url.replace("/?", "/api/info?"))[1])
check(st == 200 and b"GenoAstra" in body and info.get("platform") == "wsl", "the interface answers (platform wsl)")
check((info.get("ext") or {}).get("mafft") == os.path.join(h1, "tools", "mafft"),
      "the programs of the login shell (~/.bashrc: ~/tools) found by the interface (--login-env)")
# a second start: the running one opened
r2 = Run(["--port", str(port), "--login-env", "--log", log1], e1)
rc2 = r2.finish(60)
cs2 = calls(h1)
check(rc2 == 0 and "已经在运行" in r2.text() and "已在浏览器中打开" in r2.text() and cs2[-1] == ["cmd.exe", "/c", "start", "", url],
      "a second start: the running interface opened in the browser, exit code 0")
rc1 = r1.stop()
lg = open(log1, encoding="utf-8").read()
check(rc1 == 0 and "已退出" in r1.text() and not os.path.exists(os.path.join(h1, ".genoastra-gui", "server.json")) and
      "mumsyn-gui: 正在启动" in lg and "browser opened" in lg and "login environment:" in lg and "已经在运行" in lg,
      "stopped cleanly (window closed); the starts in the log (--log)")

# ---------------------------------------------------------------- 3. another interface holds the lock
HOLDER = r'''#!/usr/bin/env python3
# holds the lock of the state folder like a starting (WAIT seconds, then it answers), hanging or foreign program
import fcntl, http.server, json, os, sys, threading, time
state, mode, port = sys.argv[1], sys.argv[2], int(sys.argv[3])
os.makedirs(state, exist_ok=True)
lock = open(os.path.join(state, "server.lock"), "a+")
fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
open(os.path.join(state, "holding"), "w").close()
url = "http://127.0.0.1:%d/?token=t" % port
if mode == "starting":
    time.sleep(3)
    class H(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200); self.end_headers(); self.wfile.write(b"GenoAstra")
        def log_message(self, *a):
            pass
    srv = http.server.HTTPServer(("127.0.0.1", port), H)
    json.dump({"url": url, "pid": os.getpid(), "port": port}, open(os.path.join(state, "server.json"), "w"))
    srv.serve_forever()
elif mode == "hung":
    json.dump({"url": url, "pid": os.getpid(), "port": port}, open(os.path.join(state, "server.json"), "w"))
    t = time.time() - 120
    os.utime(os.path.join(state, "server.json"), (t, t))
    while True:
        time.sleep(1)
else:
    while True:
        time.sleep(1)
'''
for nm in ("fake-mumsyn-gui.py", "holder.py"):
    with open(os.path.join(W, nm), "w") as f:
        f.write(HOLDER)
    os.chmod(os.path.join(W, nm), 0o755)


def holder(script, home, mode, port):
    p = subprocess.Popen([sys.executable, os.path.join(W, script), os.path.join(home, ".genoastra-gui"), mode, str(port)])
    end = time.time() + 10
    while not os.path.exists(os.path.join(home, ".genoastra-gui", "holding")) and time.time() < end:
        time.sleep(0.1)
    return p


# starting: the second start waits for it, then opens it
h3 = new_home("h-starting")
p3 = free_port()
hp = holder("fake-mumsyn-gui.py", h3, "starting", p3)
r3 = Run(["--port", str(free_port())], genv(h3))
rc3 = r3.finish(60)
check(rc3 == 0 and "正在启动，等待它" in r3.text() and "已经在运行：http://127.0.0.1:%d/" % p3 in r3.text() and
      calls(h3)[-1][:3] == ["cmd.exe", "/c", "start"], "a start while another one is starting (a second double click): it waits, then opens it")
hp.kill()
hp.wait()
# hung: stopped, replaced
h4 = new_home("h-hung")
hp = holder("fake-mumsyn-gui.py", h4, "hung", free_port())
r4 = Run(["--port", str(free_port())], genv(h4))
ok = r4.wait_for("图形界面已启动", 60)
hp_rc = hp.poll()
check(ok and "没有响应，正在关闭它" in r4.text() and hp_rc is not None,
      "an interface holding the lock without answering (server.json old): stopped, a new one started")
r4.stop()
if hp.poll() is None:
    hp.kill()
hp.wait()
# not GenoAstra: not stopped, a message
h5 = new_home("h-foreign")
hp = holder("holder.py", h5, "foreign", free_port())
t = time.time()
r5 = Run(["--port", str(free_port()), "--log", os.path.join(h5, "launch.log")], genv(h5, MUMSYN_GUI_WAIT="2"))
# Windows does not reach the interface: the browser opened all the same, a message (in parallel with the case above)
h6 = new_home("h-noreach")
r6 = Run(["--port", str(free_port())], genv(h6, FAKEWIN_CURL="fail"))
rc5 = r5.finish(60)
dt = time.time() - t
check(rc5 == 1 and hp.poll() is None and "无法启动" in r5.text() and "wsl --shutdown" in r5.text() and dt < 30 and
      "wsl --shutdown" in open(os.path.join(h5, "launch.log"), encoding="utf-8").read(),
      "a program that is not GenoAstra holds the lock: left alone; the message says what to do (wsl --shutdown), in the log too")
hp.kill()
hp.wait()
ok = r6.wait_for("可能连接不到", 60)
c6 = [c[0] for c in calls(h6)]
check(ok and c6.count("curl.exe") >= 10 and "cmd.exe" in c6 and "localhostForwarding" in r6.text(),
      "Windows cannot reach the interface (curl.exe): the browser opened all the same after a while, a message with what to do")
r6.stop()

# ---------------------------------------------------------------- 4. the old crash, a failing start, --check
h7 = new_home("h-gbk")
r7 = Run(["--port", str(free_port()), "--login-env"], genv(h7, FAKEWIN_PS="raw"))
check(r7.wait_for("图形界面已启动", 90) and "Traceback" not in r7.text(),
      "PowerShell answering in GBK (a Chinese user name, OneDrive\\桌面): the interface starts")
r7.stop()
h8 = new_home("h-fail")
with open(os.path.join(h8, "afile"), "w") as f:
    f.write("x")
r8 = Run(["--state-dir", os.path.join(h8, "afile", "state"), "--log", os.path.join(h8, "launch.log")], genv(h8))
rc8 = r8.finish(60)
lg = open(os.path.join(h8, "launch.log"), encoding="utf-8").read() if os.path.exists(os.path.join(h8, "launch.log")) else ""
check(rc8 == 1 and "GenoAstra 图形界面无法启动：无法创建文件夹" in r8.text() and "启动记录" in r8.text() and "无法创建文件夹" in lg,
      "a start that fails: the reason in Chinese, exit code 1 (the launcher keeps its window open), in the log")
r9 = Run(["--check", "--login-env", "--log", os.path.join(h8, "check.log")], genv(h8))
rc9 = r9.finish(120)
check(rc9 == 0 and "检查通过：GenoAstra 图形界面可以启动" in r9.text() and "比对引擎：" in r9.text() and
      not os.path.exists(os.path.join(h8, ".genoastra-gui", "server.json")), "--check (the installer): everything the start does, no server")

print("%d failure(s)" % fails if fails else "all WSL start checks passed")
sys.exit(1 if fails else 0)
