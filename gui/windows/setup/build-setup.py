#!/usr/bin/env python3
"""Build GenoAstra-Setup-VERSION.exe, the Windows installer, on Linux (or macOS) with LLVM:

    build-setup.py --tarball genoastra-VERSION.tar.gz --version VERSION --out GenoAstra-Setup-VERSION.exe

needs clang, lld-link, llvm-rc and llvm-dlltool (Ubuntu: apt install clang lld llvm). No Windows SDK: stub.c
declares the few functions it uses, the import libraries are made from .def files.

The .exe = the stub (stub.c: writes setup.ps1, uninstall.ps1, the launcher GenoAstra.exe (launcher.c, a console
program), GenoAstra.bat and the icon compiled into it to %LOCALAPPDATA%\\GenoAstra\\setup and starts setup.ps1 with
Windows PowerShell, no console window), then the source tarball, then a 24-byte trailer: b"MXSETUP1", the offset and
the length of the tarball (little-endian 64-bit).

    build-setup.py --launcher-only --version VERSION --out GenoAstra.exe      the launcher alone (tests)
"""
import argparse
import os
import shutil
import struct
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
WIN = os.path.dirname(HERE)                       # gui/windows
GUI = os.path.dirname(WIN)                        # gui
# the functions of Windows used by stub.c and launcher.c (import libraries made from .def files; a program imports
# only those it calls)
DEFS = {"kernel32": ["GetModuleFileNameW", "GetEnvironmentVariableW", "GetSystemDirectoryW", "CreateDirectoryW",
                     "CreateFileW", "WriteFile", "ReadFile", "CloseHandle", "CreateProcessW", "WaitForSingleObject",
                     "GetExitCodeProcess", "ExitProcess", "GetStdHandle", "WriteConsoleW", "SetConsoleTitleW",
                     "SetConsoleOutputCP", "SetConsoleCtrlHandler", "GetConsoleMode", "SetConsoleMode",
                     "FlushConsoleInputBuffer", "ReadConsoleInputW", "GetTickCount64", "GetLocalTime", "GetLastError",
                     "Sleep"],
        "user32": ["MessageBoxW"]}
CFLAGS = ["--target=x86_64-pc-windows-msvc", "-Os", "-ffreestanding", "-fno-builtin", "-fno-stack-protector",
          "-fno-stack-check", "-mno-stack-arg-probe", "-Wall", "-Werror"]
MAGIC = b"MXSETUP1"


def tool(*names):
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    sys.exit("build-setup.py: %s not found (Ubuntu: apt install clang lld llvm)" % " / ".join(names))


def ps1(path, version):
    """a PowerShell script for Windows PowerShell 5.1: UTF-8 with BOM (without it the Chinese text is read in the
    ANSI code page), CR LF lines"""
    t = open(path, encoding="utf-8-sig").read().replace("@VERSION@", version)
    return b"\xef\xbb\xbf" + t.replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-8")


def c_bytes(name, data):
    out = ["static const unsigned char %s[%d] = {" % (name, len(data))]
    for k in range(0, len(data), 24):
        out.append("  " + ",".join(str(b) for b in data[k:k + 24]) + ",")
    out.append("};")
    return "\n".join(out)


def import_libs(tmp):
    dlltool = tool("llvm-dlltool")
    libs = []
    for dll, funcs in DEFS.items():
        d = os.path.join(tmp, dll + ".def")
        open(d, "w").write("LIBRARY %s.dll\nEXPORTS\n%s\n" % (dll.upper(), "\n".join(funcs)))
        lib = os.path.join(tmp, dll + ".lib")
        subprocess.check_call([dlltool, "-m", "i386:x86-64", "-d", d, "-l", lib])
        libs.append(lib)
    return libs


def resources(version, tmp, rc_name, manifest):
    """the compiled resources: icon, manifest, version"""
    rc = tool("llvm-rc")
    nums = [int(x) for x in "".join(c if c.isdigit() or c == "." else "." for c in version).split(".") if x][:4]
    nums += [0] * (4 - len(nums))
    rcs = open(os.path.join(HERE, rc_name), encoding="utf-8").read()
    rcs = rcs.replace("@VERSION@", version).replace("@VERNUM@", ",".join(str(n) for n in nums))
    rcs = rcs.replace("@ICON@", os.path.join(GUI, "icons", "genoastra.ico").replace("\\", "/"))
    rcs = rcs.replace("@MANIFEST@", os.path.join(HERE, manifest).replace("\\", "/"))
    base = os.path.join(tmp, os.path.splitext(rc_name)[0])
    open(base + ".rc", "w", encoding="utf-8").write(rcs)
    subprocess.check_call([rc, "/C", "65001", "/fo", base + ".res", base + ".rc"])
    return base + ".res"


def build_launcher(version, tmp):
    """GenoAstra.exe: a console program (its window shows the messages of the interface)"""
    clang, lld = tool("clang"), tool("lld-link")
    obj = os.path.join(tmp, "launcher.obj")
    subprocess.check_call([clang] + CFLAGS + ["-c", os.path.join(HERE, "launcher.c"), "-o", obj])
    exe = os.path.join(tmp, "GenoAstra.exe")
    subprocess.check_call([lld, "/nologo", "/out:" + exe, "/subsystem:console,6.1", "/entry:start", "/nodefaultlib",
                           "/machine:x64", "/dynamicbase", "/nxcompat", "/highentropyva", "/opt:ref", "/Brepro",
                           obj, resources(version, tmp, "launcher.rc", "launcher.manifest")] + import_libs(tmp))
    return open(exe, "rb").read()


def build_stub(version, tmp, files):
    clang, lld = tool("clang"), tool("lld-link")
    h = ["/* generated by build-setup.py */"]
    for i, (name, data) in enumerate(files):
        h.append(c_bytes("F%d" % i, data))
    h.append("static const struct { const wchar_t *name; const unsigned char *data; DWORD size; } FILES[] = {")
    for i, (name, data) in enumerate(files):
        h.append('  {L"%s", F%d, %d},' % (name, i, len(data)))
    h.append("};\n#define NFILES %d" % len(files))
    open(os.path.join(tmp, "payload.h"), "w").write("\n".join(h) + "\n")
    obj = os.path.join(tmp, "stub.obj")
    subprocess.check_call([clang] + CFLAGS + ["-I", tmp, "-c", os.path.join(HERE, "stub.c"), "-o", obj])
    exe = os.path.join(tmp, "stub.exe")
    subprocess.check_call([lld, "/nologo", "/out:" + exe, "/subsystem:windows,6.1", "/entry:start", "/nodefaultlib",
                           "/machine:x64", "/dynamicbase", "/nxcompat", "/highentropyva", "/opt:ref", "/Brepro",
                           obj, resources(version, tmp, "setup.rc", "setup.manifest")] + import_libs(tmp))
    return open(exe, "rb").read()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tarball", help="genoastra-VERSION.tar.gz (made by make dist / the release)")
    ap.add_argument("--version", required=True, help="e.g. 4.0.1-gpu27")
    ap.add_argument("--out", required=True, help="the installer to write")
    ap.add_argument("--launcher-only", action="store_true", help="write only the launcher GenoAstra.exe to --out")
    a = ap.parse_args()
    if not a.launcher_only and not a.tarball:
        ap.error("--tarball is needed")
    tmp = tempfile.mkdtemp(prefix="genoastra-setup-")
    try:
        launcher = build_launcher(a.version, tmp)
        if a.launcher_only:
            with open(a.out, "wb") as f:
                f.write(launcher)
            print("%s: %d bytes" % (a.out, len(launcher)))
            return
        files = [("setup.ps1", ps1(os.path.join(HERE, "setup.ps1"), a.version)),
                 ("uninstall.ps1", ps1(os.path.join(HERE, "uninstall.ps1"), a.version)),
                 ("GenoAstra.exe", launcher),
                 ("GenoAstra.bat", open(os.path.join(WIN, "GenoAstra.bat"), "rb").read()),
                 ("genoastra.ico", open(os.path.join(GUI, "icons", "genoastra.ico"), "rb").read())]
        stub = build_stub(a.version, tmp, files)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    tar = open(a.tarball, "rb").read()
    if tar[:2] != b"\x1f\x8b":
        sys.exit("build-setup.py: %s is not a .tar.gz file" % a.tarball)
    with open(a.out + ".part", "wb") as f:
        f.write(stub)
        f.write(tar)
        f.write(MAGIC + struct.pack("<qq", len(stub), len(tar)))
    os.replace(a.out + ".part", a.out)
    print("%s: %d bytes (stub %d, sources %d)" % (a.out, os.path.getsize(a.out), len(stub), len(tar)))


if __name__ == "__main__":
    main()
