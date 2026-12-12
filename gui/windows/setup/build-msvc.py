#!/usr/bin/env python3
"""Build the native x64 GenoAstra installer in an x64 Native Tools prompt.

    python gui/windows/setup/build-msvc.py --version 4.0.1-gpu26 \
        --tarball genoastra-4.0.1-gpu26.tar.gz --out GenoAstra-Setup-4.0.1-gpu26.exe

Requires Python 3.8+, MSVC (VS 2022) and Windows SDK 10. The executable uses
the same C sources, manifests, PowerShell scripts and trailer as build-setup.py.
For staged builds, --stub-only emits the PE before the source archive is added.
That intermediate file is not a usable installer and must not be distributed.
"""
import argparse
import os
from pathlib import Path
import re
import runpy
import shutil
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
WIN = HERE.parent
ICON = WIN.parent / "icons" / "genoastra.ico"
shared = runpy.run_path(str(HERE / "build-setup.py"))


def compile_pe(temp, version, launcher):
    """Use the same entry point, Win32 resources and x64 ABI as the LLVM build."""
    kind = "launcher" if launcher else "setup"
    source = HERE / ("launcher.c" if launcher else "stub.c")
    exe = temp / ("GenoAstra.exe" if launcher else "stub.exe")
    rc = temp / (kind + ".rc")
    res = temp / (kind + ".res")
    obj = temp / (kind + ".obj")
    tag = (re.findall("[0-9]+", version) + ["0"] * 4)[:4]
    rc_text = (HERE / rc.name).read_text(encoding="utf-8")
    rc_text = rc_text.replace("@VERSION@", version).replace("@VERNUM@", ",".join(tag))
    rc_text = rc_text.replace("@ICON@", ICON.as_posix())
    rc_text = rc_text.replace("@MANIFEST@", (HERE / (kind + ".manifest")).as_posix())
    rc.write_text(rc_text, encoding="utf-8-sig")
    cl = Path(shutil.which("cl.exe"))
    link = cl.with_name("link.exe")
    if not link.is_file():
        raise RuntimeError("Cannot find link.exe alongside cl.exe")
    subprocess.run([str(cl), "/nologo", "/c", "/TC", "/std:c11", "/utf-8",
                    "/O1", "/W3", "/WX", "/GS-", "/Zl", "/I" + str(temp),
                    "/Fo" + str(obj), str(source)], check=True, cwd=temp)
    subprocess.run(["rc.exe", "/nologo", "/c65001", "/fo", str(res), str(rc)],
                   check=True, cwd=temp)
    system = "console" if launcher else "windows"
    subprocess.run([str(link), "/nologo", "/machine:x64", "/subsystem:" + system + ",6.1",
                    "/entry:start", "/nodefaultlib", "/manifest:no", "/dynamicbase",
                    "/highentropyva", "/nxcompat", "/opt:ref", "/incremental:no", "/Brepro",
                    "/out:" + str(exe), str(obj), str(res), "kernel32.lib", "user32.lib"],
                   check=True, cwd=temp)
    return exe.read_bytes()


def build_stub(temp, version):
    launcher = compile_pe(temp, version, True)
    script = shared["ps1"]
    assets = [
        ("setup.ps1", script(HERE / "setup.ps1", version)),
        ("uninstall.ps1", script(HERE / "uninstall.ps1", version)),
        ("GenoAstra.exe", launcher),
        ("GenoAstra.bat", (WIN / "GenoAstra.bat").read_bytes()),
        (ICON.name, ICON.read_bytes()),
    ]
    parts = [shared["c_bytes"]("F%d" % i, data) for i, (_, data) in enumerate(assets)]
    parts.append("static const struct { const wchar_t *name; const unsigned char *data; DWORD size; } FILES[] = {")
    for i, (name, blob) in enumerate(assets):
        parts.append('  {L"%s", F%d, %d},' % (name, i, len(blob)))
    parts.append("};\n#define NFILES %d\n" % len(assets))
    (temp / "payload.h").write_text("\n".join(parts), encoding="ascii")
    stub = compile_pe(temp, version, False)
    for name, data in assets:
        if data not in stub or name.encode("utf-16-le") not in stub:
            raise RuntimeError("Embedded asset verification failed: " + name)
    return stub


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--out", type=Path, required=True)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--tarball", type=Path)
    sources.add_argument("--stub-only", action="store_true")
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9][A-Za-z0-9._+-]*", args.version):
        parser.error("Invalid release version")
    if os.name != "nt" or not (shutil.which("cl.exe") and shutil.which("rc.exe")):
        parser.error("Run this in the x64 Native Tools command prompt for VS 2022 with the Windows SDK")
    target = args.out.resolve()
    if args.tarball and args.tarball.resolve() == target:
        parser.error("Source and output paths must differ")
    with tempfile.TemporaryDirectory(prefix="genoastra-", dir=str(target.parent)) as folder:
        temp = Path(folder)
        stub = build_stub(temp, args.version)
        product = temp / "output.bin"
        with product.open("wb") as out:
            out.write(stub)
            if args.tarball:
                with args.tarball.open("rb") as src:
                    if src.read(2) != b"\x1f\x8b":
                        parser.error("Expected a gzip-compressed source tarball")
                    src.seek(0)
                    shutil.copyfileobj(src, out)
                out.write(shared["MAGIC"] + struct.pack("<qq", len(stub), out.tell() - len(stub)))
        os.replace(str(product), str(target))
    print("%s: %d bytes (stub %d bytes)" % (target.name, target.stat().st_size, len(stub)))


if __name__ == "__main__":
    main()
