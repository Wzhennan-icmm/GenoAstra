#!/usr/bin/env python3
"""GenoAstra command line. Existing mumsyn, mumsyn-gui and nucmer commands remain available."""
import re
import runpy
import sys
from pathlib import Path

VERSION = "@VERSION@"
HERE = Path(__file__).resolve().parent
SOURCE = Path(__file__).suffix == ".py"
if VERSION.startswith("@") and SOURCE:
    config = (HERE.parent / "configure.ac").read_text(encoding="utf-8")
    VERSION = re.search(r"AC_INIT\(\[[^\]]+\],\s*\[([^\]]+)\]", config).group(1)


def main():
    args = sys.argv[1:]
    if args in (["--version"], ["-V"]):
        print("GenoAstra " + VERSION)
        return
    if not args or args[0] in ("-h", "--help"):
        print("GenoAstra " + VERSION)
        print("  genoastra gui                     Open the local interface")
        print("  genoastra run -o DIR A.fa B.fa    Compare assemblies")
        print("  genoastra orthology -o DIR --loci 100   Audit candidate intervals")
        print("  genoastra dotplot A.paf           Plot an existing alignment")
        print("  genoastra --version               Print the software version")
        print("  genoastra COMMAND --help          Show options for a mumsyn command")
        print("  mumsyn --help                     List all analysis commands")
        return
    command = "mumsyn-gui" if args[0] == "gui" else "mumsyn"
    if command == "mumsyn-gui":
        args = args[1:]
    program = HERE / (command + (".py" if SOURCE else ""))
    if not program.is_file():
        raise SystemExit("GenoAstra could not find " + str(program))
    sys.argv = [str(program), *args]
    runpy.run_path(str(program), run_name="__main__")


if __name__ == "__main__":
    main()
