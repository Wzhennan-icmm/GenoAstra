#!/usr/bin/env python3
"""Build the GenoAstra viewer: one HTML file that runs in a browser on Windows, macOS or Linux, nothing installed
(alignment files PAF, delta, SAM, BAM, BLAST tabular and FASTA files read in the browser; dot plots; extraction).

It is made of scripts/viewer.html (the page around), the dot plot page of mumsyn dotplot (DOT_HTML of mumsyn.py:
its tool bar, canvas and side panel), dotplot_view.js (the dot plot), viewer_core.js (the files, the data of a dot
plot, the counterparts of regions) and viewer_app.js (the page).

    build_viewer.py [--version VERSION] [--out FILE]      (default: the version of configure.ac, GenoAstra-Viewer.html)
"""
import argparse
import ast
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f:
        return f.read()


def dot_html():
    """the template of the dot plot page, as mumsyn.py has it"""
    tree = ast.parse(read("mumsyn.py"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "DOT_HTML" for t in node.targets):
            return ast.literal_eval(node.value)
    raise SystemExit("build_viewer.py: DOT_HTML not found in mumsyn.py")


def version_of_configure():
    path = os.path.join(HERE, "..", "configure.ac")
    if os.path.isfile(path):
        m = re.search(r"AC_INIT\(\[[^\]]*\],\s*\[([^\]]+)\]", open(path, encoding="utf-8").read())
        if m:
            return m.group(1)
    return ""


def build(version):
    page = dot_html()
    style = re.search(r"<style>\n(.*?)</style>", page, re.S)
    body = re.search(r"<body>\n(.*?)<script type=\"application/json\" id=\"dotdata\">", page, re.S)
    if not style or not body:
        raise SystemExit("build_viewer.py: unexpected DOT_HTML in mumsyn.py")
    out = read("viewer.html")
    out = out.replace("__DOT_STYLE__", style.group(1).rstrip()).replace("__DOT_BODY__", body.group(1).replace("__LW__", "1.6").rstrip())
    out = out.replace("__VERSION__", version)
    for key, name in (("__DOT_JS__", "dotplot_view.js"), ("__CORE_JS__", "viewer_core.js"), ("__APP_JS__", "viewer_app.js")):
        code = read(name).replace("__VERSION__", version)
        if "</script" in code.lower():
            raise SystemExit("build_viewer.py: %s contains </script" % name)
        if out.count(key) != 1:
            raise SystemExit("build_viewer.py: %s not once in viewer.html" % key)
        out = out.replace(key, code.rstrip())
    left = re.findall(r"__[A-Z_]+__", out)
    if left:
        raise SystemExit("build_viewer.py: placeholders left: %s" % ", ".join(sorted(set(left))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--version", help="version shown (default: the one of configure.ac)")
    ap.add_argument("--out", default="GenoAstra-Viewer.html", help="the HTML file to write")
    a = ap.parse_args()
    html = build(a.version if a.version is not None else version_of_configure())
    tmp = a.out + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        f.write(html)
    os.replace(tmp, a.out)
    print("%s: %d bytes" % (a.out, len(html.encode("utf-8"))))


if __name__ == "__main__":
    main()
