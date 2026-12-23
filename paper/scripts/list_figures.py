#!/usr/bin/env python3
"""The raster figures that the text includes, and whether paper/figures holds them.

    python3 scripts/list_figures.py             list them
    python3 scripts/list_figures.py --missing   print only those that are missing
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
names = []
for tex in sorted((HERE / "sections").glob("*.tex")):
    names += re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex.read_text())
for name in dict.fromkeys(names):
    found = [p for p in (HERE / "figures").glob(name + ".*") if p.suffix in (".jpg", ".png", ".pdf")]
    if "--missing" in sys.argv:
        if not found:
            print("  figures/%s.{jpg,png,pdf}" % name)
    else:
        print("%-28s %s" % (name, found[0].name if found else "MISSING"))
