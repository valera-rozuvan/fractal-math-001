#!/usr/bin/env python
"""Notebook section tool for sheet_dynamics.ipynb.

Run with .venv/bin/python from the project root:

    tools/nb.py sync <ID>        rebuild one section from entries/<ID>*.py
    tools/nb.py run <ID>         fresh kernel: the `setup` cell, then that section
    tools/nb.py run-all          fresh kernel: every code cell, in order
    tools/nb.py check [--gallery]

Sections are P0, E1 ... E9, F1, F2 and always appear in that order. Every
cell carries its section ID as a tag; the one cell tagged `setup` holds the
imports that every entry may rely on. (Session S0 owns section P0.)
"""
import argparse
import os
import sys
import time
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = ROOT / "sheet_dynamics.ipynb"
ENTRIES = ROOT / "entries"
RENDERS = ROOT / "renders"

ORDER = ["P0"] + ["E%d" % i for i in range(1, 10)] + ["F1", "F2"]
SETUP_TAG = "setup"
MAX_MB = 100.0             # raised from 40 on 2026-12-23 (session E9, at the user's request)
CELL_TIMEOUT = 1800          # seconds per cell
KERNEL_NAME = "python3"      # resolves to the interpreter that runs this script


# ------------------------------------------------------------------ helpers

def tags_of(cell):
    return list(cell.get("metadata", {}).get("tags", []))


def section_of(cell):
    """Section ID of a cell (its first tag that is a section ID), or None."""
    for tag in tags_of(cell):
        if tag in ORDER:
            return tag
    return None


def entry_path(section, entries_dir=ENTRIES):
    """The entry file for a section: entries/<ID>.py or entries/<ID>_<anything>.py."""
    found = [p for p in sorted(Path(entries_dir).glob(section + "*.py"))
             if p.stem == section or p.stem.startswith(section + "_")]
    if len(found) != 1:
        raise SystemExit("expected exactly one entry file for %s in %s, found %d"
                         % (section, entries_dir, len(found)))
    return found[0]


def read_entry(section, entries_dir=ENTRIES):
    """Parse the py:percent entry file into fresh notebook cells tagged with the section."""
    import jupytext

    src = jupytext.read(str(entry_path(section, entries_dir)), fmt="py:percent")
    cells = []
    for cell in src.cells:
        source = cell.source.strip("\n")
        if not source.strip():
            continue
        if cell.cell_type == "markdown":
            new = new_markdown_cell(source)
        elif cell.cell_type == "code":
            new = new_code_cell(source)
        else:
            raise SystemExit("unsupported cell type %r in entry %s" % (cell.cell_type, section))
        extra = [t for t in tags_of(cell) if t != section]
        new.metadata["tags"] = [section] + extra
        new["id"] = "%s-%03d" % (section.lower(), len(cells))
        cells.append(new)
    if not cells:
        raise SystemExit("entry %s has no cells" % section)
    return cells


def load(notebook_path=NOTEBOOK):
    return nbformat.read(str(notebook_path), as_version=4)


def write(nb, notebook_path=NOTEBOOK):
    """Validate, then replace the notebook file atomically."""
    nbformat.validate(nb)
    notebook_path = Path(notebook_path)
    tmp = notebook_path.with_name(notebook_path.name + ".tmp")
    nbformat.write(nb, str(tmp))
    os.replace(str(tmp), str(notebook_path))


def empty_notebook():
    nb = new_notebook()
    nb.metadata["kernelspec"] = {
        "display_name": "Python 3 (ipykernel)", "language": "python", "name": KERNEL_NAME,
    }
    nb.metadata["language_info"] = {"name": "python"}
    return nb


# --------------------------------------------------------------------- sync

def sync(section, notebook_path=NOTEBOOK, entries_dir=ENTRIES, quiet=False):
    """Replace (or insert) one section. Other sections are untouched; idempotent.

    Code cells whose source is unchanged keep their outputs.
    """
    if section not in ORDER:
        raise SystemExit("unknown section %r; valid: %s" % (section, " ".join(ORDER)))
    notebook_path = Path(notebook_path)
    nb = load(notebook_path) if notebook_path.exists() else empty_notebook()
    new_cells = read_entry(section, entries_dir)

    old = [c for c in nb.cells if section_of(c) == section]
    pool = {}
    for c in old:
        if c.cell_type == "code":
            pool.setdefault(c.source, []).append(c)
    kept = 0
    for c in new_cells:
        if c.cell_type == "code" and pool.get(c.source):
            prev = pool[c.source].pop(0)
            c.outputs = prev.outputs
            c.execution_count = prev.execution_count
            kept += 1

    rest = [c for c in nb.cells if section_of(c) != section]
    rank = ORDER.index(section)
    at = 0
    for i, c in enumerate(rest):
        s = section_of(c)
        if s is not None and ORDER.index(s) < rank:
            at = i + 1
    nb.cells = rest[:at] + new_cells + rest[at:]
    write(nb, notebook_path)
    if not quiet:
        n_code = sum(1 for c in new_cells if c.cell_type == "code")
        print("synced %s: %d cells (%d code, outputs kept for %d), replaced %d"
              % (section, len(new_cells), n_code, kept, len(old)))
    return nb


# ---------------------------------------------------------------------- run

def run(section=None, notebook_path=NOTEBOOK):
    """Execute in a fresh kernel. section=None runs every code cell.

    With a section: the `setup` cell first, then the section's code cells.
    Outputs are written in place, also when a cell fails. Returns True on success.
    """
    from nbclient import NotebookClient

    nb = load(notebook_path)
    if section is not None and section not in ORDER:
        raise SystemExit("unknown section %r" % section)
    targets = []
    for i, c in enumerate(nb.cells):
        if c.cell_type != "code":
            continue
        if section is None or SETUP_TAG in tags_of(c) or section_of(c) == section:
            targets.append(i)
    if section is not None and not any(section_of(nb.cells[i]) == section for i in targets):
        raise SystemExit("section %s has no code cells in the notebook; run sync first" % section)
    for i in targets:
        nb.cells[i].outputs = []
        nb.cells[i].execution_count = None

    client = NotebookClient(nb, timeout=CELL_TIMEOUT, kernel_name=KERNEL_NAME,
                            record_timing=False, allow_errors=False,
                            resources={"metadata": {"path": str(ROOT)}})
    client.reset_execution_trackers()
    ok = True
    t_all = time.time()
    with client.setup_kernel(cwd=str(ROOT)):
        for i in targets:
            cell = nb.cells[i]
            label = "%s %s" % (section_of(cell) or "?", cell.get("id", i))
            t0 = time.time()
            try:
                client.execute_cell(cell, i)
            except Exception as exc:                       # CellExecutionError, timeout, dead kernel
                ok = False
                first = str(exc).strip().splitlines()
                print("FAILED %s after %.1fs: %s" % (label, time.time() - t0, type(exc).__name__))
                print("\n".join(first[-25:]))
                break
            print("ran %-12s %6.1fs" % (label, time.time() - t0))
    write(nb, notebook_path)
    print("%s: %d cells in %.1fs -> %s" % ("ok" if ok else "ERROR", len(targets),
                                           time.time() - t_all, Path(notebook_path).name))
    return ok


# -------------------------------------------------------------------- check

def _png_outputs(cell):
    return sum(1 for o in cell.get("outputs", []) if "image/png" in o.get("data", {}))


def check(gallery=False, notebook_path=NOTEBOOK, entries_dir=ENTRIES, renders_dir=RENDERS):
    """Returns (problems, warnings) as two lists of strings and prints a report."""
    problems, warnings = [], []
    notebook_path = Path(notebook_path)
    if not notebook_path.exists():
        print("PROBLEM: %s is missing - run session S0" % notebook_path.name)
        return ["notebook missing"], []
    try:
        nb = load(notebook_path)
        nbformat.validate(nb)
    except Exception as exc:
        print("PROBLEM: notebook does not load or validate: %s" % exc)
        return ["invalid notebook"], []

    setup_cells = [c for c in nb.cells if SETUP_TAG in tags_of(c)]
    if len(setup_cells) != 1:
        problems.append("expected exactly one `setup` cell, found %d" % len(setup_cells))
    if any(section_of(c) is None for c in nb.cells):
        problems.append("%d cells carry no section tag" % sum(1 for c in nb.cells if section_of(c) is None))

    seq = []
    for c in nb.cells:
        s = section_of(c)
        if s is not None and (not seq or seq[-1] != s):
            seq.append(s)
    if len(set(seq)) != len(seq) or seq != sorted(seq, key=ORDER.index):
        problems.append("sections are not contiguous and in canonical order: %s" % " ".join(seq))

    present = [s for s in ORDER if s in seq]
    for s in present:
        cells = [c for c in nb.cells if section_of(c) == s]
        code = [c for c in cells if c.cell_type == "code"]
        n_out = sum(len(c.outputs) for c in code)
        not_run = sum(1 for c in code if c.execution_count is None)
        errors = sum(1 for c in code for o in c.outputs if o.get("output_type") == "error")
        if not_run:
            problems.append("%s: %d code cells not executed" % (s, not_run))
        if n_out == 0:
            problems.append("%s: no outputs" % s)
        if errors:
            problems.append("%s: %d error outputs" % (s, errors))
        try:
            want = [(c.cell_type, c.source, tags_of(c)) for c in read_entry(s, entries_dir)]
            have = [(c.cell_type, c.source, tags_of(c)) for c in cells]
            if want != have:
                warnings.append("%s differs from its entry file - run sync and run" % s)
        except SystemExit as exc:
            warnings.append("%s: %s" % (s, exc))
        print("  %-3s %3d cells, %3d code, %3d outputs, %2d png" %
              (s, len(cells), len(code), n_out, sum(_png_outputs(c) for c in code)))

    size_mb = notebook_path.stat().st_size / 1e6
    print("  notebook size %.2f MB (limit %.0f MB)" % (size_mb, MAX_MB))
    if size_mb > MAX_MB:
        problems.append("notebook is %.1f MB, over the %.0f MB limit" % (size_mb, MAX_MB))

    if gallery:
        pngs = sum(_png_outputs(c) for c in nb.cells if section_of(c) == "F2")
        if pngs < 5:
            problems.append("F2 has %d embedded PNG outputs, needs 5" % pngs)
        files = sorted(Path(renders_dir).glob("*.png")) if Path(renders_dir).exists() else []
        if len(files) != 5:
            problems.append("renders/ holds %d PNG files, needs 5" % len(files))

    for w in warnings:
        print("WARNING: " + w)
    for p in problems:
        print("PROBLEM: " + p)
    if not problems:
        print("check: clean" if not warnings else "check: ok with %d warning(s)" % len(warnings))
    return problems, warnings


# ---------------------------------------------------------------------- cli

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    sub.required = True
    sp = sub.add_parser("sync", help="rebuild one section from its entry file")
    sp.add_argument("section")
    sp = sub.add_parser("run", help="execute the setup cell and one section in a fresh kernel")
    sp.add_argument("section")
    sub.add_parser("run-all", help="execute the whole notebook in a fresh kernel")
    sp = sub.add_parser("check", help="validate the notebook")
    sp.add_argument("--gallery", action="store_true")
    args = ap.parse_args(argv)

    if args.cmd == "sync":
        sync(args.section)
        return 0
    if args.cmd == "run":
        return 0 if run(args.section) else 1
    if args.cmd == "run-all":
        return 0 if run(None) else 1
    problems, _ = check(gallery=args.gallery)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
