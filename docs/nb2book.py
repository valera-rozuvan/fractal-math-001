#!/usr/bin/env python3
"""Turn the notebook into the chapters of the mdBook in this directory.

    .venv/bin/python nb2book.py          (build.sh runs it before `mdbook build`)

Reads   ../jupyter-notebook/sheet_dynamics.ipynb   the notebook, with its outputs
        ../paper/sheet-dynamics.pdf                the built paper
        src/SUMMARY.md                             to make sure it lists every chapter
Writes  src/notebook/*.md                          one chapter per part and per experiment
        src/notebook/img/*                         the images of the notebook, and their previews
        src/paper/sheet-dynamics.pdf               a copy, so that the site serves the paper
        .build/manifest.json                       what was written; check.mjs compares the built site with it

Everything it writes is ignored by git and is rebuilt from the notebook. Nothing outside this
directory is written. Needs Python 3.9 or later and Pillow (setup.sh installs it into .venv).

The rules of the conversion are described in README.md, "How the conversion works".
"""

import argparse
import base64
import html
import io
import json
import re
import sys
from pathlib import Path

try:
    from PIL import Image
except ImportError:  # pragma: no cover
    sys.exit("nb2book.py: Pillow is not installed for this Python. Run ./setup.sh, then use .venv/bin/python.")

HERE = Path(__file__).resolve().parent
NOTEBOOK = HERE.parent / "jupyter-notebook" / "sheet_dynamics.ipynb"
PAPER_PDF = HERE.parent / "paper" / "sheet-dynamics.pdf"
SRC = HERE / "src"
OUT = SRC / "notebook"          # generated chapters; the images go to OUT / "img"
PAPER_OUT = SRC / "paper"
SUMMARY = SRC / "SUMMARY.md"
MANIFEST = HERE / ".build" / "manifest.json"

# Previews. An image larger than PREVIEW_MIN_BYTES gets a JPEG preview, at most PREVIEW_MAX_WIDTH pixels
# wide. The page shows the preview only if it is at most PREVIEW_MAX_RATIO of the size of the original;
# otherwise it shows the original. Every image links to its original.
PREVIEW_MIN_BYTES = 300_000
PREVIEW_MAX_WIDTH = 1600
PREVIEW_QUALITY = 85
PREVIEW_MAX_RATIO = 0.70

HINT_MAX_CHARS = 90             # length of the comment shown beside "Code · N lines"


def die(message):
    sys.exit("nb2book.py: " + message)


def text_of(value):
    """Notebook JSON stores text as a string or as a list of lines."""
    return value if isinstance(value, str) else "".join(value)


def plural(n, word):
    return "%d %s%s" % (n, word, "" if n == 1 else "s")


def human(n_bytes):
    if n_bytes >= 1_000_000:
        return "%.1f MB" % (n_bytes / 1e6)
    return "%d KB" % round(n_bytes / 1e3)


# --------------------------------------------------------------------------------------------------
# Pages
# --------------------------------------------------------------------------------------------------

class Page:
    def __init__(self, section, index):
        self.section = section      # the tag of the notebook section: P0, E1 … E9, F1, F2
        self.index = index
        self.cells = []             # (index in the notebook, cell)
        self.slug = None            # file name without .md
        self.title = None           # text of the first heading
        self.label = None           # short name, used in the alt text of the images
        self.shift = 0              # how many levels the headings move up
        self.blocks = []
        self.formulas = []          # ["i" | "d", tex] in page order
        self.images = []
        self.counts = {"markdown_cells": 0, "code_cells": 0, "listings": 0, "streams": 0,
                       "tables": 0, "literal_dollars": 0}


def section_of(cell, index):
    tags = [t for t in cell.get("metadata", {}).get("tags", []) if t != "setup"]
    if len(tags) != 1:
        die("cell %d has no single section tag (tags: %s)" % (index, cell.get("metadata", {}).get("tags")))
    return tags[0]


def split_pages(cells):
    """A page starts where the section tag changes and at every Markdown cell that begins with `# `."""
    pages = []
    for index, cell in enumerate(cells):
        section = section_of(cell, index)
        starts_part = cell["cell_type"] == "markdown" and text_of(cell["source"]).startswith("# ")
        if not pages or section != pages[-1].section or starts_part:
            pages.append(Page(section, len(pages)))
        pages[-1].cells.append((index, cell))
    return pages


def identify(page):
    """Slug, title and heading shift of a page, from the heading that opens it."""
    index, cell = page.cells[0]
    first_line = text_of(cell["source"]).split("\n", 1)[0]
    match = re.match(r"^(#{1,2}) +(.*\S)\s*$", first_line)
    if cell["cell_type"] != "markdown" or not match:
        die("cell %d opens a page but does not begin with a heading: %r" % (index, first_line[:60]))
    level, title = len(match.group(1)), match.group(2)
    part = re.match(r"Part (\d+)\.", title)
    entry = re.match(r"(E\d+)\b", title)
    if level == 1 and part:
        page.slug, page.label = "part-" + part.group(1), "Part " + part.group(1)
    elif level == 2 and entry and entry.group(1) == page.section:
        page.slug, page.label = page.section.lower(), page.section
    elif level == 1 and page.index == 0:
        page.slug, page.label = "overview", "Overview"
    else:
        die("cell %d opens a page that is neither a part nor an experiment: %r" % (index, first_line[:60]))
    page.title = title
    page.shift = level - 1


# --------------------------------------------------------------------------------------------------
# Markdown
# --------------------------------------------------------------------------------------------------

FENCE_OPEN = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")
HEADING = re.compile(r"^(#{1,6})(?=[ \t])", re.M)
TABLE_RULE = re.compile(r"^\|?\s*:?-+:?\s*(\|\s*:?-+:?\s*)*\|?$")
BLANK_LINE = re.compile(r"\n[ \t]*\n")


def split_fences(text):
    """Split Markdown into [is_fenced_code, text] chunks. Joined with a newline they give `text` back."""
    chunks, lines, fence = [], [], None
    for line in text.split("\n"):
        if fence is None:
            match = FENCE_OPEN.match(line)
            if match and not (match.group(1)[0] == "`" and "`" in match.group(2)):
                if lines:
                    chunks.append([False, lines])
                lines, fence = [line], match.group(1)
            else:
                lines.append(line)
        else:
            lines.append(line)
            stripped = line.strip()
            indent = len(line) - len(line.lstrip(" "))
            if stripped and set(stripped) == {fence[0]} and len(stripped) >= len(fence) and indent <= 3:
                chunks.append([True, lines])
                lines, fence = [], None
    if lines:
        chunks.append([fence is not None, lines])
    return [[is_code, "\n".join(part)] for is_code, part in chunks]


def encode_tex(tex):
    """Write TeX so that Markdown sees nothing in it: all but letters, digits and spaces as entities."""
    return "".join(c if (c.isascii() and c.isalnum()) or c == " " else "&#%d;" % ord(c) for c in tex)


def closing_backticks(text, start, length, limit):
    """End of the code span opened by `length` backticks, or None."""
    pos = start
    while True:
        pos = text.find("`", pos, limit)
        if pos < 0:
            return None
        end = pos
        while end < limit and text[end] == "`":
            end += 1
        if end - pos == length:
            return end
        pos = end


def closing_dollars(text, start, delimiter, limit):
    """Position of the closing `$` or `$$`, skipping `\\$`, or None."""
    pos = start
    while True:
        pos = text.find(delimiter, pos, limit)
        if pos < 0:
            return None
        backslashes = 0
        while pos - backslashes - 1 >= start and text[pos - backslashes - 1] == "\\":
            backslashes += 1
        if backslashes % 2 == 0:
            return pos
        pos += 1


def escape_prose(text):
    """The notebook's Markdown holds no HTML, so `<` and a bare `&` are meant literally."""
    text = text.replace("<", "&lt;")
    return re.sub(r"&(?!(#[0-9]+|#[xX][0-9a-fA-F]+|[A-Za-z][A-Za-z0-9]*);)", "&amp;", text)


def protect_prose(chunk, page, where):
    """Replace the formulas of a piece of Markdown (no fenced code in it) and escape the prose."""
    out, prose, pos, end = [], [], 0, len(chunk)

    def flush():
        if prose:
            out.append(escape_prose("".join(prose)))
            prose.clear()

    while pos < end:
        char = chunk[pos]
        if char == "\\" and pos + 1 < end:
            if chunk[pos + 1] == "$":
                page.counts["literal_dollars"] += 1
            prose.append(chunk[pos:pos + 2])
            pos += 2
            continue
        if char not in "`$":
            prose.append(char)
            pos += 1
            continue
        blank = BLANK_LINE.search(chunk, pos)
        paragraph_end = blank.start() if blank else end
        if char == "`":
            run = pos
            while run < end and chunk[run] == "`":
                run += 1
            close = closing_backticks(chunk, run, run - pos, paragraph_end)
            if close is None:               # backticks that open nothing
                prose.append(chunk[pos:run])
                pos = run
                continue
            flush()
            out.append(chunk[pos:close])    # a code span, kept as it is
            pos = close
            continue
        display = chunk.startswith("$$", pos)
        delimiter = "$$" if display else "$"
        close = closing_dollars(chunk, pos + len(delimiter), delimiter, end if display else paragraph_end)
        tex = " ".join(chunk[pos + len(delimiter):close].split()) if close is not None else ""
        if not tex:
            line = chunk.count("\n", 0, pos) + 1
            die("%s: a `$` near line %d of the text opens no formula: %r\n"
                "             (write \\$ for a literal dollar sign)" % (where, line, chunk[pos:pos + 50]))
        flush()
        page.formulas.append(["d" if display else "i", tex])
        out.append('<span class="nb-math%s">%s</span>' % (" nb-display" if display else "", encode_tex(tex)))
        pos = close + len(delimiter)
    flush()
    return "".join(out)


def count_tables(chunk):
    count = 0
    for line in chunk.split("\n"):
        stripped = line.strip().lstrip("> ").strip()
        if "|" in stripped and "-" in stripped and TABLE_RULE.match(stripped):
            count += 1
    return count


def convert_markdown(text, page, where):
    """Markdown of the notebook -> Markdown that mdBook renders the way Jupyter does."""
    def shifted(match):
        level = len(match.group(1)) - page.shift
        if level < 1:
            die("%s: a heading above the level of the page title: %r" % (where, match.group(0)))
        return "#" * level

    parts = []
    for is_code, chunk in split_fences(text.strip("\n")):
        if not is_code:
            if page.shift:
                chunk = HEADING.sub(shifted, chunk)
            page.counts["tables"] += count_tables(chunk)
            chunk = protect_prose(chunk, page, where)
        parts.append(chunk)
    return "\n".join(parts)


# --------------------------------------------------------------------------------------------------
# Cells and outputs
# --------------------------------------------------------------------------------------------------

def longest_run(text, char):
    return max((len(run) for run in re.findall(re.escape(char) + "+", text)), default=0)


def code_hint(source):
    """The comment that opens a code cell, shortened, as a hint beside "Code · N lines"."""
    first = source.split("\n", 1)[0]
    if not first.startswith("#"):
        return ""
    hint = first.lstrip("#").strip()
    if len(hint) > HINT_MAX_CHARS:
        hint = hint[:HINT_MAX_CHARS].rsplit(" ", 1)[0].rstrip(",;:") + " …"
    return hint


def code_block(source, page):
    source = source.strip("\n")
    page.counts["code_cells"] += 1
    fence = "`" * max(3, longest_run(source, "`") + 1)
    hint = code_hint(source)
    summary = "Code · " + plural(source.count("\n") + 1, "line")
    if hint:
        summary += ' <span class="nb-hint">%s</span>' % html.escape(hint, quote=False)
    return ('<details class="nb-code">\n<summary>%s</summary>\n\n%spython\n%s\n%s\n\n</details>'
            % (summary, fence, source, fence))


ANSI = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]")


def stream_block(text, page, name="stdout"):
    text = ANSI.sub("", text).replace("\r\n", "\n").strip("\n")
    page.counts["streams"] += 1
    css = "nb-stream" + ("" if name == "stdout" else " nb-" + name)
    # The parser drops the newline that follows <pre>, so the first line keeps its indentation.
    return '<pre class="%s">\n%s</pre>' % (css, html.escape(text, quote=False))


def make_preview(image):
    if image.mode not in ("RGB", "L"):
        flat = Image.new("RGB", image.size, (255, 255, 255))
        rgba = image.convert("RGBA")
        flat.paste(rgba, mask=rgba.split()[3])
        image = flat
    width, height = image.size
    if width > PREVIEW_MAX_WIDTH:
        image = image.resize((PREVIEW_MAX_WIDTH, round(height * PREVIEW_MAX_WIDTH / width)), Image.LANCZOS)
    buffer = io.BytesIO()
    image.save(buffer, "JPEG", quality=PREVIEW_QUALITY, optimize=True, progressive=True)
    return buffer.getvalue(), image.size


def image_block(data, page, writer):
    mime = "image/png" if "image/png" in data else "image/jpeg"
    raw = base64.b64decode(text_of(data[mime]))
    number = len(page.images) + 1
    stem = "%s-%02d" % (page.slug, number)
    original = "img/%s.%s" % (stem, "png" if mime == "image/png" else "jpg")
    writer.write(OUT / original, raw)
    image = Image.open(io.BytesIO(raw))
    image.load()
    width, height = image.size
    shown, shown_bytes, shown_size = original, len(raw), (width, height)
    if len(raw) > PREVIEW_MIN_BYTES:
        preview, preview_size = make_preview(image)
        if len(preview) <= PREVIEW_MAX_RATIO * len(raw):
            shown, shown_bytes, shown_size = "img/%s.preview.jpg" % stem, len(preview), preview_size
            writer.write(OUT / shown, preview)
    page.images.append({"original": "notebook/" + original, "original_bytes": len(raw),
                        "shown": "notebook/" + shown, "shown_bytes": shown_bytes,
                        "width": width, "height": height})
    title = "Open the original image (%s, %d × %d, %s)" % (
        "PNG" if mime == "image/png" else "JPEG", width, height, human(len(raw)))
    return ('<p class="nb-figure"><a href="%s" title="%s"><img src="%s" width="%d" height="%d" '
            'loading="lazy" alt="%s, figure %d"></a></p>'
            % (original, title, shown, shown_size[0], shown_size[1], page.label, number))


def markdown_block(text, page, where):
    text = text.strip("\n")
    chunks = split_fences(text)
    code = [chunk for is_code, chunk in chunks if is_code]
    if code and not any(chunk.strip() for is_code, chunk in chunks if not is_code):
        # Nothing but fenced code: a listing printed by sl.show_source. Collapsed, like a code cell.
        page.counts["listings"] += 1
        lines = sum(chunk.count("\n") - 1 for chunk in code)
        names = re.findall(r"^(?:def|class) (\w+)", text, re.M)
        summary = "Library source"
        if names:
            summary += ": " + ", ".join("<code>%s</code>" % name for name in names[:3])
        summary += " · " + plural(lines, "line")
        return '<details class="nb-code nb-source">\n<summary>%s</summary>\n\n%s\n\n</details>' % (summary, text)
    return '<div class="nb-output nb-md">\n\n%s\n\n</div>' % convert_markdown(text, page, where)


def output_blocks(cell, index, page, writer):
    blocks, pending, pending_name = [], [], None

    def flush():
        if pending:
            blocks.append(stream_block("".join(pending), page, pending_name))
            pending.clear()

    for number, output in enumerate(cell.get("outputs", [])):
        where = "cell %d, output %d" % (index, number)
        kind = output["output_type"]
        if kind == "stream":
            if pending and output["name"] != pending_name:
                flush()
            pending_name = output["name"]
            pending.append(text_of(output["text"]))
            continue
        flush()
        if kind in ("display_data", "execute_result"):
            data = output.get("data", {})
            if "image/png" in data or "image/jpeg" in data:
                blocks.append(image_block(data, page, writer))
            elif "text/markdown" in data:
                blocks.append(markdown_block(text_of(data["text/markdown"]), page, where))
            elif "text/plain" in data and "text/html" not in data:
                blocks.append(stream_block(text_of(data["text/plain"]), page))
            else:
                die("%s: no rule for an output of the types %s" % (where, sorted(data)))
        elif kind == "error":
            blocks.append(stream_block("\n".join(output.get("traceback", [])), page, "error"))
        else:
            die("%s: unknown output type %r" % (where, kind))
    flush()
    return blocks


def render(page, writer):
    page.blocks.append("<!-- Generated by docs/nb2book.py from jupyter-notebook/sheet_dynamics.ipynb. Do not edit. -->")
    for index, cell in page.cells:
        source = text_of(cell["source"])
        if cell["cell_type"] == "markdown":
            page.counts["markdown_cells"] += 1
            page.blocks.append(convert_markdown(source, page, "cell %d" % index))
        elif cell["cell_type"] == "code":
            page.blocks.append(code_block(source, page))
            page.blocks.extend(output_blocks(cell, index, page, writer))
        else:
            die("cell %d: unknown cell type %r" % (index, cell["cell_type"]))
    writer.write(OUT / (page.slug + ".md"), ("\n\n".join(page.blocks) + "\n").encode("utf-8"))


# --------------------------------------------------------------------------------------------------
# Files
# --------------------------------------------------------------------------------------------------

class Writer:
    """Writes a file only if its content changed, and remembers what belongs to this run."""

    def __init__(self):
        self.kept = set()
        self.written = 0

    def write(self, path, data):
        self.kept.add(path)
        if path.is_file() and path.read_bytes() == data:
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        self.written += 1

    def remove_stale(self, *roots):
        removed = 0
        for root in roots:
            if not root.is_dir():
                continue
            for path in sorted(root.rglob("*"), reverse=True):
                if path.is_file() and path not in self.kept:
                    path.unlink()
                    removed += 1
                elif path.is_dir() and not any(path.iterdir()):
                    path.rmdir()
        return removed


def check_summary(pages):
    """Every generated chapter must be in SUMMARY.md, and SUMMARY.md must not name one that is gone."""
    if not SUMMARY.is_file():
        die("%s is missing" % SUMMARY.relative_to(HERE))
    listed = set(re.findall(r"\]\((notebook/[^)#]+\.md)\)", SUMMARY.read_text(encoding="utf-8")))
    made = {"notebook/%s.md" % page.slug for page in pages}
    problems = []
    if made - listed:
        problems.append("not listed in src/SUMMARY.md: " + ", ".join(sorted(made - listed)))
    if listed - made:
        problems.append("listed in src/SUMMARY.md but not in the notebook: " + ", ".join(sorted(listed - made)))
    if problems:
        die("the chapters and the table of contents disagree\n             " + "\n             ".join(problems))


def main():
    parser = argparse.ArgumentParser(description="Turn the notebook into the chapters of this mdBook.")
    parser.add_argument("--notebook", type=Path, default=NOTEBOOK, help="default: %(default)s")
    args = parser.parse_args()
    if not args.notebook.is_file():
        die("no notebook at %s" % args.notebook)

    with open(args.notebook, encoding="utf-8") as handle:
        cells = json.load(handle)["cells"]

    pages = split_pages(cells)
    writer = Writer()
    slugs = set()
    for page in pages:
        identify(page)
        if page.slug in slugs:
            die("two pages would be written to %s.md" % page.slug)
        slugs.add(page.slug)
        render(page, writer)
    check_summary(pages)

    if PAPER_PDF.is_file():
        writer.write(PAPER_OUT / PAPER_PDF.name, PAPER_PDF.read_bytes())
    else:
        die("no paper at %s (build it with paper/build.sh)" % PAPER_PDF)
    removed = writer.remove_stale(OUT, PAPER_OUT)

    def total(key):
        return sum(page.counts[key] for page in pages)

    manifest = {
        "generator": "docs/nb2book.py",
        "notebook": "jupyter-notebook/" + args.notebook.name,
        "preview": {"min_bytes": PREVIEW_MIN_BYTES, "max_width": PREVIEW_MAX_WIDTH,
                    "quality": PREVIEW_QUALITY, "max_ratio": PREVIEW_MAX_RATIO},
        "paper": "paper/" + PAPER_PDF.name,
        "totals": {"cells": len(cells), "pages": len(pages),
                   "markdown_cells": total("markdown_cells"), "code_cells": total("code_cells"),
                   "listings": total("listings"), "streams": total("streams"), "tables": total("tables"),
                   "images": sum(len(page.images) for page in pages),
                   "previews": sum(1 for page in pages for im in page.images if im["shown"] != im["original"]),
                   "formulas": sum(len(page.formulas) for page in pages)},
        "pages": [{"slug": page.slug, "title": page.title, "section": page.section,
                   "source": "notebook/%s.md" % page.slug, "html": "notebook/%s.html" % page.slug,
                   "cells": [page.cells[0][0], page.cells[-1][0]], **page.counts,
                   "images": page.images, "formulas": page.formulas} for page in pages],
    }
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST.write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")

    print("%-9s %5s %5s %8s %6s %7s %9s %11s  %s" % ("page", "cells", "code", "formulas", "tables", "images",
                                                    "shown", "originals", "title"))
    for page in pages:
        print("%-9s %5d %5d %8d %6d %7d %9s %11s  %s" % (
            page.slug, len(page.cells), page.counts["code_cells"], len(page.formulas), page.counts["tables"],
            len(page.images), human(sum(im["shown_bytes"] for im in page.images)),
            human(sum(im["original_bytes"] for im in page.images)), page.title))
    totals = manifest["totals"]
    shown = sum(im["shown_bytes"] for page in pages for im in page.images)
    originals = sum(im["original_bytes"] for page in pages for im in page.images)
    print("nb2book.py: %d cells -> %d pages; %d code cells, %d library listings, %d formulas, %d tables"
          % (totals["cells"], totals["pages"], totals["code_cells"], totals["listings"], totals["formulas"],
             totals["tables"]))
    print("nb2book.py: %d images, %d of them with a preview; the pages load %s where the originals are %s"
          % (totals["images"], totals["previews"], human(shown), human(originals)))
    print("nb2book.py: %s written, %s unchanged, %s removed"
          % (plural(writer.written, "file"), plural(len(writer.kept) - writer.written, "file"),
             plural(removed, "stale file")))


if __name__ == "__main__":
    main()
