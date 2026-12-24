# Sheet dynamics: the docs site

The notebook of [`../jupyter-notebook`](../jupyter-notebook/) as a website of several pages, built with [mdBook](https://rust-lang.github.io/mdBook/):

**<https://valera-rozuvan.github.io/fractal-math-001/>**

The notebook can also be exported as a single static page, but that page is 60 MB, because every picture is embedded in it. Here each part and each experiment is a page of its own (25 to 215 KB of HTML), and the pictures are separate files that load when they are scrolled to.

This directory holds the sources of the site: the configuration, the converter that turns the notebook into chapters, and the two hand-written pages. The chapters themselves and the built site are generated and are not kept on this branch. The built site lives on the branch `gh-pages`, which GitHub Pages serves.

**All commands in this file are run from this directory** (`docs/`).

## Quick start

```
./setup.sh        # once: mdbook, Node.js, a Python environment with Pillow
./build.sh        # notebook → chapters → site in book/, then the checks
node serve.mjs    # http://localhost:8080/fractal-math-001/
```

A build takes about three seconds.

## What the site holds

| Page | File | From the notebook |
|---|---|---|
| Sheet dynamics | `src/index.md`, written by hand | nothing: the landing page, with the links to the paper and to the repository |
| Overview and setup | `notebook/overview.md` | the title cell and the setup cell |
| Part 0. Source material | `notebook/part-0.md` | section `P0`, first part |
| Part 1. Theory | `notebook/part-1.md` | section `P0`, second part |
| Part 2. Experiments | `notebook/part-2.md` | the cell that opens Part 2 |
| E1 … E9 | `notebook/e1.md` … `notebook/e9.md` | sections `E1` … `E9` |
| Part 3. Final suggested solution | `notebook/part-3.md` | section `F1` |
| Part 4. Gallery | `notebook/part-4.md` | section `F2` |

The site also serves the built paper, at `paper/sheet-dynamics.pdf`.

## Requirements

- **Linux**, x86_64 or arm64. `setup.sh` downloads the mdBook binary for these two. On another system install mdBook 0.5.4 and Node.js 22 by other means and create `.venv` by hand (see Setup).
- **`bash`, `curl`, `tar`, `git`.**
- **Python 3.9 or later** with the `venv` module. On Debian and Ubuntu the module is a package of its own: `sudo apt install python3-venv`.
- **Internet access** during the setup. A build needs none.
- **About 140 MB of disk**: 34 MB for `.venv/`, 48 MB for the generated chapters and images, 61 MB for the built site.
- **The notebook and the built paper** in their places: `../jupyter-notebook/sheet_dynamics.ipynb` and `../paper/sheet-dynamics.pdf`. Both are in the repository. The Python environments of the notebook and of the paper are not needed.

What the three tools are for:

| Tool | Version | Used by | For |
|---|---|---|---|
| mdBook | 0.5.4, pinned in `setup.sh` | `build.sh` | turns the Markdown chapters into the site |
| Python with Pillow | Pillow 11.3.0, pinned in `requirements.txt` | `nb2book.py` | turns the notebook into chapters; Pillow makes the image previews |
| Node.js | 22, named in `.nvmrc` | `check.mjs`, `serve.mjs` | checks the built site; serves the preview |

## Setup

```
./setup.sh
```

It installs the following and skips whatever is already there:

- `mdbook`, a prebuilt binary, into `~/.local/bin`;
- [nvm](https://github.com/nvm-sh/nvm) and the newest Node.js of the version named in `.nvmrc`;
- `.venv/` in this directory, with the packages of `requirements.txt`.

Open a new terminal afterwards, so that nvm is loaded.

The script is safe to run again. Three variables change what it installs: `MDBOOK_VER`, `NVM_VER`, and `PYTHON` (the interpreter that `.venv` is made from, `python3` by default), for example `PYTHON=python3.12 ./setup.sh`.

To create the Python environment by hand:

```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Build

```
./build.sh
```

Three steps; one that fails stops the build.

1. **`nb2book.py`** reads the notebook and writes the chapters to `src/notebook/`, the images to `src/notebook/img/` and a copy of the paper to `src/paper/`. It prints one line per page: cells, formulas, tables, images.
2. **`mdbook build`** empties `book/` and writes the site into it.
3. **`check.mjs`** compares the built site with what `nb2book.py` wrote. See "The checks" below.

The steps can be run on their own:

| Command | What it does |
|---|---|
| `.venv/bin/python nb2book.py` | Writes the chapters, the images and `.build/manifest.json` |
| `.venv/bin/python nb2book.py --notebook PATH` | The same, from another notebook file |
| `mdbook build` | Builds `book/` from `src/` |
| `node check.mjs` | Checks `book/` against `.build/manifest.json` |

The notebook is only read. Nothing outside this directory is written.

## Preview

**As GitHub Pages will serve it:**

```
node serve.mjs          # http://localhost:8080/fractal-math-001/
```

`serve.mjs` serves `book/` under the `site-url` prefix of `book.toml` and answers unknown addresses with `404.html`, like a GitHub Pages project site. Use `PORT=9000 node serve.mjs` for another port. Stop it with `Ctrl+C`.

**With live reload,** while editing `src/index.md`, `src/SUMMARY.md` or the files in `theme/`:

```
mdbook serve --open     # http://localhost:3000
```

It rebuilds when a file under `src/` or `theme/` changes. It does not run `nb2book.py`, so run `./build.sh` once before it. It writes a live-reload build into `book/`; that build must not be published, and it is not: `deploy.sh` always builds again first, and `check.mjs` refuses a live-reload build.

## Publish

```
./deploy.sh             # build, check, commit the site to the local branch gh-pages
./deploy.sh <remote>    # the same, then: git push <remote> gh-pages
```

`deploy.sh` runs `./build.sh` and then commits the content of `book/` to the branch `gh-pages`. It does this with git plumbing and a temporary index: no branch is checked out, and the working tree and the index of the branch you are on are not touched. Every commit has the same one-line message, `publish docs`; the revision of the sources is noted only in the local reflog (`git reflog gh-pages`). If `commit.gpgsign` is true for the repository, the commit is signed with the key that `git commit` would use.

- The first run creates `gh-pages`. The branch shares no history with `main` and holds only the site.
- Later runs add one commit each. A run that builds the same site says so and commits nothing.
- It pushes only when a remote is named. With a remote it first fetches that remote's `gh-pages` and continues from it, so the site can be deployed from more than one machine.
- If the local branch and the remote branch each have a commit that the other lacks, it stops and says how to continue from the remote.

**Once, on GitHub:** Settings → Pages → Build and deployment → Source: "Deploy from a branch", branch `gh-pages`, folder `/ (root)`. The site appears at the address above about a minute after a push.

The address is in three places: `site-url` and `git-repository-url` in `book.toml`, the links of `src/index.md`, and the two README files. If the repository is renamed, change it there. `site-url` must be `/<repository name>/`.

## How the conversion works

`nb2book.py` works from the notebook file, with the outputs that are stored in it. No cell is run.

**Pages.** A page starts where the section tag of the cells changes and at every Markdown cell that begins with a level-1 heading. The page is named after the heading that opens it: `Part N.` gives `part-N.md`, `E<n>` gives `e<n>.md`, the first cell gives `overview.md`. `src/SUMMARY.md` lists the pages by hand, and the converter stops if the two disagree, in either direction.

**Markdown cells** are copied. On the pages of the experiments every heading moves up one level, so that `## E1 — …` becomes the title of the page. A `<` in the prose is written as `&lt;`: the notebook's Markdown holds no HTML.

**Formulas.** mdBook's Markdown parser knows nothing about `$…$` and would damage the TeX: `_` and `*` become emphasis, `\,` loses its backslash, `|` ends a table cell. The converter therefore finds every `$…$` and `$$…$$` outside code and writes it as

```
<span class="nb-math">…</span>            <span class="nb-math nb-display">…</span>
```

with each character of the TeX that is not a letter, a digit or a space written as a numeric HTML entity. Markdown then sees plain text, and the browser gives the original TeX to [KaTeX](https://katex.org/), which `theme/notebook.js` calls for every such element. A `$` that opens no formula stops the converter; a literal dollar sign is written `\$`, as in Jupyter.

**Code cells** become a Python code block inside `<details class="nb-code">`, closed until it is clicked. The line that opens it reads "Code · N lines", followed by the comment that begins the cell, if there is one. The button under the title of a page opens or closes all of them.

**Outputs** follow their cell in the order of the notebook:

| Output | Becomes |
|---|---|
| Text printed by the cell | One `<pre class="nb-stream">`. The notebook stores the text of a cell in many pieces, mostly one per line; they are joined |
| An image | A file and a `<img>`; see below |
| Markdown, for example a table | Markdown, with its formulas treated as above |
| A listing of library code, printed by `sl.show_source` | A collapsed block like a code cell, labelled "Library source" with the name of the function |

**Images.** Each image is written to `src/notebook/img/<page>-<nn>.png` or `.jpg`, byte for byte as the notebook stores it. An image over 300 KB also gets a JPEG preview (quality 85, at most 1600 pixels wide) named `<page>-<nn>.preview.jpg`. The page shows the preview only if it is at most 70% of the size of the original; otherwise it shows the original. Every picture is a link to its original, carries its `width` and `height`, so the text does not jump when it arrives, and loads only when it is scrolled to. The four numbers are constants at the top of `nb2book.py`. At present 17 of the 83 images are shown as previews, and the pages load 17.9 MB of pictures where the originals are 40.8 MB; the gallery page loads 2.0 MB where it would load 17.3 MB.

**Repeated runs.** A file is rewritten only if its content changed, and a file in `src/notebook/` or `src/paper/` that the run did not produce is deleted. Two builds from the same notebook give the same site, byte for byte.

## The checks

`check.mjs` reads `.build/manifest.json`, the record that `nb2book.py` keeps of what it wrote, and tests the built site against it:

- every formula of the notebook is in its page and in `print.html`, in order, with exactly its TeX;
- the vendored KaTeX parses every formula;
- every page has its code cells, library listings, text outputs, tables and images;
- no `$` of a formula is left in the prose, and no `**` of unrendered Markdown;
- every image and every preview is in the site with the size that was written;
- every local link and image address of every page points at a file of the site;
- the KaTeX files, the paper and `.nojekyll` are there, and the site is not a live-reload build.

It prints the size of each page and ends with `check.mjs: all N tests passed`, or lists what is wrong and exits with status 1.

## Changing things

| To change | Edit |
|---|---|
| The text, the code or a picture of a notebook page | The notebook, through its entry files; see [`../jupyter-notebook/README.md`](../jupyter-notebook/README.md). Then `./build.sh`. Never the files in `src/notebook/`: the next build overwrites them |
| The landing page | `src/index.md` |
| The sidebar: order and titles of the pages | `src/SUMMARY.md` |
| Title, description, themes, search, the address of the site | `book.toml` |
| The look of code cells, outputs, figures, tables; the width of the text | `theme/notebook.css` |
| How formulas are rendered; the "Show all code" button | `theme/notebook.js` |
| What a cell or an output is turned into; the preview sizes | `nb2book.py` |

A new section of the notebook needs one line in `src/SUMMARY.md`. If its opening heading is neither `# Part N. …` nor `## E<n> …`, it also needs a rule in `identify()` of `nb2book.py`.

The landing page is ordinary Markdown and is not converted, so a `$…$` in it is not a formula.

## What is here

| Path | Content |
|---|---|
| `README.md` | This file |
| `book.toml` | The configuration of mdBook |
| `src/SUMMARY.md` | The table of contents: the sidebar and the order of the pages |
| `src/index.md` | The landing page |
| `src/assets/katex/` | KaTeX: `katex.min.js`, `katex.min.css`, the fonts as `.woff2`, `LICENSE` |
| `theme/head.hbs` | Added to the `<head>` of every page: loads KaTeX |
| `theme/notebook.css`, `theme/notebook.js` | Layout and behaviour of the notebook pages |
| `nb2book.py` | The converter: notebook → chapters, images, manifest |
| `check.mjs` | The checks of the built site |
| `build.sh` | `nb2book.py`, `mdbook build`, `check.mjs` |
| `serve.mjs` | Serves `book/` locally the way GitHub Pages will |
| `deploy.sh` | Build, then commit `book/` to the branch `gh-pages` |
| `setup.sh` | Installs mdbook, nvm, Node.js and `.venv/` |
| `requirements.txt`, `.nvmrc` | The Python package and the Node.js version that `setup.sh` installs |
| `.gitignore` | Ignores everything in the next table |

Generated, ignored by git, and back after `./setup.sh` and `./build.sh`:

| Path | Content | Written by |
|---|---|---|
| `src/notebook/` | The fifteen chapters and `img/` with 83 images and 17 previews | `nb2book.py` |
| `src/paper/` | A copy of `../paper/sheet-dynamics.pdf` | `nb2book.py` |
| `.build/manifest.json` | What `nb2book.py` wrote, for `check.mjs` | `nb2book.py` |
| `book/` | The built site: 177 files, 61 MB | `mdbook build` |
| `.venv/` | Python with Pillow | `setup.sh` |

## Where this comes from

The setup follows a template for mdBook projects: `book.toml`, `setup.sh`, `serve.mjs`, `deploy.sh` and `.nvmrc` started as its files. What differs here:

- the chapters are generated from the notebook and are not written by hand;
- the built site goes to the branch `gh-pages` and is not committed to a `docs/` directory on `main`;
- there is no Mermaid: the notebook has no diagram, and its script would add 2.7 MB to every page;
- KaTeX, the collapsed code cells and the checks are new.

## KaTeX

KaTeX 0.19.1 is kept in `src/assets/katex/`, so the site loads nothing from another server. The files are those of the npm package `katex` (`dist/katex.min.js`, `dist/katex.min.css`, `dist/fonts/*.woff2`, `LICENSE`), unchanged:

```
fa140498b8cfc8302cbe5e7cb1bdbc1f952bc38b3fa258ede09e73edbf9a74bc  katex.min.js
00e0b094171b07f58422075f469b4feac2b2f7bce1aeec943c08da4d697f4dcf  katex.min.css
```

The stylesheet also names `.woff` and `.ttf` fonts, which are not kept: a browser that reads `.woff2` never asks for them.

To move to another version, replace these files with those of the new package and run `./build.sh`: `check.mjs` parses every formula of the notebook with the new version and reports any that it rejects.

## Troubleshooting

| What you see | What to do |
|---|---|
| `build.sh: there is no .venv in this directory.` | Run `./setup.sh` |
| `build.sh: mdbook was not found.` or `node was not found.` | Run `./setup.sh`, then open a new terminal |
| `Could not create .venv` from `setup.sh` | Install the `venv` module: `sudo apt install python3-venv` |
| `nb2book.py: Pillow is not installed for this Python` | The script was run with another Python: use `.venv/bin/python nb2book.py` |
| `nb2book.py: the chapters and the table of contents disagree` | The notebook has a section that `src/SUMMARY.md` does not list, or the other way round: bring `src/SUMMARY.md` in line |
| `nb2book.py: cell N opens a page that is neither a part nor an experiment` | A new kind of opening heading: add a rule to `identify()` in `nb2book.py` |
| ``nb2book.py: … a `$` near line N of the text opens no formula`` | A dollar sign without a partner in a Markdown cell: write `\$` for a literal one |
| `nb2book.py: … no rule for an output of the types …` | A cell has an output of a kind the notebook did not have before (HTML, for example): add a rule to `output_blocks()` |
| `nb2book.py: no paper at …` | `../paper/sheet-dynamics.pdf` is missing: build it with `./build.sh` in `../paper` |
| `mdbook build` stops at a missing chapter | `src/notebook/` is empty or stale: run `./build.sh`, which writes it first |
| `check.mjs: … KaTeX cannot render formula …` | The formula uses a command that KaTeX does not have: change it in the notebook's entry file |
| `check.mjs: … formulas, the notebook has …` or `formula N differs` | A formula was damaged between the converter and the page: a case that `protect_prose()` in `nb2book.py` does not cover yet |
| ``check.mjs: … written by `mdbook serve` `` | `book/` holds a live-reload build: run `./build.sh` |
| A page shows TeX source in place of formulas | `assets/katex/katex.min.js` did not load: look at the browser's console and network tab |
| `deploy.sh: there is no git remote named '…'` | `git remote -v` lists the remotes; add GitHub with `git remote add github <address>` |
| `deploy.sh: the local gh-pages and …/gh-pages have diverged` | Another machine deployed, and this one has an unpushed deploy of its own: `git branch -f gh-pages <remote>/gh-pages`, then `./deploy.sh <remote>` again |
| On GitHub the "page not found" page has no styling and its links are dead | `site-url` in `book.toml` is not `/<repository name>/`. The other pages use relative addresses and do not depend on it |
