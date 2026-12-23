# Sheet dynamics: the paper

A mathematical paper built on the results of the notebook in the parent directory. Everything
the paper needs is in this directory; nothing outside it is written by any script here.

## Build

```
./build.sh
```

writes `sheet-dynamics.pdf`. It needs `python3` (standard library only) and a LaTeX
installation with `latexmk` and `pdflatex` (TeX Live: `texlive-latex-extra`, `texlive-science`,
`texlive-pictures`, `texlive-fonts-recommended`, `latexmk`). Without `latexmk` it runs
`pdflatex` and `bibtex` itself (tested); without either it tries `tectonic` (written, not
tested).

| Command | What it does |
|---|---|
| `./build.sh` | numbers and tables from `../results/*.json`, the self-check, LaTeX |
| `./build.sh --figures` | also renders the raster figures again through `../sheetlib.py` |
| `./build.sh --no-check` | skips `scripts/check_claims.py` |
| `./build.sh --clean` | deletes `build/` and `generated/` first |

## The repository link

The paper refers to the repository at the address in `paper.conf`:

```
REPO_URL=https://github.com/valera-rozuvan/fractal-math
REPO_BRANCH=main
```

Change it there and run `./build.sh` again: every link in the PDF and the bibliography entry
follow. `REPO_URL=... ./build.sh` overrides the file for one run. The PDF also names the git
revision it was built from.

## What is here

| Path | Content |
|---|---|
| `paper.tex`, `preamble.tex`, `meta.tex` | main file, packages and macros, title and author |
| `sections/` | one file per section |
| `tikz/` | the diagram of the cover and the four charts (pgfplots) |
| `references.bib` | the bibliography |
| `figures/` | the raster figures and `manifest.json` (what each one is, SHA-256) |
| `scripts/gen_numbers.py` | `../results/*.json` → `generated/numbers.tex`, tables, chart data |
| `scripts/check_claims.py` | numerical checks of the closed-form statements of the paper |
| `scripts/make_figures.py` | the raster figures, through `../sheetlib.py` |
| `scripts/setup_env.sh` | creates `.venv` for `make_figures.py` |
| `scripts/list_figures.py` | which figure files the text needs |
| `generated/`, `build/`, `.venv/`, `.cache/` | derived; ignored by git |

## How the numbers get into the text

No measured number is typed into a `.tex` file. The text says `\res{E3.A.lift.cut}`;
`gen_numbers.py` defines that key from a path in a results file and writes
`generated/numbers.tex`, where every value is listed with its source. A key that the text uses
and the script does not define stops the build. Three values that only the prose of the
notebook states are in the last block of the script, each with its source.

Statements come in three kinds, and the paper keeps them apart: theorems, propositions, lemmas
and corollaries are proved in the text; observations are computations of the notebook;
conjectures and questions are open. `check_claims.py` tests the formulas of the first kind
numerically where a formula can be tested (it is a guard against slips, not a proof; existence
statements such as the dichotomy theorem are not of that kind), and names each check by the
LaTeX label of the statement.

## The figures

`figures/` holds the files the PDF includes, so a normal build needs no scientific Python.
To render them again:

```
bash scripts/setup_env.sh      # once: .venv with numpy, numba, scipy, matplotlib, pillow, mpmath
./build.sh --figures           # a few minutes; the first run compiles the kernels
```

`setup_env.sh` needs the `venv` module of Python (`apt install python3-venv` on Debian and
Ubuntu) and installs the versions pinned in `../requirements.txt`. The numba cache and all
other by-products go to `.cache/` in this directory. The five pictures of the last figure are
reduced copies of `../renders/*.png`.
