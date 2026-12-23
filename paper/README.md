# Sheet dynamics: the paper

*Sheet dynamics. Escape-time fractals of multivalued maps on the universal cover*: a mathematical paper (53 pages, A4) built on the results of the notebook in [`../jupyter-notebook`](../jupyter-notebook/). This directory holds the LaTeX sources, the scripts that feed them and the built PDF, `sheet-dynamics.pdf`, which is kept in git beside its sources.

**All commands in this file are run from this directory** (`paper/`).

## Quick start

```
./build.sh
```

writes `sheet-dynamics.pdf`. A build from nothing takes a few seconds; the raster figures are stored in `figures/` and are not computed again.

## Requirements

**For the build:**

- `bash` and `python3`. The build scripts use the standard library only: no package and no virtual environment is needed.
- A LaTeX installation with `pdflatex`, `bibtex` and `latexmk`. On Debian and Ubuntu:

  ```
  sudo apt install latexmk texlive-latex-extra texlive-science texlive-pictures texlive-plain-generic lmodern
  ```

  The list was derived from the files that the build reads with TeX Live 2023; these packages bring `texlive-latex-base` and `texlive-latex-recommended` with them. On macOS, MacTeX holds everything. The LaTeX packages in use are amsmath, mathtools, microtype, booktabs, tabularx, multirow, xcolor, caption and subcaption, enumitem, TikZ and pgfplots, algorithm and algpseudocode, natbib, hyperref, cleveref and the Latin Modern fonts.
- The notebook project in `../jupyter-notebook`, for its results files. Its Python environment is not needed.
- `git` is optional. It supplies the revision that the PDF names; without it the PDF says `unknown`.

Without `latexmk` the script runs `pdflatex` and `bibtex` itself (tested). Without either it tries `tectonic` (written, not tested).

**To render the raster figures again** (`./build.sh --figures`), also:

- Python with the `venv` module (`sudo apt install python3-venv` on Debian and Ubuntu). Python 3.9 to 3.12 gets the versions pinned by the notebook; the upper limit comes from numba 0.60.0. With another Python `scripts/setup_env.sh` falls back to unpinned versions.
- About 500 MB of disk for `.venv/`, and internet access while `pip` installs it.

## Commands

**`build.sh`:**

| Command | What it does |
|---|---|
| `./build.sh` | Numbers and tables from `../jupyter-notebook/results/*.json`, the self-check, LaTeX |
| `./build.sh --figures` | Also renders the raster figures again through `../jupyter-notebook/sheetlib.py` (about a minute and a half) |
| `./build.sh --no-check` | Skips `scripts/check_claims.py` |
| `./build.sh --clean` | Deletes `build/` and `generated/` first |
| `./build.sh --help` | Prints the options |

The options combine, for example `./build.sh --clean --figures`. An unknown option stops the script with status 2.

**Environment variables**, each for one run:

| Variable | Effect |
|---|---|
| `REPO_URL=... ./build.sh` | Overrides `REPO_URL` of `paper.conf` |
| `REPO_BRANCH=... ./build.sh` | Overrides `REPO_BRANCH` of `paper.conf` |
| `PYTHON=python3.12 ./build.sh` | The interpreter for the build scripts and, in `scripts/setup_env.sh`, the one `.venv` is made from. The default is `python3` |

**The scripts on their own:**

| Command | What it does |
|---|---|
| `python3 scripts/gen_numbers.py` | Writes `generated/numbers.tex`, the generated tables and the chart data, and prints how many numbers are defined and used. Exits with 1 if the text uses a key that is not defined |
| `python3 scripts/check_claims.py` | Runs the 40 numerical checks, one line `ok` or `FAIL` each. Exits with 1 if any fails |
| `python3 scripts/list_figures.py` | Lists the raster figures that the text includes and the file found for each |
| `python3 scripts/list_figures.py --missing` | Prints only those with no file in `figures/` |
| `bash scripts/setup_env.sh` | Creates `.venv` for `make_figures.py` |
| `.venv/bin/python scripts/make_figures.py` | Renders every raster figure and updates `figures/manifest.json` |
| `.venv/bin/python scripts/make_figures.py sheets gallery` | Renders only the figures whose name contains one of the words. The names are `principal-loci`, `seam-tree`, `three-rules`, `propagated`, `reference`, `sheets`, `tetration`, `gallery` |
| `latexmk -pdf -outdir=build paper.tex` | LaTeX alone, once `generated/` exists. The result is `build/paper.pdf`; only `build.sh` copies it to `sheet-dynamics.pdf` |

## How the build works

`build.sh` reads `paper.conf`, takes the revision from `git rev-parse --short HEAD` of the repository, and then runs six steps. A step that fails stops the build.

1. **The link.** Writes `generated/meta-repo.tex` (the macros `\repourl`, `\repobranch`, `\reporevision`, `\repolink` and `\repofile`) and `generated/repo.bib` (the bibliography entry of the repository).
2. **The numbers.** `scripts/gen_numbers.py` reads the twelve results files `S0`, `E1` … `E9`, `F1`, `F2` and writes `generated/numbers.tex` (366 numbers), three tables in `generated/tables/`, five data files for the charts in `generated/data/` and `generated/chart_seams_cuts.tex`.
3. **The self-check.** `scripts/check_claims.py` tests the closed-form statements of the paper numerically. `--no-check` skips it.
4. **The figures.** With `--figures`, `scripts/make_figures.py` renders the raster figures in `.venv`, which `scripts/setup_env.sh` creates first if it is missing. In every build `scripts/list_figures.py --missing` then makes sure that `figures/` holds each file the text includes.
5. **LaTeX.** `latexmk` runs `pdflatex` and `bibtex` as often as needed, with all by-products in `build/`.
6. **The log.** An undefined reference, an undefined citation or an unknown result key in `build/paper.log` stops the build. Otherwise `build/paper.pdf` is copied to `sheet-dynamics.pdf`.

## What the paper reads from the notebook

| File in `../jupyter-notebook/` | Read by | When |
|---|---|---|
| `results/*.json` | `scripts/gen_numbers.py` | every build |
| `sheetlib.py` (imported, never modified), `results/E2_centres.json`, `renders/*.png` | `scripts/make_figures.py` | `--figures` only |
| `requirements.txt` | `scripts/setup_env.sh` | when `.venv` is created |

Nothing outside this directory is written by any script here. `make_figures.py` calls the renderer with its cache off and sends the numba cache, the bytecode cache and the matplotlib configuration to `.cache/`.

If the notebook directory is renamed or moved, these are the places to change:

- `NOTEBOOK = ROOT / "jupyter-notebook"` in `scripts/gen_numbers.py` and in `scripts/make_figures.py`;
- `REQ=` in `scripts/setup_env.sh`;
- the `\repofile{jupyter-notebook/...}` paths in `sections/*.tex`: the `Data:` lines of the captions and the two appendices `A2-evidence.tex` and `A3-reproducibility.tex`.

`git grep -n jupyter-notebook -- .` lists every one of them, with the comments, the mentions in this file and the notes of `figures/manifest.json`.

## The repository link

The paper refers to the repository at the address in `paper.conf`:

```
REPO_URL=https://github.com/valera-rozuvan/fractal-math-001
REPO_BRANCH=main
```

Change it there and run `./build.sh` again: every link in the PDF and the bibliography entry follow.

In the text, `\repofile{path}` takes a path from the root of the repository, for example `\repofile{jupyter-notebook/results/E3.json}`. It prints the path and links it to `REPO_URL/blob/REPO_BRANCH/path`, so the path must exist in the repository on that branch for the link to work.

The PDF also names the git revision it was built from, which is `HEAD` at the time of the build. For the stored PDF to name a revision that holds its own sources, commit the sources, build, then commit the PDF.

## What is here

| Path | Content |
|---|---|
| `sheet-dynamics.pdf` | The built paper |
| `build.sh` | The build script |
| `paper.conf` | The address and the branch of the repository |
| `paper.tex`, `preamble.tex`, `meta.tex` | Main file, packages and macros, title and author |
| `sections/` | One file per section: `00-abstract.tex` … `13-acknowledgements.tex`, and the appendices `A1-metrics.tex`, `A2-evidence.tex`, `A3-reproducibility.tex` |
| `tikz/` | The diagram of the cover and the four charts (pgfplots) |
| `references.bib` | The bibliography |
| `figures/` | The twelve raster figures and `manifest.json` (what each one is, its size and SHA-256) |
| `scripts/gen_numbers.py` | `../jupyter-notebook/results/*.json` → `generated/numbers.tex`, tables, chart data |
| `scripts/check_claims.py` | Numerical checks of the closed-form statements of the paper |
| `scripts/make_figures.py` | The raster figures, through `../jupyter-notebook/sheetlib.py` |
| `scripts/setup_env.sh` | Creates `.venv` for `make_figures.py` |
| `scripts/list_figures.py` | Which figure files the text needs |
| `generated/`, `build/`, `.venv/`, `.cache/` | Derived; ignored by git |

## How the numbers get into the text

No measured number is typed into a `.tex` file. The text says `\res{E3.A.lift.cut}`; `gen_numbers.py` defines that key from a path in a results file and writes `generated/numbers.tex`, where every value is listed with its source. A key that the text uses and the script does not define stops the build. Three values that only the prose of the notebook states are in the block `MANUAL` of the script, each with its source.

To add a number:

1. In `scripts/gen_numbers.py`, define the key from the results file, with one of the formatters of the script: `put("E3.my.key", I(E3["block"]["field"]))`. `I` writes an integer with thousands separators, `F` and `FM` a fixed number of decimals, `P` a percentage, `S` a mantissa with a power of ten, `L` a list of integers.
2. In the text, write `\res{E3.my.key}`.
3. Run `./build.sh`. The first line of its output says how many keys are defined, used and unused.

## The three kinds of statement

Statements come in three kinds, and the paper keeps them apart: theorems, propositions, lemmas and corollaries are proved in the text; observations are computations of the notebook; conjectures and questions are open.

`check_claims.py` tests the formulas of the first kind numerically where a formula can be tested, and names each check by the LaTeX label of the statement. It is a guard against slips of sign, index and constant, not a proof, and existence statements such as the dichotomy theorem are not of that kind. Appendix B of the paper (`sections/A2-evidence.tex`) lists, for each observation, the results file and the blocks of it that the numbers come from.

## The figures

There are two kinds.

**Charts and the diagram** are drawn by LaTeX itself. `tikz/cover.tex` is a TikZ drawing; the four `tikz/chart-*.tex` are pgfplots charts whose data `gen_numbers.py` writes to `generated/data/*.dat` in every build.

**Raster figures** are the twelve JPEG files in `figures/`: seven computed pictures (`fig-*.jpg`) and the five pictures of the last figure (`gallery-*.jpg`), which are copies of `../jupyter-notebook/renders/*.png` reduced to a width of 1600 px. They are stored in git, so a normal build needs no scientific Python. `figures/manifest.json` records for each file what it shows, its size and its SHA-256.

To render them again:

```
bash scripts/setup_env.sh      # once: .venv with numpy, numba, scipy, matplotlib, pillow, mpmath
./build.sh --figures           # about a minute and a half; the first run compiles the kernels
```

`setup_env.sh` installs the versions pinned in `../jupyter-notebook/requirements.txt`, and only the packages that `sheetlib.py` uses, not the Jupyter stack. `./build.sh --figures` calls it by itself when `.venv` is missing.

A render is a function of its parameters with no random number in it. On the machine that made the stored files a new render reproduces them byte for byte (compare `git status figures/` before and after); on another machine or with other library versions the bytes may differ.

To add a raster figure, write a function `fig_<name>()` in `scripts/make_figures.py` that ends with `save(fig, "fig-<name>", "<what it shows>")`, add it to the dictionary `FIGURES`, and include it in a section with `\includegraphics{fig-<name>}` (`figures/` is on the graphics path).

## Editing the paper

| To change | Edit |
|---|---|
| The text of a section | `sections/NN-name.tex` |
| The order of the sections, or to add one | the `\input` lines of `paper.tex` |
| Title, subtitle, author, date | `meta.tex` |
| Packages, macros, theorem environments, colours | `preamble.tex` |
| The bibliography | `references.bib`. The entry `repo` is generated: cite it with `\cite{repo}` and do not add it by hand |
| A measured number | never in the text; see "How the numbers get into the text" |

The statement environments are `theorem`, `proposition`, `lemma`, `corollary`, `conjecture`, `definition`, `observation`, `question`, `example` and `remark`, all on one counter per section.

## Cleaning

`./build.sh --clean` deletes `build/` and `generated/` and builds again. Everything derived can be deleted and comes back: `build/` and `generated/` with the next build, `.venv/` and `.cache/` with the next `./build.sh --figures`.

## Troubleshooting

| What you see | What to do |
|---|---|
| `build.sh: no LaTeX engine found` | Install LaTeX, see Requirements |
| `! LaTeX Error: File '….sty' not found.` | A TeX package is missing; install the list of Requirements |
| `gen_numbers.py: the text uses keys that are not defined` | A `\res{key}` has no `put("key", …)` in `scripts/gen_numbers.py`: add it or correct the name |
| `FileNotFoundError` or `KeyError` from `gen_numbers.py` | A results file is not where the script looks (was the notebook directory moved?), or it no longer holds a block that the script reads |
| `check_claims.py: n failed` | The lines marked `FAIL` name the label of the statement whose formula and check disagree. `--no-check` builds the PDF anyway |
| `build.sh: figure files are missing; run ./build.sh --figures` | The text includes a figure that `figures/` does not hold |
| `build.sh: unresolved references, citations or result keys` | The lines above the message name the `\ref`, `\cite` or `\res` with no target |
| `build.sh: REPO_URL is empty (paper.conf)` | Give `REPO_URL` a value in `paper.conf` |
| `setup_env.sh: a pinned version has no wheel for this Python; installing unpinned` | Not an error: the newest versions were installed instead. The figures may then differ from the stored ones |
| `python3 -m venv` fails with `ensurepip is not available` | `sudo apt install python3-venv` |
| LaTeX stops on an error that survives a fix | Old by-products in `build/`: run `./build.sh --clean` |
