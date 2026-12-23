# Sheet dynamics: the notebook

A study of fractals with branch cuts (`z → z^p + c` for non-integer `p`, tetration), started from three Discord screenshots. The work was done one experiment per session and is collected in a single Jupyter notebook, `sheet_dynamics.ipynb`. This directory holds the notebook and everything it is built from. The paper that reports its results is in [`../paper`](../paper/).

`session-plan.md` is the source of truth: the theory, the session specs, the status board and the handoff log. Read it before changing anything.

**All commands in this file are run from this directory** (`jupyter-notebook/`). They are written for Linux and macOS.

## What the notebook holds

| Part | Section | Content |
|---|---|---|
| 0 | `P0` | Source material: the three screenshots and what is taken from each |
| 1 | `P0` | Theory: the lifted iteration and nine claims, C1 to C9 |
| 2 | `E1` … `E9` | One entry per experiment: question, prediction, method, results, verdict, what is carried forward |
| 3 | `F1` | Final suggested solution |
| 4 | `F2` | Gallery of five renders with their parameters |

The experiments of Part 2:

| Section | Experiment |
|---|---|
| `E1` | Baseline: principal-branch cuts, scenes, cut metric |
| `E2` | Branch points and monodromy |
| `E3` | Lifted iteration and the precision horizon |
| `E4` | Neighbour continuation |
| `E5` | Perturbation |
| `E6` | Unrolled sheets: periodicity, Roberts link, spiral view |
| `E7` | Tetration, exponentials, complex exponents |
| `E8` | Noise threads: hashes, circle maps, twists |
| `E9` | Rendering: colouring, sampling, dither |

The notebook has 244 cells (122 of them code) in twelve sections and is 56 MB, because every output is embedded. It can be read without running a cell.

## Requirements

- **Python 3.9 to 3.12** with the `venv` module. On Debian and Ubuntu the module is a package of its own: `sudo apt install python3-venv`. The upper limit comes from the pinned numba 0.60.0, which has no build for a later Python.
- **About 700 MB of disk** for the environment, and internet access while `pip` installs it.
- **A web browser**, for JupyterLab.

Nothing has to be installed system-wide: Jupyter, numpy, numba and the rest go into `.venv/` in this directory.

The notebook was built with Python 3.9.6 on macOS (Apple M3 Pro, 12 cores), numpy 2.0.2, numba 0.60.0 and matplotlib 3.9.4, and the embedded outputs come from that machine. The setup below was also checked on Linux with Python 3.12.3: every pin of `requirements.txt` installs, the tests pass and `tools/nb.py check --gallery` is clean.

## Setup

```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

`requirements.txt` pins every package of the environment (115 lines, the output of `pip freeze`), so `pip` installs exactly the versions the notebook was built with. Every command in this file calls the environment by path (`.venv/bin/...`), so it does not have to be activated.

Then run the preflight. It is also the first thing to run at the start of every session:

```
.venv/bin/python -c "import numpy, numba, scipy, matplotlib, PIL, mpmath, nbclient, nbformat, jupytext, sheetlib; print('imports ok')"
.venv/bin/python -m pytest -q tests
.venv/bin/python tools/nb.py check
```

A healthy project prints `imports ok`, passes every test and ends with `check: clean`.

## View the notebook

**In JupyterLab (interactive):**

```
.venv/bin/jupyter lab sheet_dynamics.ipynb
```

This opens the notebook in the browser at `http://localhost:8888`. If no window opens, copy the URL with the token that the command prints. If port 8888 is taken, Jupyter picks the next free one and prints it. The file is large, so the first load takes a few seconds. Stop the server with `Ctrl+C` in the terminal.

The outputs are already embedded, so there is no need to run any cell. If you do run cells, run the `setup` cell (the second one) first. Its output names the kernel: it must read `kernel .venv/bin/python`.

**As a static page (read-only, no server):**

```
.venv/bin/jupyter nbconvert --to html sheet_dynamics.ipynb --output-dir scratch
xdg-open scratch/sheet_dynamics.html        # macOS: open scratch/sheet_dynamics.html
```

The page is one 60 MB HTML file with the pictures inside. `scratch/` is ignored by git, so the export does not end up in the repository.

## How the notebook is built

The notebook is not edited by hand. It is generated, section by section, from the source files in `entries/`, and `tools/nb.py` is the tool that does it:

```
entries/<ID>.py ──sync──▶ section <ID> of sheet_dynamics.ipynb ──run──▶ outputs in the notebook,
                                                                        results/<ID>.json, results/fig/
sheetlib.py ─── imported by the setup cell as `sl`, used by every entry
```

**Sections.** The notebook is a sequence of twelve sections, always in the order `P0`, `E1` … `E9`, `F1`, `F2`. Every cell carries the ID of its section as a tag. Each section has one source file: `entries/<ID>.py` or `entries/<ID>_<name>.py` (`P0` is `entries/P0_intro.py`).

**Entry files.** An entry file is a Python file in jupytext's py:percent format. A line `# %% [markdown]` starts a Markdown cell, whose text follows as comments, and a line `# %%` starts a code cell. They are plain text, so they diff and review well; the notebook itself does not.

**The setup cell.** One cell, in `entries/P0_intro.py` and tagged `setup`, holds the imports that every entry may rely on (`numpy as np`, `matplotlib.pyplot as plt`, `sheetlib as sl`, …) and prints the versions and the kernel. Every entry must run with only this cell before it. Entries share code through `sheetlib.py` and data through `results/`, never through the state of a kernel.

**`sync <ID>`** parses `entries/<ID>.py`, tags each cell with `<ID>` and replaces that section in the notebook, or inserts it at its place in the order if it is absent. Other sections and their outputs are untouched. A code cell whose source did not change keeps its outputs. `sync` runs nothing, and running it twice changes nothing.

**`run <ID>`** starts a fresh kernel in this directory, executes the `setup` cell and then the code cells of the section, and writes the outputs into the notebook. A cell may take up to 30 minutes. At the first cell that fails it stops, keeps the outputs produced so far (the error among them) and exits with status 1. **`run-all`** does the same for every code cell in order.

**`check`** validates the notebook: it loads, there is exactly one `setup` cell, every cell has a section tag, the sections are contiguous and in order, every code cell has been executed, no output is an error, and the file is under 100 MB. It warns when a section differs from its entry file. `check --gallery` also requires five embedded pictures in `F2` and five PNG files in `renders/`.

**What a run writes besides the notebook.** Each entry stores its numbers with `sl.save_result` in `results/<ID>.json` (`P0` writes `results/S0.json`) and its key figures in `results/fig/`. Candidates for the gallery go to `results/gallery_candidates.json`. `F2` writes the five pictures of `renders/`. `sl.render` keeps a cache in `results/gallery/*.npz`, which git ignores and which is rebuilt when missing. Some results hold measured run times, so a run changes those files even when nothing else changed.

**Compiled kernels.** The numerical kernels of `sheetlib.py` are compiled by numba on first use and cached in `__pycache__/`. The first run after the setup, and the first after `sheetlib.py` changed, is slower for that reason.

**From the entries alone.** The entry files hold everything but the outputs: `sync` of all twelve sections into an empty notebook gives the cells of `sheet_dynamics.ipynb` exactly, and `run-all` then fills in the outputs. The last full run from a clean kernel (session F2) took 1,753 s for the 122 code cells on the machine named above, eleven minutes of it for the five renders of Part 4.

```
for id in P0 E1 E2 E3 E4 E5 E6 E7 E8 E9 F1 F2; do .venv/bin/python tools/nb.py sync $id; done
.venv/bin/python tools/nb.py run-all
.venv/bin/python tools/nb.py check --gallery
```

## Changing an entry

Edit the file in `entries/`, never the notebook: `sync` overwrites the section from its entry file.

```
$EDITOR entries/E3.py
.venv/bin/python tools/nb.py sync E3
.venv/bin/python tools/nb.py run E3
.venv/bin/python tools/nb.py check
.venv/bin/python -m pytest -q tests        # if sheetlib.py changed
```

Three rules for `sheetlib.py`, from its own header: Python 3.9 syntax only; append-only for anything a finished entry uses, so changed behaviour goes into a new function; every public function has a test.

## Commands

**Notebook tool** (`<ID>` is a section: `P0`, `E1` … `E9`, `F1`, `F2`):

| Command | What it does |
|---|---|
| `.venv/bin/python tools/nb.py sync <ID>` | Rebuild one section from `entries/<ID>.py`; other sections are untouched |
| `.venv/bin/python tools/nb.py run <ID>` | Fresh kernel: run the `setup` cell, then that section, and store the outputs |
| `.venv/bin/python tools/nb.py run-all` | Fresh kernel: run the whole notebook (about half an hour, eleven minutes of it the five renders of Part 4) |
| `.venv/bin/python tools/nb.py check` | Validate the notebook; a healthy one ends with `check: clean` |
| `.venv/bin/python tools/nb.py check --gallery` | The same, and that Part 4 holds its five pictures and `renders/` its five files |
| `.venv/bin/python tools/nb.py --help` | The usage text |

Always call the tool with `.venv/bin/python`: the kernel that `run` starts is the interpreter that runs the tool.

**Viewing:**

| Command | What it does |
|---|---|
| `.venv/bin/jupyter lab sheet_dynamics.ipynb` | Open the notebook in JupyterLab |
| `.venv/bin/jupyter nbconvert --to html sheet_dynamics.ipynb --output-dir scratch` | Export it as one static HTML page |

**Tests:**

```
.venv/bin/python -m pytest -q tests
```

165 tests, about a minute and a half: `tests/test_core.py` for `sheetlib.py` and `tests/test_nb.py` for `tools/nb.py`. They write to temporary directories only. `pytest.ini` points pytest at `tests/` and silences two deprecation warnings of matplotlib and jupyter_client.

**Rebuild the environment** (if `.venv/` is missing or broken):

```
rm -rf .venv
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## What is here

| Path | Content |
|---|---|
| `session-plan.md` | Plan, theory, status board, handoff log |
| `sheet_dynamics.ipynb` | The notebook, built from `entries/`, outputs embedded |
| `entries/` | One source file per notebook section (`P0_intro.py`, `E1.py`, `E2.py`, …) in py:percent format |
| `sheetlib.py` | Shared kernels and helpers used by every entry |
| `tools/nb.py` | Tool that builds, runs and checks the notebook |
| `tests/`, `pytest.ini` | pytest tests for `sheetlib.py` and `tools/nb.py`, and their configuration |
| `results/` | `<ID>.json` per session, `E2_centres.json`, `E3_classes.npz`, `gallery_candidates.json`, figures in `fig/` |
| `backups/` | A copy of the notebook after each finished session (`sheet_dynamics.<ID>.ipynb`), made by hand at the end of the session |
| `renders/` | The five gallery renders of Part 4 as 3840 × 2400 PNG (`01_silk.png` … `05_necklace.png`); `tools/nb.py run F2` writes them again |
| `scratch/` | Throwaway exploration scripts and exports, ignored by git |
| `Screenshot *.png` | The three source screenshots, shown in Part 0 |
| `requirements.txt`, `.venv/` | Pinned packages and the environment built from them (`.venv/` is ignored by git) |
| `resume.txt` | A note: the command line that resumes a Claude Code session |
| `.gitignore` | Ignores `.venv/`, the caches, `scratch/` and `results/gallery/*.npz` |

## What the paper uses

[`../paper`](../paper/) reads files of this directory and writes none:

| File here | Read by | When |
|---|---|---|
| `results/*.json` | `paper/scripts/gen_numbers.py` | every build of the paper |
| `sheetlib.py`, `results/E2_centres.json`, `renders/*.png` | `paper/scripts/make_figures.py` | `./build.sh --figures` only |
| `requirements.txt` | `paper/scripts/setup_env.sh` | when the paper's own `.venv` is created |

So a change of a results file changes the numbers of the paper at its next build, and a key that the paper reads and no longer finds stops that build. The PDF also links to `sheetlib.py`, `sheet_dynamics.ipynb`, `entries/`, `results/`, `renders/` and `tests/` by their paths in the repository. If one of these is renamed or moved, the places to update are listed in [`../paper/README.md`](../paper/README.md).

## Running a session

Open Claude Code in this folder and say `Run session <ID> from session-plan.md`. Sessions run one per conversation, in the order of the status board in `session-plan.md`.

All twelve sessions of the status board (S0, E1 … E9, F1, F2) are done: the notebook is complete, from the source material (Part 0) to the gallery (Part 4).

## Troubleshooting

| What you see | What to do |
|---|---|
| `python3 -m venv .venv` fails with `ensurepip is not available` | Install the `venv` module: `sudo apt install python3-venv` |
| `pip` fails on a pinned package (`No matching distribution found`, or a build error for numba or llvmlite) | The Python is outside 3.9 to 3.12; create `.venv` with another one, for example `python3.12 -m venv .venv` |
| The `setup` cell prints `kernel NOT THE PROJECT VENV` | The kernel is not the Python of `.venv/`. Start JupyterLab with `.venv/bin/jupyter lab` and choose the kernel "Python 3 (ipykernel)" |
| `ModuleNotFoundError: No module named 'sheetlib'` in a cell | The kernel does not run in this directory; start JupyterLab from here |
| `check` warns `<ID> differs from its entry file - run sync and run` | The entry file was edited after the last `sync`: run `sync <ID>`, then `run <ID>` |
| `check` reports `<ID>: n code cells not executed` | The section was synced with changed code and not run: `run <ID>` |
| `expected exactly one entry file for <ID>` | `entries/` holds no file, or more than one, named `<ID>.py` or `<ID>_<name>.py` |
| `section <ID> has no code cells in the notebook; run sync first` | `run` was called for a section that is not in the notebook yet |
| A `run` stops with `FAILED <ID> <cell>` | The traceback is printed and stored in the notebook; fix the entry file, then `sync` and `run` again |
