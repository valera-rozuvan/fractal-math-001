# Sheet dynamics

A study of fractals with branch cuts (`z → z^p + c` for non-integer `p`, tetration), started from three Discord screenshots. The work is done one experiment per session and collected in a single Jupyter notebook.

`session-plan.md` is the source of truth: the theory, the session specs, the status board and the handoff log. Read it before changing anything.

## View the notebook

All commands run from the project root.

**In JupyterLab (interactive):**

```
.venv/bin/jupyter lab sheet_dynamics.ipynb
```

This opens the notebook in the browser at `http://localhost:8888`. If no window opens, copy the URL with the token that the command prints. Stop the server with `Ctrl+C` in the terminal.

The outputs are already embedded, so there is no need to run any cell. If you do run cells, run the `setup` cell (the second one) first.

**As a static page (read-only, no server):**

```
.venv/bin/jupyter nbconvert --to html sheet_dynamics.ipynb --output-dir scratch
open scratch/sheet_dynamics.html
```

`scratch/` is ignored by git, so the export does not end up in the repository.

## What is here

| Path | Content |
|---|---|
| `session-plan.md` | Plan, theory, status board, handoff log |
| `sheet_dynamics.ipynb` | The notebook, built from `entries/`, outputs embedded |
| `entries/` | One source file per notebook section (`P0_intro.py`, `E1.py`, `E2.py`, …) in py:percent format |
| `sheetlib.py` | Shared kernels and helpers used by every entry |
| `tools/nb.py` | Tool that builds, runs and checks the notebook |
| `tests/` | pytest tests for `sheetlib.py` and `tools/nb.py` |
| `results/` | `<ID>.json` per session, `E2_centres.json`, `E3_classes.npz`, `gallery_candidates.json`, figures in `fig/` |
| `backups/` | A copy of the notebook after each finished session |
| `renders/` | The five gallery renders of Part 4 as 3840 × 2400 PNG (`01_silk.png` … `05_necklace.png`); `tools/nb.py run F2` writes them again |
| `scratch/` | Throwaway exploration scripts, ignored by git |
| `Screenshot *.png` | The three source screenshots |
| `requirements.txt`, `.venv/` | Pinned packages and the Python 3.9 environment |

Edit the files in `entries/`, not the notebook: `sync` overwrites the notebook section from its entry file.

## Commands

**Notebook tool** (`<ID>` is a section: `P0`, `E1` … `E9`, `F1`, `F2`):

| Command | What it does |
|---|---|
| `.venv/bin/python tools/nb.py sync <ID>` | Rebuild one section from `entries/<ID>.py`; other sections are untouched |
| `.venv/bin/python tools/nb.py run <ID>` | Fresh kernel: run the `setup` cell, then that section, and store the outputs |
| `.venv/bin/python tools/nb.py run-all` | Fresh kernel: run the whole notebook (about half an hour, eleven minutes of it the five renders of Part 4) |
| `.venv/bin/python tools/nb.py check` | Validate the notebook; a healthy one ends with `check: clean` |
| `.venv/bin/python tools/nb.py check --gallery` | The same, and that Part 4 holds its five pictures and `renders/` its five files |

**Tests:**

```
.venv/bin/python -m pytest -q tests
```

**Preflight** (run at the start of every session):

```
.venv/bin/python -c "import numpy, numba, scipy, matplotlib, PIL, mpmath, nbclient, nbformat, jupytext, sheetlib; print('imports ok')"
.venv/bin/python -m pytest -q tests
.venv/bin/python tools/nb.py check
```

**Rebuild the environment** (only if `.venv/` is missing):

```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Running a session

Open Claude Code in this folder and say `Run session <ID> from session-plan.md`. Sessions run one per conversation, in the order of the status board in `session-plan.md`.

All twelve sessions of the status board (S0, E1 … E9, F1, F2) are done: the notebook is complete, from the source material (Part 0) to the gallery (Part 4).
