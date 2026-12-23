# Sheet dynamics

A study of escape-time fractals of multivalued maps (`z → z^p + c` for non-integer `p`, tetration) and of how to draw them without the tears that branch cuts leave in the picture. The repository has two parts:

| Directory | Content |
|---|---|
| [`jupyter-notebook/`](jupyter-notebook/) | The Jupyter notebook `sheet_dynamics.ipynb` with every experiment and its outputs, and what it is built from: the library, the entry sources, the results, the tests and the five gallery renders |
| [`paper/`](paper/) | A mathematical paper built on the results of the notebook: LaTeX sources, the build script and the built PDF, `sheet-dynamics.pdf` |

## Run the notebook

```
cd jupyter-notebook
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/jupyter lab sheet_dynamics.ipynb
```

The outputs are embedded, so the notebook can be read without running a cell. Setup, the commands that rebuild and run the notebook, and the tests are described in [`jupyter-notebook/README.md`](jupyter-notebook/README.md).

## Build the paper

```
cd paper
./build.sh
```

This writes `paper/sheet-dynamics.pdf`. It needs `python3` and a LaTeX installation, and reads the numbers of the text from `jupyter-notebook/results/`. Requirements, options and the build steps are described in [`paper/README.md`](paper/README.md).
