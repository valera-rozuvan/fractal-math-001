# Sheet dynamics

A study of escape-time fractals of multivalued maps (`z → z^p + c` for non-integer `p`, tetration) and of how to draw them without the tears that branch cuts leave in the picture.

**Read it online:** <https://valera-rozuvan.github.io/fractal-math-001/> is the notebook as a website, one page per part and per experiment, with a link to the paper.

The repository has three parts:

| Directory | Content |
|---|---|
| [`jupyter-notebook/`](jupyter-notebook/) | The Jupyter notebook `sheet_dynamics.ipynb` with every experiment and its outputs, and what it is built from: the library, the entry sources, the results, the tests and the five gallery renders |
| [`paper/`](paper/) | A mathematical paper built on the results of the notebook: LaTeX sources, the build script and the built PDF, `sheet-dynamics.pdf` |
| [`docs/`](docs/) | The sources of the docs site: an [mdBook](https://rust-lang.github.io/mdBook/) whose chapters are generated from the notebook. The built site is on the branch `gh-pages` |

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

## Build the docs site

```
cd docs
./setup.sh
./build.sh
node serve.mjs
```

This builds the site into `docs/book/` and serves it at `http://localhost:8080/fractal-math-001/`. `./setup.sh` is needed once: it installs mdbook, Node.js and a small Python environment. `./deploy.sh` commits the built site to the branch `gh-pages`, which GitHub Pages serves at the address above. The requirements, how the notebook is converted and how the site is published are described in [`docs/README.md`](docs/README.md).
