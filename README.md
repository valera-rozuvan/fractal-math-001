# Sheet dynamics

A study of escape-time fractals of multivalued maps (`z → z^p + c` for non-integer `p`, tetration) and of how to draw them without the tears that branch cuts leave in the picture.

**Read it online:** <https://valera-rozuvan.github.io/fractal-math-001/> is the notebook as a website, one page per part and per experiment, with a link to the paper.

The repository has four parts:

| Directory | Content |
|---|---|
| [`jupyter-notebook/`](jupyter-notebook/) | The Jupyter notebook `sheet_dynamics.ipynb` with every experiment and its outputs, and what it is built from: the library, the entry sources, the results, the tests and the five gallery renders |
| [`paper/`](paper/) | A mathematical paper built on the results of the notebook: LaTeX sources, the build script and the built PDF, `sheet-dynamics.pdf` |
| [`docs/`](docs/) | The sources of the docs site: an [mdBook](https://rust-lang.github.io/mdBook/) whose chapters are generated from the notebook. The built site is on the branch `gh-pages` |
| [`cpp-checks/`](cpp-checks/) | An independent check of the paper: short C++ programs, written from the text of the paper alone, that recompute its statements and numbers with 256-bit arithmetic |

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

## Run the C++ checks

```
cd cpp-checks
cmake -S . -B build
cmake --build build --parallel
ctest --test-dir build -L quick
```

`cpp-checks/` checks the paper a second time, independently of the notebook. There is one short C++ program per labelled statement of the paper (theorem, proposition, observation, table), and each prints the value the paper gives beside the value it computes. The programs use none of the Python of this repository and read none of its result files. Numbers have a 256-bit mantissa ([Boost.Multiprecision](https://github.com/boostorg/multiprecision)) and loops over pixels run on a thread pool ([BS::thread_pool](https://github.com/bshoshany/thread-pool)); CMake fetches both, so a C++17 compiler and CMake are all that is needed. The prerequisites, the long-running pixel-grid checks, what is covered and what is not, and what the last run found are described in [`cpp-checks/README.md`](cpp-checks/README.md).
