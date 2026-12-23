# Sheet dynamics

**Escape-time fractals of multivalued maps on the universal cover**

A study of the escape-time fractals of multivalued maps, such as `z → z^p + c` for a non-integer `p` and tetration, and of how to draw them without the tears that branch cuts leave in the picture. The work started from three screenshots of a `#maths` Discord channel and was done as a series of experiments in one Jupyter notebook. These pages are that notebook, one page per part and per experiment.

## The paper and the repository

- **The paper.** The results are written up as a mathematical paper, *Sheet dynamics. Escape-time fractals of multivalued maps on the universal cover*: [read the PDF](paper/sheet-dynamics.pdf). Its LaTeX sources are in [`paper/`](https://github.com/valera-rozuvan/fractal-math-001/tree/main/paper) of the repository.
- **The repository.** Everything is on GitHub at [valera-rozuvan/fractal-math-001](https://github.com/valera-rozuvan/fractal-math-001): the notebook [`sheet_dynamics.ipynb`](https://github.com/valera-rozuvan/fractal-math-001/tree/main/jupyter-notebook) with the library, the results and the tests it is built from, the paper, and the sources of this site.

<p class="nb-figure"><a href="notebook/part-4.html" title="Part 4. Gallery"><img src="notebook/img/part-4-02.preview.jpg" width="1600" height="1000" alt="Silk, the first of the five gallery renders"></a></p>

## The notebook, page by page

| Part | Content |
|---|---|
| [Overview and setup](notebook/overview.md) | The ground rules of the notebook and the setup cell that every entry runs after |
| [0. Source material](notebook/part-0.md) | The three screenshots and what is taken from each |
| [1. Theory](notebook/part-1.md) | The lifted iteration and nine claims, C1 to C9. Each claim is a hypothesis until an experiment has tested it |
| [2. Experiments](notebook/part-2.md) | E1 to E9, one entry each: question, prediction, method, results, verdict, what is carried forward |
| [3. Final suggested solution](notebook/part-3.md) | The answer, the scoreboard of the claims, the algorithm, limits and open questions |
| [4. Gallery](notebook/part-4.md) | Five renders with their parameters |

The experiments of Part 2:

| Entry | Experiment |
|---|---|
| [E1](notebook/e1.md) | Baseline: principal-branch cuts, scenes, cut metric |
| [E2](notebook/e2.md) | Branch points and monodromy |
| [E3](notebook/e3.md) | Lifted iteration and the precision horizon |
| [E4](notebook/e4.md) | Neighbour continuation |
| [E5](notebook/e5.md) | Perturbation |
| [E6](notebook/e6.md) | Unrolled sheets: periodicity, Roberts link, spiral view |
| [E7](notebook/e7.md) | Tetration, exponentials, complex exponents |
| [E8](notebook/e8.md) | Noise threads: hashes, circle maps, twists |
| [E9](notebook/e9.md) | Rendering: colouring, sampling, dither |

## Reading these pages

- **Code is collapsed.** Each code cell of the notebook sits behind a line that reads "Code · N lines"; click it to open the cell. The button under the title of a page opens all of them at once. Library functions that the notebook prints in full are collapsed in the same way, as "Library source".
- **Figures link to their originals.** A large picture is shown as a smaller preview; a click opens the image exactly as the notebook stores it.
- **The pages are generated.** They are built from the notebook file with its stored outputs, so nothing here was run again. How the site is built is described in [`docs/README.md`](https://github.com/valera-rozuvan/fractal-math-001/blob/main/docs/README.md) of the repository.
