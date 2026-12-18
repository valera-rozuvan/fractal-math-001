# Sheet dynamics — multi-session plan

Turning three `#maths` Discord screenshots into a fractal theory, one experiment per session.

## 1. How to use this file

This file is the only thing a session needs besides the files on disk. Each session starts with no memory of earlier ones and may follow a reboot.

**To start a session**, open Claude Code in this folder and say: `Run session <ID> from session-plan.md` (IDs in the status board). With no ID given, take the first row that is not `done`.

**Session start**
1. Read this file completely, including the handoff log (section 9) and amendments (section 10).
2. Run the preflight (section 6.3). If `.venv` or the notebook is missing, run session S0 first.
3. If the target row says `in progress`, resume: read `entries/<ID>.py`, `scratch/<ID>/`, and the latest log lines for it.
4. Set the row to `in progress`.

**During the session**
- Iterate in `scratch/<ID>/` inside the project. Never rely on the system temp directory or a running kernel; both vanish on restart.
- Look at every figure (open the PNG) before writing a verdict about it.
- After each milestone add a `WIP` line to the handoff log, so a crash costs little.

**Session end (definition of done)**
1. `entries/<ID>.py` holds the entry in the template of section 7.3.
2. `tools/nb.py sync <ID>` and `tools/nb.py run <ID>` succeed; `tools/nb.py check` is clean.
3. `results/<ID>.json` is written; key figures are saved under `results/fig/`.
4. Anything added to `sheetlib.py` has a test and `pytest` passes.
5. Notebook copied to `backups/sheet_dynamics.<ID>.ipynb`.
6. Status board row updated; handoff log gets a dated paragraph: what was found, what the next session must know, any gallery candidates.
7. If a result changes what a later session should do, edit that session's spec and record the change in section 10.
8. Stop. Do not start the next session in the same conversation.

**Rules**
- One session per conversation, in board order. If a prerequisite is not `done`, say so and stop.
- Each notebook entry must run with only the `setup` cell before it. Sessions share code through `sheetlib.py` and data through `results/`, never through kernel state.
- `sheetlib.py` is append-only for anything a `done` entry uses. Changed behaviour goes in a new function.
- Record refuted hypotheses and dead ends in the entry. The reviewer wants to see every approach.

## 2. Status board

| ID | Title | Status | Date | Outcome (one line) |
|---|---|---|---|---|
| S0 | Bootstrap: environment, tooling, notebook intro | done | 2026-12-17 | Environment, `sheetlib`, `tools/nb.py`, 37 tests and notebook section P0 in place; C2 holds within the float64 safe depth, and beyond it interior points escape falsely |
| E1 | Baseline: principal-branch cuts, scenes, cut metric | done | 2026-12-17 | C3 (E1 part) confirmed with a correction: 99.9 % of detected cuts lie on predicted `z_n ∈ R⁻` loci and integer `p` has none, but the jump in `μ` dies out as `\|c\|^(1−p^m)`, so only the orbit is cut out to infinity. Metric amended (local roughness replaces the percentile cap). Baselines: A 159, B 1,753, C 9,552, D 51 cut edges |
| E2 | Branch points and monodromy | done | 2026-12-18 | C4 (E2 part) confirmed: one turn around a centre of level `m` changes `z_(m+1)` by exactly `(e^(2πip) − 1)·z_m^p` (order `b` for `p = a/b`, never for `φ`, nothing for integer `p`), and a cut leaves each of the 498 principal-rule centres of scene A, so cuts move but cannot be removed. Centres depend on the branch rule (the lift shares only level 2 and one mirror pair per level) and under the lift they are not component centres. Accumulation at the boundary is supported to level 7, not established |
| E3 | Lifted iteration and the precision horizon | todo | | |
| E4 | Neighbour continuation (Rychveldir's proposal) | todo | | |
| E5 | Perturbation (the "for free" claim) | todo | | |
| E6 | Unrolled sheets: periodicity, Roberts link, spiral view | todo | | |
| E7 | Tetration, exponentials, complex exponents | todo | | |
| E8 | Noise threads: hashes, circle maps, twists | todo | | |
| E9 | Rendering: colouring, sampling, dither | todo | | |
| F1 | Final suggested solution | todo | | |
| F2 | Gallery of 5 renders, clean full run | todo | | |

## 3. Goal and deliverables

- `sheet_dynamics.ipynb`: one notebook. Part 0 source material, Part 1 theory, Part 2 one entry per experiment E1 … E9 in order, Part 3 final suggested solution, Part 4 gallery of 5 renders with their parameter sets. All outputs embedded.
- `renders/`: the 5 final renders as full-resolution PNG.
- `sheetlib.py`, `tools/nb.py`, `entries/`, `results/`, `tests/`, `requirements.txt`, `.venv/`.

## 4. Source material

Three screenshots in this folder (Discord, `#maths`):

| File | Thread | Content |
|---|---|---|
| `Screenshot 2026-12-16 at 16.51.29.png` | Tetration / exponential fractals, 1 Dec | Calibas shows a tetration and an exponential fractal that look alike. Rychveldir: tetration is repeated exp; sin/cos consist of exps but behave differently. He asks whether **branch consistency** is possible for functions with branch cuts: force each pixel onto the same branch as its neighbours, starting from a reference orbit and propagating outward, tracking branches at all iterations; worries it is infeasible in dense regions and that data is missing when the iteration count jumps; suggests computing a distance estimate first and starting inside. `claude` replies that cuts end at critical points whose preimages are probably dense in the boundary, and that naive perturbation would give continuity for free. Calibas: smoothed escape time for the exponential, orbit traps for the tetration. |
| `Screenshot 2026-12-16 at 16.52.51.png` | Noise sampling, 24 Nov | Transmuting white noise into red/blue noise (Alan Wolfe's post), rejection sampling in 16 dimensions, the 4D Roberts sequence being hard to beat, floating-point versus fixed-point "integer add" versions. |
| `Screenshot 2026-12-16 at 16.53.09.png` | Perlin noise, 23 Nov | lycium: Perlin noise is interpolated hash functions, linear or monotonic, and `sin(nonsense)` is not a hash. TEttinger: another noise uses many sine waves and no hashes. |

Interpretation: screenshot 1 poses the fractal problem and is the centrepiece. Screenshots 2 and 3 are folded into the same theory, not treated as separate toys.

## 5. Theory reference

Everything here was derived on paper in the planning session. Treat each claim as a hypothesis until the session listed against it has tested it.

### 5.1 One-sentence version

A branch cut, a hash and a low-discrepancy sequence are three ways of handling the same integer: the sheet index of a point on the universal cover of the punctured plane. `Arg`, `Log` and `fract` discard that integer; `floor` and winding number keep it.

### 5.2 Coordinates

- Parameter `c = e^γ`, state `z = e^w`, with `w = ρ + iΘ`, `ρ = ln|z|`, and `Θ` the unwrapped argument (any real number). Sheet index `k = round(Θ/2π)`.
- Views: the c-plane (uses `γ = Log c`, one seam on the negative real axis), the unrolled γ-plane (all sheets stacked vertically), the spiral view (section 5.7).

### 5.3 Lifted iteration for `z → z^p + c`

```
w_1 = γ
u   = p * w_n                    # the power is exact on the cover; p may be complex
d   = γ0 - u                     # γ0 = Log c (principal). d = log of X = c*e^(-u)
w_{n+1} = u + Log(1 + e^d)       # principal Log
```

This is the "z-anchored" lift: the branch of `z^p + c` that is continuous along `z^p + t·c`, `t ∈ [0,1]`. It is discontinuous only where `X ∈ (−∞, −1]`.

- Overflow-safe: if `Re d > 36` use `w' = u + Re d + i·wrap(Im d)` with `wrap` into `(−π, π]`; if `Re d < −36` use `w' = u + e^d`.
- Escape when `Re w > 46` (`|z| > 1e20`). Smooth count `μ = n − ln(Re w_n / 46) / ln|p|`.
- Alternative "c-anchored" lift, to compare in E3: `w' = γ + Log(1 + e^(u−γ))`, cut where `z^p/c ∈ (−∞, −1]`.
- Generalised Böttcher coordinate: `B(γ) = lim w_n / p^(n−1) = γ + Σ_n p^(−n)·Log(1 + X_n)`. `Re B` is a potential, `Im B` an unwrapped external angle.
- Distance estimate in the γ-plane: `W'_1 = 1`, `W'_{n+1} = (p·W'_n + X_n)/(1 + X_n)`, `DE ≈ Re(w_n)/|W'_n|`. Multiply by `|c|` for c-plane distance.

### 5.4 Claims

| ID | Claim | Tested in |
|---|---|---|
| C1 | `fract(K·sin x) = Arg(exp(2πi·K·sin x))/2π mod 1`: the sin-hash is the branch cut of an entire function, and its "branch-consistent" version is the smooth `K·sin x`. Roberts' `fract(n·α)` is a rigid torus rotation. Perlin noise is `hash(floor x)` blended by `fade(fract x)`: a hash of the sheet index, interpolated within the sheet. | E8 |
| C2 | For integer `p` the lifted iteration reproduces the classic set exactly and is independent of the sheet of `γ`; `B` is the classical Böttcher coordinate. | S0 test, E3 |
| C3 | For non-integer `p` the z-anchored lift is the true analytic continuation on the exterior region connected to `Re γ → +∞`. Its cuts are short arcs from zeros of `z_{n+1}` to zeros of `z_n`; none run to infinity. Principal-branch cuts (`z_n ∈ R⁻`) do run to infinity. | E1, E3 |
| C4 | Zeros of `z_n(γ)` ("centres") are true branch points with non-trivial monodromy, and they accumulate on the boundary. Cuts can be moved but not removed. Continuation along rays from infinity turns them into radial slits behind each centre. | E2, E4 |
| C5 | `Θ_{n+1} = p·Θ_n + α_n` with `|α_n| < π`. Outside the band `|Θ| ≤ π/(p−1)` the unwrapped angle grows like `p^n` ("winding escape") even when `|z|` stays bounded. Every attracting cycle of the lifted system lies inside the band. | E3 |
| C6 | Sheet `k` of `γ` enters through the phase `e^(2πi·p·k)`: `z_2 = e^(2πi·p·k)·c^p + c`. For rational `p = a/b` the depth-`n` picture has vertical period `2π·b^(n−1)`; for irrational `p` it never repeats. The angle dynamics is multiplication by `p` on the line, a β-transformation. For `p = φ` (golden ratio) the first-level sheet twists `fract(k·φ)` are Roberts' R1 sequence; for the plastic number the pair `(fract(k·p), fract(k·p²))` is R2 up to an integer unimodular change of coordinates. Golden and plastic are Pisot numbers: sheet `F_m` (Fibonacci) should match sheet 0 down to depth about `m`. | E6 |
| C7 | Tetration `z → c^z` is `z → e^(γz)`, single-valued in `γ`: the c-plane tetration fractal is the image under `exp` of one strip of the exponential family's parameter plane, and the other strips are its other branches. With `κ = log γ` it is also `z → e^z + κ`. This is why the two pictures in the chat look alike. | E7 |
| C8 | Winding-escaped orbits receive phases that behave like `fract(p^n·x)`, the same stretch-and-wrap mechanism as `fract(K·sin x)`. The region that is radially bounded but winding-escaped should look like hash noise. Twist profiles unify the options: `arg ← p·Θ + 2π·T(Θ/2π)` with `T ≡ 0` analytic continuation, `T(x) = −p·round(x)` the principal branch, `T` = Perlin value noise a smoothly hashed sheet structure. | E3, E8 |
| C9 | The Böttcher series is an fBm whose octave-doubling is replaced by the dynamics. To first order the Julia set of `z² + c` is the circle with radius `1 − c·Σ_{n≥1} 2^(−n)·cos(2^n·θ)` (real small `c`), a Weierstrass-type sum of sines with no hash. | E8 |

### 5.5 Known hazard: the precision horizon

Because `Θ_n` grows like `p^n`, float64 loses the phase `p·Θ mod 2π` after roughly `N_safe ≈ 28 / ln|p|` iterations: about 30 for `p = 2.5`, 58 for `p = φ`, 100 for the plastic number. Beyond that the lifted iteration returns noise that can be mistaken for structure. E3 must measure this against `mpmath` and choose a remedy:

1. Rational `p = a/b`: keep `Θ/2π = k + t` with `k` an exact multi-limb integer and `t` a float in `(−½, ½]`. Then `p·k = q + r/b` with `a·k = q·b + r`, so the phase needs only `r`, and `q` carries forward. Limb arrays work in numba; cost is negligible next to `exp`/`log`.
2. Irrational `p`: multi-limb fixed-point `Θ` times a multi-limb constant `p`, or double-double as a cheaper partial fix.
3. Always: an "unresolved" mask for pixels that pass the horizon without one of the above.

### 5.6 Pre-check from the planning session

A pure-Python run (float64, 60 iterations, `p = 2.5`, 20000 samples per circle) counted jumps larger than 0.05 in the smooth count:

| Circle | Principal branch | z-anchored lift |
|---|---|---|
| `|c| = 1.30` | 790 | 78 |
| `|c| = 1.45` | 492 | 130 |
| `|c| = 1.70` | 2 | 0 |
| `|c| ≥ 2.2` | 0 | 0 |

Sheets `k = −2 … 4` at one fixed `c` gave different escape counts, roughly repeating with period 4. `p = 2` was sheet-independent and matched the classic count to 6 decimals. Caveats: the jump counts near the set are upper bounds (they include legitimate steep variation), and 60 iterations exceeds the float64 horizon for `p = 2.5`, so the inner two rows are not trustworthy until E3 repeats them.

### 5.7 Spiral view

Wraps the unrolled strip `Re γ ∈ [x0, x0+Δx)` into a spiral where each turn climbs one sheet. For image point `ζ`:

```
L = ln|ζ| + i*Arg(ζ)
g = γ_a + (1 - i*Δx/2π) * L
n = floor((Re g - x0) / Δx)
γ = g - n*(Δx + 2πi)
```

Continuous across the `Arg` cut. Choose `x0` below `ln c*(p)`, where `c*(p) = (p−1)/p^(p/(p−1))` is the radius inside which every orbit is bounded on every sheet.

## 6. Project layout and tooling (created by S0)

### 6.1 Layout

```
session-plan.md          this file
sheet_dynamics.ipynb     the notebook (built from entries/, outputs embedded)
sheetlib.py              shared kernels and helpers
tools/nb.py              notebook section tool
entries/                 P0_intro.py, E1.py … E9.py, F1.py, F2.py   (py:percent format)
results/                 <ID>.json, gallery_candidates.json, fig/, gallery/*.npz
renders/                 final PNGs
tests/                   pytest tests for sheetlib
scratch/<ID>/            throwaway work, safe to delete once the session is done
backups/                 notebook copy per finished session
```

### 6.2 `tools/nb.py`

Always run with `.venv/bin/python` from the project root.

| Command | Behaviour |
|---|---|
| `sync <ID>` | Parse `entries/<ID>.py` with `jupytext`, tag every cell with `<ID>`, and replace that section in the notebook (insert in canonical order `P0, E1 … E9, F1, F2` if absent). Other sections and their outputs are untouched. Idempotent. |
| `run <ID>` | Start a fresh kernel in the project root, execute the cell tagged `setup` and then the cells tagged `<ID>`, write outputs in place. Uses `nbclient.NotebookClient` with `setup_kernel()` and `execute_cell(cell, index)`. |
| `run-all` | Execute the whole notebook from a clean kernel. |
| `check` | Valid JSON; every synced section has outputs and no error outputs; prints notebook size. `check --gallery` also requires 5 embedded PNG outputs in F2 and 5 files in `renders/`. |

As built in S0: notebook sections are `P0, E1 … E9, F1, F2`. Session S0 owns section `P0` (entry file `entries/P0_intro.py`), so its commands are `sync P0` and `run P0`; for every other session the section ID equals the session ID. An entry file is `entries/<ID>.py` or `entries/<ID>_<name>.py`. `sync` keeps the outputs of code cells whose source did not change. `check` exits non-zero on problems; a section that differs from its entry file is only a warning (`check: ok with 1 warning(s)`), so "clean" means the literal line `check: clean`.

### 6.3 Preflight (every session)

```
test -x .venv/bin/python || echo "NO VENV - run S0"
.venv/bin/python -c "import numpy, numba, scipy, matplotlib, PIL, mpmath, nbclient, nbformat, jupytext, sheetlib; print('imports ok')"
.venv/bin/python -m pytest -q tests
.venv/bin/python tools/nb.py check
```

### 6.4 Technical notes

- The machine: Apple M3 Pro, 12 cores, system Python 3.9.6 only (no numpy, no Jupyter, no `uv`; Homebrew is present). Python 3.9 syntax only.
- numba kernels use `@njit(parallel=True, cache=True)` so compilation survives restarts. numba has no big integers: use limb arrays.
- Guard `exp` overflow as in 5.3. The pixel `c = 0` is interior by definition.
- Experiment figures go in as matplotlib PNGs at moderate size; close figures after display. Keep the notebook under about 40 MB.

## 7. Shared conventions

### 7.1 Benchmark scenes (frozen in E1)

| Scene | Map | View | Window | Max iterations | Principal-branch baseline (cut edges) |
|---|---|---|---|---|---|
| A | `z^2.5 + c` | c-plane | centre 0, width 4 | 200 | 159 |
| B | `z^2.5 + c` | c-plane zoom where the level-2 cut slices the decorations beside the upper antenna | centre `−0.15 + 1.10i`, width 0.5 | 300 | 1,753 |
| C | `z^φ + c` | unrolled γ-plane | `Re γ ∈ [−2.5, 1.5]`, `Im γ ∈ [−π, 7π]` (600 × 3770 px) | 200 | 9,552 |
| D | tetration `c^z` | c-plane | centre 0, width 8 | 200 | 51 (a floor, not branch cuts) |

The scenes are in `sheetlib.SCENES`; `sl.scene_grid(name, nx)` returns `(grid, extent)` (for C the grid holds `γ`) and `sl.scene_principal(name, nx)` returns the baseline `(mu, n, extent)`. Benchmark resolution 600 px wide (and 1200 px for the metric). Exploration figures about 900 px wide.

### 7.2 Cut metric (as built in E1)

`sl.cut_metric(mu_600, mu_1200)` with its defaults. For 4-neighbour pixel pairs at 600 px where both escaped, `J = |μ_a − μ_b|`. An edge is a **cut edge** if

1. both pixels are **eligible**: `sl.roughness(mu_1200, tau = 0.125, win = 12)` is below 0.25 at each. Roughness is the share of escaped fine pixels, in a 12 × 12 fine-pixel window, whose jump to the right or upper neighbour exceeds `J_min / 2` (or whose neighbour did not escape). A single cut marks about a tenth of the window; unresolved boundary detail or a steep gradient marks nearly all of it;
2. `J > J_min = 0.25`;
3. the largest jump between adjacent fine pixels in the 2 × 4 block of 1200 px pixels under the two coarse pixels exceeds `0.7·J` (a true discontinuity persists under refinement, a resolved gradient halves).

Report `cut_edges`, `eligible_edges` and `cut_fraction = cut_edges / exterior_edges` (exterior = both pixels escaped). The function also returns the edge masks (`cut_h`, `cut_v`, `elig_h`, `elig_v`) and the roughness map.

Validated in E1: 0 false cut edges on twelve integer-`p` fields (`p = 2, 3`, full view and five zooms), a planted step found completely (1,964 of 1,964 edges, none elsewhere), and 99.9 % of the cut edges of scenes A–C lie on a predicted `z_n ∈ R⁻` crossing. The original rule (exclude pixels above the scene's 90th percentile of the escape count) is still available as `cut_metric(lo, hi, rough_max=None, pct=90)` but must not be used: it gave 103,757 false cut edges on the same twelve fields.

Limits: the metric is a lower bound. It does not count cuts where the picture is unresolved (7 to 15 % of the exterior edges of scenes A–C) or cuts whose jump is below 0.25, and `μ` only sees `|z|`, so a cut that changes the angle but hardly the modulus is invisible to it (see the note in the E3 spec).

### 7.3 Notebook entry template

```
## E# — Title
Question      which chat message or claim this answers
Prediction    copied from this plan, written before running
Method        short prose, then code cells (new sheetlib functions shown with show_source)
Results       figures and a small metric table
Verdict       confirmed / refuted / partial, one paragraph, with the numbers
Carried forward   what later sessions and the final solution should take from this
```

Entry run time at most about 5 minutes. Save key figures to `results/fig/<ID>_*.png`.

### 7.4 Gallery candidates

Any session that finds a striking view appends `{id, session, params, thumb, note}` to `results/gallery_candidates.json`, with a thumbnail in `results/fig/`. F2 picks from this pool.

## 8. Sessions

### S0 — Bootstrap

1. `python3 -m venv .venv`; install `numpy numba scipy matplotlib pillow mpmath pytest jupyterlab nbclient nbformat ipykernel jupytext`; write pinned `requirements.txt`. Fallback if numba has no wheel for 3.9: `brew install uv`, then a Python 3.12 venv.
2. `sheetlib.py`: `grid_c`, `grid_gamma`, numba `principal_escape(c, p, max_iter)`, pure-Python reference `lift_step_py(w, c, p)`, `palette`, `show`, `show_source`, `save_fig`, `r2(n)` (Roberts sequence), `save_result`, `load_result`, `add_candidate`, empty `SCENES`.
3. `tests/test_core.py`: lifted reference equals classic for `p = 2, 3` on random points; `e^(w_n) = z_n`; sheet independence for `p = 2`.
4. `tools/nb.py` as in 6.2.
5. `entries/P0_intro.py`: title; Part 0 with the three screenshots embedded (downscaled) and the reading from section 4; Part 1 with the theory of section 5 and the claims table marked "to be tested"; the `setup` code cell; the heading "Part 2 — Experiments".
6. `sync P0`, `run P0`, preflight clean.

### E1 — Baseline: principal-branch cuts, scenes, cut metric

- **Question:** what exactly goes wrong today (Rychveldir's starting point)?
- **Prediction (C3):** cuts are the curves where some `z_n(c)` is negative real; they run out to infinity; integer `p` has none.
- **Do:** render the principal-branch iteration `z ← exp(p·Log z) + c`, `z_1 = c`, for `p ∈ {2, 2.5, φ, 3.7, 2+0.3i}`, and principal-branch tetration (`z_0 = 1`, `z ← exp(z·Log c)`). Overlay the predicted loci (zero contour of `Im z_n` where `Re z_n < 0`, `n = 1 … 5`). Implement and validate the cut metric. Freeze scenes A–D in section 7.1 and in `sheetlib.SCENES`.
- **Hand on:** baseline metric per scene in `results/E1.json`.

### E2 — Branch points and monodromy

- **Question:** is `claude`'s objection right, that the cuts end at points dense in the boundary and cannot be removed?
- **Prediction (C4):** centres are branch points; a loop around one changes `z_N`; a loop around none does not. Exact check: zeros of `z_2 = c(c^(p−1) + 1)` lie at `c = 0` and `arg c = (2j+1)π/(p−1)`, so ±120° for `p = 2.5`.
- **Do:** locate centres of `z_n`, `n ≤ 7`, by Newton from grid minima. Write `continue_along_path(gammas, N)`: 1-D continuation that keeps every `w_j` nearest its previous value, with an `mpmath` twin as ground truth. Measure monodromy on loops around a centre, around no centre, around `c = 0`, and around infinity. Plot centres over the escape-time image.
- **Hand on:** `results/E2_centres.json`; `continue_along_path` in `sheetlib` (ground truth for E3–E5).

### E3 — Lifted iteration and the precision horizon

- **Question:** does keeping the state on the cover fix the cuts, and how deep can float64 be trusted?
- **Prediction (C2, C3, C5):** cut metric falls sharply versus E1; remaining cuts are arcs between the E2 centres; float64 fails near `28/ln|p|` iterations.
- **From S0:** past the horizon the float64 lift does not just blur the picture, it makes interior points escape. Measured with the pure-Python reference on 2000 random `|c| < 2`: `p = 3`, 60 iterations, 143 points whose classic orbit stays bounded escape in the lift, the earliest at `n = 38`; `p = 2`, 5 at 60 iterations and 104 at 100, the earliest at `n = 59`. Reproduce this with the compiled kernel, and make sure the unresolved mask covers it.
- **Do:** numba `lifted_escape` with z-anchored and c-anchored variants (5.3). Verify C2. Compare float64 against `mpmath` on a small grid for `p = 2.5` and `φ` and plot the iteration at which the phase error passes 1e-3. Implement exact sheet arithmetic for rational `p` (5.5 option 1); irrational `p` and double-double are stretch goals; add the unresolved mask. Re-run the 5.6 pre-check properly. Cut metric on scenes A–C. Compare against `continue_along_path` along horizontal rays from large `Re γ`. Classify pixels: radial escape, trapped band, winding escape.
- **From E1:** score with `sl.cut_metric` at its defaults against the baselines of section 7.1, and report `eligible_edges` too (a different branch changes where the picture is resolved). `μ` cannot certify branch consistency on its own: across a cut the orbit jumps by the factor `|1 − e^(2πip)|` at any distance while the jump of `μ` decays like `|c|^(1−p^m)`. Also test a quantity that carries the angle (`w_n`, or `Im B`) for continuity between neighbouring pixels. `sl.first_crossing_level` gives the principal-branch loci to compare the lifted cuts with; `p = 2 + 0.3i` on the full view (4,992 cut edges) is a useful stress case.
- **From E2:** ground truth is `sl.continue_along_path(gammas, p, N, w0=None)` → `(w, info)`. `info["itin"]` is all zeros exactly where the continued branch is the pointwise z-anchored lift; `info["ok"]` turns False where the path cannot be resolved (near the set, at 40 levels, 0.01 of path was given up after 870 steps). Where it reports `ok` it agreed with its `mpmath` twin (`sl.continue_along_path_mp`) to 5e-15 at up to 40 levels and escape level 17, so exterior rays are safe in float64: look for the horizon on orbits that stay bounded for 30 levels or more. Centres of the lift are in `results/E2_centres.json` (sets `A_lift`, `B_lift`, `C_lift`); the principal-rule sets are different points beyond level 2. Up to level 8 the lift has no seam on the circles `|c| = 2, 3, 10` (principal rule: 60, 60, 22) and has 8 on `|c| = 1.45` and 28 on `|c| = 1.2`. Under the lift a centre is not the centre of a component: around 406 of 444 the orbit escapes within 28 levels, and several seams meet at each (five at `e^(2πi/3)`, with `w_3` on sheets 2, 3, 1, 2 between them). A seam can be invisible to the cut metric: across a continued seam near a centre the jump of `μ` was at most 0.09, so also test `|Δz|` or the angle. Phase portraits (`phase_rgb` in entry E2) show seams directly.
- **Hand on:** default arithmetic backend and safe depth per `p`; metric table; the classification map (input to E8).

### E4 — Neighbour continuation (Rychveldir's proposal)

- **Question:** can propagating branches pixel to pixel remove what E3 leaves, and is his feasibility worry justified?
- **Prediction (C4):** seams move but do not vanish; from infinity they become radial slits behind centres; the cost explodes near the boundary.
- **Do, four variants:**
  1. Inside-out from a deep reference pixel, as he proposed; document the missing-data problem when iteration count rises.
  2. Row marching from large `Re γ` inward in the γ-plane. For each new pixel and each `n` in order: compute `w_n` from the already-adjusted `w_{n−1}`, then add `2πi·round((Im w_n^prev − Im w_n)/2π)`. Beyond the neighbour's escape index use the z-anchored formula. Sub-step when the pixel spacing exceeds `(π/2)/max_n |W'_n|`, and map the number of sub-steps needed: that map is the quantitative answer to "in dense regions even that might not be feasible".
  3. Fast marching from the exterior inward, ordered by escape count or DE; record where fronts meet.
  4. Hybrid of 2 and the E3 formula with a sub-step budget.
- **From E2:** `sl.continue_along_path` is the 1-D primitive. It keeps `L_n = w_(n+1) − p·w_n` continuous with an adaptive step (`|dL_n/dγ|·|step| ≤ 0.25`); `info["substeps"]` is the cost map that variant 2 asks for. The correction `2πi·round(…)` of variant 2 must be applied to `L_n`, not to `w_n`: after escape `w_n` moves by about `p^n` times the step (`|dw_40/dγ| = 3e15` far outside). Continuing over a region leaves one seam behind every centre inside it (arcs in the ring construction of E2, 60 centres in a disc of radius 0.45). The jump across a seam at level `m + 1` is `|1 − e^(2πip)|·|z_m|^p`, so it fades towards the centre like `r^p`. The centres that matter are those of the branch being continued; beyond the first seam they are neither the principal-rule nor the pointwise-lift sets of `results/E2_centres.json`.
- **Hand on:** metric and cost per variant; which one, if any, belongs in the final solution.

### E5 — Perturbation (the "for free" claim)

- **Question:** does naive perturbation give branch consistency for free?
- **Prediction:** yes inside the region where `|δ_n| < |Z_n|` for all `n`; there it equals continuation along the straight segment from the reference. It fails at centres, with cuts where `z_n/Z_n ∈ R⁻`.
- **Do:** reference orbit `Z_n` from E3. z-space recursion `δ' = Z^p·expm1(p·log1p(δ/Z)) + δc`, and the log-space form `ε' = p·ε + Log((1+X)/(1+X_ref))`. Map validity regions for several references, compare with `continue_along_path`, cut metric on scenes A and B, note what rebasing does to the sheet.
- **From E2:** compare with `sl.continue_along_path(np.linspace(γ_ref, γ, m), p, N, w0=<reference orbit>)`; `sl.lift_init(γ, p, N, rule)` gives a start state for the lift or for the principal branch. In E2 a loop with no centre inside returned bit for bit, so a disagreement between the two is the perturbation's.
- **Hand on:** verdict on the claim; whether perturbation is a usable backend.

### E6 — Unrolled sheets: periodicity, Roberts link, spiral view

- **Question:** what does the whole Riemann surface look like, and is the Roberts sequence really in it?
- **Prediction (C6):** as stated in 5.4, including the Fibonacci-sheet test.
- **Do:** unrolled renders for `p = 5/2, 3/2, 7/3, φ`, plastic. Vertical autocorrelation of depth-capped images to test period `2π·b^(n−1)`. Check `z_2` twist identity. Sheet-to-sheet similarity against circular distance of `fract(k·p)`; discrepancy of the twist sequence versus random; find the unimodular matrix for the plastic case. Fibonacci sheets `F_m` versus sheet 0 for `p = φ`, with a non-Pisot control such as `p = √3`. Implement the spiral view (5.7).
- **From E2:** followed continuously along a circle `|c| = r` (a vertical line in `γ`), `z_n` returns after `b^(n−1)` turns on large circles, with winding `a^(n−1)` (exact up to `n = 7` for 5/2 and `n = 5` for 7/3), but after `b` turns at every level near zero (`r < 0.92` for 5/2 at six levels, `r < 0.63` for 7/3 at five). The count changes only where the circle passes a centre; for `b = 2` that is almost only at `|c| = 1`. The pointwise lift is not this continuation (it has seams on those circles), so measure its vertical period separately and say which of the two a picture shows. For `φ` the closest returns are at Fibonacci numbers of turns (34, 55, 89, 144). Scene C centres are in `results/E2_centres.json` (`C_lift`: 12, 20, 14, 16 of level 7 on sheets 0 to 3); `sl.find_centres(grid, p, n_max, rule="lift")` makes more.
- **Hand on:** which parts of C6 hold; view functions in `sheetlib`; gallery candidates (frieze, spiral).

### E7 — Tetration, exponentials, complex exponents

- **Question:** why do the tetration and exponential pictures look alike, and what do the other branches look like?
- **Prediction (C7):** identical escape data under `c = e^γ` on the principal strip; other strips differ. For complex `p`, `|z^p| = e^(Re p·ρ − Im p·Θ)`, so the sheet index changes the modulus and the picture becomes strongly asymmetric.
- **Do:** tetration in the γ-plane against the c-plane picture; strips `k = −2 … 2`; the `κ = log γ` chart against `e^z + κ`; a side-by-side like the one in the chat. Lifted versus principal for `p = 2 + 0.3i` and one more complex exponent. Stretch: `z → z^z + c` via `w' = w·e^w + Log(1 + c·exp(−w·e^w))`.
- **From E1:** `sl.tetration_escape` exists (principal branch, smooth count `n − ln(ρ_n/46)/ln(ρ_n/ρ_(n−1))`). Only 10.7 % of scene D escapes. Its one seam (`c ∈ R⁻`) is invisible in `μ` because the map is mirror-symmetric (0 of 86 edges across it are cut edges), and its 51 cut edges are escape-band cliffs, not branch cuts: do not expect a branch change to lower that number. To see the other branches use the γ-plane or a colouring that carries the angle. For complex `p` the modulus jumps by `e^(2π·Im p)` across every cut, and the smooth count has a step of at most 0.03 at band edges (it divides by `ln|p|` while `ρ` grows by `Re p`).
- **Hand on:** verdict on C7; gallery candidates (tetration with all branches, complex exponent).

### E8 — Noise threads: hashes, circle maps, twists

- **Question:** do the noise discussions belong to the same theory?
- **Prediction (C1, C8, C9):** as stated in 5.4.
- **Do (required):**
  1. Verify the sin-hash identity numerically; phase portrait of `exp(2πi·K·sin z)` for a small `K` and for `K = 43758.5453`.
  2. Circle-map family `x → x + Ω − (K/2π)·sin 2πx`: `K = 0` is Roberts, large `K` is the hash. Render its complexification (complex `Ω` at fixed `K`, escape as `Im x → ±∞`).
  3. Statistics (autocorrelation, spectrum) of the escape field in E3's winding-escape region: is it white?
  4. Twist profiles: analytic, principal, Perlin value noise with an integer hash, and the sin-hash; render each on scene A.
- **Stretch:** spectrum and 2-D structure of `fract(K·sin n)` versus `fract(n·α)` versus an integer hash; first-order Julia formula of C9 against a computed Julia boundary at `c = 0.05`.
- **Hand on:** verdicts; whether a twist profile or the circle-map family earns a place in the final parameter set; gallery candidates.

### E9 — Rendering: colouring, sampling, dither

- **Question:** how should lifted fractals be drawn well?
- **Do:** colour fields from the lifted coordinate (potential, unwrapped angle stripes, sheet index, DE shading) with smooth palettes. Supersampling: R2 jitter versus regular grid versus white jitter at equal sample count, RMSE against a 16×16 reference. 8-bit quantisation: no dither versus white versus R2/blue-noise dither on a smooth gradient. Confirm the fixed-point integer-add R2 matches the float version. Build `render(params)` with compute and colour separated and raw fields cached in `results/gallery/*.npz`.
- **From E1:** colouring decides how much branch damage shows. A colouring that uses only `|z|` hides most cuts of a real exponent; one that uses the angle (stripes, binary decomposition, orbit traps) exposes every locus out to the escape radius. Show a principal-branch picture and its repaired version side by side for each angle-based colouring.
- **From E2:** a phase portrait of `z_n` (hue = angle, brightness stepping at each doubling of the modulus; `phase_rgb` in entry E2) shows every centre and every seam of a branch rule at once, and is a candidate colouring. Figures full of colour stripes take about four times the space as PNG: embed them as JPEG (`show_as_jpeg` in entry E2) and keep the PNG in `results/fig/`.
- **Hand on:** the rendering pipeline; default sampling and dither; gallery candidates.

### F1 — Final suggested solution

Appends "Part 3". Claims scoreboard C1–C9 from `results/*.json`. Comparison table of every approach (cut metric, cost, limits). The chosen algorithm stated precisely, its parameters (`p`, map family, view, continuation mode, twist profile, sheet offset, arithmetic backend, colouring), the final `render(params)`, and a section on limits and open questions. No new experiments; if evidence is missing, say so.

### F2 — Gallery of 5 renders, clean full run

Appends "Part 4". Choose 5 parameter sets from the candidate pool plus fresh exploration, covering at least: an uncut fractional exponent in the c-plane, an unrolled or spiral view, tetration or exponential, a complex exponent or twist profile, and one from the noise family if E8 produced a worthy one. Compute at 3840×2400 with R2-jittered supersampling, save PNG to `renders/`, embed at 1920×1200 with the parameter table beside each. Inspect every render before accepting it. Then `tools/nb.py run-all` from a clean kernel, `check --gallery`, final backup.

## 9. Handoff log (append only, newest last)

- 2026-12-16, planning session: plan written. No code, environment or notebook exists yet. One read-only pre-check was run (section 5.6).
- 2026-12-17, S0 WIP: `.venv` created on system Python 3.9.6 (no fallback needed), packages installed, `requirements.txt` pinned, numba parallel + cache smoke test passes (12 threads, workqueue layer). `.gitignore` added.
- 2026-12-17, S0 WIP: `sheetlib.py`, `tools/nb.py`, `tests/test_core.py`, `tests/test_nb.py`, `pytest.ini` written; 37 tests pass (one starts a real kernel). Still to do: `entries/P0_intro.py`, `sync P0`, `run P0`, backup, board.
- 2026-12-17, S0 done. Preflight passes: imports ok, 37 tests, `check: clean`; notebook 1.6 MB with section P0 (Part 0 with the three screenshots, Part 1 theory, sanity check 1.8, heading of Part 2); `run-all` also works; backup in `backups/sheet_dynamics.S0.ipynb`; `results/S0.json` and `results/fig/S0_tooling_check.png` written. Nothing was committed to git.
  - **Environment:** `.venv` on system Python 3.9.6; numpy 2.0.2, numba 0.60.0 (12 threads, workqueue), scipy 1.13.1, matplotlib 3.9.4, pillow 11.3.0, mpmath 1.4.1, jupytext 1.19.8, nbclient 0.10.2, jupyterlab 4.5.11. To read the notebook: `.venv/bin/jupyter lab sheet_dynamics.ipynb`.
  - **Found:** (1) C2, first evidence: within the safe depth (23 iterations for `p = 2`, 14 for `p = 3`) the pure-Python lift and the classic iteration agree on 2000 of 2000 random points, `max |Δμ| = 6e-11`; `p = 2` gives the same escape index on sheets `k = −2 … 4`, `max |Δμ| = 4e-10`. (2) The horizon is real and worse than "noise": beyond it interior points escape falsely (numbers are in the E3 spec). (3) `principal_escape` with `p = 2` reproduces the Mandelbrot area: 1.5263 / 1.5097 / 1.5070 at 200 / 1000 / 4000 iterations against 1.5066; 600×480 at 200 iterations takes about 0.16 s.
  - **`sheetlib` as built** (read its module docstring first): arrays are `(ny, nx)` with row 0 at the bottom, pixel centres; `n` is the index of `z_n` with `z_1 = c`; not escaped means `mu = NaN` and `n = 0`. `grid_c(center, width, nx, ny=None)` and `grid_gamma(re_range, im_range, nx, ny=None)` return `(array, extent)`. `principal_escape(c, p, max_iter)` returns `(mu, n)`; its compiled body is `principal_escape_kernel`. Pure-Python references: `lift_step_py(w, c, p)`, `lift_orbit_py(gamma, p, max_iter)`, `classic_orbit_py(c, p, max_iter)` (integer `p`), each orbit function returning `(orbit, n, mu)`; `wrap_pi`. `palette(t, period=16, phase=0, name="dusk")` (also `"ember"`, `"ice"`), `show(img, extent, title, save=<name>, width=9, cmap=…)` (a 2-D field goes through `palette` unless `cmap` is given; the figure is closed), `show_source(*fns)`, `save_fig(fig, name)`. `roberts(n, d=2, start=1)`, `roberts_alpha(d)`, `r2(n)`. `save_result(id, data)`, `load_result(id)`, `add_candidate(id, session, params, thumb, note)` (replaces an entry with the same id), `load_candidates()`. `SCENES` is empty until E1.
  - **For every later session:** the setup cell already imports `cmath, json, math, platform, sys, time, Path, matplotlib, plt, numba, np, Markdown, display` and `sheetlib as sl`. Write markdown cells in entry files as `# ` comment lines under `# %% [markdown]`; inside tables use `\lvert … \rvert`, never `|`, in formulas. Do not print absolute paths (they would put the home directory into the notebook). Size: a 900 px fractal figure costs about 0.5 MB in the notebook, a 1920×1200 supersampled render about 1.2 MB as PNG and 0.3 MB as JPEG, so the 40 MB limit leaves about 3 MB per entry.
  - **Gallery candidates:** none.
- 2026-12-17, E1 WIP: `sheetlib` gained `tetration_escape`, `principal_orbit_np`, `principal_side_codes`, `first_crossing_level`, `edge_jumps`, `roughness`, `cut_metric`, `edge_pixels`, `scene_grid`, `scene_principal` and a filled `SCENES`; 51 tests pass. Scene B chosen: centre `−0.15 + 1.10i`, width 0.5. The percentile cap of section 7.2 failed in zooms (false cuts for `p = 2, 3`), so `cut_metric` uses a local roughness rule instead; exploration scripts are in `scratch/E1/x01 … x06`. Still to do: `entries/E1.py`, sync, run, sections 7.1 / 7.2 / 10 of this file, backup, board.
- 2026-12-17, E1 done. `sync E1` / `run E1` succeed (entry runs in 74 s), `check: clean`, notebook 4.06 MB, 51 tests pass, backup in `backups/sheet_dynamics.E1.ipynb`, `results/E1.json` and five figures `results/fig/E1_*.png` written. Nothing was committed to git.
  - **Found:** (1) The cuts of the principal branch are exactly the predicted loci: 11,451 of 11,464 cut edges in scenes A–C lie where some `z_n` crosses `R⁻` before either pixel escapes; `p = 2` and `p = 3` give 0 cut edges on the full view and in five zooms. (2) "Run out to infinity" holds for the orbit only. On circles `|c| = r` the orbit jump across a locus is `|1 − e^(2πip)|` at every radius (level-2 direction `72.00°` at `r = 10⁴` for `p = 2.5`), while the jump of `μ` follows a parameter-free one-step prediction, `∝ |c|^(1−p^m)/ln|c|`, to two digits from 0.24 at `r = 1.5` down to `2e-12` at `r = 100`. For real `p` the visible tears are therefore a near-set phenomenon. (3) Mirror symmetry `μ(c̄) = μ(c)` for real `p` and for tetration hides the level-1 seam completely (0 of 169 and 0 of 86 edges across the negative real axis); for `p = 2 + 0.3i` it shows (122 of 145) and fades only like `1/ln|c|`. (4) Scene D's 51 cut edges are escape-band cliffs of the exponential map (38 continuous when refined 10⁴ ×, 13 with non-escaping points in between), a floor for that scene.
  - **Refuted / abandoned:** the 90th-percentile cap of the original section 7.2 (103,757 false cut edges over twelve integer-`p` control fields, up to 19 % of a window); no eligibility rule at all (382,758); a "smooth on both sides" filter (886 false for `p = 2`, most true cuts lost); the expectation that scene A would carry a large baseline (159 only, the damage near the set is unresolved at 600 px, so scene B carries that measurement).
  - **`sheetlib` additions** (all tested): `tetration_escape(c, max_iter)` and `tetration_escape_kernel`; `principal_orbit_np(c, p, n_levels)` (numpy, small inputs, NaN after escape); `principal_side_codes(c, p, n_levels)` (int8, side of `R⁻` per level, 0 from the escape level on); `first_crossing_level(codes)` → `(lvl_h, lvl_v)`; `edge_jumps(mu)`; `roughness(mu_hi, tau, win)`; `cut_metric(mu_lo, mu_hi, …)`; `edge_pixels(mask_h, mask_v)` (edge masks to a pixel mask, for overlays); `SCENES`, `scene_grid(name, nx)`, `scene_principal(name, nx)`. Edge masks: horizontal `(ny, nx−1)`, vertical `(ny−1, nx)`.
  - **For every later session:** matplotlib mathtext has no `\lvert`; use `|c|` in figure labels and keep `\lvert … \rvert` for markdown only. Scene C is 600 × 3770 px (and 1200 × 7540 for the metric, about 9 s to render); show it transposed. An unrolled principal-branch picture is `2π`-periodic in `Im γ`, so C's baseline is four copies. Exploration scripts are in `scratch/E1/` (`x01 … x08`) and can be deleted.
  - **Gallery candidates:** `E1_sceneB` (the principal-branch "before" picture of scene B; render it again once the cut is gone, as a before/after pair). The principal-branch `p = 2 + 0.3i` full view (in `E1_six_maps.png`) is the most damaged picture seen and would make a second before/after pair.
- 2026-12-18, E2 WIP: session started, preflight clean (51 tests, `check: clean`). Decisions before any computation: centres are computed for two branch rules (principal rule in the c-plane, z-anchored lift in the γ-plane); `continue_along_path(gammas, p, N, w0=None)` tracks `L_n = w_(n+1) − p·w_n` by continuity with an adaptive step, because keeping `w_n` itself nearest its previous value needs steps of size `p^(−n)` after escape. Nothing written to `sheetlib` yet.
- 2026-12-18, E2 WIP: `sheetlib` gained `lift_orbit_np`, `principal_orbit_d_np`, `principal_loci`, `centre_seed_kernel`, `polish_centres`, `find_centres`, `lift_init`, `circle_path`, `continue_kernel`, `continue_along_path`, `continue_along_path_mp`; 74 tests pass. Exploration in `scratch/E2/x01 … x11` is finished and every prediction has been measured once (finder exact for integer `p`; levels ≤ 7 stable between 1200 and 2400 px; the two rules share only the level-2 centres; loops around centres, around none, around 0 and around infinity behave as predicted; float continuation equals the `mpmath` twin to 5e-15 where it reports `ok`). Still to do: `entries/E2.py`, sync, run, results files, backup, board, amendments.
- 2026-12-18, E2 done. `sync E2` / `run E2` succeed (entry runs in 64 s), `check: clean`, notebook 6.47 MB (E2 adds 2.4 MB), 74 tests pass, backup in `backups/sheet_dynamics.E2.ipynb`; `results/E2.json`, `results/E2_centres.json` and six figures `results/fig/E2_*.png` written. Nothing was committed to git.
  - **Found:** (1) Centres are branch points. One turn around a centre of level `m` leaves `w_j` (`j < m`) unchanged, adds exactly `2πi` to `w_m`, and changes `z_(m+1)` by `(e^(2πip) − 1)·z_m^p` (measured to 2e-13 at levels 2, 3, 5); every later level changes by 0.3 to 45 %. A loop with no centre inside returns bit for bit. For `p = 2, 3` the same loop changes no `z_n`. Order: 2 turns for 5/2, 3 for 7/3, never for `φ` (closest at Fibonacci numbers of turns). (2) A cut of its own level leaves each of the 498 principal-rule centres of scene A (levels 2 to 7), and each sits in a bounded disc whose radius falls about 5 × per level (0.067 at level 2, 1.6e-5 at level 7, 3 % above one pixel). (3) Centres depend on the branch rule: the principal rule and the pointwise z-anchored lift share the two level-2 centres and one mirror pair per level, nothing else (316 against 276 at level 7, 2 common). Under the lift a centre is not a component centre: around 406 of 444 the orbit escapes within 28 levels. (4) Circles: around `c = 0` every `z_n` returns after `b` turns; around infinity after `b^(n−1)` turns with winding `a^(n−1)` (5/2: 2, 4, …, 64 turns and 5, 25, …, 15625 windings). In between the count changes only where the circle passes a centre; for 5/2 almost entirely at `|c| = 1`. (5) Moving the slit of a continued branch moves the seam; it always ends at the centre and its jump is `|1 − e^(2πip)|·|z_2|^p` to 3e-8 on 200 rings; the jump of `μ` there is at most 0.09. (6) Up to level 8 the lift meets 28, 8, 0, 0, 0 seams on the circles `|c| = 1.2, 1.45, 2, 3, 10`, the principal rule 192, 188, 60, 60, 22. (7) Centre counts grow by about 2.8 (principal) and 2.7 (lift) per level for `p = 2.5` and 1.7 for `φ`; the median distance from a boundary pixel of scene A to the nearest centre of level ≤ `n` falls from 0.56 to 0.048 (`n = 2 … 7`), the largest from 1.24 to 0.25.
  - **Refuted / abandoned:** the plan's "keep every `w_j` nearest its previous value" (needs steps below 1e-15 at 40 levels; `L_n = w_(n+1) − p·w_n` is tracked instead); Newton from grid minima (misses 46 of 317 zeros at level 7, zeros a pixel apart share a minimum); "the centres" as one set; "a centre is the centre of a component" for the lift; the escape count as the picture of a moved cut (jump at most 0.09, invisible; the phase of `z_8` shows it); scene B's own window for nearest-centre statistics (centres just outside were missing); a gradual change of the return count between zero and infinity for `b = 2`.
  - **`sheetlib` additions** (all tested): `lift_orbit_np(gamma, p, L)` → `(w, dw)` (pointwise z-anchored lift with `W'_n`); `principal_orbit_d_np(c, p, L)` → `(z, dz)`; `principal_loci(c, p, n, levels)` (E1's entry-local `loci`); `centre_seed_kernel`, `polish_centres(x, p, n, rule, …)` → `(x, last_step)`, `merge_points(x, tol)`, `find_centres(grid, p, n_max, rule="principal"|"lift")` → dict with `centres` and `zeros` by level, `n_seeds`, `n_converged`, `pixel`; `lift_init(gamma, p, N, rule)`; `circle_path(centre, radius, n, turns, start)`; `_lift_state`, `continue_kernel`, `continue_along_path(gammas, p, N, w0=None, tol=0.25, max_halvings=40, max_substeps=1000000)` → `(w, info)` with `info` keys `ok`, `substeps`, `dw`, `itin`; `continue_along_path_mp(…, dps=40)` (lists of `mpmath` numbers). Rule names are `"principal"` (coordinate `c`) and `"lift"` (coordinate `γ`).
  - **`results/E2_centres.json`:** `sets` is a list of `{id, p, rule, coordinate, window, grid_px, complete_to_level, centres: {level: [[re, im], …]}}` with ids `A_principal`, `B_principal`, `phi_principal`, `A_lift`, `B_lift`, `C_lift`. Each set was found on two grids and holds only the levels on which they agree (7 for A, 8 for the others).
  - **For every later session:** `info["itin"]` is relative to the z-anchored rule applied to the continued state, so "all zeros" means "the lift is the continuation", but counting its changes along a path does not count the seams of the pointwise lift once it is non-zero; count those from jumps of `Im(w_(n+1) − p·w_n)` of `lift_orbit_np` (`lift_seams` in entry E2). Compare `z` values only at the same `γ` (whole turns), never along a loop. A window-limited centre set biases nearest-centre statistics near the window edge. Rainbow figures: embed as JPEG with `show_as_jpeg` (entry E2), about a quarter of the PNG size. Exploration scripts are in `scratch/E2/` (`x01 … x11`, `readings.py`) and can be deleted.
  - **Gallery candidates:** `E2_phase_unrolled` (phase portrait of `z_6` for `p = φ` over four sheets, pointwise lift). The 2 × 3 phase portraits of `z_3 … z_5` under both rules (`E2_phase_portraits.png`) would make a strong before/after plate once E3 has the lifted escape picture.

## 10. Plan amendments

- 2026-12-17 (S0), additions beyond the S0 spec: `.gitignore` (`.venv/`, caches, `scratch/`) and `pytest.ini`; `tests/test_nb.py` for the notebook tool; in `sheetlib`: `lift_orbit_py`, `classic_orbit_py`, `wrap_pi`, `roberts`, `roberts_alpha`, `load_candidates`, `PALETTES`, and `principal_escape_kernel` as the compiled body of `principal_escape`.
- 2026-12-17 (S0), choices the spec left open: the grid functions return `(array, extent)`; a pixel that does not escape has `n = 0`, not `max_iter`; the setup cell sits directly after the title cell so that `run-all` meets it before any other code; the screenshots are embedded as PNG outputs of code cells at 1200 px.
- 2026-12-17 (S0), section 6.2: note added on the `P0` section name, entry file naming, output preservation in `sync`, and the warning level of `check`.
- 2026-12-17 (S0), section 5.5: horizon figures corrected to match `28 / ln|p|` (58 for `φ`, 100 for the plastic number; were 57 and 98).
- 2026-12-17 (S0), E3 spec: "From S0" line added with the measured false escapes beyond the horizon.
- 2026-12-17 (S0), tests: the integer-`p` comparisons are capped at depth `int(16 / ln p)` (23 for `p = 2`, 14 for `p = 3`), where the float64 phase error is near 1e-9. The S0 spec did not name a depth.
- 2026-12-17 (E1), section 7.1: scenes frozen. A, C and D as proposed; B chosen (centre `−0.15 + 1.10i`, width 0.5, 300 iterations). The table now carries the baselines.
- 2026-12-17 (E1), section 7.2 rewritten. The 90th-percentile cap is replaced by a local roughness rule, because the cap let 103,757 false cut edges through on integer-`p` zooms. "Largest jump on the same segment at 1200 px" is defined as the largest fine jump in the 2 × 4 fine block under the two coarse pixels. `cut_fraction` keeps the denominator the plan named (exterior edges); `eligible_edges` is reported beside it.
- 2026-12-17 (E1), tetration smooth count: `μ = n − ln(ρ_n/46)/ln(ρ_n/ρ_(n−1))`, because the `ln|p|` form of section 5.3 has no meaning without an exponent. It reduces to the plan's formula when `ρ_n = p·ρ_(n−1)`.
- 2026-12-17 (E1), claim C3: "principal-branch cuts run to infinity" is true of the orbit, not of the escape count. Read C3 with that distinction in E3 and F1.
- 2026-12-17 (E1), specs of E3, E7 and E9: a "From E1" line added to each (angle-carrying continuity test and metric usage; the tetration floor and symmetry; colouring and visibility of cuts).
- 2026-12-17 (E1), additions beyond the E1 spec: the far-field measurement on circles, the planted-step positive control, the sensitivity table, the per-level attribution of cut edges, and in `sheetlib` the helpers `principal_orbit_np`, `edge_jumps`, `edge_pixels`, `roughness`, `scene_grid`, `scene_principal`.
- 2026-12-18 (E2), `continue_along_path`: the signature is `(gammas, p, N, w0=None, …)` (the spec omitted `p`) and it returns `(w, info)`. It keeps `L_n = w_(n+1) − p·w_n` continuous instead of "every `w_j` nearest its previous value": the two are the same in exact arithmetic, but the second needs steps of size `p^(−n)` after escape. The step is adaptive (`|dL_n/dγ|·|step| ≤ 0.25` at both ends, `|ΔL_n| ≤ 0.5`), and a path that cannot be resolved is flagged in `info["ok"]`.
- 2026-12-18 (E2), centres: "zeros of `z_n`" is defined for two branch rules, the principal rule (coordinate `c`) and the pointwise z-anchored lift (coordinate `γ`), and `results/E2_centres.json` holds six sets instead of one list. Seeds are all non-escaped pixels whose Newton step is under 1.5 px, not grid minima. Read claim C4 with this in mind: which points are centres depends on the rule beyond level 2, and "centre of a component" holds for the principal rule only.
- 2026-12-18 (E2), claim C4: "they accumulate on the boundary" is supported to level 7 (median distance × 0.6 per level) and not established; "radial slits behind each centre" is left to E4.
- 2026-12-18 (E2), claim C6: the vertical period `2π·b^(n−1)` is what continuation along a large circle gives; near `c = 0` every level has period `2π·b`. E6 must separate the continued function from the pointwise lift (spec line added).
- 2026-12-18 (E2), specs of E3, E4, E5, E6 and E9: a "From E2" line added to each.
- 2026-12-18 (E2), additions beyond the E2 spec: the circles around zero and infinity with the return count against the radius; the slit-disc construction for "cuts can be moved"; seams met on circles for both rules; the test of what surrounds a lift centre; the number and distance statistics; `sheetlib` helpers `lift_orbit_np`, `principal_orbit_d_np`, `principal_loci`, `polish_centres`, `merge_points`, `lift_init`, `circle_path`; JPEG embedding for three figures.
