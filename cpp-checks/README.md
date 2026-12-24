# cpp-checks: the paper, recomputed in C++ at 256 bits

This directory checks the paper [`../paper/sheet-dynamics.pdf`](../paper/sheet-dynamics.pdf) a second time, independently of the notebook that produced its numbers. It was written the way a reader of the paper would do it: take a statement, write a short program from the text, and compare what comes out with what the paper says.

- One program per labelled statement of the paper. `thm_monodromy.cpp` checks Theorem 4.2 (`thm:monodromy` in the LaTeX sources), `obs_circles` is Observation 4.8, and so on.
- No Python is used, and no result file of the repository is read. The value the paper gives is typed into each program beside the check.
- Numbers are binary floating-point numbers with a mantissa of 256 bits (77 decimal digits). Sheet indices are exact integers of any length.
- Loops over pixels and samples run on all cores.

The output of the last full run is in [`results/report.txt`](results/report.txt). What it found is summarised [below](#what-the-last-run-found).

## Prerequisites

| Needed | Version | Notes |
|---|---|---|
| A C++17 compiler | GCC 9 or newer, Clang 10 or newer, Apple clang (Xcode 12 or newer), or MSVC 2019 16.8 or newer | Checked here with GCC 13.3 and Clang 18.1 on Linux. The code is written for Apple clang and MSVC as well, but those two builds have not been run |
| CMake | 3.20 or newer | |
| git and a network connection | | Only for the first `cmake` run, which fetches the two libraries below. See [Building offline](#building-offline) |
| A build tool | Ninja, Make, Xcode or Visual Studio | Whatever CMake finds |

Nothing else has to be installed. CMake fetches two header-only libraries at pinned tags:

| Library | Tag | Used for |
|---|---|---|
| [Boost.Multiprecision](https://github.com/boostorg/multiprecision) with [Boost.Config](https://github.com/boostorg/config) | `boost-1.93.0` | `cpp_bin_float` (the 256-bit numbers) and `cpp_int` (the sheet indices). Standalone mode: no other part of Boost, no GMP, no MPFR |
| [BS::thread_pool](https://github.com/bshoshany/thread-pool) | `v5.1.0` | A thread pool on `std::thread`; works with Apple clang on macOS and with MSVC on Windows |

Memory: under 1 GB for everything at the default sizes. Disk: about 150 MB for the build tree.

## Build

Linux and macOS:

```
cd cpp-checks
cmake -S . -B build
cmake --build build --parallel
```

Windows, in a "Developer PowerShell for VS" (the Visual Studio generator is multi-configuration, so the configuration is named when building and testing):

```
cd cpp-checks
cmake -S . -B build
cmake --build build --config Release --parallel
```

The build takes one to two minutes on a six-core machine. The programs land in `build/bin/` (`build\bin\Release\` with Visual Studio).

### Options

| CMake option | Default | Meaning |
|---|---|---|
| `-DCPPCHECKS_BITS=256` | 256 | Mantissa bits of every number. The tolerances of the checks are written for 256 bits and verified at 256 bits only; another value builds, but some rows will then report FAIL for that reason alone |
| `-DCMAKE_BUILD_TYPE=Release` | Release | Single-configuration generators only. A Debug build is many times slower |
| `-DCPPCHECKS_BOOST_TAG=...`, `-DCPPCHECKS_THREAD_POOL_TAG=...` | see above | Other versions of the two libraries |

### Building offline

Give CMake local copies of the three repositories and it does not touch the network:

```
cmake -S . -B build \
  -DFETCHCONTENT_SOURCE_DIR_BOOST_MULTIPRECISION=/path/to/multiprecision \
  -DFETCHCONTENT_SOURCE_DIR_BOOST_CONFIG=/path/to/config \
  -DFETCHCONTENT_SOURCE_DIR_BS_THREAD_POOL=/path/to/thread-pool
```

## Run

The programs come in two groups.

| Group | Programs | Time (six cores, twelve threads) | What |
|---|---|---|---|
| `quick` | 34 | about eight minutes in all; most take seconds | Every proved statement, every closed-form constant, and the Observations that follow one orbit, one path or one formula |
| `grid` | 15 | from under a minute to an hour and twenty-five minutes (`scene_W`) each, about four and three quarter hours in all | The Observations made on pictures (the scenes of Section 2.3 with the two scores of Appendix A) and the searches (the census of centres, the sets of Observation 3.10) |

```
ctest --test-dir build -L quick                # the quick group
ctest --test-dir build -L grid                 # the grid group
ctest --test-dir build -R thm_monodromy -V     # one program, with its output
build/bin/thm_monodromy                        # the same, directly
```

With Visual Studio add `-C Release` to `ctest`.

Two targets run the programs and collect their output into one file, with a summary in front:

```
cmake --build build --target report-quick      # writes results/report-quick.txt
cmake --build build --target report            # everything; writes results/report.txt
```

### Settings at run time

| Setting | Meaning |
|---|---|
| `CPPCHECKS_THREADS=4` (environment) | Number of threads. Default: all hardware threads |
| `--width 300` on a grid program, or `CPPCHECKS_WIDTH=300` (environment) | Pixels across. The paper's pictures are 600 wide. A smaller picture is faster; its edge counts are then printed as notes and not compared with the paper's |

Three grid programs do not run at the paper's size by default, because that would take from half an hour to seven hours at 256 bits. They say so in their first row:

| Program | Default | Paper's size | Time at the paper's size |
|---|---|---|---|
| `scene_C` | 150 pixels across | `--width 600` (2.3 million pixels, 9 million at double resolution, three rules) | about seven hours |
| `frontier` | 150 | `--width 600` (360,000 pixels to 2000 levels) | about an hour and a half |
| `rays_W` | 200 | `--width 600` (471,000 pixels, each continued from its neighbour in sub-steps) | about half an hour |

`sheets` and `obs_reference` sample fewer pixels than the paper for the same reason; their rows say how many. (`--width` sets the number of sampled columns of `obs_reference`, 12 by default.)

## Reading the output

Each program prints one row per quantity:

```
label | quantity | paper | computed | verdict
```

| Verdict | Meaning |
|---|---|
| `ok` | An identity holds to working precision (the computed column then shows the size of the error as a power of two, for example `2^-251.3`), or the computed value rounds to the number the paper prints, or two integers are equal |
| `ok~` | The paper leaves part of the setup open (a window, a sample, a random seed). The value lies in a band around the paper's, and the row says in braces which choice was made here |
| `DIFF` | The computed value does not agree with the number printed in the paper |
| `FAIL` | A statement that should hold does not |
| `note` | The paper gives no number to compare with, or the run is not at the paper's size; the value is reported |

A program exits with status 1 if any of its rows is `DIFF` or `FAIL`, so `ctest` reports it.

The checks of the proved statements are not proofs. They guard formulas against slips of sign, index and constant, on many random inputs and far below the rounding error of double precision. A statement of existence such as Theorem 6.2 is illustrated on examples, not tested.

## What is covered

| Section of the paper | Programs | Statements |
|---|---|---|
| 2 Setting | `eq_power_on_sheet` | (2.1), (2.2), the constants of Section 2.3 |
| 3 The lifted iteration | `prop_lift_basic`, `prop_integer`, `eq_radii`, `lem_radii`, `prop_symmetry`, `prop_band`, `prop_small_c`, `thm_no_seam`; grid: `obs_Mall`, `obs_seam_reach`, `obs_de` | Propositions 3.2, 3.3, 3.8, 3.9, 3.11, 3.12, 3.14, 3.18; Lemma 3.5; Corollary 3.7; Theorems 3.13, 3.16; (3.2), (3.6); Observations 3.10, 3.15 (i), (ii), 3.17, 3.19 |
| 4 Branch points | `prop_level2`, `thm_monodromy`, `thm_impossible`, `prop_circles`; grid: `obs_centres` | Propositions 4.1, 4.4, 4.7, 4.11; Theorems 4.2, 4.3; Observations 4.5, 4.8, 4.9, 4.12, and the left and right charts of Fig. 3 |
| 5 The principal rule | `eq_beta_map`, `prop_mirror`, `sec_complex_principal` | (5.2), (5.3); Proposition 5.2; Corollary 5.3; Remark 5.4; Observations 5.1 (ii), (iii), 5.5 (i), (ii), 5.6 |
| 6 The structure of the lift | `sec_seam_trees`, `eq_horizon`, `prop_c_anchored` | Section 6.1; Theorem 6.2 (on examples); (6.1); Proposition 6.7; Observations 6.1 (in `obs_centres`), 6.6 (i), (ii), (v), 6.8, and Fig. 6 |
| 7 Continuation | `prop_cost`, `prop_reference`; grid: `rays_W`, `obs_reference` | Propositions 7.1, 7.2, 7.4; (7.3); Observations 7.3 (ii), (iii), (v), 7.5 (i) |
| 8 The sheets | `thm_sheet_shift`, `prop_roberts`, `prop_symbol`; grid: `sheets` | Theorem 8.1; Corollary 8.2; Propositions 8.4, 8.5, 8.6, 8.8, 8.10; (8.4); Observations 8.3 (i), (ii), 8.7, 8.9, 8.11 |
| 9 Tetration | `prop_tetration`, `prop_complex_lift`; grid: `tetration`, `complex_exponents` | Propositions 9.1, 9.3, 9.5, 9.7; Observations 9.2, 9.4, 9.6, 9.8 |
| 10 Hashes and noise | `prop_sinhash`, `prop_circle`, `prop_beltrami`, `prop_julia`; grid: `frontier` | Propositions 10.1, 10.3, 10.6, 10.7; Table 5; Observations 10.2 (i), (ii), (iii), (v), 10.4, 10.5, 10.9 (i), 10.10 (the Beltrami part), 10.8, and Fig. 8 |
| 11 Algorithm | `alg_lift`, `obs_sampling` | Algorithm 1; Observations 11.1, 11.2 (iii) |
| Appendix A and the scenes | `app_metrics`; grid: `scene_A`, `scene_B`, `scene_C`, `scene_W`, `integer_controls` | Table 2; the pointwise and stated-reference rows of Table 3; Observations 3.4, 3.15 (iii), (iv), 5.1 (i), 5.5 (iii), (v), 6.4 (i), (ii), 6.6 (iii) |

`s00-selftest/selftest` checks the shared code itself against the library's own functions and against known digits.

### How a few of the checks work

- **Monodromy** (`thm_monodromy`). A branched orbit is continued along a closed polygon around a centre, keeping every increment `L_n` continuous as in Section 7.1, and what it has gained is compared with (4.1). The centres of the levels 3 and 5 are found by Newton iteration first.
- **Census of centres** (`obs_centres`). Newton iteration is started in double precision from every point of a grid; each candidate is then polished with 256-bit numbers and counted only if `z_m` vanishes there to working precision. The search is run from two grids to see that the count does not depend on the grid.
- **The sine hash on 10^9 integers** (`prop_sinhash`). The mean of `exp(i a sin n)` over `n = 1..N` is computed exactly through the Jacobi-Anger expansion (a sum of about `2a` Bessel terms times a geometric sum), so no loop over 10^9 integers is needed, and the "measured" columns of Table 5 come out to all printed digits.
- **Bessel functions** are computed by three routes that are checked against each other in `selftest`: Hankel's asymptotic expansion, the backward recurrence, and the trapezoid sum of the defining integral.
- **Winding orbits to any depth.** `common/orbit.cpp` holds Algorithm 1 of the paper line by line. The integer `k` is a `cpp_int`; for an irrational exponent the product `p k` is formed in fixed point with as many bits as the depth needs. `alg_lift` compares it with the three rules written directly on complex numbers.

## What was looked up in the notebook

The paper does not state every detail of its Observations. Where a check needed one, that single value was read from the notebook's sources (`../jupyter-notebook/`), and nothing else: no code was run or ported. These are the lookups, by program.

| Program | Looked up |
|---|---|
| `common/grid` | Pixel centres at `(i + 1/2) dx`, row 0 at the bottom; the double-resolution grid is the exact refinement. The details of the cut-edge metric that Appendix A leaves open: the roughness window is the 12 x 12 fine pixels at the offsets -6..+5 with edges replicated, the share is taken among escaped fine pixels and averaged over the four fine pixels of a coarse pixel. A side code is +1 or -1 where the logarithm in question has an imaginary part beyond pi/2 in size |
| `prop_small_c` | The four circles of Observation 3.15 (i): radii 0.05, 0.15, 0.25, 0.32, 3600 samples each, 400 levels |
| `scene_C` | The edge of the trapped strip is read off column 5 of the grid |
| `prop_circles` | The chart of Fig. 3 (right) samples the radii `0.2 * 20^(k/120)` and starts at `arg c = 0.3` |
| `obs_centres` | The lift is searched on the strip `Re gamma in [-1.5, 1.1]`. Rings: radius 1e-4 with 64 points (escape within 28 levels) or 720 points (seams up to level m + 8). The bounded disc: the largest circle, doubling from 1e-9, on which 16 points stay bounded. The growth factor quoted for the golden ratio is that of the lift on scene C |
| `eq_horizon` | The two grids of Observation 6.6 (i); the horizon is the first level at which the unwrapped angle is off by more than 1e-3; the blind depth of Fig. 6 uses the tolerance `e^28` |
| `prop_symbol` | The orbit of Observation 8.11 starts at `gamma = ln 0.3 + 3i` |
| `prop_roberts` | The real-axis threshold of Observation 8.7 (iii) is the first of 2001 points of `Re gamma` across the window of the exponent |
| `sheets` | The windows in `Re gamma` of the six exponents, the grids, the test for a periodic `z_n` (state at level 400 against the levels 401..406, to 1e-8), the best-return sheets, and the definition of the depth of a match |
| `tetration` | The grids of Observations 9.2 to 9.6; a pixel is captured when `Re w_n < -46`; a cycle is `w_{N+q} = w_N` to 1e-8 with `q <= 64` |
| `prop_sinhash` | The echo table uses the integers up to 2,000,000; the single-precision share is taken on random arguments in [-1000, 1000] |
| `prop_circle` | The orbit of Observation 10.4 starts at 0.123 and drops its first 2000 points; the centres of Observation 10.5 belong to the period-3 window near `Omega = 0.46` |
| `prop_julia` | The cover curve of Observation 10.8 is taken at `c = 0.05` over 8 turns of the angle |
| `obs_sampling` | The integer form starts at `2^(B-1)`. The "fewer than six distinct columns" of Observation 11.2 (i) is an effective number (5.6) derived from an error, not a count |
| `scene_A` | Why the count of seam edges of the c-anchored rule in Table 2 is larger than the one found here: the notebook also takes the side of `Log(z_n / c)` at the level at which the pixel escapes |
| `complex_exponents` | Observation 9.8 (ii) is measured on the unrolled plane (`Re gamma` in (-8, 6), sheets -3 to 3, 420 x 192 pixels per sheet), not on the c-plane window |
| `scene_W`, `obs_reference` | The exterior reference, printed as 0.5012 + 2.1978 i, is the centre of the pixel (577, 391) of scene W: 0.50125 + 2.197834 i |
| `obs_reference` | The paper samples every third pixel and traces seams on the pixel grid; its 0.13 % is the connected piece around the reference on which the classical criterion holds at every level before the pixel escapes |
| `obs_de` | Observation 3.19 is measured on the picture of 1200 pixels across with a distance transform. A pixel takes part if it lies at least 3 pixels from the boundary and at most 150 from the set and its disc of radius 2 DE is inside the window; escaping pixels with DE below half a pixel count as the set. The count of seam edges by side codes in Appendix A stops at level 40. The window of the control `p = 2` |

## What is not checked

These numbers of the paper need the notebook's own code, or a setup that the paper does not describe. They were left alone.

| In the paper | Why not |
|---|---|
| Table 3, the rows for propagation orders other than rays from infinity (columns, inside-out, floods, fast marching, step budgets) | Each is an algorithm of the notebook that the paper names but does not specify |
| Table 3, the references "further in", "trapped", "in the principal body"; Observation 7.5 (ii) to (vi) | The positions of these references are not given |
| Table 3, seam edges in use | Counted by continuation along every pixel edge; here only the count by side codes of the lift is compared (it is quoted in Appendix A) |
| Table 4 and Observation 5.5 (iv): colourings other than the escape count | Relief, stripes, sheet colourings and traps are defined by the notebook's renderer |
| Observation 6.4 (iii), 8.3 (iii), 8.7 (iv), 10.9 (ii), (iii) | Correlations and curves whose precise definition is not in the paper |
| Observation 3.19, the second window ("on the body of the set", 2,546 edges) | The window is not given; everything else in that Observation is checked on scene W, in `obs_de` |
| Observation 4.5 (iv), the jump of the smooth count across the moved seam (0.092) | How the two branches are continued to escape is not stated |
| Observation 6.6 (iv), (v) (the timing) | "Equals the exact orbit" is not defined; timings belong to one machine |
| Observation 7.3 (i), (iv), (vi), (vii), (viii) | Orders of visit and step rules of the notebook |
| Observation 9.4, the side-by-side windows | "Calm neighbourhoods" is not defined |
| Observation 10.2 (iv) | The share of the periodogram near the predicted lines needs a windowed transform of 2^24 terms; the number of predicted lines (550,687) is checked |
| Observation 10.5, the 162 centres at K = 0.5 and their cusps; the pixels flagged at 1500 levels | A classification of components by the notebook |
| Observation 10.10, the cut edges of twist profiles | They use the notebook's integer hash |
| Observation 11.2 (i), (ii) | Sampling and dither errors of rendered pictures |
| Observation 8.11, the 40 fringe pixels; Observation 10.9 (i), the ceiling of 63.4 %; the box dimension of Section 12 | The pixels, and the set `M_all` on that window, are not specified closely enough |
| Appendix A, ten of the twelve integer fields (the zooms) and the two rejected variants of the metric | The zoom windows are not given; the two full views are checked in `integer_controls` |
| The software versions of Appendix C; the gallery | Not numerical statements |

## What the last run found

The run of 2026-12-24 (g++ 13.3 on Linux, an AMD Ryzen 5 5600 with six cores and twelve threads, 256 bits, 49 programs) is in [`results/report.txt`](results/report.txt). Its header counts the rows: 581 `ok`, 65 `ok~`, 2 `DIFF`, 0 `FAIL`, 119 `note`.

The paper holds up. Every proved statement that was checked passes: of the 91 identities that should be zero, 79 hold to better than 2^-240 and the worst to 2^-197. Nearly every number of the Observations that could be recomputed from the text comes out again, most of them to the last printed digit and many pixel counts exactly.

### Disagreements with numbers printed in the paper

| Where | Paper | Found | Comment |
|---|---|---|---|
| Observation 3.17, outermost seam of the lift up to level 12 | `|c| = 1.5525` | `1.5590` | A seam ends at a centre of level 9 at `|c| = 1.559030`. Seams are met on the circle 0.002 inside that radius and none on the circle 0.002 outside. The paper's search stopped short of the tip. Both values are below `R_p = 1.5874`, so Theorem 3.16 is not touched |
| Observation 10.5, the Mandelbrot comparison ratio | `4.388` | `4.386` | The centres of period 2, 4, 8 on the real axis give `(c2 - c4) / (c4 - c8) = 4.3857`. The printed value is `0.3107 / 0.0708`, the quotient of the gaps after rounding them to four decimals. The other ratio, 3.219, is right |

### Numbers that depend on something the paper does not say

These reproduce, but only after a detail was looked up, and the detail changes the number.

| Where | What was found |
|---|---|
| Table 2, seam edges of the c-anchored rule (101,801; 79,684 resolved) | Reproduced (101,799 and 79,681) only when the side of `Log(z_n / c)` is also taken at the level at which a pixel escapes, where a seam no longer changes anything that is computed. Counted like the principal rule and the lift, the rule has 60,557 seam edges, 41,523 of them resolved. The ranking of the three rules is the same either way |
| Table 3, z-form from the exterior reference (99.91 % escaping, 1,580 cut edges) | The row depends on digits of the reference that are not printed. From the reference as printed, `0.5012 + 2.1978 i`: 99.38 % escaping. From the pixel centre it was taken at, `0.50125 + 2.197834 i`: 99.84 % and 1,477 cut edges. The log-form from the same reference does not care (99.43 %, 4,003 cut edges, against 99.4 % and 4,008) |
| Observation 7.5 (i), "12,765 of 12,844" | By Proposition 7.4 (b) a form is the continued branch on every pixel whose segment crosses none of its seams. The 79 exceptions come from tracing the seams on the pixel grid. With the seams detected exactly there is no exception in the sample of `obs_reference`, which is small: 180 pixels, 43 of them without a crossing |
| Observation 7.5 (i), the classical criterion on 0.13 % of the window | 0.13 % is the connected piece around the reference. With the criterion tested at every level before a pixel escapes that piece is 0.18 % of the window here (866 pixels against 619) |
| Observation 9.8 (ii), "44 of 242,465 pixels" | Reproduced exactly, on the unrolled plane over the sheets -3 to 3. The heading of the Observation names the c-plane window of width 4 for all its items |
| Observation 3.19 | Reproduced with the conditions of the notebook (the picture of 1200 pixels, pixels at least 3 pixels from the boundary, the disc of radius 2 DE inside the window). Six of the 610,124 pixels that take part then still seem to violate `d <= 2 DE`. Each of them has a seam within 2 DE that the side codes missed, and continuation along rays finds it: for four of them it is a seam of level 75 or 76, and side codes are taken for the first 64 levels only. Without those conditions, on the picture of 600 pixels, 591 pixels seemed to violate the bound |
| Observation 11.2 (i), "fewer than six distinct columns" | Not a count: it is an effective number of columns (5.6) derived from an error. The first 16 points of `R_2` fall into 8 of 16 equal columns |

### Remarks on statements

- **Proposition 9.7 (a), second case.** The hypothesis `p_2 Theta_n - p_1 rho_n -> -infinity` cannot hold along an orbit. Far out `w_{n+1} = p w_n`, which turns `w` by `arg p` at every level, so the real part changes sign again: of 147 test orbits that passed the escape radius, 123 had a negative `rho` at a later level. The statement is true at one level (`p_1 rho_n - p_2 Theta_n` large makes `|z_{n+1}|` large), which is how escape is defined.
- **Equation (6.1).** `ln(10^-3 * 2^53)` is 29.83; the paper rounds it to 30, so its 32.7 and 62.3 would be 32.6 and 62.0. The measured medians (33 and 60) are reproduced exactly.
- **Corollary 5.3 at `|c| = 1.5`.** The first form, `-ln(rho+/rho-)/ln p`, agrees with the measured jump to two digits (0.243 against 0.238). The first-order form is 12 % off there, because `|c| / s^p` is not small so close to the set.
- **Observation 10.2 (ii).** Computed exactly, the largest deviation of the characteristic function on the integers up to 10^9 is `1.5505e-6`; the paper prints `1.5e-6`.
- **Observation 10.8.** The curve on the cover is measured at `c = 0.05`, above the bound `(p - 1) e^-p / 2p = 0.0246` of Proposition 10.7 for `p = 5/2`. The curve exists there all the same.

### Reproduced exactly

A selection; the report has every row.

- **Constants:** `c*` and `R_p`, the bound 2.1074 of Proposition 9.5, the directions 72.02 and 72.00 degrees, `0x9E3779B9`.
- **Table 2:** cut edges of scene A (159 / 813 / 17) and of scene B (1,753 / 307 / 200); the lift's 6,277 seam edges, 928 of them resolved; the escaping shares.
- **Table 3:** cut edges 607 and 87 of the principal and the c-anchored rule; the three escaping shares.
- **Table 5:** all 28 entries, the measured ones as well as the predicted ones.
- **Centres:** 498 of the principal rule and 444 of the lift up to level 7; 316, 276 and 2 in common at level 7; 406 and 6 neighbourhoods; rings 444 and 442; the sectors `k = 2, 3, 1`.
- **Circles:** turns 2, 4, ..., 64 and windings 5, 25, ..., 15,625; the staircase of Fig. 3; crossings 1, 2, 6, 14, 36, 88, 222, 552 and 1, 2, 6, 14, 38, 92, 232, 576; seams 60, 60 and 22.
- **Horizon:** 40 of 2,304 and 309 of 1,600 points, medians 33 and 60, ranges 31 to 34 and 56 to 64; the seven blind depths of Fig. 6; the index of 5,286 bits at level 4000.
- **Integer controls:** 360,000 of 360,000 pixels for `p = 2` and `p = 3`; 15,564 trapped, 18,804 winding, 34,368 on sheet 1; 18,022 and 20,600 false escapes in double precision.
- **Sheets:** the twisted kernel on sheet 0 and the kernel on sheet `k` give the same escape level at all 12,600 sample points; star discrepancies 0.0007 and 0.0009; the threshold 0.1759 on eight sheets; the best-return depths 11, 15, 21, 28, 35 (golden), 13, 15, 18, 20, 22, 25 (root 3), 11, 16, 20, 22, 22, 24 (plastic), and their slopes 2.03, 0.99, 0.49.
- **Tetration:** 139,916 captured pixels, all with a cycle of period `n + 1`; 210, 186 and 0 pairs across the axis; autocorrelation 0.75; mismatches 27 % and 7.5 %.
- **Complex exponents:** 140,642 stuck pixels; 242,465 and 44; 145 and 122; all six escaping shares.
- **Small parameters and classes:** 9,600 of 9,600 and 4,800 of 4,800; the strip edge 5.0815.

### Within a band

Rows marked `ok~` in the report. The more telling ones:

| Where | Paper | Found | Why a band |
|---|---|---|---|
| Observation 3.10, boundary of `M_all` | 0.328 to 0.388 | 0.331 to 0.388 | My own search of the tree of branches, on a grid of cells |
| Observation 3.10, reach of `M_some`; shares of the window | 1.49; 3.5 % and 30.9 % | 1.50; 3.53 % and 30.92 % | The same |
| Table 3, cut edges of the lift on scene W | 3,857 | 3,850 | A count of edges |
| Table 2, seam edges of the principal rule; resolved | 56,363; 34,570 | 56,379; 34,567 | A count of edges |
| Observation 9.6, pixels with an attracting fixed point | 16,496 | 16,402 | The test for a cycle is taken at one depth and one tolerance |
| Observation 5.6, cut edges for `2 + 0.3 i` and `2 + i` | 4,992; 6,678 | 4,991; 6,656 | The smooth count of a complex exponent is not fixed by the text |
| Observation 10.9 (i), escaped shares of the frontier | 42.45, 50.15, 52.04 % | 42.48, 50.27, 52.18 % | 150 pixels across instead of 600 |
| Observation 7.3, rays from infinity | 51.2 % before the first seam; 99.8 % escaping | 51.35 %; 99.77 % | 200 pixels across instead of 600 |
| Observation 8.7 (ii), winding pixels with periodic `z_n` | 88 to 92 %; 79 to 90 %; zero | 87.8 to 91.7 %; 78.7 to 90.2 %; zero | Half the paper's grid |

### Not at the paper's size

`scene_C` ran at 150 pixels across: the strip edge 5.0815 and the ranking of the three rules are confirmed, the cut-edge counts of Table 2 for scene C (9,552 / 1,893 / 1,480) are not. `frontier` ran at 150 pixels, `rays_W` at 200, and `sheets` and `obs_reference` on fewer pixels than the paper. See [Settings at run time](#settings-at-run-time).

### Compilers

The full run is with g++ 13.3. With clang++ 18.1 everything compiles without a warning and the quick group gives the same verdicts: 33 of 34 programs pass, and the one that exits with a failure is `prop_circle`, which carries the disagreement about the ratio 4.388. MSVC and Apple clang have not been run.

### Times of the grid programs in that run

On the six cores and twelve threads of an AMD Ryzen 5 5600, in minutes. The quick group takes eight minutes in all.

| Program | Minutes | Size |
|---|---|---|
| `scene_W` | 84 | paper (600 x 785, and twice that) |
| `complex_exponents` | 40 | paper |
| `scene_C` | 26 | 150 pixels across |
| `obs_de` | 25 | paper (1200 x 1570) |
| `tetration` | 22 | paper |
| `integer_controls` | 20 | paper |
| `scene_A` | 18 | paper |
| `scene_B` | 15 | paper |
| `sheets` | 10 | half the grid for the periodic orbits, the paper's grid for the best returns |
| `obs_centres` | 8 | paper |
| `frontier` | 6 | 150 pixels across |
| `rays_W` | 3 | 200 pixels across |
| `obs_seam_reach`, `obs_reference`, `obs_Mall` | 2, 2, under 1 | |

## Layout

```
cpp-checks/
  CMakeLists.txt        the build; cmake/deps.cmake fetches the two libraries
  cmake/programs.cmake  the list of programs, by section
  cmake/report.cmake    runs the programs and writes results/report*.txt
  common/               the paper's definitions, compiled once into a library
    mp.hpp              the number types; Log, Arg, Pow, fract, round, wrap with the paper's conventions
    orbit.hpp           the three pointwise rules, Algorithm 1, reference forms, sheet twists
    continuation.hpp    continuation of a branch along a path (Section 7.1)
    newton.hpp          Newton iteration for centres
    bessel.hpp          Bessel functions by three routes
    grid.hpp            the scenes, and the two scores of Appendix A
    parallel.hpp        loops on the thread pool
    report.hpp          the rows and the verdicts
  s00-selftest/ ... s11-algorithm/, appA-metrics/    one program per labelled statement
  grids/                the pictures: one program per scene
  results/              the output of the last run
```
