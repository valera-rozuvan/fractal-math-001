# %% [markdown]
# # Sheet dynamics
#
# **Branch cuts, hashes and low-discrepancy sequences as three ways of handling one integer**
#
# This notebook starts from three screenshots of a `#maths` Discord channel and works towards a method for drawing fractals of multi-valued maps such as $z \mapsto z^{2.5} + c$ without the tears that branch cuts leave in the picture.
#
# | Part | Content |
# |---|---|
# | 0 | Source material: the three screenshots and what is taken from each |
# | 1 | Theory: the lifted iteration and nine claims, C1 to C9. Each claim is a hypothesis until an experiment has tested it |
# | 2 | Experiments E1 to E9, one entry each: question, prediction, method, results, verdict, what is carried forward |
# | 3 | Final suggested solution |
# | 4 | Gallery of five renders with their parameters |
#
# Ground rules:
#
# - Every entry runs on its own with only the setup cell below before it. Shared code lives in `sheetlib.py`, shared data in `results/`.
# - Predictions are written down before the experiment runs.
# - Refuted hypotheses and dead ends stay in the notebook.

# %% tags=["setup"]
# Setup. Every entry in this notebook runs with only this cell before it.
import cmath
import json
import math
import platform
import sys
import time
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numba
import numpy as np
from IPython.display import Markdown, display

import sheetlib as sl

plt.rcParams.update({"figure.dpi": 100, "savefig.dpi": 110, "font.size": 10,
                     "axes.titlesize": 11, "image.origin": "lower"})
np.set_printoptions(precision=6, suppress=True, linewidth=120)

try:
    _kernel = str(Path(sys.executable).relative_to(sl.ROOT))
except ValueError:
    _kernel = "NOT THE PROJECT VENV"
print("python %s | numpy %s | numba %s | matplotlib %s"
      % (platform.python_version(), np.__version__, numba.__version__, matplotlib.__version__))
print("kernel %s | numba threads %d" % (_kernel, numba.get_num_threads()))

# %% [markdown]
# # Part 0. Source material
#
# Three screenshots from the `#maths` channel of a fractal Discord server. The first poses the problem and is the centrepiece. The other two are about noise. The working assumption of this notebook is that they belong to the same theory, so they are folded into it and not treated as separate toys.
#
# | # | Thread | Date | Where it is used |
# |---|---|---|---|
# | 0.1 | Tetration and exponential fractals, branch consistency | 1 Dec 2026 | E1 to E5, E7, E9 |
# | 0.2 | Noise sampling, the Roberts sequence | 24 Nov 2026 | E6, E9 |
# | 0.3 | Perlin noise, hashes and `sin` | 23 Nov 2026 | E8 |
#
# ## 0.1 Tetration, exponentials and branch consistency

# %%
import io

from IPython.display import Image as PNG
from PIL import Image


def screenshot(filename, width=1200):
    """Show a screenshot from the project folder, downscaled to `width` pixels."""
    im = Image.open(sl.ROOT / filename).convert("RGB")
    im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, "PNG", optimize=True)
    display(PNG(data=buf.getvalue()))


screenshot("Screenshot 2026-12-16 at 16.51.29.png")

# %% [markdown]
# The thread opens with two pictures that are cut off at the top of the screenshot: a tetration fractal and an exponential fractal that look alike. From the reply chain the poster is Calibas, whose message "I believe tetration and exponentials are related" is the one Rychveldir answers.
#
# > "Exponential on the right, tetration on the left. I have trouble telling them apart."
#
# > **Rychveldir:** "Yes, they are. Tetration is just repeated exp functions. Similar with sin/cos btw, they consist of exps, but their fractals behave a bit differently"
#
# > **Rychveldir:** "I wonder if branch consistency could somehow be achieved for functions that have branch cuts. like force them to always use the same branch as the adjacent pixels, based on one reference pixel, so that cuts disappear. maybe one would need to start from a reference orbit and then propagate the calculation outward, keeping track of all adjacent branches at all iterations and move from one pixel to the next, but in dense regions even that might not be feasible. also if iteration count jumps up, one would lack the necessary data, so in practice the reference orbit would have to lie inside the fractals to hit the max, then slowly move outward. maybe do a DE first, then start inside and slowly move to higher distances"
#
# > **Calibas:** "I used smoothed escape-time coloring for the exponential, and orbit trapping for the tetration."
#
# > **claude:** "mm, but usually the cuts go to critical points? presumable whose preimages are dense in boundary (if is anything like m-set)... might get messy. naive perturbation would probably do it for free, as it assumes continuity i guess"
#
# What this notebook takes from it:
#
# | Statement in the chat | Question | Answered in |
# |---|---|---|
# | Functions with branch cuts show cuts in the picture | What exactly goes wrong, and where do the cuts lie? | E1 |
# | "the cuts go to critical points ... dense in boundary" | Are the cut ends true branch points, and can cuts be removed at all? | E2 |
# | "branch consistency" | Does keeping the state on the Riemann surface give it, with no neighbours involved? | E3 |
# | "same branch as the adjacent pixels", "propagate the calculation outward", "in dense regions even that might not be feasible", "one would lack the necessary data", "do a DE first" | Does pixel-to-pixel propagation work, in which order, and what does it cost? | E4 |
# | "naive perturbation would probably do it for free" | Does it, and where does it stop being true? | E5 |
# | "Tetration is just repeated exp functions", "I have trouble telling them apart" | Why do the two pictures look alike? | E7 |
# | "sin/cos ... consist of exps, but their fractals behave a bit differently" | Touched in E8 through sine circle maps; no experiment of its own | E8 |
# | Smoothed escape time, orbit traps | How should fractals on the cover be coloured and sampled? | E9 |
#
# ## 0.2 Noise sampling

# %%
screenshot("Screenshot 2026-12-16 at 16.52.51.png")

# %% [markdown]
# > **TEttinger:** "something I've wondered about since seeing Alan Wolfe's blog post about transmuting white noise to red/blue/other noise types is how it might be useful"
#
# > **lycium:** "try filling a 16 dimensional space with rejection... gg"
#
# > **lycium:** "honestly, just the 4D Roberts sequence is pretty difficult to beat, and can be satisfyingly implemented. i.e. better than what's on his website"
#
# > **TEttinger:** "his website just has the FP version right? I know about the integer add version yeah"
#
# The rest of the exchange settles that "FP" meant floating point, as opposed to the fixed-point "integer add" version.
#
# What this notebook takes from it: the Roberts sequence is $\operatorname{fract}(n\,\alpha)$, a rotation of the torus by an irrational vector built from the golden ratio (1-D) or the plastic number (2-D). E6 asks whether that same sequence appears in the sheet structure of $z^p + c$ when $p$ is one of those numbers. E9 uses the sequence for supersampling and dither, and checks the integer-add version against the floating-point one.
#
# ## 0.3 Perlin noise, hashes and sine

# %%
screenshot("Screenshot 2026-12-16 at 16.53.09.png")

# %% [markdown]
# > **lycium:** "i want someone to try to explain to me how that sin junk makes sense :D"
#
# > **lycium:** "the point is that perlin noise is just interpolated hash functions. and it's all linear. and if it's not linear, it's monotonic, etc. and sin(nonsense is not a hash function"
#
# > **TEttinger:** "the other noise that I linked does use quite a lot of sine waves. but no hashes, which is odd"
#
# The "sin junk" is the shader idiom `fract(sin(x) * 43758.5453)`. What this notebook takes from it: E8 tests whether that idiom is the branch cut of an entire function (claim C1), whether Perlin noise is a hash of a sheet index interpolated within the sheet, and whether a noise made of sine waves with no hash is what a fractal boundary already is (claim C9).

# %% [markdown]
# # Part 1. Theory
#
# Everything in this part was derived on paper before any code existed. Each claim is a hypothesis until the experiment listed against it has tested it.
#
# ## 1.1 The idea in one sentence
#
# A branch cut, a hash and a low-discrepancy sequence are three ways of handling the same integer: the sheet index of a point on the universal cover of the punctured plane. `Arg`, `Log` and `fract` discard that integer; `floor` and the winding number keep it.
#
# In more words: the punctured plane $\mathbb{C}\setminus\{0\}$ is covered by the $w$-plane through $z = e^{w}$. A point $z$ has infinitely many logarithms $w = \ln\lvert z\rvert + i\,(\operatorname{Arg} z + 2\pi k)$, and the integer $k$ says which sheet $w$ is on. A program that stores $z$ as a complex number has thrown $k$ away and has to invent it again, as $k = 0$, every time it evaluates $z^p$ for a non-integer $p$. That invention is the branch cut. Store $w$ instead and the integer is never lost.
#
# ## 1.2 Coordinates
#
# - Parameter $c = e^{\gamma}$ and state $z = e^{w}$, with $w = \rho + i\,\Theta$, $\rho = \ln\lvert z\rvert$, and $\Theta$ the unwrapped argument, which may be any real number.
# - Sheet index $k = \operatorname{round}(\Theta / 2\pi)$.
# - Three views of the parameter space: the **c-plane** (uses $\gamma = \operatorname{Log} c$ and has one seam on the negative real axis), the **unrolled γ-plane** (all sheets stacked vertically, one per $2\pi$ of $\operatorname{Im}\gamma$), and the **spiral view** of section 1.7.
#
# ## 1.3 The lifted iteration for $z \mapsto z^p + c$
#
# $$w_1 = \gamma, \qquad u_n = p\,w_n, \qquad X_n = c\,e^{-u_n} = e^{\gamma_0 - u_n}, \qquad w_{n+1} = u_n + \operatorname{Log}(1 + X_n)$$
#
# with $\gamma_0 = \operatorname{Log} c$ and $\operatorname{Log}$ the principal logarithm. Because $e^{u}(1 + X) = e^{p w} + c$, this is the map $z \mapsto z^p + c$ with the power taken as $e^{p w}$, which is exact on the cover. The exponent $p$ may be complex.
#
# This is the **z-anchored lift**: of all logarithms of $z^p + c$ it picks the one that is continuous along $z^p + t\,c$ for $t \in [0, 1]$. It is discontinuous only where $X_n \in (-\infty, -1]$. For contrast, the usual iteration $z_{n+1} = \exp(p \operatorname{Log} z_n) + c$ is discontinuous wherever some $z_n$ lies on the negative real axis.
#
# - **Overflow safety.** With $d = \gamma_0 - u$: if $\operatorname{Re} d > 36$ use $w' = u + \operatorname{Re} d + i\,\operatorname{wrap}(\operatorname{Im} d)$ with $\operatorname{wrap}$ into $(-\pi, \pi]$; if $\operatorname{Re} d < -36$ use $w' = u + e^{d}$.
# - **Escape** when $\operatorname{Re} w_n > 46$, which is $\lvert z\rvert > 10^{20}$. Smooth count $\mu = n - \ln(\operatorname{Re} w_n / 46) / \ln\lvert p\rvert$.
# - **c-anchored alternative**, compared in E3: $w' = \gamma + \operatorname{Log}(1 + e^{u - \gamma})$, with its cut where $z^p / c \in (-\infty, -1]$.
# - **Generalised Böttcher coordinate.** $B(\gamma) = \lim_n w_n / p^{\,n-1} = \gamma + \sum_{n \ge 1} p^{-n} \operatorname{Log}(1 + X_n)$. Its real part is a potential, its imaginary part an unwrapped external angle.
# - **Distance estimate** in the γ-plane. With $W_n = \mathrm{d}w_n / \mathrm{d}\gamma$: $W_1 = 1$, $W_{n+1} = (p\,W_n + X_n) / (1 + X_n)$, and $\mathrm{DE} \approx \operatorname{Re}(w_n) / \lvert W_n\rvert$. Multiply by $\lvert c\rvert$ for a distance in the c-plane.
#
# ## 1.4 Claims
#
# | ID | Claim | Tested in | Status |
# |---|---|---|---|
# | C1 | $\operatorname{fract}(K \sin x) = \operatorname{Arg}\!\big(e^{2\pi i K \sin x}\big) / 2\pi \bmod 1$: the sin-hash is the branch cut of an entire function, and its branch-consistent version is the smooth $K \sin x$. Roberts' $\operatorname{fract}(n\alpha)$ is a rigid rotation of the torus. Perlin noise is $\operatorname{hash}(\lfloor x \rfloor)$ blended by $\operatorname{fade}(\operatorname{fract} x)$: a hash of the sheet index, interpolated within the sheet. | E8 | to be tested |
# | C2 | For integer $p$ the lifted iteration reproduces the classic set exactly and does not depend on the sheet of $\gamma$; $B$ is the classical Böttcher coordinate. | section 1.8, E3 | first evidence in 1.8 |
# | C3 | For non-integer $p$ the z-anchored lift is the true analytic continuation on the exterior region connected to $\operatorname{Re}\gamma \to +\infty$. Its cuts are short arcs from zeros of $z_{n+1}$ to zeros of $z_n$; none runs to infinity. Principal-branch cuts ($z_n \in \mathbb{R}^-$) do run to infinity. | E1, E3 | to be tested |
# | C4 | Zeros of $z_n(\gamma)$ ("centres") are true branch points with non-trivial monodromy, and they accumulate on the boundary. Cuts can be moved but not removed. Continuation along rays from infinity turns them into radial slits behind each centre. | E2, E4 | to be tested |
# | C5 | $\Theta_{n+1} = p\,\Theta_n + \alpha_n$ with $\lvert\alpha_n\rvert < \pi$. Outside the band $\lvert\Theta\rvert \le \pi/(p-1)$ the unwrapped angle grows like $p^n$ ("winding escape") even when $\lvert z\rvert$ stays bounded. Every attracting cycle of the lifted system lies inside the band. | E3 | to be tested |
# | C6 | Sheet $k$ of $\gamma$ enters through the phase $e^{2\pi i p k}$: $z_2 = e^{2\pi i p k} c^p + c$. For rational $p = a/b$ the depth-$n$ picture has vertical period $2\pi b^{\,n-1}$; for irrational $p$ it never repeats. The angle dynamics is multiplication by $p$ on the line, a β-transformation. For $p = \varphi$ (golden ratio) the first-level sheet twists $\operatorname{fract}(k\varphi)$ are Roberts' R1 sequence; for the plastic number the pair $(\operatorname{fract}(kp), \operatorname{fract}(kp^2))$ is R2 up to an integer unimodular change of coordinates. Golden and plastic are Pisot numbers: sheet $F_m$ (Fibonacci) should match sheet 0 down to depth about $m$. | E6 | to be tested |
# | C7 | Tetration $z \mapsto c^z$ is $z \mapsto e^{\gamma z}$, single-valued in $\gamma$: the c-plane tetration fractal is the image under $\exp$ of one strip of the exponential family's parameter plane, and the other strips are its other branches. With $\kappa = \log\gamma$ it is also $z \mapsto e^z + \kappa$. This is why the two pictures in the chat look alike. | E7 | to be tested |
# | C8 | Winding-escaped orbits receive phases that behave like $\operatorname{fract}(p^n x)$, the same stretch-and-wrap mechanism as $\operatorname{fract}(K \sin x)$. The region that is radially bounded but winding-escaped should look like hash noise. Twist profiles unify the options: $\arg \leftarrow p\,\Theta + 2\pi\,T(\Theta/2\pi)$ with $T \equiv 0$ analytic continuation, $T(x) = -p \operatorname{round}(x)$ the principal branch, and $T$ a Perlin value noise a smoothly hashed sheet structure. | E3, E8 | to be tested |
# | C9 | The Böttcher series is an fBm whose octave doubling is replaced by the dynamics. To first order in a small real $c$, the Julia set of $z^2 + c$ is the curve $r(\theta) = 1 - c \sum_{n \ge 1} 2^{-n} \cos(2^n \theta)$, a Weierstrass-type sum of sines with no hash. | E8 | to be tested |
#
# ## 1.5 Known hazard: the precision horizon
#
# Because $\Theta_n$ grows like $p^n$, float64 loses the phase $p\,\Theta \bmod 2\pi$ after roughly $N_\text{safe} \approx 28 / \ln\lvert p\rvert$ iterations: about 30 for $p = 2.5$, 58 for $p = \varphi$ and 100 for the plastic number. Beyond that the lifted iteration returns noise that can be mistaken for structure. E3 measures this against `mpmath` and chooses a remedy:
#
# 1. Rational $p = a/b$: keep $\Theta / 2\pi = k + t$ with $k$ an exact multi-limb integer and $t$ a float in $(-\tfrac12, \tfrac12]$. Then $p\,k = q + r/b$ with $a\,k = q\,b + r$, so the phase needs only $r$, and $q$ carries forward.
# 2. Irrational $p$: multi-limb fixed-point $\Theta$ times a multi-limb constant $p$, or double-double as a cheaper partial fix.
# 3. Always: an "unresolved" mask for pixels that pass the horizon without one of the above.
#
# ## 1.6 Pre-check from the planning session (not yet trustworthy)
#
# A pure-Python run (float64, 60 iterations, $p = 2.5$, 20000 samples per circle) counted jumps larger than 0.05 in the smooth count along circles $\lvert c\rvert = \text{const}$:
#
# | Circle | Principal branch | z-anchored lift |
# |---|---|---|
# | $\lvert c\rvert = 1.30$ | 790 | 78 |
# | $\lvert c\rvert = 1.45$ | 492 | 130 |
# | $\lvert c\rvert = 1.70$ | 2 | 0 |
# | $\lvert c\rvert \ge 2.2$ | 0 | 0 |
#
# Sheets $k = -2 \dots 4$ at one fixed $c$ gave different escape counts, roughly repeating with period 4. Caveats: the jump counts near the set are upper bounds, because they include legitimate steep variation, and 60 iterations is beyond the float64 horizon for $p = 2.5$. The inner two rows are therefore not to be trusted until E3 repeats them.
#
# ## 1.7 Spiral view
#
# The spiral view wraps the unrolled strip $\operatorname{Re}\gamma \in [x_0, x_0 + \Delta x)$ into a spiral in which each turn climbs one sheet. For an image point $\zeta$:
#
# $$L = \ln\lvert\zeta\rvert + i \operatorname{Arg}\zeta, \qquad g = \gamma_a + \Big(1 - \frac{i\,\Delta x}{2\pi}\Big) L, \qquad n = \Big\lfloor \frac{\operatorname{Re} g - x_0}{\Delta x} \Big\rfloor, \qquad \gamma = g - n\,(\Delta x + 2\pi i)$$
#
# It is continuous across the cut of $\operatorname{Arg}$: there $L$ jumps by $2\pi i$, so $g$ jumps by $\Delta x + 2\pi i$, $n$ by one, and $\gamma$ not at all. Choose $x_0$ below $\ln c^*(p)$, where $c^*(p) = (p-1) / p^{\,p/(p-1)}$ is the radius inside which every orbit is bounded on every sheet.
#
# ## 1.8 Sanity check of the reference implementation
#
# The one piece of theory that the bootstrap session checks is the integer case of C2, because every later experiment leans on the reference step below. The check compares the pure-Python lifted orbit with the classic iteration $z \leftarrow z^p + c$ for $p = 2$ and $p = 3$, where no branch is involved and the two must agree.

# %%
sl.show_source(sl.lift_step_py)

# %%
def disc(n, radius, seed):
    """n random points, uniform in the disc of the given radius."""
    rng = np.random.default_rng(seed)
    return radius * np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))


def compare(p, depth, n_points=2000, seed=1):
    """Lifted orbit (float64, principal sheet) against classic z**p + c at random c with |c| < 2."""
    same = escaped = false_escape = other = first_false = 0
    worst = 0.0
    for c in disc(n_points, 2.0, seed):
        c = complex(c)
        _, n1, mu1 = sl.classic_orbit_py(c, p, depth)
        _, n2, mu2 = sl.lift_orbit_py(cmath.log(c), p, depth)
        if n1 == n2:
            same += 1
            if n1:
                escaped += 1
                worst = max(worst, abs(mu1 - mu2))
        elif n1 == 0:                     # classic stays bounded, the lift escapes
            false_escape += 1
            first_false = n2 if first_false == 0 else min(first_false, n2)
        else:
            other += 1
    return {"p": p, "depth": depth, "points": n_points, "same_escape_index": same, "escaped": escaped,
            "max_dmu": worst, "false_escapes": false_escape, "first_false_escape": first_false,
            "other_mismatch": other}


# Depths 23 and 14 keep the float64 phase error near 1e-9 (eps * p^n). 60 is beyond the horizon of 1.5.
rows = [compare(2, 23), compare(3, 14), compare(2, 60), compare(3, 60)]
print(" p  depth  same index  escaped   max |dmu|   false escapes (first at n)")
for r in rows:
    print("%2d  %5d  %4d/%4d   %6d   %9.1e   %4d (%s)"
          % (r["p"], r["depth"], r["same_escape_index"], r["points"], r["escaped"], r["max_dmu"],
             r["false_escapes"], r["first_false_escape"] or "-"))

# Sheet independence for p = 2: start from gamma + 2*pi*i*k instead of gamma.
sheet_worst = 0.0
sheet_same = True
for c in disc(200, 2.0, 5):
    g0 = cmath.log(complex(c))
    _, n_ref, mu_ref = sl.lift_orbit_py(g0, 2, 23)
    for k in range(-2, 5):
        _, n_k, mu_k = sl.lift_orbit_py(g0 + 2j * math.pi * k, 2, 23)
        sheet_same = sheet_same and (n_k == n_ref)
        if n_k and n_k == n_ref:
            sheet_worst = max(sheet_worst, abs(mu_k - mu_ref))
print("\np = 2, sheets k = -2..4, 200 points, depth 23: same escape index on every sheet: %s, max |dmu| = %.1e"
      % (sheet_same, sheet_worst))

# %% [markdown]
# Reading the table:
#
# - Within the safe depth the lift and the classic iteration agree on every one of the 2000 points, with the smooth count equal to better than $10^{-10}$. For $p = 2$ the escape index is the same on all seven sheets tried, and the smooth count differs between sheets by at most $4 \times 10^{-10}$. This is first evidence for C2. E3 repeats it with the compiled kernel and against `mpmath`.
# - At depth 60 the two disagree, and nearly all disagreements are of one kind: points whose classic orbit stays bounded but whose float64 lifted orbit escapes. For $p = 3$ that is 143 of 2000 points, the earliest at iteration 38. This is the precision horizon of section 1.5 seen directly, in the easiest case there is (integer $p$, where the sheet does not even matter mathematically). The lifted iteration in plain float64 must not be run past the horizon without the remedies of 1.5.
#
# The last cell checks the tooling end to end: compiled kernel, palette, figure, result file. For $p = 2$ the principal-branch kernel computes the classic Mandelbrot set, whose area is known to be about 1.5066, so the interior pixel count gives an independent check of the kernel.

# %%
c, extent = sl.grid_c(-0.6 + 0j, 3.2, 600, 480)
sl.principal_escape(c[:2, :2], 2, 10)                 # compile, or load from the numba cache
t0 = time.time()
mu, n = sl.principal_escape(c, 2, 200)
elapsed = time.time() - t0
pixel_area = 3.2 * (3.2 * 480 / 600) / c.size
areas = {}
for depth in (200, 1000, 4000):
    areas[depth] = float((sl.principal_escape(c, 2, depth)[1] == 0).sum() * pixel_area)
print("600 x 480 pixels, 200 iterations: %.0f ms" % (1000 * elapsed))
print("area of the interior at depth 200 / 1000 / 4000: %.4f / %.4f / %.4f   (Mandelbrot set: about 1.5066)"
      % (areas[200], areas[1000], areas[4000]))

sl.show(mu, extent, title=r"Tooling check: $z^2 + c$ through principal_escape, palette and show",
        xlabel="Re c", ylabel="Im c", save="S0_tooling_check")

sl.save_result("S0", {
    "session": "S0",
    "date": "2026-12-17",
    "versions": {"python": platform.python_version(), "numpy": np.__version__,
                 "numba": numba.__version__, "matplotlib": matplotlib.__version__},
    "c2_first_evidence": rows,
    "sheet_independence_p2": {"points": 200, "sheets": [-2, 4], "depth": 23,
                              "same_escape_index": sheet_same, "max_dmu": sheet_worst},
    "tooling_check": {"shape": [480, 600], "interior_area_by_depth": areas, "reference_area": 1.5066},
})
print("wrote results/S0.json")

# %% [markdown]
# # Part 2. Experiments
#
# One entry per experiment, in order, each with the same shape:
#
# | Field | Content |
# |---|---|
# | Question | which chat message or claim the entry answers |
# | Prediction | what the theory of Part 1 says, written before running |
# | Method | short prose, then code; new library functions are shown in full |
# | Results | figures and a small metric table |
# | Verdict | confirmed, refuted or partial, with the numbers |
# | Carried forward | what later entries and the final solution take from it |
