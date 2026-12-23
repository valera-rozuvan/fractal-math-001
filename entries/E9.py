# %% [markdown]
# ## E9 — Rendering: colouring, sampling, dither
#
# **Question.** How should lifted fractals be drawn? The last word of the chat on this is Calibas's (screenshot 0.1): smoothed escape time for the exponential fractal, orbit traps for the tetration. Screenshot 0.2 is about where samples should go: white noise turned into blue noise, the Roberts sequence that is "hard to beat", floating point against "integer add". Every earlier entry left a note for this one, and E1's is the thread through all of them: the colouring decides how much of the branch damage shows.
#
# **Prediction.** The plan gives this session tasks, not a prediction: colour fields from the lifted coordinate (potential, stripes of the unwrapped angle, sheet index, shading by the distance estimate); R2 jitter against a regular grid against white jitter at equal sample count, by the RMS error against a 16 × 16 reference; no dither against white against R2 or blue-noise dither on a smooth gradient at 8 bits; the integer-add R2 against the float one; a `render(params)` with compute and colour apart and the raw fields cached. Twelve sharper predictions were written into the session plan before anything was computed. $f = n - \mu \in (0, 1]$ is the position of a pixel inside its escape band, and an LSB is one step of the 8-bit output.
#
# *Colour fields.*
#
# 1. **P1, the fields.** For real $p$, $\mu = 1 - \ln(\operatorname{Re}b/46)/\ln p$ to rounding: the smooth count is the potential, not a second field. $b$ is continuous across the edge of an escape band (the tail is below $10^{-40}$); the angle $\Theta_n$ is not. Any texture $g$ of the angle becomes continuous as $(1-f)\,g(\Theta_n) + f\,g(\Theta_{n-1})$, because the inner neighbour's previous level is this pixel's escape level. Control: for $p = 2, 3$ every colouring built this way has 0 cut edges of the picture on the twelve fields of E1. The new kernel equals `lifted_escape` field by field, `principal_escape` on all but about 100 of 360,000 pixels and `lifted_escape(anchor="c")` on 99.9 %; its derivative `db` equals a finite difference of $b$ to $10^{-6}$ off the seams.
# 2. **P2, mirror law.** For real $p$ and $\gamma = \operatorname{Log}c$, $z_n(\bar c) = \overline{z_n(c)}$ under every pointwise rule. A colouring that is even in the angle (the count, $\cos\Theta$, $\lvert k\rvert$) is continuous across the negative real axis. An odd one ($\sin\Theta$, binary decomposition, hue), or one on the cover (a hash of the signed sheet index), jumps on all of it, at every radius: the jump of an odd field is twice its value. Far out ($\lvert c\rvert \ge 10$) the two sides differ by $\operatorname{fract}(p^{N-1})$ turns at the escape level $N$: ½, ¼, 0.625, the twists of sheet 1 (E6).
# 3. **P3, seams on circles.** Under an angle colouring a seam of level $m$ shows wherever $m$ is below the escape level. Jumps counted on $\lvert c\rvert = 2, 3, 10$ (escape levels 6, 6, 5): principal 60, 60, 22 ($2 + 6 + 14 + 38$ and $2 + 6 + 14$; one more for an odd colouring); lift 0, 0, 0 (one more for an odd one); c-anchored 2 and 6 at the levels 2 and 3 by hand, deeper levels not derived. Under the count: 0 for every rule.
# 4. **P4, the reversal.** With `sl.picture_cut_metric` (a step of 8/255 in some channel that persists at double resolution in a resolved region), scene A: the count colouring gives the order of E3 (c-anchored < principal < lift, near 17 / 159 / 813); every angle colouring (stripes, phase, orbit trap, sheet index) gives the order of the seam counts (lift < principal < c-anchored: the lift under 1,500, the other two above 10,000). On the window of E4 with five rules (rays from infinity and the z form from a trapped reference added) the lift has the fewest under every angle colouring and the most under the count (3,857). Shading by the distance estimate, and relief, follow the count, not the angle.
# 5. **P5, the distance estimate** $DE = \operatorname{Re}B/\lvert B'\rvert$ in the $\gamma$-plane. By the Schwarz–Pick lemma: on a disc free of non-escaping points and of seams, $B$ is analytic with $\operatorname{Re}B > 0$, so $d_{\min} \le 2\,DE$ at every pixel, $d_{\min}$ being the distance to the nearest non-escaping point or seam. Koebe's theorem gives $d \ge DE/2$ for $p = 2$ (the ratio in $[\tfrac12, 2]$ on 99 % of the pixels with $d \ge 3$ fine pixels). For the lift the lower bound has no proof, and it fails by design at the winding set: $B$ is constant on a winding patch without seams ($\operatorname{Re}B \equiv 0$ on an open set), so the frontier between winding and escape is made of seams, the potential has a cliff there and $DE$ does not vanish. Of the pixels with $d_{\text{set}} < DE/2$ at least 90 % have a seam as near as the set. $B'$ is finite at a centre ($W'_{m+1} = 1$ there): no hot spots.
#
# *Sampling* (RMS error per pixel against a 16 × 16 reference, $S$ samples).
#
# 6. **P6, null test.** On the hash walk of E8 (`profile_escape(index="pixel_hash")`, a new seed for every sample) every sampler gives $\text{RMSE}\,\sqrt S$ constant to 3 %: where a sample sits cannot matter when the integrand is a hash.
# 7. **P7, planted figures.** A binary edge with uniform coverage: one sample at the centre 0.289; white jitter $0.408/\sqrt S$ (0.204, 0.102 at $S = 4, 16$); the regular grid and R2 about $0.46\,S^{-3/4}$ (0.16, 0.058; an estimate taken from stratified sampling, ±25 %); an edge along an axis: grid $0.289/\sqrt S$ (0.144, 0.072), R2 unchanged. A smooth field: the grid is exact for a linear one, R2 goes like $1/S$, white like $1/\sqrt S$.
# 8. **P8, fractal scenes.** The pixels that the picture does not resolve hold more than half of the squared error, and there every sampler is equal to 10 %, with a slope of $-0.5$ to $-0.6$. In total at $S = 16$: R2 within 10 % of the grid and 15 to 35 % below white. A shift of the R2 pattern from pixel to pixel changes the structure of the error, not its size: after a 2 × 2 box average (the 3840 → 1920 of F2) independent shifts halve it ($0.50 \pm 0.03$), a shared pattern stays above 0.55 on edge pixels.
#
# *Dither.*
#
# 9. **P9, size of the error.** Per pixel: rounding $1/\sqrt{12} = 0.289$ LSB, any uniform dither $1/\sqrt6 = 0.408$. After a Gaussian blur of $\sigma = 1$ px: none 0.28 (banding passes a blur), white 0.115, the R2 mask about 0.04; $\sigma = 2$: none above 0.27, white 0.058, R2 about 0.010. Void-and-cluster blue noise between R2 and white (not derived).
# 10. **P10, shape of the error.** The R2 mask $\operatorname{fract}(\alpha_1 x + \alpha_2 y)$ has a line spectrum at $m\,(\alpha_1, \alpha_2) \bmod 1$ with the weights $6/(\pi^2m^2)$. Its first harmonics below 0.1 cycles per pixel are 49, 65, 86, 114, 151, 200, so under 0.1 % of the error power lies there (white: $\pi\cdot0.01 = 3.1$ %). PNG size of a dithered ramp: white at least 0.72 bit per pixel and channel (the mean entropy, $1/(2\ln2)$), R2 well below half of white, blue like white. JPEG removes any of them.
#
# *The integer-add sequence.*
#
# 11. **P11.** $x_n = (x_{n-1} + A) \bmod 2^B$ with $A = \operatorname{round}(\alpha\,2^B)$ is the rotation by $A/2^B$, with no rounding. Against the exact sequence: 64 bits $n\,2^{-65}$ ($3\times10^{-14}$ at $n = 10^6$, better than float64 at every $n$); float64 $n\alpha\,2^{-53}$ ($10^{-10}$); 32 bits $1.16\times10^{-10}\,n$ for R1 ($1.2\times10^{-4}$), where $A = \texttt{0x9E3779B9} = $ `sl.HASH_GOLD`: the multiplicative hash is R1 in integers. float32: 8 bits left at $n = 65{,}536$, dead from $n \approx 1.4\times10^7$. Star discrepancy of the 32-bit form equal to that of float64 within 2 % for $N \le 2^{16}$ (they share their convergents that far); beyond that not predicted.
#
# *Pipeline.*
#
# 12. **P12.** Recolouring from the cache gives the same bytes and is at least 10 times faster than a cold render; the fields kernel costs at most 1.5 times `lifted_escape`. Averaged in linear light, a pixel that is half black and half white is 188, not 128.
#
# What was known when these were written. E1: for a real exponent the jump of $\mu$ across a cut of the principal rule dies out like $\lvert c\rvert^{1-p^m}$, while "a colouring that uses the angle exposes every locus out to the escape radius". E3: scene A has 159 / 813 / 17 cut edges under the principal rule, the lift and the c-anchored rule, and 56,363 / 6,277 / 101,801 seam edges; $B = \lim w_n/p^{n-1}$ is the lift's Böttcher coordinate. E4, E5: scores of a marched branch and of a reference form on one window. E6, E7, E8: the views, the period colourings, `sl.hash01`, and the hash walk as a picture made for a sampling test.
#
# Decisions taken on paper.
#
# - **One kernel for every rule.** A rule is the sheet on which the next power is taken: the sheet the orbit is on (the lift), sheet 0 (principal), the sheet nearest $\gamma$ (c-anchored), or the lift plus an itinerary (a marched branch of E4, a form of E5). `sl.lift_fields` is E3's exact-index kernel with that choice and with everything a colouring can use: the derivative $W'_n = dw_n/d\gamma$, the angle and the sheet index at the last two levels, an orbit trap, the period of $z$.
# - **A colouring must be continuous where the orbit is.** Then every jump of the picture is a seam, and an integer exponent, which has no seam in $z$, is the control: any cut edge found there is the colouring's own. The band blend of P1 is what makes an angle texture pass.
# - **Score the picture, not a field.** `sl.picture_cut_metric` is E1's metric with the jump of a colour (the largest channel difference) in place of the jump of $\mu$, and 8 of 255 levels as the threshold.
# - **A sample position and a dither value are the same thing:** a number in $[0, 1)$ added before a step function. Under the step of a quantiser it is a dither, under the edge of a shape it is a sub-pixel sample. The same three sources serve both: a hash, a rotation of the torus, a blue-noise mask.
# - **Average in linear light.** The palette gives sRGB codes; the samples of a pixel are decoded, averaged and coded again.
# - **The cache is only a cache.** Its key is a hash of the parameters that reach the kernels; a missing file is computed again; `results/gallery/*.npz` is not committed.
# - **Not done.** Stripe-average colouring; error diffusion and triangular dither; reconstruction filters wider than a pixel; the 4-D Roberts sequence and the rejection sampling of screenshot 0.2 (this project has no four-dimensional integrand).
#
# **Method.**
#
# 1. The kernel against the old ones; the potential; band edges; the control on integer exponents. Tests P1.
# 2. Scene A under three rules and every colouring; the real axis; circles. Tests P2, P3, P4.
# 3. The window of E4 under five rules. Tests P4.
# 4. The distance estimate against measured distances, for $p = 2$ and for the lift. Tests P5.
# 5. Samplers at equal sample count: planted figures, the hash walk, scene A. Tests P6, P7, P8.
# 6. Quantisation of a ramp and of a picture. Tests P9, P10.
# 7. The integer-add sequence against the float forms. Tests P11.
# 8. `render(params)`: cache, cost, linear light; one picture per map family and view. Tests P12.

# %%
sl.show_source(sl.lift_fields_kernel, sl.colour_fields, sl.picture_cut_metric, sl.quantise, sl.render)

# %% [markdown]
# New in `sheetlib` (all tested):
#
# - `sl.lift_fields(gamma, p, max_iter, rule, itin, trap)`: the kernel above. Besides the fields of `sl.lifted_escape` it returns `tp` (the angle one level earlier), `db` ($W'_n/p^{n-1}$), `lde` (the logarithm of the distance estimate; the derivative is kept as a mantissa and a logarithmic scale, so it survives any depth), `ga` (the direction of the gradient), `klo`, `kp` (the sheet index of the last two levels mod $2^{60}$), `trap`, `per`.
# - `sl.picture_fields` (fields and view to what a colouring needs: the distance estimate in pixels, the gradient direction in the picture, the classes) and `sl.colour_fields(pf, spec)`: bases `count`, `stripes`, `phase`, `sheet`, `trap`; shades `de`, `relief`. `sl.band_weight`. `sl.atlas_rgb`, `sl.circle_rgb`, `sl.count_rgb`, `sl.complex_classes` are the colourings of entries E7 and E8, moved in.
# - `sl.picture_cut_metric(img_lo, img_hi)`.
# - `sl.sample_offsets(s, sampler)` for `grid`, `lattice`, `r2`; `sl.lattice_generator`; `sl.pixel_shift`, `sl.pixel_offsets`; `sl.r2_mask`, `sl.blue_noise_mask` (void and cluster); `sl.roberts_constants`, `sl.roberts_int`.
# - `sl.srgb_to_linear`, `sl.linear_to_srgb`, `sl.quantise(img, dither, bits)`, `sl.png_bytes`, `sl.show_image` (exact pixels: no resampling, no JPEG).
# - `sl.exponent`, `sl.view_grid` (views `c`, `gamma`, `sheets`, `spiral`, `lambda`, `kappa`, `omega`), `sl.render_fields`, `sl.render_key`, `sl.render(params)`.

# %%
import io
import os
import mpmath as mp
from fractions import Fraction
from PIL import Image
from scipy import ndimage

TWO_PI = 2.0 * math.pi
P = 2.5
WINDOW = ((-0.75, 0.55), (1.35, 3.05))             # the seam-tree window of E4 (gamma-plane, p = 5/2)
COAST = ((-0.9, -0.1), (0.5, 1.3))                 # a window on the body of the lifted set and its decorations
FULL = 1 << 14                                     # steps allowed per edge when a branch is continued (as in E4)
TRAP = ("cross", 1.0)                              # the orbit trap of this entry: two segments [-1, 1] on the axes
COLS = {                                           # the colourings that are scored
    "count": {"base": "count"},
    "stripes, even": {"base": "stripes"},
    "stripes, odd": {"base": "stripes", "odd": True},
    "sheet": {"base": "sheet"},
    "sheet, even": {"base": "sheet", "even": True},
    "trap": {"base": "trap"},
    "relief": {"base": "count", "shade": "relief"},
}
E9 = {"session": "E9", "date": "2026-12-23"}       # everything that goes to results/E9.json


def window_grid(nx, win=WINDOW):
    """A gamma window at nx pixels across (the E4 window is 600 x 785 and exact multiples of it)."""
    return sl.grid_gamma(win[0], win[1], nx, 785 * nx // 600 if win is WINDOW else None)


def score(pf_lo, pf_hi, spec):
    """Cut edges of a picture: the colouring at 600 px against the same at 1200 px."""
    return sl.picture_cut_metric(sl.colour_fields(pf_lo, spec, None), sl.colour_fields(pf_hi, spec, None))


def rmse(a, b, mask=None):
    d = (np.asarray(a, dtype=np.float64) - b) ** 2
    if d.ndim == 3:
        d = d.mean(axis=2)
    return float(np.sqrt(d[mask].mean() if mask is not None else d.mean()))


def estimate(imgfun, shape, s, sampler, shift=None, seed=0):
    """The mean of imgfun over the s samples of a sampler; imgfun(dx, dy, i) is the picture of the grid moved by (dx, dy) pixels."""
    acc = 0.0
    for i in range(s):
        dx, dy = sl.pixel_offsets(shape, i, s, sampler, shift, seed)
        acc = acc + imgfun(dx, dy, i)
    return acc / s


def thumb(img, name, size):
    """Write a thumbnail of a uint8 picture (row 0 at the bottom) to results/fig; returns the path for a candidate."""
    Image.fromarray(np.asarray(img)[::-1]).resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


def circ(d):
    """Distance on the circle of a difference of numbers mod 1."""
    d = np.abs(d) % 1.0
    return np.minimum(d, 1.0 - d)


# %% [markdown]
# ### Results 1: the fields of the lift, and one rule for a continuous colouring
#
# The lift gives a complex number per pixel, $B = \lim w_n/p^{n-1}$, where the classical iteration gives a count. Its real part is the potential, its imaginary part the unwrapped external angle, and its derivative the distance estimate. The first cell checks the new kernel against the three old ones and measures what is continuous. The second runs the control: twelve pictures of $z^2 + c$ and $z^3 + c$ (the full view and five zooms, the fields on which E1 validated its metric), where a colouring has nothing to show.

# %%
# P1: the new kernel against the old ones; the potential; band edges; the derivative.
c12, _ = sl.scene_grid("A", 1200)
g12 = np.log(c12)
sl.lift_fields(g12[:8], P, 20); sl.lifted_escape(g12[:8], P, 20, backend="exact"); sl.principal_escape(c12[:8], P, 20)
tt = {}
for name, fn in (("lift_fields", lambda: sl.lift_fields(g12, P, 200)), ("lift_fields with a trap", lambda: sl.lift_fields(g12, P, 200, trap=TRAP)),
                 ("lifted_escape, exact", lambda: sl.lifted_escape(g12, P, 200, backend="exact")), ("principal_escape", lambda: sl.principal_escape(c12, P, 200))):
    best = 1e9
    for _ in range(3):
        t0 = time.time(); fn(); best = min(best, time.time() - t0)
    tt[name] = best
print("1200 x 1200 px, 200 levels, best of three: " + ", ".join("%s %.2f s" % kv for kv in tt.items()))
print("   lift_fields / lifted_escape = %.2f" % (tt["lift_fields"] / tt["lifted_escape, exact"]))

c6, extA = sl.scene_grid("A", 600)
g6 = np.log(c6)
f = sl.lift_fields(g6, P, 200)
o = sl.lifted_escape(g6, P, 200, backend="exact")
same = {k: bool(np.array_equal(f[k], o[k], equal_nan=True)) for k in ("mu", "n", "nw", "nu", "rho", "t", "b")}
mu_p, n_p = sl.principal_escape(c6, P, 200)
fp = sl.lift_fields(g6, P, 200, rule="principal")
fc = sl.lift_fields(g6, P, 200, rule="c")
oc = sl.lifted_escape(g6, P, 200, anchor="c")
esc = f["n"] > 0
ident = float(np.abs(f["mu"][esc] - (1.0 - np.log(f["b"].real[esc] / sl.ESCAPE_RHO) / math.log(P))).max())
print("scene A, 600 px. Rule lift against lifted_escape, bit for bit:", same)
print("   rule principal against principal_escape: escape index differs on %d of %d pixels; rule c against lifted_escape(anchor='c'): on %d"
      % ((fp["n"] != n_p).sum(), n_p.size, (fc["n"] != oc["n"]).sum()))
print("   the smooth count is the potential: largest |mu - (1 - ln(Re b / 46) / ln p)| = %.1e" % ident)

# band edges in the far field (no seam beyond |c| = 2^(1/(p-1)) = 1.587)
far = np.abs(c6) > 1.7
nn = f["n"]
edge = (nn[:, 1:] != nn[:, :-1]) & far[:, 1:] & far[:, :-1]
inside = (nn[:, 1:] == nn[:, :-1]) & far[:, 1:] & far[:, :-1]
ratio = np.abs(np.diff(f["b"], axis=1)) / (0.5 * (np.abs(f["db"][:, 1:]) + np.abs(f["db"][:, :-1])) * np.abs(np.diff(g6, axis=1)))
dt = circ(np.diff(f["t"], axis=1))
w = sl.band_weight(f["mu"], f["n"], smooth=False)
raw = np.abs(np.diff(np.sin(TWO_PI * f["t"]), axis=1))
blend = np.abs(np.diff((1 - w) * np.sin(TWO_PI * f["t"]) + w * np.sin(TWO_PI * f["tp"]), axis=1))
print("far field, neighbours in a row: |delta b| / (|db| |delta gamma|) = %.6f +- %.0e inside a band, %.6f +- %.0e across a band edge (%d edges)"
      % (ratio[inside].mean(), ratio[inside].std(), ratio[edge].mean(), ratio[edge].std(), edge.sum()))
print("   the angle of z at escape jumps by %.3f turns (median) across a band edge, %.3f inside a band; sin of it by %.3f, blended with the level before by %.3f"
      % (np.median(dt[edge]), np.median(dt[inside]), np.median(raw[edge]), np.median(blend[edge])))
rng = np.random.default_rng(3)
gs = np.log(rng.uniform(1.7, 4.0, 4000)) + 1j * rng.uniform(-math.pi, math.pi, 4000)
fs = sl.lift_fields(gs, P, 200)
num = (sl.lift_fields(gs + 1e-6, P, 200)["b"] - sl.lift_fields(gs - 1e-6, P, 200)["b"]) / 2e-6
db_err = float(np.abs(fs["db"] / num - 1.0).max())
print("db against a central difference of b at 4,000 points with 1.7 < |c| < 4: largest relative error %.1e" % db_err)
E9["fields"] = {"seconds_1200": tt, "cost_ratio": tt["lift_fields"] / tt["lifted_escape, exact"], "identical_to_lifted_escape": same,
                "principal_differs": int((fp["n"] != n_p).sum()), "c_anchored_differs": int((fc["n"] != oc["n"]).sum()), "potential_identity": ident,
                "band_edge_ratio": [float(ratio[edge].mean()), float(ratio[edge].std())], "band_edge_angle_jump": float(np.median(dt[edge])),
                "db_against_difference": db_err}

# %%
# P1, the control: an integer exponent has no seam in z, so every cut edge a colouring shows there is its own.
CONTROL_WINDOWS = [("full view", 0j, 4.0, 200), ("scene B window", -0.15 + 1.10j, 0.5, 300), ("antenna of p = 2.5", -0.02 + 1.30j, 0.5, 300),
                   ("bulb edge of p = 2.5", -0.2 + 0.98j, 0.3, 300), ("seahorse valley", -0.75 + 0.1j, 0.1, 500), ("mini-set at -1.76", -1.76 + 0j, 0.08, 500)]
CONTROL_COLS = dict(COLS, **{"binary, sharp": {"base": "stripes", "odd": True, "sharp": 6.0}})
tot = {k: 0 for k in CONTROL_COLS}
elig = {k: 0 for k in CONTROL_COLS}
on_axis = 0
t0 = time.time()
for name, centre, width, n_it in CONTROL_WINDOWS:
    for p_int in (2, 3):
        cl, _ = sl.grid_c(centre, width, 600)
        ch, _ = sl.grid_c(centre, width, 1200)
        pl = sl.picture_fields(sl.lift_fields(np.log(cl), p_int, n_it, trap=TRAP), p_int, "lift", 1.0 / cl, width / 600)
        ph = sl.picture_fields(sl.lift_fields(np.log(ch), p_int, n_it, trap=TRAP), p_int, "lift", 1.0 / ch, width / 1200)
        for cn, spec in CONTROL_COLS.items():
            m = score(pl, ph, spec)
            tot[cn] += m["cut_edges"]
            elig[cn] += m["eligible_edges"]
            if cn == "sheet":                      # the c-plane is two sheets of gamma side by side: count what lies on that edge
                rows = np.flatnonzero(np.abs(cl[:-1, 0].imag + 0.5 * width / 600) < 1e-12)
                on_axis += int(m["cut_v"][rows].sum()) if rows.size else 0
print("false cut edges on E1's twelve integer fields (p = 2, 3; full view and five zooms), 600 px against 1200 px   [%.0f s]" % (time.time() - t0))
for cn in CONTROL_COLS:
    print("   %-15s %6d   (%d eligible edges)%s" % (cn, tot[cn], elig[cn], "   %d of them on the negative real axis" % on_axis if cn == "sheet" else ""))
E9["controls"] = {"false_cut_edges": tot, "eligible_edges": elig, "sheet_on_the_negative_real_axis": on_axis}

# the colourings on the Mandelbrot set
cm, extM = sl.grid_c(-0.6 + 0j, 2.8, 420)
pfm = sl.picture_fields(sl.lift_fields(np.log(cm), 2, 200, trap=TRAP), 2, "branch", 1.0 / cm, 2.8 / 420)       # "branch": one interior class
shown = [("count", {"base": "count"}), ("stripes, even: cos of the angle", {"base": "stripes"}), ("stripes, odd: sin of the angle", {"base": "stripes", "odd": True}),
         ("binary decomposition (sharp, odd)", {"base": "stripes", "odd": True, "sharp": 6.0}), ("phase: hue = angle", {"base": "phase"}),
         ("sheet: value noise of the unrolled angle", {"base": "sheet"}), ("trap: a cross of arm 1", {"base": "trap"}),
         ("count with relief", {"base": "count", "shade": "relief", "height": 4.0})]
fig, axes = plt.subplots(2, 4, figsize=(16, 8.4))
for ax, (title, spec) in zip(axes.ravel(), shown):
    ax.imshow(sl.colour_fields(pfm, spec), origin="lower", extent=extM, interpolation="nearest")
    ax.set_title(title, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle(r"$z^2 + c$ through the lifted kernel: eight colourings from one set of fields", fontsize=11)
fig.tight_layout(h_pad=2.0)
_ = sl.show_as_jpeg(fig, "E9_colourings")

# %% [markdown]
# The figure shows eight colourings of the Mandelbrot set, all from one call of the kernel.
#
# - **The kernel (P1: confirmed).** `sl.lift_fields` is `sl.lifted_escape` bit for bit on all seven fields of scene A, the principal rule on all but 73 of 360,000 pixels and the c-anchored rule on all but 7. It takes about the time of `sl.lifted_escape`, the derivative included: 1.11 of it in the run shown here, 0.94 when the session first measured it (best of three each time). `db` equals a central difference of $b$ to $7\times10^{-10}$.
# - **The count is the potential.** $\mu = 1 - \ln(\operatorname{Re}b/46)/\ln p$ to $3\times10^{-14}$. A "potential colouring" is the count colouring.
# - **What is continuous across a band edge.** $b$ is: the step between two neighbours is its derivative times their distance, to $3\times10^{-6}$, inside a band and across its edge alike. The angle of $z$ at escape is not: it jumps by a quarter of a turn (median) where the escape level changes. Blended with the level before, the sine of the angle changes by 0.14 across a band edge where the raw one changes by 0.68.
# - **The control.** On the twelve integer fields the count, the even stripes, the even sheet colouring and the relief have 0 cut edges on 3.5 to 6.3 million eligible edges; the odd stripes have 7.
# - **Three things fail the control, each for a reason.** A sharp binary decomposition has 65,087: its cell edges are steps by design, and that is why the textures here are smooth waves. The orbit trap has 1,529, nearly all in the deep zooms: a trap draws lines that get thinner than any pixel near the set. (An unbounded trap, such as the two axes, does that over the whole exterior; the cross used here has arms of length 1. A palette of $-\ln d$ has a pole on the trap; `colour_fields` uses $1/(1 + d/d_0)$.) The signed sheet colouring has 703, and 699 of them lie on the negative real axis: a colouring of the cover shows that the c-plane is two sheets of $\gamma$ side by side, for any exponent. That is P2.
#
# ### Results 2: three rules under every colouring; the mirror law
#
# E1 asked for a principal-branch picture beside its repaired version under each angle colouring, and E3 changed that to three rules side by side, because the lift is another picture and not a repair. The cell scores scene A (600 px against 1200 px) under the lift, the principal rule and the c-anchored rule with every colouring, then looks at the real axis, where the two halves of a c-plane picture meet, and at circles far from the set, where the seams can be counted one by one.

# %%
# P2, P3, P4: scene A under the lift, the principal rule and the c-anchored rule.
RULES = ("lift", "principal", "c")
RNAME = {"lift": "lift", "principal": "principal", "c": "c-anchored"}
c12, _ = sl.scene_grid("A", 1200)
FA, PA = {}, {}
for rule in RULES:
    lo = sl.lift_fields(np.log(c6), P, 200, rule=rule, trap=TRAP)
    hi = sl.lift_fields(np.log(c12), P, 200, rule=rule, trap=TRAP)
    FA[rule] = (lo, hi)
    PA[rule] = (sl.picture_fields(lo, P, rule, 1.0 / c6, 4.0 / 600), sl.picture_fields(hi, P, rule, 1.0 / c12, 4.0 / 1200))
print("scene A, 600 px against 1200 px: cut edges of the picture (eligible edges in thousands; cut edges on the negative real axis)")
print("%-15s" % "colouring" + "".join("%26s" % RNAME[r] for r in RULES))
tabA = {}
for cn, spec in COLS.items():
    line = "%-15s" % cn
    for rule in RULES:
        m = score(PA[rule][0], PA[rule][1], spec)
        ax_ = int(m["cut_v"][299, :300].sum())
        tabA[cn + " | " + rule] = {"cut_edges": m["cut_edges"], "eligible_edges": m["eligible_edges"], "on_axis": ax_}
        line += "%12d (%4dk, %3d)" % (m["cut_edges"], m["eligible_edges"] // 1000, ax_)
    print(line)
mu_metric = {r: sl.cut_metric(FA[r][0]["mu"], FA[r][1]["mu"])["cut_edges"] for r in RULES}
print("%-15s" % "E1's metric of mu" + "".join("%26d" % mu_metric[r] for r in RULES))
print("%-15s" % "seam edges (E3)" + "".join("%26s" % v for v in ("6,277", "56,363", "101,801")))
mph = score(PA["lift"][0], PA["lift"][1], {"base": "phase"})
print("the phase colouring cannot be scored at this size: %d of %d exterior edges are eligible (the hue turns too fast)" % (mph["eligible_edges"], mph["exterior_edges"]))

# the mirror law on the real axis: rows 299 and 300 are conjugate
print("\nconjugate rows 299 and 300: fields, and the jump of the colour across the negative real axis (x < 0, both pixels escaped)")
mirror = {}
for rule in RULES:
    lo = FA[rule][0]
    both = (lo["n"][299] > 0) & (lo["n"][300] > 0)
    mirror[rule] = {"n_equal": bool(np.array_equal(lo["n"][299], lo["n"][300])), "t_plus_t": float(np.nanmax(np.abs(lo["t"][299] + lo["t"][300])[both])),
                    "k_minus_k": bool(np.array_equal(lo["klo"][299], -lo["klo"][300]))}
    print("   %-10s escape index equal: %s; t' = -t to %.0e turns; k' = -k: %s" % (RNAME[rule], mirror[rule]["n_equal"], mirror[rule]["t_plus_t"], mirror[rule]["k_minus_k"]))
axis = {}
for cn, spec in dict(COLS, phase={"base": "phase"}).items():
    line = "   %-15s" % cn
    for rule in RULES:
        img = sl.colour_fields(PA[rule][0], spec, None)
        d = np.abs(img[300, :300] - img[299, :300]).max(axis=1)
        ok = np.isfinite(d)
        axis[cn + " | " + rule] = {"pairs": int(ok.sum()), "median": float(np.median(d[ok])), "share_above": float((d[ok] > 8 / 255).mean())}
        line += "   %s: %3d pairs, %5.1f %% above 8/255" % (RNAME[rule][:6], ok.sum(), 100 * (d[ok] > 8 / 255).mean())
    print(line)
print("far out, just above and just below the negative real axis (the same c on two sheets): unrolled angle at escape, above minus below")
farout = []
for r in (1e8, 1e4, 100.0, 10.0):
    a = sl.lift_fields(np.array([math.log(r) + 1j * math.pi]), P, 60)
    b = sl.lift_fields(np.array([math.log(r) - 1j * math.pi]), P, 60)
    N = int(a["n"][0])
    d = (int(a["klo"][0]) - int(b["klo"][0])) + (a["t"][0] - b["t"][0])
    farout.append({"r": r, "N": N, "turns": float(d), "power": P ** (N - 1), "twist_of_sheet_1": float(sl.sheet_twists(1, P, N)[N - 2] % 1.0)})
    print("   |c| = %-6g escape level %d: %.6f turns; p^(N-1) = %.6f; fractional parts %.4f and %.4f (the twist of sheet 1 at that level: %.4f)"
          % (r, N, d, P ** (N - 1), d % 1.0, (P ** (N - 1)) % 1.0, farout[-1]["twist_of_sheet_1"]))

# seams on circles
print("\ncircles |c| = R, 400,000 steps: discontinuities of the angle of z at escape, of its sine, of its cosine, of mu")
M = 400000
th = -math.pi + (np.arange(M) + 0.5) * TWO_PI / M
circles = {}
for R in (2.0, 3.0, 10.0):
    line = "   R = %-3g" % R
    for rule in RULES:
        fr = sl.lift_fields(math.log(R) + 1j * th, P, 60, rule=rule)
        cnt = {"level": int(fr["n"][0]), "levels_differ": bool(np.unique(fr["n"]).size > 1), "angle": int((circ(np.diff(fr["t"])) > 0.02).sum()),
               "sin": int((np.abs(np.diff(np.sin(TWO_PI * fr["t"]))) > 0.1).sum()), "cos": int((np.abs(np.diff(np.cos(TWO_PI * fr["t"]))) > 0.1).sum()),
               "mu": int((np.abs(np.diff(fr["mu"])) > 1e-3).sum())}
        circles["%g | %s" % (R, rule)] = cnt
        line += " | %s (level %d): %d, %d, %d, %d" % (RNAME[rule], cnt["level"], cnt["angle"], cnt["sin"], cnt["cos"], cnt["mu"])
    print(line)
# across a cut of the principal rule the orbit continues as its mirror image, shifted by 2i Im c
fr = sl.lift_fields(math.log(2.0) + 1j * th, P, 60, rule="principal")
cuts = np.flatnonzero(circ(np.diff(fr["t"])) > 0.02)
defect = np.abs(fr["t"][cuts] + fr["t"][cuts + 1])
print("principal rule on |c| = 2: %d cuts; across a cut t' + t is %.1e turns (median), %.4f at most" % (cuts.size, np.median(defect), defect.max()))
ident_rows = []
for k in (cuts[np.argmax(defect)], cuts[len(cuts) // 3]):
    lo_, hi_ = th[k], th[k + 1]
    while hi_ - lo_ > 1e-12:                       # bisect to the cut
        mid = 0.5 * (lo_ + hi_)
        tm = sl.lift_fields(np.array([math.log(2.0) + 1j * mid]), P, 60, rule="principal")["t"][0]
        if circ(tm - fr["t"][k]) < circ(tm - fr["t"][k + 1]):
            lo_ = mid
        else:
            hi_ = mid
    ca, cb = 2.0 * cmath.exp(1j * lo_), 2.0 * cmath.exp(1j * hi_)
    za, zb = sl.principal_orbit_np(np.array([ca]), P, 6)[:, 0], sl.principal_orbit_np(np.array([cb]), P, 6)[:, 0]
    m = next(q for q in range(6) if za[q].real < 0 and za[q].imag * zb[q].imag < 0)          # z_(m+1) is the one on the cut
    res_ = abs(zb[m + 1] - (np.conj(za[m + 1]) + 2j * ca.imag)) / abs(za[m + 1])
    ident_rows.append({"theta_deg": math.degrees(lo_), "level": m + 1, "residual": float(res_), "modulus_ratio": float(abs(zb[m + 1]) / abs(za[m + 1]))})
    print("   cut at %.4f degrees, of level %d: z_%d on the two sides is %s and %s; |z' - (conj(z) + 2i Im c)| / |z| = %.1e"
          % (math.degrees(lo_), m + 1, m + 2, np.round(za[m + 1], 4), np.round(zb[m + 1], 4), res_))
E9["scene_A"] = {"cut_edges": tabA, "mu_metric": mu_metric, "phase_eligible": [mph["eligible_edges"], mph["exterior_edges"]], "mirror": mirror,
                 "axis": axis, "far_out": farout, "circles": circles, "principal_cuts_R2": int(cuts.size),
                 "mirror_defect": [float(np.median(defect)), float(defect.max())], "mirror_identity": ident_rows}

fig, axes = plt.subplots(3, 4, figsize=(16, 12.4))
panel = (("count", COLS["count"]), ("stripes, odd", COLS["stripes, odd"]), ("stripes, even", COLS["stripes, even"]), ("sheet", COLS["sheet"]))
for row, rule in enumerate(RULES):
    for col, (cn, spec) in enumerate(panel):
        axes[row, col].imshow(sl.colour_fields(PA[rule][0], spec), origin="lower", extent=extA, interpolation="nearest")
        axes[row, col].set_title("%s, %s: %d cut edges" % (RNAME[rule], cn, tabA[cn + " | " + rule]["cut_edges"]), fontsize=10)
        axes[row, col].set_xticks([]); axes[row, col].set_yticks([])
fig.suptitle(r"Scene A, $z^{2.5} + c$: three rules (rows) under four colourings (columns)", fontsize=11)
fig.tight_layout(h_pad=2.0)
_ = sl.show_as_jpeg(fig, "E9_scene_A")

# %% [markdown]
# In the figure the rows are the rules and the columns the colourings; each title carries the cut edges of that picture.
#
# - **The count reproduces E3.** 729 / 168 / 15 cut edges for the lift, the principal rule and the c-anchored rule; E1's metric on $\mu$ itself gives 813 / 159 / 17. Relief follows the count (734 / 168 / 18), as predicted.
# - **An odd colouring turns the order over (P4: right for the lift, low for the other two).** With the sine of the angle: 102 / 8,683 / 7,478. All 102 of the lift's lie on the negative real axis; elsewhere its picture has no resolved tear. Predicted: the lift under 1,500, the other two above 10,000, in the order of their seam counts. The principal rule has more than the c-anchored rule here, although it has half the seams.
# - **An even colouring does not: 0 / 6 / 6,638.** With the cosine of the angle the principal rule shows almost nothing. This was not predicted, and the reason is exact. On a cut $z_m \in \mathbb{R}^-$ the principal power takes the two conjugate values $\lvert z_m\rvert^p e^{\pm i\pi p}$, so $$z_{m+1}^- = \overline{z_{m+1}^+} + 2i\operatorname{Im}c.$$ Across a cut the orbit continues as its mirror image, shifted by $2i\operatorname{Im}c$, which is small against $\lvert z_{m+1}\rvert = \lvert c\rvert^{p^m}$. The last lines of the cell check it at two cuts: to $3\times10^{-12}$ at a cut of level 2 and $5\times10^{-11}$ at one of level 5. So everything that conjugation leaves alone is nearly continuous across every cut of the principal rule: the modulus and with it the count (this is where E1's law $\lvert c\rvert^{1-p^m}$ for the jump of $\mu$ comes from), the cosine of the angle, a symmetric orbit trap. E1's note for this entry, "a colouring that uses the angle exposes every locus", is true of odd colourings only.
# - **The c-anchored rule has no such symmetry.** Its cuts show under both parities (6,638 and 7,478) and only the count hides them (15).
# - **Circles (P3: confirmed for the angle, refuted for an even colouring).** The angle of $z$ at escape jumps 60, 60, 22 times on $\lvert c\rvert = 2, 3, 10$ under the principal rule, exactly the predicted numbers, never under the lift, and 68, 66, 24 times under the c-anchored rule. The sine sees the same (60, 60, 22 and 66, 66, 24). The cosine sees 0 of the principal rule's cuts and 64, 64, 24 of the c-anchored rule's. $\mu$ sees 2, 2, 0 and none. At a cut of the principal rule the two angles add up to $1.3\times10^{-4}$ of a turn (median), 0.0012 at most.
# - **Mirror law (P2: confirmed).** Two conjugate rows have the same escape index, $t' = -t$ (to $7\times10^{-10}$ of a turn under the lift, $9\times10^{-5}$ under the principal rule, where rounding is amplified) and $k' = -k$. Across the negative real axis the count, the even stripes, the even sheet colouring and the trap change by more than 8/255 on 0 % of the 230 / 169 / 177 pixel pairs. The odd stripes do on 79 / 74 / 68 %, the phase on 97 / 96 / 96 %, the signed sheet colouring on 99 / 97 / 97 %. A relief is not mirror symmetric (the light comes from one side) but it is continuous there; its 6 to 14 % are steep pixels next to the set.
# - **The two sides of the axis are one sheet apart.** Far out the unrolled angles at escape differ by 2.500000 turns at $\lvert c\rvert = 10^8$ and 6.250001 at $10^4$: $p^{N-1}$, whose fractional parts 0.5 and 0.25 are the twists of sheet 1 (E6). At $\lvert c\rvert = 100$ it is 15.627 against 15.625. At $\lvert c\rvert = 10$ it is 39.22 against 39.06: the prediction named 10 as the radius from which this holds, and it holds from about 100.
# - **The sheet colouring belongs to the lift.** Under the lift it has 66 cut edges, 43 of them on the axis. Under the other two rules it has thousands (12,589 and 7,191): they keep no sheet index, the colouring reads sheet 0 everywhere and draws the cut of $\operatorname{Log}z_N$ itself.
# - **The orbit trap shows nothing: 0 / 0 / 0.** The cross of arm 1 is reached by the first levels of an orbit only, which are continuous across the cuts of later levels, and it is symmetric. For a bounded symmetric trap E1's expectation fails.
# - **The phase colouring cannot be scored at this size.** Its hue turns $p^{N-1}$ times around the set; 7,571 of 682,288 exterior edges are eligible.
#
# ### Results 3: five rules on the window of E4
#
# E4 and E5 asked for two more rules under the angle colourings: the branch continued along rays from infinity (a slit behind every centre, faint in the escape count) and the z form of perturbation from a bounded reference (about 140,000 seam edges that the count does not show). Both are the lift plus an itinerary, so they run through the same kernel: the marched branch with its 27 levels of itinerary, continued to the fine grid by `sl.refine_branch`, and the z form with the full itinerary of 199 levels that `sl.perturb_escape` returns.

# %%
# P4: the pointwise rules, the rays from infinity of E4 and a z form of E5, all through one kernel.
g6w, extW = window_grid(600)
g12w, _ = window_grid(1200)
FW = {}
for rule in RULES:
    FW[RNAME[rule]] = (sl.lift_fields(g6w, P, 200, rule=rule, trap=TRAP), sl.lift_fields(g12w, P, 200, rule=rule, trap=TRAP), rule)
t0 = time.time()
tree = sl.tree_sweep(g6w.shape, "left")            # every pixel continued from its right neighbour (E4, variant 2)
mrc = sl.march_branch(g6w, P, 28, tree[0], tree[1], budget=FULL)
fine = sl.refine_branch(mrc["gamma"], mrc["itin"], g12w, P, n_trust_lo=mrc["n_trust"], budget=FULL)
FW["rays"] = (sl.lift_fields(mrc["gamma"], P, 200, itin=mrc["itin"], trap=TRAP), sl.lift_fields(fine["gamma"], P, 200, itin=fine["itin"], trap=TRAP), "branch")
be = sl.branch_escape(mrc["gamma"], P, mrc["itin"], 200)
rays_same = {k: bool(np.array_equal(be[k], FW["rays"][0][k], equal_nan=True)) for k in ("mu", "n", "rho", "t", "b")}
print("rays from infinity: lift_fields with the itinerary against branch_escape, bit for bit: %s   [%.0f s]" % (rays_same, time.time() - t0))
GREF = -0.699 + 1.501j                             # the trapped reference of E5
ref = sl.ref_orbit(GREF, P, 200)
zf, z_equal = [], []
for g in (g6w, g12w):
    pe = sl.perturb_escape(g, P, 200, ref, form="eps", rule="z", n_itin=199)
    fz = sl.lift_fields(g, P, 200, itin=pe["itin"], trap=TRAP)
    z_equal.append([int((fz["n"] == pe["n"]).sum()), int(g.size)])
    zf.append(fz)
    del pe
FW["z form"] = (zf[0], zf[1], "branch")
print("z form from the trapped reference: lift_fields with its itinerary of 199 levels has the escape index of perturb_escape on %d of %d pixels (600 px) and %d of %d (1200 px)"
      % (z_equal[0][0], z_equal[0][1], z_equal[1][0], z_equal[1][1]))
ORDER = ("lift", "principal", "c-anchored", "rays", "z form")
PW = {k: (sl.picture_fields(FW[k][0], P, FW[k][2], 1.0, 1.3 / 600), sl.picture_fields(FW[k][1], P, FW[k][2], 1.0, 1.3 / 1200)) for k in ORDER}
WCOLS = {k: COLS[k] for k in ("count", "stripes, even", "stripes, odd", "sheet", "trap")}
print("\nE4 window, 600 x 785 against 1200 x 1570: cut edges of the picture (eligible edges in thousands)")
print("%-15s" % "colouring" + "".join("%18s" % r for r in ORDER))
tabW = {}
for cn, spec in WCOLS.items():
    line = "%-15s" % cn
    for k in ORDER:
        m = score(PW[k][0], PW[k][1], spec)
        tabW[cn + " | " + k] = {"cut_edges": m["cut_edges"], "eligible_edges": m["eligible_edges"]}
        line += "%10d (%4dk)" % (m["cut_edges"], m["eligible_edges"] // 1000)
    print(line)
mu_w = {k: sl.cut_metric(FW[k][0]["mu"], FW[k][1]["mu"])["cut_edges"] for k in ORDER}
esc_w = {k: float((FW[k][0]["n"] > 0).mean()) for k in ORDER}
print("%-15s" % "E1's metric of mu" + "".join("%18d" % mu_w[k] for k in ORDER))
print("%-15s" % "seams in use" + "".join("%18s" % v for v in ("23,448", "146,945", "145,765", "150,214", "136,693")) + "   (E4, E5)")
print("%-15s" % "escaping share" + "".join("%17.1f%%" % (100 * esc_w[k]) for k in ORDER))
E9["window"] = {"cut_edges": tabW, "mu_metric": mu_w, "escaping_share": esc_w, "rays_equal_branch_escape": rays_same, "z_form_equal": z_equal,
                "reference_gamma": GREF}

fig, axes = plt.subplots(3, 5, figsize=(16, 12.9))
for col, k in enumerate(ORDER):
    for row, cn in enumerate(("count", "stripes, odd", "stripes, even")):
        axes[row, col].imshow(sl.colour_fields(PW[k][0], COLS[cn]), origin="lower", extent=extW, interpolation="nearest")
        axes[row, col].set_title("%s, %s: %d" % (k, cn, tabW[cn + " | " + k]["cut_edges"]), fontsize=10)
        axes[row, col].set_xticks([]); axes[row, col].set_yticks([])
fig.suptitle(r"The window of E4 ($z^{2.5} + c$, unrolled plane): five rules (columns) under three colourings (rows), with the cut edges of each picture", fontsize=11)
fig.tight_layout(h_pad=2.0)
_ = sl.show_as_jpeg(fig, "E9_five_rules")
del FW, zf, fine, mrc

# %% [markdown]
# - **One kernel for all five.** With the itinerary of the row march `sl.lift_fields` is `sl.branch_escape` bit for bit. With the itinerary of the z form it has the escape index of `sl.perturb_escape` on 470,998 of 471,000 pixels (1,883,975 of 1,884,000 at 1200 px). Every rule of E3 to E5 is the lift plus an itinerary, at full depth.
# - **The count:** 3,535 / 548 / 108 / 3,590 / 275 for the lift, principal, c-anchored, rays and the z form. E1's metric on $\mu$ gives 3,857 / 608 / 87 / 3,243 / 281, the numbers of E4 and E5.
# - **Odd stripes: 186 / 4,588 / 3,376 / 599 / 4,593.** The lift has the fewest, as predicted, by a factor of 3 to 25.
# - **Even stripes: 171 / 27 / 2,993 / 559 / 3,723.** Here the principal rule has the fewest, by the mirror law of Results 2. The second half of P4 ("the lift has the fewest under every angle colouring") is refuted for the even one.
# - **The z form shows under both parities** (3,723 and 4,593). Its cuts are where $z_n/Z_n$ is negative real: a reflection in the direction of the reference orbit, not in the real axis, so no parity hides it. Under the count it has 275.
# - **The rays.** Their slits are plain in the figure under either parity, as E4 expected. The metric counts 559 and 599 of them against 3,590 under the count, and the same holds for the lift (171 and 186 against 3,535). That is eligibility, not continuity: near the set the stripes are finer than a pixel, and the eligible edges fall from 812,000 to 273,000. Compare the rules within one row of the table, not the rows with each other.
# - **The trap sees the slits** (1,941 for the rays; 194 or fewer for the others): behind a centre $z_{m+1}$ is near $c$, inside the reach of the trap, and it jumps there.
# - **The sets differ** as before: 98.6 % of the window escapes under the lift, 99.8 % along the rays, 54.5 to 55.5 % under the other three.
#
# So the answer to E1's question has three cases. A colouring that conjugation leaves alone (count, relief, even stripes) shows the seams of the lift and of a continued branch and hides the cuts of the principal rule. An odd one shows every cut of every rule, and under it the lift is the cleanest picture. The c-anchored rule and the z form are hidden by the count alone.
#
# ### Results 4: the distance estimate
#
# In the $\gamma$-plane the distance estimate is $DE = \operatorname{Re}B/\lvert B'\rvert$; times $\lvert c\rvert$ it is the estimate in the c-plane. Two statements can be proved. If $B$ is analytic with a positive real part on a disc of radius $d$ around a point, the Schwarz–Pick lemma gives $\lvert B'\rvert \le 2\operatorname{Re}B/d$ there: $d \le 2\,DE$. If moreover $B$ maps the exterior conformally onto a half plane, as it does for an integer exponent, Koebe's theorem gives $d \ge DE/2$. For the lift the first needs the disc to be free of seams, and the second has no proof. The cell measures distances with a distance transform: for $p = 2$ at points where the distance is known, and on a window; for the lift of $5/2$ on the window of E4 and on a window that holds the body of the set, with the seams found by side codes (200 levels) and by continuation (28 levels).

# %%
# P5: DE = Re B / |B'| in the gamma-plane.
print("p = 2, real c = -2 - s: the distance to the set is known (the tip of the antenna); d / DE in the gamma-plane")
tip = []
for s in (1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 1e3):
    ft = sl.lift_fields(np.array([cmath.log(complex(-2.0 - s))]), 2.0, 20000, q_max=0)
    tip.append({"s": s, "ratio": float(math.log1p(s / 2.0) / math.exp(ft["lde"][0])), "n": int(ft["n"][0])})
print("   " + "   ".join("s = %g: %.4f" % (r["s"], r["ratio"]) for r in tip))


def de_table(label, g, f, seam_px=None, lo_px=3.0, hi_px=150.0):
    """d / DE on a grid: d from the nearest non-escaping pixel, or a pixel that DE puts within half a pixel of the set (a filament),
    or a seam pixel; only pixels whose disc of radius 2 DE lies inside the window."""
    h = (g[0, 1] - g[0, 0]).real
    esc = f["n"] > 0
    de = np.exp(f["lde"]) / h
    ny, nx = esc.shape
    jj, ii = np.mgrid[0:ny, 0:nx]
    room = np.minimum(np.minimum(jj, ny - 1 - jj), np.minimum(ii, nx - 1 - ii)) + 0.5
    d_pix = ndimage.distance_transform_edt(esc)
    d_set = ndimage.distance_transform_edt(~(~esc | (de < 0.5)))
    d_min = d_set if seam_px is None else np.minimum(d_set, ndimage.distance_transform_edt(~seam_px))
    ok = esc & (d_min >= lo_px) & (d_set <= hi_px) & np.isfinite(de) & (2.0 * de < room)
    r = d_min[ok] / de[ok]
    okp = esc & (d_pix >= lo_px) & (d_pix <= hi_px) & np.isfinite(de)
    row = {"pixels": int(ok.sum()), "upper": float((r <= 2.0).mean()), "largest": float(r.max()), "lower": float((r >= 0.5).mean()),
           "median": float(np.median(r)), "q01": float(np.quantile(r, 0.01)), "q99": float(np.quantile(r, 0.99)),
           "lower_against_pixels": float((d_pix[okp] / de[okp] >= 0.5).mean()), "pixels_against_pixels": int(okp.sum())}
    print("%s: %d pixels; d <= 2 DE on %.4f %% (largest d / DE %.2f); d >= DE / 2 on %.4f %%; d / DE: median %.3f, 1 %% to 99 %%: %.3f to %.3f"
          % (label, row["pixels"], 100 * row["upper"], row["largest"], 100 * row["lower"], row["median"], row["q01"], row["q99"]))
    return row, ok, d_set, de


t0 = time.time()
g2w, _ = sl.grid_gamma((-1.2, 0.8), (1.2, 3.1), 1200)
f2w = sl.lift_fields(g2w, 2.0, 800, q_max=0)
de2, *_ = de_table("p = 2, Re gamma in [-1.2, 0.8], Im gamma in [1.2, 3.1], %d x %d px, 800 levels" % (g2w.shape[1], g2w.shape[0]), g2w, f2w)
print("   against the non-escaping pixels alone (no filaments, any distance to the edge): d >= DE / 2 on %.4f %% of %d pixels   [%.0f s]"
      % (100 * de2["lower_against_pixels"], de2["pixels_against_pixels"], time.time() - t0))
E9["de"] = {"tip": tip, "p2": de2, "lift": {}}
del f2w
DEPIC = {}
for label, win in (("E4 window", WINDOW), ("coast window", COAST)):
    g, ext = window_grid(1200, win)
    fl = sl.lift_fields(g, P, 200)
    codes = sl.lift_side_codes(g, P, 200, backend="exact")
    lh, lv = sl.first_crossing_level(codes)
    del codes
    se = sl.branch_seam_levels(g, P, np.zeros(g.shape + (27,), dtype=np.int8), budget=FULL)
    sh, sv = (lh > 0) | (se["lvl_h"] > 0), (lv > 0) | (se["lvl_v"] > 0)
    seam_px = sl.edge_pixels(sh, sv)
    cls = sl.lift_classify(fl)
    esc = fl["n"] > 0
    print("\nlift of 5/2, %s, %d x %d px: trapped %.2f %%, escaping %.2f %%, winding %.2f %%; seam pixels %.2f %% (side codes to 200 levels and continuation to 28)"
          % (label, g.shape[1], g.shape[0], 100 * (cls == 0).mean(), 100 * (cls == 1).mean(), 100 * (cls == 2).mean(), 100 * seam_px.mean()))
    r_set, *_ = de_table("   boundary = the set", g, fl)
    r_all, ok, d_set, de = de_table("   boundary = the set or a seam", g, fl, seam_px)
    d_seam = ndimage.distance_transform_edt(~seam_px)
    bad = ok & (d_set / de < 0.5)
    near = float((d_seam[bad] <= d_set[bad] + 2).mean())
    free = int((esc & (d_set >= 3) & (d_seam > 2 * d_set)).sum())
    print("   the set is nearer than DE / 2 on %d of these pixels (%.1f %%); a seam is as near as the set at %.2f %% of them; pixels with no seam within twice the distance to the set: %d"
          % (bad.sum(), 100 * bad.sum() / ok.sum(), 100 * near, free))
    row = {"set_only": r_set, "set_or_seam": r_all, "lower_bound_fails": int(bad.sum()), "seam_as_near": near, "seam_free_pixels": free, "classes": {}}
    for name, k in (("trapped", 0), ("winding", 2)):
        nb = ndimage.binary_dilation(cls == k, structure=np.ones((3, 3), bool)) & esc
        eh = ((cls[:, :-1] == k) & esc[:, 1:]) | (esc[:, :-1] & (cls[:, 1:] == k))
        ev = ((cls[:-1, :] == k) & esc[1:, :]) | (esc[:-1, :] & (cls[1:, :] == k))
        n_e = int(eh.sum() + ev.sum())
        if n_e:
            row["classes"][name] = {"edges": n_e, "seam_edges": int((eh & sh).sum() + (ev & sv).sum()), "de_median_px": float(np.nanmedian(de[nb])),
                                    "de_below_1px": float((de[nb] < 1).mean()), "escape_index_median": float(np.median(fl["n"][nb]))}
            print("   edges between a %s and an escaping pixel: %d, seam edges among them %d (%.1f %%); next to that class DE is %.1f px (median), below 1 px on %.1f %%; escape index %d (median)"
                  % (name, n_e, row["classes"][name]["seam_edges"], 100 * row["classes"][name]["seam_edges"] / n_e, row["classes"][name]["de_median_px"],
                     100 * row["classes"][name]["de_below_1px"], row["classes"][name]["escape_index_median"]))
    if label == "E4 window":
        wind = cls == 2
        lab, nlab = ndimage.label(wind)
        sizes = ndimage.sum(wind, lab, index=np.arange(1, nlab + 1))
        big = np.argsort(-sizes)[:8] + 1
        spread = [float(np.ptp(fl["b"].imag[lab == q])) for q in big]
        row["winding"] = {"pixels": int(wind.sum()), "patches": int(nlab), "re_b_max": float(np.abs(fl["b"].real[wind]).max()), "spread_of_im_b": spread,
                          "distinct_values": int(len(np.unique(np.round(fl["b"].imag[wind], 12))))}
        print("   B on the winding set: %d pixels in %d patches, |Re B| below %.0e; on the eight largest patches Im B varies by %s; %d distinct values in all"
              % (wind.sum(), nlab, row["winding"]["re_b_max"], ", ".join("%.0e" % v for v in spread), row["winding"]["distinct_values"]))
    E9["de"]["lift"][label] = row
    DEPIC[label] = (g, ext, fl, np.where(ok, d_set / de, np.nan))
    del se, lh, lv
gstar = 2j * math.pi / 3.0
centre = []
for r in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
    fr = sl.lift_fields(gstar + r * np.exp(1j * np.linspace(0, TWO_PI, 720, endpoint=False)), P, 200)
    centre.append({"r": r, "escaping": float((fr["n"] > 0).mean()), "db_median": float(np.median(np.abs(fr["db"]))), "de_median": float(np.median(np.exp(fr["lde"])))})
print("\ncircles around the level-2 centre gamma* = 2 pi i / 3: |B'| (median) " + ", ".join("%.4f at r = %g" % (c_["db_median"], c_["r"]) for c_ in centre)
      + "; DE %.3f at r = 1e-6" % centre[-1]["de_median"])
E9["de"]["centre"] = centre

g, ext, fl, ratio_map = DEPIC["coast window"]
pfc = sl.picture_fields(fl, P, "lift", 1.0, 0.8 / 1200)
fig, axes = plt.subplots(1, 4, figsize=(18, 5.2))
axes[0].imshow(sl.colour_fields(pfc, {"base": "count"}), origin="lower", extent=ext); axes[0].set_title("count", fontsize=10)
axes[1].imshow(sl.colour_fields(pfc, {"base": "count", "shade": "de", "glow": 4.0}), origin="lower", extent=ext); axes[1].set_title("darkened where DE is below 4 px", fontsize=10)
axes[2].imshow(sl.colour_fields(pfc, {"base": "count", "shade": "relief", "height": 8.0}), origin="lower", extent=ext); axes[2].set_title("relief, height 8", fontsize=10)
im = axes[3].imshow(np.log2(ratio_map), origin="lower", extent=ext, cmap="coolwarm", vmin=-4, vmax=4)
axes[3].set_title(r"$\log_2(d / DE)$, $d$ to the set or a seam; white: not scored", fontsize=10)
fig.colorbar(im, ax=axes[3], fraction=0.046)
for ax in axes:
    ax.set_xlabel(r"Re $\gamma$")
axes[0].set_ylabel(r"Im $\gamma$")
fig.suptitle(r"Lift of $z^{2.5} + c$, the body of the set and its decorations (Re $\gamma \in [-0.9, -0.1]$, Im $\gamma \in [0.5, 1.3]$)", fontsize=11)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E9_distance_estimate")
del DEPIC

# %% [markdown]
# The figure shows the second window: the count, the same darkened where $DE$ is below 4 px, with relief, and the ratio $d/DE$.
#
# - **The estimate is right, and sharp.** On the real axis left of $c = -2$ the distance to the Mandelbrot set is known. $d/DE$ is 0.5001 at $s = 10^{-4}$ from the tip, Koebe's constant at the end of a slit, and 0.90 at $s = 1000$, on its way to 1.
# - **$p = 2$ on a window (P5: confirmed, 100 % where 99 % was predicted).** Both bounds hold on 251,092 of 251,092 pixels; $d/DE$ has the median 0.957, lies between 0.644 and 1.360 on 98 % of them and reaches 1.73. Two things had to be learned first. A filament of the set contains no pixel that fails to escape, so the set must also be marked by the pixels that $DE$ itself puts within half a pixel of it; with non-escaping pixels alone "$d \le 2\,DE$" held on 62 %. And the nearest point of the set can lie outside the window: the disc of radius $2\,DE$ must fit inside.
# - **The lift, upper bound: a seam counts as boundary.** With the set alone $d \le 2\,DE$ holds on 99.82 % and 98.27 % of the pixels of the two windows, with ratios up to 18.5 and 31.5. With the seams added it holds on 100.0000 % (largest ratio 1.65 and 1.59). The lemma needs $B$ analytic, and the seams are where it is not.
# - **The lift, lower bound: it fails, and always at a seam.** The set is nearer than $DE/2$ on 6.2 % and 16.9 % of the pixels. A seam is as near as the set at 100.00 % of them (predicted: at least 90 %). There is no place to test the bound without seams: 7 and 0 pixels have no seam within twice their distance to the set.
# - **The body of the lifted set ends at seams, not at a coast.** Every edge between a trapped and an escaping pixel is a seam edge: 415 of 415 and 2,546 of 2,546. Next to the body the distance estimate is 24 px and 67 px (median) and the escape index 35 and 27: the potential has a cliff there. P5 said this of the winding set; it holds for the body as well, and for the same reason: $B \equiv 0$ on the trapped set, an analytic function cannot leave that value without a seam. Of the edges between a winding and an escaping pixel 83 % are found as seam edges (3,363 of 4,035; the two detectors together do not find every seam).
# - **$B$ on the winding set is constant on patches.** 3,311 winding pixels in 479 patches, $\lvert\operatorname{Re}B\rvert < 3\times10^{-78}$. On seven of the eight largest patches $\operatorname{Im}B$ varies by $2\times10^{-16}$ or by nothing, on one by $5\times10^{-5}$ (two patches that touch). The whole winding set takes 146 values.
# - **No hot spots.** Around the level-2 centre $\gamma^* = 2\pi i/3$, $\lvert B'\rvert$ tends to 0.0998 and $DE$ to 0.485: at a centre $z_{m+1} = c$ and $W'_{m+1} = 1$, the orbit starts again.
#
# For drawing: shading by $DE$ outlines the decorations, where the potential does go to zero, and leaves the body and the winding patches without an outline. Relief works everywhere and shows the cliffs as steps.
#
# ### Results 5: sampling
#
# What a pixel should show is the mean of the picture over its square. Four ways to place $S$ samples in it are compared at equal $S$: the regular grid; the first $S$ points of Roberts' R2, the same in every pixel or moved in each pixel by a hashed shift; white jitter; and a rank-1 lattice, $((i + \tfrac12)/S,\ (i g \bmod S + \tfrac12)/S)$, which was added after the first results (for a Fibonacci number $S$ it is the Fibonacci lattice). Three kinds of picture: planted figures whose answer is known, the hash walk of E8, and scene A under the lift with the count colouring. Errors are RMS differences in linear light.

# %%
# P7: planted figures. P6: the hash walk.
NXP = 256
yy, xx = np.mgrid[0:NXP, 0:NXP]
X0, Y0 = (xx + 0.5) / NXP - 0.5, (yy + 0.5) / NXP - 0.5
PLANTED = {
    "disc": lambda dx, dy, i: (((X0 + dx / NXP) ** 2 + (Y0 + dy / NXP) ** 2) < 0.37 ** 2).astype(np.float64),
    "edge along an axis": lambda dx, dy, i: ((X0 + dx / NXP) < 0.0137 + (Y0 + dy / NXP) / 256.0).astype(np.float64),
    "edge at 45 degrees": lambda dx, dy, i: ((X0 + dx / NXP) + (Y0 + dy / NXP) < 0.0137).astype(np.float64),
    "smooth wave": lambda dx, dy, i: 0.5 + 0.5 * np.sin(TWO_PI * (3.3 * (X0 + dx / NXP) + 2.1 * (Y0 + dy / NXP))),
}
SAMPLERS = (("grid", "grid", None, (4, 16, 64)), ("lattice", "lattice", None, (5, 13, 34)), ("r2, one pattern", "r2", None, (4, 16, 64)),
            ("r2, hashed shift", "r2", "hash", (4, 16, 64)), ("white", "white", None, (4, 16, 64)))
print("planted figures, 256 x 256 px: RMS error on the pixels that the edge crosses (every pixel for the wave); in brackets RMSE x S^(3/4)")
planted = {}
for kind, fn in PLANTED.items():
    ref = estimate(fn, (NXP, NXP), 4096, "grid")
    mask = (ref > 1e-9) & (ref < 1 - 1e-9) if kind != "smooth wave" else np.ones((NXP, NXP), bool)
    planted[kind] = {"pixels": int(mask.sum()), "centre": rmse(fn(0.0, 0.0, 0), ref, mask)}
    print("%s (%d pixels; one sample at the centre: %.4f)" % (kind, mask.sum(), planted[kind]["centre"]))
    for label, sampler, shift, sizes in SAMPLERS:
        row = []
        for s in sizes:
            seeds = range(3) if (sampler == "white" or shift) else range(1)
            row.append(float(np.mean([rmse(estimate(fn, (NXP, NXP), s, sampler, shift, sd), ref, mask) ** 2 for sd in seeds]) ** 0.5))
        planted[kind][label] = dict(zip(map(str, sizes), row))
        print("   %-17s " % label + "   ".join("S = %2d: %.4f (%.3f)" % (s, v, v * s ** 0.75) for s, v in zip(sizes, row))
              + "   slope %.2f" % (math.log(row[-1] / row[0]) / math.log(sizes[-1] / sizes[0])))
cols_ = {}
for s in (4, 16, 64):
    xs = sl.roberts(s, 2, start=0)
    rng = np.random.default_rng(0)
    a, u = rng.random(400000), rng.random(400000)
    cols_[s] = [float(0.408248 / np.sqrt(((((xs[:, q][None, :] + u[:, None]) % 1.0 < a[:, None]).mean(axis=1) - a) ** 2).mean())) for q in (0, 1)]
print("the first S points of R2 as seen by an edge along an axis: effective columns and rows (0.408 / RMSE): "
      + "; ".join("S = %d: %.1f and %.1f" % (s, v[0], v[1]) for s, v in cols_.items()) + "   (4 alpha_1 = %.4f, 7 alpha_2 = %.4f)" % (4 * sl.roberts_alpha(2)[0], 7 * sl.roberts_alpha(2)[1]))
planted["r2_effective_columns_rows"] = {str(k): v for k, v in cols_.items()}

ch, _ = sl.grid_c(0j, 2.2, 120)
hh = 2.2 / 120


def walk(dx, dy, i, base=0):
    """One sample of the hash walk of E8: the branch of every level from a hash of pixel, level and seed."""
    n = sl.profile_escape(np.log(ch + (dx + 1j * dy) * hh), P, 200, index="pixel_hash", seed=base + i, full=False)["n"]
    return sl.srgb_to_linear(sl.count_rgb(n, period=32.0))


t0 = time.time()
ref_w = estimate(lambda dx, dy, i: walk(dx, dy, i, 100000), ch.shape, 1024, "r2", "hash", seed=5)
one = rmse(walk(0.0, 0.0, 0, 5000), ref_w)
print("\nthe hash walk, 120 px, 200 levels; reference: 1,024 samples; one sample: RMSE %.4f   [%.0f s]" % (one, time.time() - t0))
walk_rows = {}
for label, sampler, shift, _ in SAMPLERS:
    row = [float(np.mean([rmse(estimate(lambda dx, dy, i: walk(dx, dy, i, 7000 * (k + 1) + 300 * s), ch.shape, s, sampler, shift, seed=k), ref_w) for k in range(2)]))
           for s in (4, 16, 36)]
    walk_rows[label] = row
    print("   %-17s RMSE sqrt(S) at S = 4, 16, 36: %.4f  %.4f  %.4f   slope %.3f" % (label, row[0] * 2, row[1] * 4, row[2] * 6, math.log(row[2] / row[0]) / math.log(9.0)))
allv = np.array([[r[k] * math.sqrt(s) for k, s in enumerate((4, 16, 36))] for r in walk_rows.values()])
print("   RMSE sqrt(S) over five samplers and three sample counts: %.4f to %.4f, a spread of %.1f %%" % (allv.min(), allv.max(), 100 * (allv.max() / allv.min() - 1)))
E9["sampling"] = {"planted": planted, "walk": {"one_sample": one, "rmse": walk_rows, "spread": float(allv.max() / allv.min() - 1)}}

# %%
# P8: scene A under the lift, count colouring, 400 px, against the regular 16 x 16 grid.
NXS = 400
cS, extS = sl.grid_c(0j, 4.0, NXS)
hS = 4.0 / NXS


def scene(dx, dy, i=0):
    c = cS + (dx + 1j * dy) * hS
    return sl.srgb_to_linear(sl.colour_fields(sl.picture_fields(sl.lift_fields(np.log(c), P, 200), P, "lift", 1.0 / c, hS)))


t0 = time.time()
sub = np.zeros((16, 16) + cS.shape, dtype=np.float32)       # luminance of the 256 sub-samples, to sort the pixels
ref_s = np.zeros(cS.shape + (3,))
for q, (bx, by) in enumerate(sl.sample_offsets(256, "grid")):
    im = scene(float(bx), float(by))
    ref_s += im
    sub[q // 16, q % 16] = im.mean(axis=2)
ref_s /= 256.0
jx, jy = np.abs(np.diff(sub, axis=1)) > 0.02, np.abs(np.diff(sub, axis=0)) > 0.02
rough = (jx.sum(axis=(0, 1)) + jy.sum(axis=(0, 1))) / 480.0
kind = np.where(rough == 0, 0, np.where(rough <= 0.2, 1, 2))          # smooth, crossed by an edge, not resolved
KIND = ("smooth", "edge", "unresolved")
ref_r2 = sum(scene(float(a), float(b)) for a, b in sl.sample_offsets(256, "r2")) / 256.0
centre_img = scene(0.0, 0.0)
print("scene A, lift, count, 400 px: reference = the 16 x 16 grid   [%.0f s]" % (time.time() - t0))
print("   pixels: " + ", ".join("%s %.2f %%" % (KIND[k], 100 * (kind == k).mean()) for k in range(3))
      + "; the reference against 256 points of R2: %.5f; one sample at the centre: %.4f" % (rmse(ref_s, ref_r2), rmse(centre_img, ref_s)))
SCENE_RUNS = (("grid", "grid", None, (4, 9, 16, 36)), ("grid, hashed shift", "grid", "hash", (4, 16)), ("lattice", "lattice", None, (5, 8, 13, 21, 34)),
              ("lattice, hashed shift", "lattice", "hash", (13,)), ("r2, one pattern", "r2", None, (4, 16)), ("r2, hashed shift", "r2", "hash", (2, 4, 8, 16, 21)),
              ("r2, blue shift", "r2", "blue", (4, 16)), ("white", "white", None, (4, 16, 36)))
scene_rows, EST = {}, {}
print("   %-22s %3s  %8s  %9s   %s   %s   %s" % ("pattern", "S", "RMSE", "x S^0.66", "per class (smooth, edge, unresolved)", "share of the squared error", "after a 2 x 2 box"))
b2 = lambda a: 0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2])
for label, sampler, shift, sizes in SCENE_RUNS:
    for s in sizes:
        est = estimate(scene, cS.shape, s, sampler, shift, seed=1)
        e2 = ((est - ref_s) ** 2).mean(axis=2)
        r = float(np.sqrt(e2.mean()))
        per = [float(np.sqrt(e2[kind == k].mean())) for k in range(3)]
        share = [float(e2[kind == k].sum() / e2.sum()) for k in range(3)]
        box = float(np.sqrt(((b2(est) - b2(ref_s)) ** 2).mean()) / r)
        scene_rows["%s | %d" % (label, s)] = {"rmse": r, "per_class": per, "share": share, "box": box}
        if (label, s) in (("grid", 4), ("lattice", 5), ("r2, hashed shift", 4), ("r2, blue shift", 4), ("white", 4), ("r2, one pattern", 4), ("grid", 16), ("lattice", 13)):
            EST[(label, s)] = est
        print("   %-22s %3d  %.5f  %.4f     %.5f %.4f %.4f               %.2f %.2f %.2f              %.3f"
              % (label, s, r, r * s ** 0.66, per[0], per[1], per[2], share[0], share[1], share[2], box))
slope = {lab: math.log(scene_rows[lab + " | %d" % b]["per_class"][2] / scene_rows[lab + " | %d" % a]["per_class"][2]) / math.log(b / a)
         for lab, a, b in (("grid", 4, 36), ("lattice", 5, 34), ("r2, hashed shift", 4, 16), ("white", 4, 36))}
print("   slope of the error on the unresolved pixels: " + ", ".join("%s %.2f" % kv for kv in slope.items()))
g16, r16, w16, l13 = (scene_rows[k]["rmse"] for k in ("grid | 16", "r2, hashed shift | 16", "white | 16", "lattice | 13"))
print("   at S = 16: r2 with a hashed shift / grid = %.2f, / white = %.2f; grid with a hashed shift / grid = %.2f; lattice (13) x 13^0.66 / grid (16) x 16^0.66 = %.2f"
      % (r16 / g16, r16 / w16, scene_rows["grid, hashed shift | 16"]["rmse"] / g16, l13 * 13 ** 0.66 / (g16 * 16 ** 0.66)))
fy_, fx_ = np.meshgrid(np.fft.fftfreq(NXS), np.fft.fftfreq(NXS), indexing="ij")
lowf = np.hypot(fx_, fy_) < 0.1
struct = {}
for key in (("grid", 4), ("lattice", 5), ("r2, one pattern", 4), ("r2, hashed shift", 4), ("r2, blue shift", 4), ("white", 4)):
    e = (EST[key] - ref_s).mean(axis=2)
    e = e - e.mean()
    pw = np.abs(np.fft.fft2(e)) ** 2
    struct["%s | %d" % key] = {"neighbour_correlation": float((e[:, 1:] * e[:, :-1]).mean() / (e ** 2).mean()), "low_frequency_share": float(pw[lowf].sum() / pw.sum())}
print("   the error picture at 4 or 5 samples, correlation between neighbours and share of its power below 0.1 cycles per pixel (white noise: 0.031): "
      + "; ".join("%s %+.3f, %.3f" % (k.split(" | ")[0], v["neighbour_correlation"], v["low_frequency_share"]) for k, v in struct.items()))
E9["sampling"]["scene"] = {"classes": [float((kind == k).mean()) for k in range(3)], "reference_against_r2": rmse(ref_s, ref_r2), "centre": rmse(centre_img, ref_s),
                           "rows": scene_rows, "unresolved_slope": slope, "error_structure": struct}

fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
for label, style in (("grid", "o-"), ("lattice", "s-"), ("r2, hashed shift", "^-"), ("white", "x-")):
    pts = sorted((int(k.split(" | ")[1]), v["rmse"], v["per_class"][2]) for k, v in scene_rows.items() if k.split(" | ")[0] == label)
    ax[0].loglog([p_[0] for p_ in pts], [p_[1] for p_ in pts], style, label=label)
    ax[1].loglog([p_[0] for p_ in pts], [p_[2] for p_ in pts], style, label=label)
for a_, title in zip(ax, ("scene A, every pixel", "the pixels that the picture does not resolve")):
    a_.set_xlabel("samples per pixel"); a_.set_ylabel("RMS error (linear light)"); a_.set_title(title, fontsize=10); a_.legend(fontsize=9); a_.grid(alpha=0.3, which="both")
fig.tight_layout()
sl.save_fig(fig, "E9_sampling_rmse")
display(fig)
plt.close(fig)
# a crop at exact pixels, three times enlarged: one sample, four patterns at 4 or 5 samples, the reference; below it the errors, times 6 about mid grey
j0, i0, sz = 205, 90, 96
keys = (("grid", 4), ("lattice", 5), ("r2, hashed shift", 4), ("white", 4))
top = [centre_img] + [EST[k] for k in keys] + [ref_s]
row1 = np.concatenate([sl.linear_to_srgb(t[j0:j0 + sz, i0:i0 + sz]) for t in top], axis=1)
row2 = np.concatenate([np.clip(0.5 + 6.0 * (t - ref_s)[j0:j0 + sz, i0:i0 + sz], 0, 1) for t in top], axis=1)
print("crops of 96 px, three times enlarged. Top, from the left: one sample; grid 4; lattice 5; R2 4 with a hashed shift; white 4; the reference. Bottom: their errors, six times, about mid grey")
sl.show_image(np.concatenate([row2, row1], axis=0), "E9_sampling_crops", scale=3)
del sub, EST

# %% [markdown]
# The plot shows the error against the number of samples; the crops below it are exact pixels, three times enlarged, with their errors in the lower row.
#
# - **The null test (P6: confirmed).** On the hash walk $\text{RMSE}\,\sqrt S$ lies between 0.1463 and 0.1491 for five samplers and $S = 4, 16, 36$: a spread of 1.9 %, slopes $-0.494$ to $-0.502$. Where a sample sits does not matter when the picture is a hash.
# - **Planted edges (P7: right for white and for the grid on an axis, wrong about R2 and about the grid on a disc).** White jitter: 0.186 / 0.096 / 0.047 on the disc at $S = 4, 16, 64$, within 9 % of $0.408/\sqrt S$. The grid on an edge along an axis: 0.1453 / 0.0715 / 0.0360, which is $0.289/\sqrt S$ to three digits. On the disc, where every direction occurs, the grid is the best pattern of all: 0.029 at $S = 16$, half of the estimate, against 0.054 for R2 and 0.096 for white.
# - **Sixteen points of R2 have 5.6 columns.** On the edge along an axis R2 was to be "unchanged" (about 0.058 at $S = 16$). It has 0.0735, no better than the grid. The reason is arithmetic: $4\alpha_1 = 3.0195$, so every fourth point returns to almost the same column, and 16 points have 5.6 effective columns and 7.5 rows ($7\alpha_2 = 3.989$). At $S = 64$ they have 22.8 and 21.8. On a smooth field R2 has the slope $-0.66$, not $-1$: its prefix is not centred on the pixel.
# - **The lattice has $S$ columns and $S$ rows.** On the edge along an axis: 0.058 / 0.023 / 0.0095 at $S = 5, 13, 34$ (slope $-0.95$), three times better than the grid at 16. On the disc 0.040 at $S = 13$.
# - **Scene A (P8: the first clause right, the others wrong).** 96.2 % of the pixels are smooth, 2.0 % are crossed by an edge, 1.7 % are not resolved, and those hold 65 to 83 % of the squared error. But they are not like a hash: their error falls with the slope $-0.63$ (grid), $-0.65$ (lattice), $-0.64$ (R2), and $-0.50$ only for white. A boundary of dimension $D$ inside a pixel gives $S^{-1/2-(2-D)/4}$ for a regular pattern; $-0.64$ means $D \approx 1.45$. At $S = 16$ the grid has 0.0401 there, R2 0.0481, white 0.0717: not "equal to 10 %".
# - **In total at $S = 16$:** grid 0.00588, R2 with a hashed shift 0.00745, white 0.01136. R2 is 34 % below white, as predicted, and 27 % above the grid, where "within 10 %" was predicted.
# - **A fixed pattern beats the same pattern shifted at random.** Grid: 0.00588, with a hashed shift 0.00860 (46 % more). A shift turns the deterministic error of a regular rule into variance: on an edge that costs $\sqrt2$, the same two numbers $1/\sqrt{12}$ and $1/\sqrt6$ as rounding and dither in Results 6. The lattice loses 1 % (0.00734 and 0.00744 at 13). For R2 a shift helps (0.00888 to 0.00745) only because its prefix is off centre.
# - **After a 2 × 2 box** the error is 0.47 to 0.55 of what it was for every pattern. Hashed shifts: 0.50 to 0.51, as predicted. The shared R2 pattern: 0.52 and 0.55 (predicted above 0.55 on edge pixels; a weak effect). A blue-noise shift: 0.50, no gain, and its error picture is as white as the others (3.0 % of its power below 0.1 cycles per pixel).
# - **The lattice against the grid.** $\text{RMSE}\cdot S^{0.66}$ is 0.039 to 0.041 for the lattice at $S = 5 \dots 34$ and 0.037 to 0.038 for the grid: at equal cost the lattice is 6 to 10 % behind on this scene, and three times ahead where an edge runs along an axis. A lifted picture has such edges: the level-1 seam on the real axis, and the seams along $\operatorname{Im}\gamma = \text{const}$ of an unrolled view.
# - **The reference.** The 16 × 16 grid differs from 256 points of R2 by 0.00144. Against a jittered reference of 1,024 samples (exploration) the ranking is the same: grid 0.00583, lattice (13) 0.00712, R2 with a hashed shift 0.00744, white 0.01134.
#
# The default of `sl.render` is therefore the lattice, one pattern for all pixels, with 5, 8, 13, 21 or 34 samples. For a Fibonacci number $S = F_k$ its generator is $F_{k-2}$: it is Roberts' R1 sequence $\operatorname{fract}(i/\varphi)$ drawn against its index, with the rotation number rounded to the fraction $F_{k-1}/F_k$, the integer form of Results 7 in two dimensions. R2 itself is "hard to beat" as a sequence that can be extended one point at a time; as a fixed set of 16 it is beaten by a grid.
#
# ### Results 6: dither
#
# A picture leaves the pipeline as $\lfloor 255\,v + d\rfloor$: rounding is $d = \tfrac12$, a dither is a number $d$ in $[0, 1)$ that changes from pixel to pixel. Any uniform $d$ makes the expectation of the output equal to the input; the dithers differ in where the error goes. Three sources: a hash (white), the R2 mask $\operatorname{fract}(\alpha_1x + \alpha_2y)$, and a 64 × 64 blue-noise mask made by void and cluster. The test picture is a ramp of 7.65 levels over 1,024 pixels, the kind of gradient that the far exterior of a fractal is.

# %%
# P9, P10: quantising a smooth gradient to 8 bits.
DITHERS = ("none", "white", "r2", "blue")
ramp = np.linspace(0.20, 0.23, 1024)[None, :] * np.ones((256, 1))          # 7.65 levels across 1,024 px
fy_, fx_ = np.meshgrid(np.fft.fftfreq(256), np.fft.fftfreq(1024), indexing="ij")
rad = np.hypot(fx_, fy_)
print("a ramp of 7.65 levels over 1,024 px (256 rows): the error q - 255 v in levels")
print("   %-7s %9s  %7s  %7s  %7s   %s   %s" % ("dither", "per pixel", "blur 1", "blur 2", "blur 4", "power below 0.1 c/px", "PNG bit per pixel"))
dith = {}
for d in DITHERS:
    q = sl.quantise(ramp, d)
    e = q.astype(np.float64) - 255.0 * ramp
    bl = [float(np.sqrt((ndimage.gaussian_filter(e, s_, mode="wrap")[32:-32, 64:-64] ** 2).mean())) for s_ in (1.0, 2.0, 4.0)]
    pw = np.abs(np.fft.fft2(e - e.mean())) ** 2
    dith[d] = {"per_pixel": float(np.sqrt((e ** 2).mean())), "blur": bl, "low_share": float(pw[rad < 0.1].sum() / pw.sum()), "png_bits": 8.0 * len(sl.png_bytes(q)) / q.size}
    print("   %-7s %9.4f  %7.4f  %7.4f  %7.4f   %20.5f   %17.3f" % (d, dith[d]["per_pixel"], bl[0], bl[1], bl[2], dith[d]["low_share"], dith[d]["png_bits"]))
print("   predicted: per pixel 1 / sqrt(12) = %.4f without, 1 / sqrt(6) = %.4f with a dither; blur 1 and 2: white %.4f and %.4f; entropy of a dithered pixel: %.3f bit"
      % (12 ** -0.5, 6 ** -0.5, 6 ** -0.5 / math.sqrt(4 * math.pi), 6 ** -0.5 / math.sqrt(16 * math.pi), 0.5 / math.log(2.0)))
# the line spectrum of the R2 mask: a flat picture at the level 100.37
flat = np.full((512, 512), 100.37 / 255.0)
a1, a2 = sl.roberts_alpha(2)
f5y, f5x = np.meshgrid(np.fft.fftfreq(512), np.fft.fftfreq(512), indexing="ij")
r5 = np.hypot(f5x, f5y)
SPEC = {}
print("a flat picture at the level 100.37: its error is the mask thresholded at 0.63")
lines = {}
for d in ("white", "r2", "blue"):
    e = sl.quantise(flat, d).astype(np.float64) - 100.37
    pw = np.abs(np.fft.fft2(e - e.mean())) ** 2
    pw /= pw.sum()
    SPEC[d] = np.array([pw[(r5 >= lo) & (r5 < lo + 0.02)].mean() * 512 * 512 for lo in np.arange(0.0, 0.5, 0.02)])
    lines[d] = {"mean": float(e.mean()), "rms": float(np.sqrt((e ** 2).mean())), "low_share": float(pw[r5 < 0.1].sum()), "top_18_bins": float(np.sort(pw.ravel())[::-1][:18].sum())}
    print("   %-6s mean error %+.4f, rms %.4f (sqrt(0.37 x 0.63) = 0.4828); power below 0.1 c/px %.5f; the 18 strongest of 262,144 bins hold %.3f"
          % (d, lines[d]["mean"], lines[d]["rms"], lines[d]["low_share"], lines[d]["top_18_bins"]))
    if d == "r2":
        harm = []
        for m in (1, 2, 4, 12):
            fxm, fym = (m * a1 + 0.5) % 1.0 - 0.5, (m * a2 + 0.5) % 1.0 - 0.5
            jj, ii = int(round(fym * 512)) % 512, int(round(fxm * 512)) % 512
            got = float(pw[jj - 2:jj + 3, ii - 2:ii + 3].sum())
            pred = math.sin(math.pi * m * 0.37) ** 2 / (math.pi ** 2 * m ** 2 * 0.37 * 0.63)
            harm.append({"m": m, "f": [fxm, fym], "measured": got, "predicted": pred})
        print("      its lines sit at m (alpha_1, alpha_2) mod 1: " + "; ".join("m = %d at (%+.3f, %+.3f): %.4f of the power, predicted %.4f" % (h["m"], h["f"][0], h["f"][1], h["measured"], h["predicted"]) for h in harm))
        lines[d]["harmonics"] = harm
lowm = [m for m in range(1, 400) if math.hypot((m * a1 + 0.5) % 1.0 - 0.5, (m * a2 + 0.5) % 1.0 - 0.5) < 0.1]
print("   harmonics of the R2 mask below 0.1 cycles per pixel: %s ...; their weights 6 / (pi^2 m^2) sum to %.5f" % (lowm[:8], sum(6 / (math.pi ** 2 * m * m) for m in lowm)))
# a picture: scene A, 5 samples
rA = sl.render({"name": "E9_tmp", "p": "5/2", "size": [600, 600], "samples": 5, "dither": "none"}, cache=False)
imgA = sl.linear_to_srgb(rA["linear"])
pic = {}
print("scene A (600 px, 5 samples), 8 bits: error after a blur of 2 px, and the size of the PNG")
for d in DITHERS:
    q = sl.quantise(imgA, d)
    e = q.astype(np.float64) - 255.0 * imgA
    eb = np.stack([ndimage.gaussian_filter(e[..., c_], 2.0) for c_ in range(3)], axis=2)
    pic[d] = {"per_pixel": float(np.sqrt((e ** 2).mean())), "blurred": float(np.sqrt((eb ** 2).mean())), "blurred_far_field": float(np.sqrt((eb[:120] ** 2).mean())),
              "png_bytes": len(sl.png_bytes(q))}
    print("   %-6s per pixel %.4f; blurred %.4f (the far-field strip at the bottom: %.4f); PNG %d bytes" % (d, pic[d]["per_pixel"], pic[d]["blurred"], pic[d]["blurred_far_field"], pic[d]["png_bytes"]))
jpeg = {}
for d in DITHERS:
    q = sl.quantise(np.stack([ramp] * 3, axis=2), d)
    buf = io.BytesIO()
    Image.fromarray(q).save(buf, format="jpeg", quality=90)
    back = np.asarray(Image.open(io.BytesIO(buf.getvalue()))).astype(np.float64)[..., 0]
    jpeg[d] = float(np.sqrt((ndimage.gaussian_filter(back - 255.0 * ramp, 2.0, mode="wrap") ** 2).mean()))
print("the ramp saved as JPEG (quality 90) and read back: error after a blur of 2 px: " + ", ".join("%s %.3f" % kv for kv in jpeg.items()))
E9["dither"] = {"ramp": dith, "flat": lines, "low_harmonics": lowm[:10], "scene_A": pic, "jpeg_blur2": jpeg}

fig, ax = plt.subplots(1, 1, figsize=(7.5, 4.2))
fr_ = np.arange(0.0, 0.5, 0.02) + 0.01
for d, style in (("white", "x-"), ("r2", "^-"), ("blue", "o-")):
    ax.semilogy(fr_, SPEC[d], style, label=d)
ax.set_xlabel("frequency (cycles per pixel)"); ax.set_ylabel("power of the error, radial mean (white = 1)"); ax.grid(alpha=0.3, which="both"); ax.legend()
ax.set_title("the error of a flat picture at the level 100.37", fontsize=10)
fig.tight_layout()
sl.save_fig(fig, "E9_dither_spectra")
display(fig)
plt.close(fig)
strip = np.linspace(0.15, 0.45, 512)[None, :] * np.ones((40, 1))
print("a ramp quantised to 4 bits so that the dither can be seen, twice enlarged. From the top: none, white, r2, blue")
sl.show_image(np.concatenate([sl.quantise(strip, d, bits=4) for d in DITHERS[::-1]], axis=0), "E9_dither_4bit", scale=2)
rF = sl.render({"name": "E9_tmp", "p": "5/2", "view": {"kind": "c", "center": [2.3, 1.7], "width": 0.5}, "size": [512, 64], "samples": 5, "dither": "none"}, cache=False)
red = sl.linear_to_srgb(rF["linear"])[..., 0]      # the red channel of a piece of the far field, where the colour hardly changes
lo_, hi_ = red.min(), red.max()
print("a far-field strip of z^2.5 + c (centre 2.3 + 1.7i, width 0.5), its red channel at 8 bits: %.1f levels across 512 px; contrast stretched %.0f times so that single levels show. From the top: none, white, r2, blue"
      % (255 * (hi_ - lo_), 1.0 / (hi_ - lo_)))
sl.show_image(np.concatenate([np.clip((sl.quantise(red, d) / 255.0 - lo_) / (hi_ - lo_), 0, 1) for d in DITHERS[::-1]], axis=0), "E9_dither_far_field", scale=2)

# %% [markdown]
# The plot is the spectrum of the error of a flat picture. The two strips below it are exact pixels: a ramp at 4 bits, where a dither can be seen, and the red channel of a far-field strip of $z^{2.5} + c$ at 8 bits (7 levels across 512 px) with its contrast stretched.
#
# - **Size (P9: confirmed, one number 30 % off).** Per pixel the error is 0.292 levels with rounding and 0.410 with any dither ($1/\sqrt{12}$ and $1/\sqrt6$). After a blur of 1 px: none 0.279, white 0.1146 (predicted 0.115), R2 0.041 (0.04). After 2 px: none 0.271, white 0.0575 (0.058), R2 0.0132 (0.010). The error of rounding is banding, which a blur does not remove; a dither pays $\sqrt2$ per pixel to move the error where a blur, or an eye, removes it.
# - **Blue noise is not between R2 and white:** 0.038 and 0.011, a little below R2.
# - **Shape (P10: confirmed in the lines, 0.13 % where under 0.1 % was predicted).** The error of the R2 mask is a comb. On a flat picture its line of $m = 1$ at $(-0.245, -0.430)$ holds 32 % of the power (predicted 36.6 %, the rest leaks to neighbouring bins), $m = 2$ 5.3 % (5.8), $m = 4$ 2.70 % (2.71), $m = 12$ 0.29 % (0.29); the 18 strongest of 262,144 bins hold 74 % (blue 3.7 %, white 0.1 %). The harmonics below 0.1 cycles per pixel are 49, 65, 86, 114, 151, 200, as derived, with weights that sum to 0.059 %. Power below 0.1 cycles per pixel: white 3.1 %; R2 0.017 % on the flat picture and 0.13 % on the ramp; blue 0.06 % and 0.11 %.
# - **PNG cost.** The ramp takes 0.02 bit per pixel without a dither, 0.15 with R2, 1.23 with blue noise and 1.56 with white (the entropy of a dithered pixel is 0.72 bit). The R2 pattern is quasi-periodic, and a compressor finds its repeats. On a real picture the margin is smaller: scene A takes 154 kB without, 250 kB with R2, 288 kB with white, 300 kB with blue noise.
# - **On scene A** the error after a blur of 2 px is 0.096 without a dither (0.110 in the far-field strip), 0.056 with white, 0.033 with R2 and with blue noise.
# - **JPEG removes a dither.** Saved at quality 90 and read back, the ramp has an error after the blur of 0.26 to 0.30 for every dither: the banding is back.
#
# The default is the R2 mask, with the three channels a third of a turn apart: as good as blue noise after a blur, no table to make or tile, and the cheapest to store. Its weakness is that the error is a regular weave (a line spectrum, the same property that disqualified the sin-hash in E8, here pushed to high frequencies by the choice of $\alpha$); blue noise is the alternative where that shows. A dithered picture must be stored as PNG.
#
# ### Results 7: the Roberts sequence by integer addition
#
# Screenshot 0.2 mentions floating-point and fixed-point "integer add" versions of the Roberts sequence. In integers the sequence is $x_n = (x_{n-1} + A) \bmod 2^B$ with $A = \operatorname{round}(\alpha\,2^B)$: one addition, and the wrap of the integer does the $\operatorname{fract}$. The cell compares it with $\operatorname{fract}(\tfrac12 + n\alpha)$ in float64 and float32, against the sequence computed with 256 bits.

# %%
# P11: x <- x + A mod 2^B against the float forms.
BITS = 256
with mp.workdps(120):
    A_BIG = int(mp.nint(mp.mpf(2) ** BITS * 2 / (1 + mp.sqrt(5))))          # alpha = 1 / phi to 256 bits
A32 = sl.roberts_constants(1, 32)[0]
A64 = sl.roberts_constants(1, 64)[0]
alpha = 1.0 / sl.PHI
d32 = float(Fraction(A_BIG, 1 << BITS) - Fraction(A32, 1 << 32))
d64 = float(Fraction(A_BIG, 1 << BITS) - Fraction(A64, 1 << 64))
print("R1: A32 = round(2^32 / phi) = %s; sl.HASH_GOLD = %s; alpha - A32 / 2^32 = %.4e; alpha - A64 / 2^64 = %.2e" % (hex(A32), hex(sl.HASH_GOLD), d32, d64))
print("R2: A32 = %s" % sl.roberts_constants(2, 32))


def exact_r1(ns):
    """fract(1/2 + n / phi), correct to the last bit of the float."""
    half, mod = 1 << (BITS - 1), 1 << BITS
    return np.array([float(Fraction((half + int(n) * A_BIG) % mod, mod)) for n in ns])


def forms(n):
    """The four forms of R1 at the integers n."""
    with np.errstate(over="ignore"):
        u64 = (n.astype(np.uint64) * np.uint64(A64) + np.uint64(1 << 63)) / 2.0 ** 64
        u32 = ((n.astype(np.uint64) * np.uint64(A32) + np.uint64(1 << 31)) & np.uint64(0xFFFFFFFF)) / 2.0 ** 32
    f32 = ((np.float32(0.5) + n.astype(np.float32) * np.float32(alpha)) % np.float32(1.0)).astype(np.float64)
    return (0.5 + n * alpha) % 1.0, u64, u32, f32


rng = np.random.default_rng(1)
print("largest error against the exact sequence over 2,000 random n in [N / 2, N)")
print("   %10s  %10s  %10s  %10s  %10s" % ("N", "float64", "uint64 add", "uint32 add", "float32"))
drift = []
for N in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8, 10 ** 9):
    ns = rng.integers(N // 2, N, 2000).astype(np.int64)
    ex = exact_r1(ns)
    row = [float(circ(v - ex).max()) for v in forms(ns)]
    drift.append({"N": N, "float64": row[0], "uint64": row[1], "uint32": row[2], "float32": row[3]})
    print("   %10d  %10.2e  %10.2e  %10.2e  %10.2e" % (N, row[0], row[1], row[2], row[3]))
print("   predicted at N: n alpha 2^-53 = %.1e N, n |alpha - A64 / 2^64| = %.1e N, n |alpha - A32 / 2^32| = %.2e N, n 2^-24 = %.1e N" % (alpha * 2.0 ** -53, abs(d64), abs(d32), 2.0 ** -24))
f32_values = {}
for k in (16, 20, 24):
    ns = np.arange(2 ** k - 4096, 2 ** k, dtype=np.float32)
    f32_values[k] = int(len(np.unique((np.float32(0.5) + ns * np.float32(alpha)) % np.float32(1.0))))
print("float32: distinct values among 4,096 consecutive terms below n = 2^16, 2^20, 2^24: %d, %d, %d" % (f32_values[16], f32_values[20], f32_values[24]))
print("star discrepancy of the first N points")
print("   %9s  %10s  %10s  %10s  %10s   uint32 / float64" % ("N", "float64", "uint64", "uint32", "float32"))
disc = []
for k in (10, 12, 14, 16, 18, 20, 22):
    n = np.arange(1, 2 ** k + 1, dtype=np.int64)
    d = [sl.star_discrepancy_1d(np.clip(v, 0.0, 1.0)) for v in forms(n)]
    disc.append({"N": 2 ** k, "float64": d[0], "uint64": d[1], "uint32": d[2], "float32": d[3]})
    print("   %9d  %10.3e  %10.3e  %10.3e  %10.3e   %.3f" % (2 ** k, d[0], d[1], d[2], d[3], d[2] / d[0]))


def cf(fr, n=120):
    out = []
    for _ in range(n):
        a = fr.numerator // fr.denominator
        out.append(a)
        fr = fr - a
        if fr == 0:
            break
        fr = 1 / fr
    return out


c32, c64 = cf(Fraction(A32, 1 << 32)), cf(Fraction(A64, 1 << 64))
ones32 = next(i for i, v in enumerate(c32[1:]) if v != 1)
ones64 = next(i for i, v in enumerate(c64[1:]) if v != 1)
k0, k1 = 1, 0
dens = []
for a in c32:
    k0, k1 = k1, a * k1 + k0
    dens.append(k1)
print("continued fraction of A32 / 2^32: %d ones, then %s; the last convergent it shares with 1 / phi has the denominator %d. A64 / 2^64: %d ones"
      % (ones32, c32[ones32 + 1:ones32 + 6], dens[ones32], ones64))
nn = np.arange(1, 200001, dtype=np.uint64)
with np.errstate(over="ignore"):
    hsh = ((nn * np.uint64(A32)) & np.uint64(0xFFFFFFFF)) >> np.uint64(22)
buck = np.floor(1024.0 * ((nn.astype(np.float64) * A32 / 2.0 ** 32) % 1.0)).astype(np.uint64)
l2 = [sl.l2_star_discrepancy(sl.roberts(1000, 2)), sl.l2_star_discrepancy(sl.roberts_int(1000, 2, 32) / 2.0 ** 32),
      sl.l2_star_discrepancy(np.clip(sl.roberts_int(1000, 2, 64) / 2.0 ** 64, 0.0, 1.0))]
print("Fibonacci hashing: (n A32 mod 2^32) >> 22 = floor(1024 fract(n A32 / 2^32)) on %d of %d integers" % ((hsh == buck).sum(), nn.size))
print("R2 in two dimensions, L2 star discrepancy of 1,000 points: float64 %.5f, uint32 %.5f, uint64 %.5f" % tuple(l2))
E9["roberts_int"] = {"A32": A32, "A32_hex": hex(A32), "alpha_minus_A32": d32, "alpha_minus_A64": d64, "drift": drift, "float32_distinct_values": f32_values,
                     "star_discrepancy": disc, "cf_ones_32": ones32, "cf_next_32": c32[ones32 + 1:ones32 + 6], "last_shared_denominator": dens[ones32],
                     "cf_ones_64": ones64, "fibonacci_hashing_equal": int((hsh == buck).sum()), "l2_star_1000": l2}

# %% [markdown]
# - **The constant is a hash constant.** $A_{32} = \operatorname{round}(2^{32}/\varphi) = \texttt{0x9E3779B9}$, the number that E8's integer hash carries as `sl.HASH_GOLD`. Multiplicative ("Fibonacci") hashing is R1 in integers: $(nA \bmod 2^{32}) \gg 22$ is $\lfloor 1024\operatorname{fract}(nA/2^{32})\rfloor$ on 200,000 of 200,000 integers. What makes `sl.int_hash` a hash is the folding that follows the multiplication.
# - **The integer form is exact, and it is another rotation.** It has no rounding at any $n$, but its rotation number is $A/2^B$, not $\alpha$. With 64 bits the difference is $2.6\times10^{-21}$ and the sequence stays within $2.7\times10^{-15}$ of the exact one at $n = 10^6$ and $2.6\times10^{-12}$ at $10^9$; float64 is at $1.1\times10^{-10}$ and $1.2\times10^{-7}$, forty thousand times worse at every $n$. With 32 bits the drift is $1.158\times10^{-10}\,n$, as predicted: $1.2\times10^{-4}$ at $10^6$ and 0.12 at $10^9$.
# - **float32 is the horizon of E3 at depth one.** $n\alpha$ uses its 24 bits for the integer part: 256 distinct values are left near $n = 2^{16}$, 16 near $2^{20}$, and one from $2^{24}$ on. The integer add is E3's remedy in its simplest form: never form the integer part.
# - **Does it "match" (P11: confirmed up to $2^{14}$, 7 % off at $2^{16}$)?** As a sequence of numbers the 32-bit form does not, beyond a few thousand terms. As a low-discrepancy sequence it does while it shares its convergents with $1/\varphi$: the continued fraction of $A_{32}/2^{32}$ begins with 22 ones, then 2, 4, 1, 1, 25; the last common denominator is 28,657. The star discrepancy of the first $N$ points, relative to float64: 1.000, 0.999, 1.010 at $N = 2^{10}, 2^{12}, 2^{14}$; 0.933 at $2^{16}$ (better, where "within 2 %" was predicted); 1.055, 0.970 and 1.369 at $2^{18}, 2^{20}, 2^{22}$. The 64-bit form (49 ones) equals float64 to four digits throughout.
# - **Two dimensions.** The $L_2$ star discrepancy of 1,000 points of R2 is 0.00171 in float64, in 32 and in 64 bits.
#
# So: use 64 bits, or 32 bits for fewer than about 30,000 points. The lattice of Results 5 is the same idea with the modulus $F_k$ in place of $2^B$.
#
# ### Results 8: `render(params)`
#
# `sl.render(params)` puts the pieces together. For every sample: the grid of the view, moved by the sample's offset (`sl.view_grid`, `sl.pixel_offsets`); the fields from the kernel of the map (`sl.render_fields`); colours (`sl.colour_fields`); linear light. Then the mean, back to sRGB, dither, 8 bits (`sl.quantise`). The fields do not depend on the colouring and are cached in `results/gallery/<name>-<key>.npz`. The first cell times it; the second makes one picture per map family and view.

# %%
# P12: the cache, the cost, linear light.
base = {"name": "E9_demo", "p": "5/2", "rule": "lift", "size": [600, 600], "samples": 13, "colour": {"base": "stripes", "shade": "relief"}}
for old in sl.GALLERY.glob("E9_demo-*.npz"):
    os.remove(str(old))
t0 = time.time(); r_cold = sl.render(base); t_cold = time.time() - t0
t0 = time.time(); r_hit = sl.render(base); t_hit = time.time() - t0
t0 = time.time(); r_new = sl.render(dict(base, colour={"base": "sheet", "shade": "relief"}, dither="blue")); t_new = time.time() - t0
t0 = time.time(); r_off = sl.render(base, cache=False); t_off = time.time() - t0
cache_mb = os.path.getsize(str(sl.ROOT / r_cold["info"]["file"])) / 1e6
print("600 x 600 px, 13 samples (the lattice): cold %.2f s (fields %.2f s, colour %.2f s); from the cache %.2f s (%s); another colouring and dither from the cache %.2f s (%s); without a cache %.2f s"
      % (t_cold, r_cold["info"]["seconds_fields"], r_cold["info"]["seconds_colour"], t_hit, r_hit["info"]["cache"], t_new, r_new["info"]["cache"], t_off))
print("   the same bytes from the cache: %s, and without it: %s; a hit is %.1f times faster; the cache file has %.0f MB = %.0f bytes per pixel and sample"
      % (np.array_equal(r_cold["image"], r_hit["image"]), np.array_equal(r_cold["image"], r_off["image"]), t_cold / t_hit, cache_mb, cache_mb * 1e6 / (600 * 600 * 13)))
key_same = sl.render_key(dict(base, colour=None, dither="none", name="other")) == r_cold["info"]["key"]
print("   the key %s depends on the compute parameters only: the same for another colouring: %s; for 201 levels: %s"
      % (r_cold["info"]["key"], key_same, sl.render_key(dict(base, max_iter=201)) == r_cold["info"]["key"]))
os.remove(str(sl.ROOT / r_cold["info"]["file"]))
r_miss = sl.render(base)
print("   with the file deleted the picture is computed again (%s) and is the same: %s" % (r_miss["info"]["cache"], np.array_equal(r_miss["image"], r_cold["image"])))
os.remove(str(sl.ROOT / r_miss["info"]["file"]))
lin_acc, cod_acc = np.zeros((600, 600, 3)), np.zeros((600, 600, 3))
for i in range(13):
    pf, _ = sl.render_fields(base, sl.pixel_offsets((600, 600), i, 13, "lattice", None))
    rgb = sl.colour_fields(pf, {"base": "count"})
    lin_acc += sl.srgb_to_linear(rgb)
    cod_acc += rgb
dd = 255.0 * np.abs(sl.linear_to_srgb(lin_acc / 13) - cod_acc / 13).max(axis=2)
darker = bool((cod_acc / 13 <= sl.linear_to_srgb(lin_acc / 13) + 1e-9).all())
print("averaging the sRGB codes instead of linear light: half black and half white gives 128 instead of %d; on scene A (count, 13 samples) %.2f %% of the pixels change by more than 8 levels, the largest by %.0f; never brighter: %s"
      % (round(255 * float(sl.linear_to_srgb(0.5))), 100 * (dd > 8).mean(), dd.max(), darker))
t0 = time.time()
r_big = sl.render(dict(base, name="E9_big", size=[1920, 1200], samples=8, view={"kind": "c", "center": [0.0, 0.0], "width": 6.4}), cache=False)
t_big = time.time() - t0
rate = 1920 * 1200 * 8 / t_big / 1e6
print("1920 x 1200 px, 8 samples, not cached: %.1f s (fields %.1f s, colour %.1f s), %.1f million samples per second; 3840 x 2400 with 13 samples would take about %.0f s"
      % (t_big, r_big["info"]["seconds_fields"], r_big["info"]["seconds_colour"], rate, 3840 * 2400 * 13 / rate / 1e6))
E9["pipeline"] = {"seconds": {"cold": t_cold, "hit": t_hit, "recolour": t_new, "no_cache": t_off, "fields": r_cold["info"]["seconds_fields"], "colour": r_cold["info"]["seconds_colour"]},
                  "same_bytes": bool(np.array_equal(r_cold["image"], r_hit["image"])), "speed_up": t_cold / t_hit, "cache_mb": cache_mb,
                  "bytes_per_pixel_sample": cache_mb * 1e6 / (600 * 600 * 13), "linear_light": {"share_above_8": float((dd > 8).mean()), "largest": float(dd.max()), "never_brighter": darker},
                  "full_size": {"seconds": t_big, "million_samples_per_second": rate}}

# %%
# One parameter set per map family and view; gallery candidates.
SHOW = {
    "E9_silk": ({"p": "5/2", "rule": "lift", "view": {"kind": "c", "center": [-0.25, 0.0], "width": 3.4}, "size": [800, 640], "samples": 8,
                 "colour": {"base": "sheet", "shade": "relief", "height": 3.0, "bands": 0.25}},
                "z^2.5 + c under the lift, coloured by the value noise of the unrolled angle of z at escape: a colour hashed from every sheet, blended by Perlin's fade. "
                "The level-1 seam on the negative real axis is the edge between two sheets of gamma."),
    "E9_rays": ({"p": "5/2", "rule": "lift", "view": {"kind": "c", "center": [-0.25, 0.0], "width": 3.4}, "size": [800, 640], "samples": 8,
                 "colour": {"base": "stripes", "depth": 0.7, "shade": "relief", "height": 4.0}},
                "The same picture with stripes of the angle (even, so that the real axis shows no seam) and relief from the distance estimate."),
    "E9_cliffs": ({"p": "5/2", "rule": "lift", "view": {"kind": "gamma", "re": [-0.9, -0.1], "im": [0.5, 1.3]}, "size": [640, 640], "samples": 8,
                   "colour": {"base": "count", "shade": "relief", "height": 8.0, "phase": 0.3}},
                  "The body of the lifted set in the unrolled plane, with relief: it ends at seams, where the potential has a cliff, not at a coast."),
    "E9_trap_rings": ({"p": "5/2", "rule": "lift", "trap": ["circle", 1.0], "view": {"kind": "c", "center": [-0.25, 0.0], "width": 3.4}, "size": [800, 640], "samples": 8,
                       "colour": {"base": "trap", "trap_scale": 0.4, "trap_span": 1.2, "palette": "ember"}},
                      "An orbit trap (the unit circle) on the lifted orbit: glowing curves where some z_n has modulus one."),
    "E9_phi_spiral": ({"p": "phi", "rule": "lift", "view": {"kind": "spiral", "center": [0.0, 0.0], "width": 2.0, "x0": -0.9, "dx": 1.6, "gamma_a": 0.7}, "size": [640, 640],
                       "samples": 8, "colour": {"base": "sheet", "shade": "relief", "height": 3.0}},
                      "The spiral view of z^phi + c with the sheet colouring; teal: winding orbits whose z converges (the Pisot class of E6)."),
    "E9_principal_odd": ({"p": "5/2", "rule": "principal", "view": {"kind": "c", "center": [-0.25, 0.0], "width": 3.4}, "size": [800, 640], "samples": 8,
                          "colour": {"base": "stripes", "odd": True, "depth": 0.8}},
                         "The principal rule under an odd colouring of the angle: every cut out to the escape radius. The even colouring of the same picture shows none."),
    "E9_tetration": ({"map": "tetration", "view": {"kind": "kappa", "re": [-3.0, 3.6], "im": [-3.141592653589793, 3.141592653589793]}, "size": [800, None],
                      "samples": 5, "max_iter": 600, "tol": 1e-6},
                     "Tetration in the chart kappa = log log c through the same pipeline (the period colouring of E7)."),
    "E9_circle": ({"map": "circle", "K": 1.0, "view": {"kind": "omega", "center": [0.0, 0.0], "width": 1.0}, "size": [640, 640], "samples": 5, "max_iter": 1500,
                   "tol": 1e-8},
                  "The circle map over complex Omega at K = 1 through the same pipeline (the colouring of E8)."),
}
t0 = time.time()
shown_imgs = {}
for name, (prm, note) in SHOW.items():
    t1 = time.time()
    r = sl.render(dict(prm, name=name), cache=False)
    shown_imgs[name] = r["image"]
    print("%-17s %4d x %4d px, %2d samples, %.1f s" % (name, r["image"].shape[1], r["image"].shape[0], r["info"]["samples"], time.time() - t1))
print("eight renders in %.0f s" % (time.time() - t0))
for name in ("E9_silk", "E9_cliffs", "E9_trap_rings", "E9_phi_spiral"):
    prm, note = SHOW[name]
    sl.add_candidate(name, "E9", dict(prm, name=name, kernel="sl.render(params)"), thumb(shown_imgs[name], name.replace("E9_", "E9_cand_"), (480, 384) if prm["size"][0] == 800 else (480, 480)), note)
E9["renders"] = {name: {"params": prm, "note": note} for name, (prm, note) in SHOW.items()}
E9["defaults"] = {"sampler": "lattice (rank-1, sl.lattice_generator), one pattern for all pixels; 5, 8, 13, 21 or 34 samples",
                  "shift": "None; 'hash' only where a fixed pattern shows a moire",
                  "average": "linear light", "dither": "r2 (sl.r2_mask, channels a third of a turn apart); blue is as good and costs more bytes",
                  "file_format": "PNG; JPEG removes the dither", "cache": "results/gallery/<name>-<key>.npz, 43 bytes per pixel and sample, off above 768 MB",
                  "colouring": "continuous in the orbit (band blend); even in the angle for a c-plane picture, or the level-1 seam shows"}
sl.save_result("E9", E9)
print("wrote results/E9.json and four gallery candidates")
print("\nE9_silk and E9_trap_rings")
sl.show_image(np.concatenate([shown_imgs["E9_silk"], shown_imgs["E9_trap_rings"]], axis=1), "E9_renders_1")
print("E9_rays and E9_principal_odd")
sl.show_image(np.concatenate([shown_imgs["E9_rays"], shown_imgs["E9_principal_odd"]], axis=1), "E9_renders_2")
print("E9_cliffs, E9_phi_spiral and E9_circle")
sl.show_image(np.concatenate([shown_imgs["E9_cliffs"], shown_imgs["E9_phi_spiral"], shown_imgs["E9_circle"]], axis=1), "E9_renders_3")
print("E9_tetration")
sl.show_image(shown_imgs["E9_tetration"], "E9_renders_4")

# %% [markdown]
# The pictures are exact pixels (PNG), 5 to 8 samples on the lattice, R2 dither.
#
# - **The cache (P12: the same bytes, four times faster, not ten).** A hit returns the picture byte for byte; so does a render without the cache, and one after the file was deleted. But a hit is only 4 to 5 times faster than a cold render: the kernels do 2 to 3 million samples per second, so the fields are four fifths of a cold render and the colour stage is what remains. The cache costs 43 bytes per pixel and sample (201 MB for 600 × 600 with 13 samples). Its key changes with the compute parameters and not with the colouring or the dither.
# - **Cost.** The fields kernel takes about the time of `sl.lifted_escape` (1.11 of it here). A picture of 1920 × 1200 with 8 samples takes 6.5 s; 3840 × 2400 with 13 samples would take about a minute and needs no cache (it would be 5 GB, above the limit of 768 MB, so `render` streams it sample by sample).
# - **Linear light.** A pixel that is half black and half white is 188; the mean of the codes is 128. On scene A with 13 samples, averaging the codes changes 2 % of the pixels by more than 8 levels, up to 72, and never to the brighter side: the fine structure next to the set comes out too dark.
# - **One pipeline for every map and view.** The lift in the c-plane (`E9_silk`, `E9_rays`, `E9_trap_rings`), the principal rule (`E9_principal_odd`), the unrolled plane (`E9_cliffs`), the spiral with an irrational exponent (`E9_phi_spiral`), tetration in the chart $\kappa$ and the circle map over complex $\Omega$ with the colourings of E7 and E8.
#
# **Verdict.**
#
# **How should lifted fractals be drawn? With one kernel, a colouring that is continuous where the orbit is, a lattice of samples averaged in linear light, and a dither; and with the parity of the colouring chosen on purpose.**
#
# - **P1, the fields: confirmed.** The kernel is `sl.lifted_escape` bit for bit and about as dear (1.11 of its time here, 0.94 in the session's own run; the prediction allowed 1.5); the count is the potential ($3\times10^{-14}$); the band blend makes an angle texture continuous (0 false cut edges on twelve integer fields, 7 for the odd stripes). A sharp binary decomposition (65,087) and an orbit trap in deep zooms (1,529) fail the control.
# - **P2, mirror law: confirmed**, and valid from $\lvert c\rvert = 100$, not 10, in its far-field form.
# - **P3, seams on circles: confirmed for the angle (60, 60, 22; lift 0), refuted for an even colouring (0).** Across a cut of the principal rule the orbit is mirrored: $z_{m+1}^- = \overline{z_{m+1}^+} + 2i\operatorname{Im}c$.
# - **P4, the reversal: confirmed for an odd colouring** (scene A: lift 102, principal 8,683, c-anchored 7,478; the count: 729, 168, 15), **refuted for an even one** (0, 6, 6,638) and for the bounded trap (0, 0, 0). The magnitudes for the principal and the c-anchored rule were predicted above 10,000.
# - **P5, the distance estimate: confirmed**, and extended: the trapped body of the lift ends at seams as the winding set does (415 of 415 and 2,546 of 2,546 edges), with a cliff in the potential.
# - **P6, null test: confirmed** (spread 1.9 %).
# - **P7, planted figures: partly.** White jitter and the grid on an axis as derived; the grid on a disc twice as good as estimated; R2 no better than the grid on an axis at 16 samples ($4\alpha_1 = 3.02$).
# - **P8, fractal scenes: mostly refuted.** Unresolved pixels hold most of the error, but samplers differ there by a factor 1.8; R2 is 27 % behind the grid; a fixed pattern beats a shifted one; a blue-noise shift gains nothing.
# - **P9, P10, dither: confirmed** within 30 % (0.0132 for 0.010; 0.13 % for under 0.1 %); blue noise is slightly better than R2 after a blur, and five to eight times dearer in a PNG of a gradient.
# - **P11, integer add: confirmed**, with a discrepancy 7 % better than float64's at $2^{16}$ where equality was predicted.
# - **P12, pipeline: the bytes and the cost confirmed, the speed-up refuted** (4, not 10).
#
# **Refuted and abandoned.**
#
# - *E1's hand-on that every angle colouring exposes the cuts.* Only odd ones do; the principal rule's cuts are mirrors.
# - *The lift as the rule with the fewest cut edges under every angle colouring* (P4): under even stripes the principal rule has fewer (27 against 171 on the window of E4).
# - *R2 jitter as the default sampler* (the plan of F2). The first 16 points of R2 are 27 % behind a regular grid on scene A and no better on an edge along an axis. The default is a rank-1 lattice.
# - *A hashed or blue-noise shift per pixel as an improvement.* It costs up to 46 % (grid) and gains nothing after a 2 × 2 box.
# - *"Unresolved pixels are like a hash"* (P8): slope $-0.64$, not $-0.5$.
# - *The speed-up of 10 from the cache* (P12).
# - *An unbounded orbit trap, and a palette of $-\ln d$:* lines thinner than a pixel over the whole exterior, and a pole on the trap; 1,821 false cut edges on the Mandelbrot set in exploration.
# - *A sharp binary decomposition as a scored colouring* (65,087 false cut edges); the soft odd stripes replace it.
# - *The phase colouring in the metric* (1 % of the edges eligible).
# - *The distance to the nearest non-escaping pixel as the distance to the set:* filaments have none; and the nearest point may lie outside the window.
# - *The cusp of the cardioid as a point of known distance:* the real axis beyond $c = \tfrac14$ runs in a valley between two lobes, and the set is far nearer than the cusp. The tip at $-2$ was used.
# - *The far field of scene A as a banding test at 600 px:* its colour changes by a quarter of a level per pixel there; a zoom of the far field was used.
# - Not run: stripe-average colouring; error diffusion and triangular dither; a reconstruction filter wider than a pixel; the 4-D Roberts sequence; a marched branch at gallery size (the itinerary hook of `sl.render` is tested, not used); a rotation-number colouring of the circle map.
#
# **Carried forward.**
#
# - **The pipeline.** `sl.render(params)` with the defaults of `results/E9.json` (`defaults`): the lattice with one pattern for all pixels and 5, 8, 13, 21 or 34 samples; linear light; R2 dither; PNG. `sl.lift_fields` is the one kernel of the power map: rules `lift`, `principal`, `c`, and any branch through its itinerary.
# - **For the final solution (F1).** The colouring is a parameter with a parity. Even (count, relief, even stripes, even sheet): hides the cuts of the principal rule and the level-1 seam of a c-plane picture, shows the seams of the lift. Odd (odd stripes, phase) or on the cover (sheet): shows every cut; under it the lift is the cleanest rule. The comparison table of F1 needs the column "cut edges under odd stripes" beside the count: scene A 102 / 8,683 / 7,478; window of E4 186 / 4,588 / 3,376 / 599 / 4,593. The limits section must say: the body of the lifted set is bounded by seams, with a cliff in the potential, so the distance estimate outlines the decorations only; $d \le 2\,DE$ holds with seams counted as boundary, $d \ge DE/2$ does not hold; the principal rule's cut is a mirror, $z^- = \overline{z^+} + 2i\operatorname{Im}c$; an orbit trap must be bounded.
# - **For the gallery (F2).** Candidates `E9_silk`, `E9_cliffs`, `E9_trap_rings`, `E9_phi_spiral`. Render at 3840 × 2400 with 13 samples on the lattice (about a minute, no cache), `sampler="lattice"`, `shift=None`, `dither="r2"`; embed as PNG, because JPEG removes the dither. Use `sl.show_image`, not matplotlib, to show a render. A c-plane picture with an odd or a cover colouring has the level-1 seam on the negative real axis: take an even colouring, or a view that leaves the axis out, or show it on purpose.
