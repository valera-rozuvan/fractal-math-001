# %% [markdown]
# ## E7 — Tetration, exponentials, complex exponents
#
# **Question.** Why do the tetration and the exponential picture of screenshot 0.1 look alike, and what do the other branches look like? Calibas posts the two and cannot tell them apart; Rychveldir answers that tetration is repeated exponentials. Tetration $z \mapsto c^z$ has a branch choice in it, $\operatorname{Log} c$, so it belongs to the subject of this notebook. The second half of the entry is the power map with a complex exponent, where the sheet changes the size of $z^p$ and not just its direction.
#
# **Prediction** (C7 and the E7 spec, copied from the plan before running): identical escape data under $c = e^\gamma$ on the principal strip; other strips differ. For complex $p$, $\lvert z^p\rvert = e^{\operatorname{Re}p\,\rho - \operatorname{Im}p\,\Theta}$, so the sheet index changes the modulus and the picture becomes strongly asymmetric.
#
# Eleven sharper predictions were written into the session plan before anything was computed.
#
# *Tetration.*
#
# 1. **P1, the lift is entire.** With $w_n = \log z_n$ the map is $w_{n+1} = \gamma\,e^{w_n}$. There is no logarithm in it. The only branch choice is the strip $k$ of $\gamma$, and $w_{n+1}$ depends on $w_n$ through $z_n$ alone. So the sheet index $k_n = \operatorname{round}(\operatorname{Im}w_n/2\pi)$ is an output and is never fed back: no twist identity, and no float64 horizon (a phase is needed beyond $\lvert\operatorname{Im}w\rvert = e^{28}$ on fewer than $10^{-4}$ of the pixels).
# 2. **P2, charts.** With $\kappa = \log\gamma$ and $E_\kappa(v) = e^v + \kappa$: $w_n = E_\kappa^{\,n}(\kappa) - \kappa$. Tetration escapes at level $n$ exactly when $\operatorname{Re}E_\kappa^{\,n}(\kappa) > 46 + \operatorname{Re}\kappa$. Branch $k$ of $c^z$ is the region $(2k-1)\pi < \operatorname{Im}e^\kappa \le (2k+1)\pi$ of one period of the $\kappa$-plane. `sl.tetration_escape` at $c = \exp(\exp\kappa)$ equals the $\kappa$-picture inside $\lvert\operatorname{Im}e^\kappa\rvert < \pi$ and not outside.
# 3. **P3, strips.** $z_2$ on strip $k$ is $z_2$ on strip 0 times $e^{2\pi i k c}$: a twist that depends on $c$, with the modulus factor $e^{-2\pi k \operatorname{Im}c}$. Strip $-k$ is the mirror image of strip $k$. A single branch $k \ne 0$ is not mirror symmetric and shows its seam on $c \in \mathbb{R}^-$. No exact vertical period; whether a correlation peak shows at whole sheets was left to the measurement.
# 4. **P4, the convergent tower.** The parameters with an attracting fixed point are $\gamma = t\,e^{-t}$, $\lvert t\rvert < 1$, and $\max\lvert\operatorname{Im}\gamma\rvert = 2.107 < \pi$ there. So no strip $k \ne 0$ has a period-1 pixel. Period 2 on strip $k$ only where about $\lvert\gamma\rvert^2\lvert c\rvert < 1$.
# 5. **P5, capture replaces winding.** Far out the fate is set at the first level with $\lvert\operatorname{Re}w_n\rvert$ large. Positive: radial escape. Negative: $z_n \approx 0$, then $z_{n+1} \approx 1 = z_0$, an attracting cycle of period $n + 1$ whose sheet indices repeat. Tetration has no winding class.
#
# *Complex exponent* ($p = 2 + 0.3i$ from E1 and E3, and $2 + i$ as the second one).
#
# 6. **P6, the direction of $w$ turns.** Under the lift $w_n \approx p^{\,n-1}\gamma$ far out, so the direction of $w$ turns by $\arg p$ per level. A pixel escapes iff some $m \ge 0$ with $\arg\gamma + m\arg p < \pi/2$ has $\lvert p\rvert^m\lvert\gamma\rvert\cos(\arg\gamma + m\arg p) > 46$. Otherwise $z_n = c$ for ever, with the angle growing like $(\operatorname{Re}p)^n$. So every pixel that does not escape and whose angle runs away ends at $z = c$.
# 7. **P7, the band is tilted.** For $\lvert c^{\,p-1}\rvert \ll 1$ and $\Lambda = (p-1)\gamma$: trapped for $\lvert\operatorname{Im}\Lambda\rvert < \pi$, stuck at $c$ above it, radial escape below it (for $\operatorname{Im}p > 0$). In the c-plane the borders are logarithmic spirals, and an escaping arm reaches $c = 0$: the whole circle escapes for $\lvert c\rvert < \exp(-2\pi(\operatorname{Re}p - 1)/\operatorname{Im}p)$, which is $8 \times 10^{-10}$ for $2 + 0.3i$ and 0.0019 for $2 + i$. The principal rule has no such arm.
# 8. **P8, sheets.** $z_2 = e^{2\pi i p k}c^p + c$; the escaping share is monotone in $k$; the level-2 centres are $\gamma_j = i\pi(2j+1)/(p-1)$; the picture of $\bar p$ is the mirror image of that of $p$.
# 9. **P9, the c-anchored rule.** It is a function of $\lambda = c^{\,p-1}$ only, so its unrolled picture has the complex period $2\pi i/(p-1)$, which is $1.729 + 5.764i$ for $2 + 0.3i$: 0 pixels differ.
# 10. **P10, the smooth count.** The kernel's $\mu$ steps by $1 - \ln(\operatorname{Re}p - \operatorname{Im}p\tan\theta_n)/\ln\lvert p\rvert$ at the edge of an escape band, $\theta_n = \arg w_n$: more than the cut metric's 0.25 once $\theta_n > 45°$. The count $\mu_{\mathrm{abs}} = 1 - \ln(\lvert B\rvert/46)/\ln\lvert p\rvert$ is continuous there. So part of the lift's 895 cut edges (E3) are band edges.
# 11. **P11, seams spiral.** Around a centre the seams of the next level follow $\operatorname{Re}p\,\phi + \operatorname{Im}p\,\ln r = \text{const}$: the slope $d\phi/d\ln r = -\operatorname{Im}p/\operatorname{Re}p$, which is $-0.5$ for $2 + i$ and $-0.15$ for $2 + 0.3i$. The cuts of the principal rule stay straight.
#
# What was known when these were written. E1 had the principal-branch tetration kernel: 10.7 % of scene D escapes, its one seam is invisible in the escape count, and its 51 cut edges are cliffs of the exponential map, not branch cuts. E3 had drawn $2 + 0.3i$ under three rules: cut edges 4,992 (principal), 895 (lift), 2,692 (c-anchored), and under the lift 78.5 % of the upper half plane was called winding. E6 had the twist identity for real exponents and expected none for tetration. No lifted kernel for tetration existed.
#
# Decisions taken on paper.
#
# - **Tetration on the cover.** $z_{n+1} = e^{\gamma z_n}$ gives $w_{n+1} = \log z_{n+1} = \gamma z_n = \gamma\,e^{w_n}$, with nothing to choose. Compare the power map, $w_{n+1} = p\,w_n + \operatorname{Log}(1 + X_n)$: there the angle of $z_n$ is multiplied by $p$, and a whole turn of it becomes $p$ turns. Here a whole turn of $z_n$ changes nothing.
# - **The third chart.** Put $v_n = w_{n+1} + \kappa$ with $\kappa = \log\gamma$. Then $v_n = \gamma e^{w_n} + \kappa = e^{w_n + \kappa} + \kappa = e^{v_{n-1}} + \kappa$, and $v_0 = \gamma + \kappa = E_\kappa(\kappa)$: the orbit of the singular value $\kappa$ of $E_\kappa$. Any branch of $\log\gamma$ gives the same orbit, so the $\kappa$-picture has the period $2\pi i$.
# - **Three classes for tetration.** Escaped at level $n$: $\rho_n = \operatorname{Re}w_n > 46$, as in E1. Captured at level $n$: $\rho_n < -46$, so $z_n$ is zero and $z_{n+1}$ is $z_0 = 1$ to $10^{-20}$. Otherwise the kernel looks for a cycle, $w_{N+q} = w_N$ with $q \le 64$. The orbit is run on through a capture, so that "period $= n + 1$" is a measurement.
# - **Colouring.** Nine tenths of scene D do not escape. Those pixels are coloured by the period of their cycle, darker where the cycle attracts more strongly ($\ln\lvert\text{multiplier}\rvert = \sum(\rho_j + \ln\lvert\gamma\rvert)$ over the cycle), and dark grey where no cycle was found.
# - **Complex exponent.** Every lifted picture uses the exact sheet index (`backend="exact"`, the real part of both exponents is 2). Classes are read from the last state: escaped; angle bounded (the body); angle run away with $z_N = c$ (stuck at $c$); angle run away with $z_N \ne c$ (predicted empty).
# - **Not done.** The stretch goal $z \mapsto z^z + c$ was left out.
#
# **Method.**
#
# 1. Build the lifted exponential kernel and check it against E1's kernel, against `mpmath`, and for precision. Tests P1.
# 2. Draw the strips $k = -2 \dots 2$ unrolled and as five c-plane pictures; periods, capture, likeness of neighbouring strips. Tests P3, P4, P5.
# 3. The $\kappa$ chart with the borders of the branches, and the side-by-side of the chat at three magnifications. Tests P2.
# 4. Two complex exponents under the principal rule, the lift and the c-anchored rule; the direction rule; the smooth count. Tests P6, P10.
# 5. The same exponents on seven sheets; the tilted band; the origin; the c-anchored period. Tests P7, P8, P9.
# 6. Seams around a centre. Tests P11.
# 7. Every branch of tetration in one picture.

# %%
sl.show_source(sl.exp_escape_kernel, sl.lift_mu_modulus)

# %% [markdown]
# `exp_escape_kernel` is the whole lifted map: one line, `w = g * np.exp(w)`, plus bookkeeping. Around it:
#
# - `sl.exp_escape(gamma, max_iter, max_period=64)` takes $\gamma$ on any strip and returns `mu`, `n` (escape, with the smooth count of E1), `nc` (capture level), `per` and `lam` (the period of the cycle found and $\ln\lvert\text{multiplier}\rvert$), `nu` (the precision flag), `rmin`, `rho`, `th`.
# - `sl.exp_orbit_mp` is its `mpmath` twin.
# - `sl.kappa_escape(kappa, max_iter, bailout=None)` iterates $v \mapsto e^v + \kappa$ from $v = \kappa$ in its own arithmetic. With `bailout=None` it escapes when $\operatorname{Re}v > 46 + \operatorname{Re}\kappa$, the test that matches tetration.
# - `sl.lift_mu_modulus(res, p)` is the smooth count of P10, from $\lvert w_n\rvert$.
#
# ### Results 1: the lifted exponential kernel

# %%
import mpmath as mp
from PIL import Image

TWO_PI = 2.0 * math.pi
GREY = (0.16, 0.16, 0.18)                          # tetration: not escaping and no cycle found
STUCK = (0.42, 0.40, 0.36)                         # complex exponent: z_n = c for ever, the angle has run away
OTHER = (1.0, 0.0, 1.0)                            # complex exponent: angle run away and z_n not at c (predicted empty)
PER_COL = np.array([                               # colour of a cycle by its period, 1 .. 12, then cycling
    (0.93, 0.90, 0.80), (0.55, 0.20, 0.45), (0.12, 0.35, 0.60), (0.10, 0.55, 0.50), (0.45, 0.65, 0.25), (0.80, 0.70, 0.20),
    (0.85, 0.45, 0.15), (0.75, 0.22, 0.20), (0.60, 0.40, 0.70), (0.35, 0.60, 0.80), (0.60, 0.75, 0.60), (0.85, 0.60, 0.60)])
E7 = {"session": "E7", "date": "2026-12-22"}       # everything that goes to results/E7.json


def atlas_rgb(res):
    """Picture of exp_escape output: escaping pixels by the smooth count, the others by the period of their cycle
    (darker where the cycle attracts more strongly), dark grey where no cycle was found."""
    img = sl.palette(res["mu"], period=8.0, name="ember")
    ne, per = res["n"] == 0, res["per"]
    col = PER_COL[(np.maximum(per, 1) - 1) % len(PER_COL)]
    lam = np.where(np.isfinite(res["lam"]), res["lam"], -60.0)
    col = col * (0.55 + 0.45 * np.exp(np.clip(lam, -60.0, 0.0) / 6.0))[..., None]
    img[ne & (per > 0)] = col[ne & (per > 0)]
    img[ne & (per == 0)] = GREY
    return img


def side(img):
    """An unrolled picture on its side: Im gamma to the right, Re gamma up."""
    return np.transpose(img, (1, 0, 2))


def same_class(a, b):
    """Pixels at which two exp_escape outputs agree in the escape index and in the period."""
    return (a["n"] == b["n"]) & (a["per"] == b["per"])


# (a) the new kernel on the principal strip against the tetration kernel of E1, scene D
c_D, ext_D = sl.scene_grid("D", 600)
mu_t, n_t = sl.tetration_escape(c_D, 200)
res_D = sl.exp_escape(np.log(c_D), 200)
both = (n_t > 0) & (res_D["n"] == n_t)
E7["against_E1"] = {"pixels": int(n_t.size), "index_differs": int((res_D["n"] != n_t).sum()), "escaping_share": float((n_t > 0).mean()),
                    "median_abs_dmu": float(np.median(np.abs(mu_t[both] - res_D["mu"][both]))), "flagged": int((res_D["nu"] > 0).sum())}
print("scene D, 600 px, 200 levels: sl.exp_escape(log c) against sl.tetration_escape(c): escape index differs on %d of %d pixels "
      "(%.2f %% escape); median |d mu| %.1e" % (E7["against_E1"]["index_differs"], n_t.size, 100 * (n_t > 0).mean(), E7["against_E1"]["median_abs_dmu"]))

# (b) against mpmath, strips -2 .. 2
rng = np.random.default_rng(71)
g_s = rng.uniform(-2.0, 3.0, 200) + 1j * rng.uniform(-5 * math.pi, 5 * math.pi, 200)
r_s = sl.exp_escape(g_s, 14)
n_ok, worst, compared = 0, 0.0, 0
for i, gg in enumerate(g_s):
    ws = sl.exp_orbit_mp(gg, 14)
    n_mp = next((m for m, w in enumerate(ws, start=1) if m >= 2 and w.real > sl.ESCAPE_RHO), 0)
    n_ok += int(n_mp == r_s["n"][i])
    if n_mp == 0 and r_s["n"][i] == 0:
        w = complex(ws[-1])
        worst = max(worst, abs(w - complex(r_s["rho"][i], r_s["th"][i])) / (1.0 + abs(w)))
        compared += 1
E7["against_mpmath"] = {"points": 200, "levels": 14, "index_equal": n_ok, "states_compared": compared, "worst_relative_error_of_w": worst}
print("mpmath (60 digits), 200 random points on strips -2 .. 2, 14 levels: escape index equal at %d of 200; "
      "w_14 of the %d that have not escaped: largest relative error %.1e" % (n_ok, compared, worst))

# (c) precision: is a phase ever needed after |Im w| has passed e^28? and how large does the sheet index get?
g_big, _ = sl.sheet_grid((-5.5, 4.5), (-20, 20), 300, 96)
r_big = sl.exp_escape(g_big, 400, full=False)
sub = g_big[::4, ::4]
w, kmax, alive = sub.copy(), np.zeros(sub.shape), np.ones(sub.shape, bool)
with np.errstate(all="ignore"):
    for n in range(1, 200):
        w = np.where(alive, sub * np.exp(w), w)
        alive &= (w.real <= sl.ESCAPE_RHO) & np.isfinite(w.real)
        kmax = np.where(alive, np.maximum(kmax, np.abs(np.round(w.imag / TWO_PI))), kmax)
ne = r_big["n"][::4, ::4] == 0
E7["precision"] = {"pixels": int(g_big.size), "sheets": [-20, 20], "levels": 400, "flagged": int((r_big["nu"] > 0).sum()),
                   "largest_sheet_index_non_escaping": {"median": float(np.median(kmax[ne])), "q90": float(np.quantile(kmax[ne], 0.9)),
                                                        "max": float(kmax[ne].max()), "share_above_1e6": float((kmax[ne] > 1e6).mean())}}
print("strips -20 .. 20 (%d pixels, 400 levels): pixels at which a phase was needed beyond |Im w| = e^28: %d" % (g_big.size, E7["precision"]["flagged"]))
print("   largest sheet index |k_n| met by an orbit that does not escape: median %.0f, 90 %% below %.3g, largest %.3g; above 10^6 on %.1f %%"
      % (np.median(kmax[ne]), np.quantile(kmax[ne], 0.9), kmax[ne].max(), 100 * (kmax[ne] > 1e6).mean()))
print("   the sheet indices k_n = round(Im w_n / 2 pi) of three orbits, levels 1 to 10:")
E7["addresses"] = {}
for gg in (3.0 + 2.0j, 1.2 + 8.0j, -0.3 + 1.0j):
    w, ks = gg, []
    for n in range(10):
        ks.append(int(round(w.imag / TWO_PI)))
        w = gg * cmath.exp(w) if w.real < 700 else complex("nan")
    r1 = sl.exp_escape(np.array([gg]), 400)
    E7["addresses"]["%g%+gi" % (gg.real, gg.imag)] = {"k": ks, "n": int(r1["n"][0]), "nc": int(r1["nc"][0]), "per": int(r1["per"][0])}
    print("      gamma = %4.1f%+.1fi: %s   (escape level %d, captured at %d, period %d)" % (gg.real, gg.imag, ks, r1["n"][0], r1["nc"][0], r1["per"][0]))

# (d) the strip enters once: z_2 on strip k is z_2 on strip 0 times exp(2 pi i k c); strip -k is the mirror image of strip k
R_ID = 64
g_id, _ = sl.sheet_grid((-2.0, 3.0), (-2, 2), 80, R_ID)
r2 = sl.exp_escape(g_id, 2)
w2 = r2["rho"] + 1j * r2["th"]
base, c_id = w2[2 * R_ID:3 * R_ID], np.exp(g_id[2 * R_ID:3 * R_ID])
err = max(float(np.max(np.abs(w2[(k + 2) * R_ID:(k + 3) * R_ID] - base - TWO_PI * 1j * k * c_id) / (1.0 + np.abs(base)))) for k in (-2, -1, 1, 2))
r_id, r_idc = sl.exp_escape(g_id, 200), sl.exp_escape(np.conj(g_id), 200)
E7["strip_identity"] = {"max_relative_error_w2": err, "mirror_pixels_differ": int((~same_class(r_id, r_idc)).sum()), "pixels": int(g_id.size)}
print("w_2 on strip k minus w_2 on strip 0 is 2 pi i k c to %.1e (k = -2, -1, 1, 2); the picture at conj(gamma) differs from the one at gamma on %d of %d pixels"
      % (err, E7["strip_identity"]["mirror_pixels_differ"], g_id.size))

# (e) cost
c_big, _ = sl.grid_c(0j, 8.0, 1200)
t0 = time.time(); sl.exp_escape(np.log(c_big), 200, full=False); t_new = time.time() - t0
t0 = time.time(); sl.tetration_escape(c_big, 200); t_old = time.time() - t0
E7["seconds_1200px_200_levels"] = {"exp_escape": t_new, "tetration_escape": t_old}
print("1200 x 1200 px, 200 levels: sl.exp_escape %.2f s (cycle search included), sl.tetration_escape %.2f s" % (t_new, t_old))

# %% [markdown]
# Reading the output:
#
# - **The new kernel is the tetration kernel of E1 on the principal strip.** On scene D the escape index differs on 62 of 360,000 pixels, and the smooth count agrees to $4 \times 10^{-16}$ in the median. The 62 are pixels where one rounding error decides: $\exp(\log c)$ is not $c$ to the last bit.
# - **It agrees with `mpmath`.** On 200 random points of strips $-2$ to 2 the escape index is equal at 200, and $w_{14}$ of the 161 orbits that have not escaped agrees to $1.2 \times 10^{-11}$.
# - **No horizon (P1).** On 41 strips, 1,180,800 pixels and 400 levels, not one pixel needs a phase after $\lvert\operatorname{Im}w\rvert$ has passed $e^{28}$. This is not because the angle stays small. Among the orbits that do not escape the largest sheet index met is 21 in the median, above $10^6$ on 10.5 % of them, and $1.6 \times 10^{21}$ at most. Such a $w_n$ has an enormous real part too, so $z_n$ is zero or has escaped, and the phase is not asked for.
# - **The sheet index is an output.** The three sample orbits read $0, 6, 0, 0, 6, 0, \dots$, then $1, 0, 0, 1, 0, 0, \dots$, then all zeros. The first is captured at level 2 and has the period 3: $z_2 \approx 0$ on sheet 6, $z_3 \approx 1$, $z_4 \approx c$. In exponential dynamics this sequence is called the external address of the orbit. Under the power map with $p = 5/2$ a sheet index near $10^{79}$ decided the next step (E3); here it decides nothing.
# - **The strip enters once (P3).** $w_2$ on strip $k$ is $w_2$ on strip 0 plus $2\pi i k c$, to $1.6 \times 10^{-14}$: $z_2$ gains the factor $e^{2\pi i k c}$. The picture at $\bar\gamma$ is the picture at $\gamma$ on all 25,600 pixels tested.
# - **Cost.** About 0.7 s for 1200 × 1200 px at 200 levels, the cycle search included: nearly the same as E1's kernel (0.6 s).
#
# ### Results 2: five strips, five branches

# %%
# Strips k = -2 .. 2 of gamma = log c: the five branches of c^z, unrolled.
RE_T, R_T, N_T = (-5.5, 4.5), 256, 400
g_T, ext_T = sl.sheet_grid(RE_T, (-2, 2), 400, R_T)
res_T = sl.exp_escape(g_T, N_T)
ne_T = res_T["n"] == 0
cap_T = ne_T & (res_T["nc"] > 0)
print("strip   escaping  captured  period 1  period 2  period 3  period 4  5 to 64   no cycle      (shares of the strip's pixels, %d levels)" % N_T)
E7["strips"] = {"re_gamma": list(RE_T), "levels": N_T, "rows": []}
for k in range(-2, 3):
    s = slice((k + 2) * R_T, (k + 3) * R_T)
    n, per, ne = res_T["n"][s], res_T["per"][s], ne_T[s]
    row = {"strip": k, "escaping": float((n > 0).mean()), "captured": float(cap_T[s].mean()),
           "period": {str(q): float((ne & (per == q)).mean()) for q in (1, 2, 3, 4)},
           "period_5_to_64": float((ne & (per > 4)).mean()), "no_cycle": float((ne & (per == 0)).mean())}
    E7["strips"]["rows"].append(row)
    print("  %+d     %.3f     %.3f     %.3f     %.3f     %.3f     %.3f     %.3f     %.3f" % (
        k, row["escaping"], row["captured"], row["period"]["1"], row["period"]["2"], row["period"]["3"], row["period"]["4"],
        row["period_5_to_64"], row["no_cycle"]))

# P4: the attracting fixed point lives on the principal strip only
theta = np.linspace(0.0, TWO_PI, 200001)
st = np.exp(1j * theta) * np.exp(-np.exp(1j * theta))                    # gamma = t exp(-t) on |t| = 1
p1 = ne_T & (res_T["per"] == 1)
p2 = ne_T & (res_T["per"] == 2)
crit = np.abs(g_T) ** 2 * np.exp(g_T.real) < 1.0
E7["shell_thron"] = {"max_im_gamma_of_the_curve": float(st.imag.max()), "at_theta": float(theta[st.imag.argmax()]),
                     "period_1_pixels_by_strip": [int(p1[(k + 2) * R_T:(k + 3) * R_T].sum()) for k in range(-2, 3)],
                     "largest_abs_im_gamma_of_a_period_1_pixel": float(np.abs(g_T.imag[p1]).max()), "period_2": []}
print("\nP4: the curve gamma = t exp(-t), |t| = 1, reaches Im gamma = %.4f (at t = exp(%.3f i)); pi = 3.1416" % (st.imag.max(), theta[st.imag.argmax()]))
print("    period-1 pixels on strips -2 .. 2: %s; the largest |Im gamma| of one: %.3f" % (E7["shell_thron"]["period_1_pixels_by_strip"], np.abs(g_T.imag[p1]).max()))
for k in (1, 2):
    s = slice((k + 2) * R_T, (k + 3) * R_T)
    a, b = p2[s], crit[s]
    E7["shell_thron"]["period_2"].append({"strip": k, "share_where_criterion": float(a[b].mean()), "share_elsewhere": float(a[~b].mean()),
                                          "largest_re_gamma": float(g_T.real[s][a].max()), "criterion_reaches": float(g_T.real[s][b].max())})
    print("    strip %+d: period 2 on %.1f %% of the pixels with |gamma|^2 |c| < 1 and on %.1f %% of the others; it reaches Re gamma = %.2f (the criterion: %.2f)"
          % (k, 100 * a[b].mean(), 100 * a[~b].mean(), g_T.real[s][a].max(), g_T.real[s][b].max()))

# P5: capture
okp = cap_T & (res_T["nc"] < 64)
E7["capture"] = {"captured_pixels": int(cap_T.sum()), "share_of_all": float(cap_T.mean()), "with_level_below_64": int(okp.sum()),
                 "period_is_level_plus_1": int((res_T["per"][okp] == res_T["nc"][okp] + 1).sum()),
                 "cycle_found_share_of_non_escaping": float((res_T["per"][ne_T] > 0).mean()), "right_of": []}
print("\nP5: %d pixels are captured (rho_n < -46 at some level n; %.1f %% of all). Of the %d captured before level 64 the cycle found has the period n + 1 on %d."
      % (cap_T.sum(), 100 * cap_T.mean(), okp.sum(), E7["capture"]["period_is_level_plus_1"]))
print("    a cycle of period up to 64 is found on %.1f %% of the pixels that do not escape" % (100 * (res_T["per"][ne_T] > 0).mean()))
for x0 in (0.0, 1.0, 2.0, 3.0):
    m = g_T.real > x0
    row = {"re_gamma_above": x0, "escaping": float((res_T["n"][m] > 0).mean()), "captured": float(cap_T[m].mean())}
    row["neither"] = 1.0 - row["escaping"] - row["captured"]
    E7["capture"]["right_of"].append(row)
    print("    Re gamma > %.0f: escaping %.3f, captured %.3f, neither %.3f" % (x0, row["escaping"], row["captured"], row["neither"]))

fig, ax = plt.subplots(figsize=(13.6, 4.9))
ax.imshow(side(atlas_rgb(res_T)), origin="lower", extent=(ext_T[2] / math.pi, ext_T[3] / math.pi, ext_T[0], ext_T[1]), aspect=1.0 / math.pi,
          interpolation="bilinear")
for k in range(-1, 3):
    ax.axvline(2 * k - 1, color="w", lw=0.5, alpha=0.6)
for k in range(-2, 3):
    ax.text(2 * k, 4.05, "k = %d" % k, color="w", ha="center", fontsize=9, bbox=dict(facecolor="black", alpha=0.55, pad=2.0, lw=0))
ax.set_xlabel(r"Im $\gamma$ / $\pi$"); ax.set_ylabel(r"Re $\gamma$ = ln |c|")
ax.set_title(r"tetration on five strips of $\gamma$ = log c: escaping (yellow to brown), cycles by period (cream 1, plum 2, blue 3, teal 4, ...), grey: no cycle found",
             fontsize=9)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_atlas")

# %%
# The same five branches in the c-plane (the window of scene D), and how alike the strips are.
N_B = 400
c_B, ext_B = sl.grid_c(0j, 8.0, 420)
fig, axes = plt.subplots(1, 5, figsize=(16.5, 3.7))
E7["branches_c_plane"] = []
print("branch  escaping  period 1  period 3  period 4   pixel pairs across c < 0 that differ   mirror image differs on")
for ax, k in zip(axes, range(-2, 3)):
    r = sl.exp_escape(np.log(c_B) + TWO_PI * 1j * k, N_B)
    ax.imshow(atlas_rgb(r), origin="lower", extent=ext_B, interpolation="bilinear")
    ax.set_title("branch k = %d" % k, fontsize=9); ax.tick_params(labelsize=7)
    ny, nx = c_B.shape
    cls = r["n"].astype(np.int64) * 1000 + r["per"]
    up, dn = cls[ny // 2, :nx // 2], cls[ny // 2 - 1, :nx // 2]
    ne = r["n"] == 0
    row = {"branch": k, "escaping": float((r["n"] > 0).mean()), "period_1": float((ne & (r["per"] == 1)).mean()),
           "period_3": float((ne & (r["per"] == 3)).mean()), "period_4": float((ne & (r["per"] == 4)).mean()),
           "pairs_across_negative_axis": int(up.size), "pairs_that_differ": int((up != dn).sum()),
           "mirror_mismatch": float((cls[ny // 2:] != cls[:ny // 2][::-1]).mean())}
    E7["branches_c_plane"].append(row)
    print("  %+d     %.3f     %.3f     %.3f     %.3f          %3d of %d                          %.1f %%"
          % (k, row["escaping"], row["period_1"], row["period_3"], row["period_4"], row["pairs_that_differ"], up.size, 100 * row["mirror_mismatch"]))
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_branches")

# strips 0 .. 40: mismatch between neighbours, and the vertical autocorrelation of the escaping mask
R_K = 128
g_K, _ = sl.sheet_grid(RE_T, (0, 40), 200, R_K)
r_K = sl.exp_escape(g_K, 200, full=False)
n_K = r_K["n"].reshape(41, R_K, 200)
cls_K = n_K.astype(np.int64) * 1000 + r_K["per"].reshape(41, R_K, 200)
ks = (0, 1, 2, 3, 5, 8, 12, 20, 30, 39)
mis_n = [float((n_K[k] != n_K[k + 1]).mean()) for k in ks]
mis_c = [float((cls_K[k] != cls_K[k + 1]).mean()) for k in ks]
mis_0 = [float((n_K[0] != n_K[k]).mean()) for k in (1, 2, 5, 12, 20, 40)]
esc_k = [float((n_K[k] > 0).mean()) for k in (0, 1, 2, 5, 12, 20, 40)]
f = (r_K["n"] > 0).astype(float)
f -= f.mean()
lags = np.arange(1, 8 * R_K + 1)
ac = np.array([(f[:-L] * f[L:]).mean() / (f * f).mean() for L in lags])
E7["strips_alike"] = {"neighbours": list(ks), "index_mismatch_k_k1": mis_n, "class_mismatch_k_k1": mis_c, "index_mismatch_0_k": dict(zip(("1", "2", "5", "12", "20", "40"), mis_0)),
                      "escaping_share": dict(zip(("0", "1", "2", "5", "12", "20", "40"), esc_k)),
                      "autocorrelation_whole_sheets": [float(v) for v in ac[R_K - 1::R_K]],
                      "autocorrelation_half_sheets": [float(v) for v in ac[R_K // 2 - 1::R_K][:4]]}
print("\nstrips 0 .. 40, share of pixels whose escape index differs between strip k and k + 1:")
print("   " + "  ".join("%d: %.3f" % kv for kv in zip(ks, mis_n)))
print("   between strip 0 and strip k: " + "  ".join("%s: %.3f" % kv for kv in zip((1, 2, 5, 12, 20, 40), mis_0)))
print("   escaping share of strip k:   " + "  ".join("%s: %.3f" % kv for kv in zip((0, 1, 2, 5, 12, 20, 40), esc_k)))
print("   autocorrelation of the escaping mask at 1 .. 8 whole sheets: %s; at 1/2, 3/2, 5/2 sheets: %s"
      % (np.round(ac[R_K - 1::R_K], 3), np.round(ac[R_K // 2 - 1::R_K][:3], 3)))
fig, axes = plt.subplots(1, 2, figsize=(12.5, 3.3))
axes[0].plot(lags / R_K, ac, lw=0.9, color="#1f4e79")
axes[0].set_xlabel("vertical lag (sheets)"); axes[0].set_ylabel("autocorrelation"); axes[0].set_title("escaping mask of strips 0 to 40", fontsize=9)
axes[0].grid(alpha=0.3)
kk = np.arange(40)
axes[1].plot(kk, [(n_K[k] != n_K[k + 1]).mean() for k in kk], lw=1.0, color="#1f4e79", label="escape index")
axes[1].plot(kk, [(cls_K[k] != cls_K[k + 1]).mean() for k in kk], lw=1.0, color="#b5651d", label="index or period")
axes[1].set_xlabel("strip k"); axes[1].set_ylabel("share of pixels that differ"); axes[1].set_title("strip k against strip k + 1", fontsize=9)
axes[1].set_ylim(0, None); axes[1].grid(alpha=0.3); axes[1].legend(fontsize=8)
fig.tight_layout()
sl.save_fig(fig, "E7_strips")
display(fig)
plt.close(fig)

# %% [markdown]
# The first figure is the plane of $\gamma = \log c$ on its side, five strips wide. The second shows the same five strips as five pictures of the c-plane. Cream is the convergent power tower (period 1). Plum is period 2, blue 3, teal 4. Yellow to brown escapes.
#
# - **The convergent tower is on the principal branch only (P4).** The curve $\gamma = t e^{-t}$, $\lvert t\rvert = 1$, reaches $\operatorname{Im}\gamma = 2.1074$, below $\pi$. The strips $-2 \dots 2$ hold 0, 0, 16,496, 0, 0 period-1 pixels, and the largest $\lvert\operatorname{Im}\gamma\rvert$ of one is 1.902. No other branch of $c^z$ has a power tower that converges.
# - **Period 2 is on every strip, far to the left.** On strip $\pm 1$ it covers 92.5 % of the pixels with $\lvert\gamma\rvert^2\lvert c\rvert < 1$ and 5.6 % of the others; on strip $\pm 2$, 99.7 % and 4.7 %. It ends near $\operatorname{Re}\gamma = -2.7$ and $-4.3$, a little to the right of the estimate ($-2.9$ and $-4.7$). The estimate is the first-order one.
# - **A branch $k \ne 0$ is lopsided (P3).** For $k > 0$ the upper half of the c-plane is one flat region of period 3 and the lower half is stripes of escape and period 4, about $1/k$ wide. The reason is the factor $e^{-2\pi k\operatorname{Im}c}$ in $\lvert z_2\rvert$: above the real axis $z_2$ is crushed to zero, and the orbit is $1, c, 0, 1, c, 0, \dots$; below it $z_2$ is huge, and the direction of $\gamma z_2$ decides between escape and the cycle $1, c, z_2, 0$. Branch $-k$ is the mirror image.
# - **The seam shows.** Across the negative real axis the class of the two neighbouring pixels differs on 186 of 210 pairs for $k = \pm1$ and on 175 for $k = \pm2$, and on none for $k = 0$. E1 found the seam of the principal branch hidden by mirror symmetry. The other branches have no such symmetry (the upper half differs from the mirrored lower half on 98 % of the pixels).
# - **Capture (P5).** 141,587 pixels are captured, 27.7 % of the five strips. Of the 139,916 captured before level 64 every one has a cycle of period $n + 1$. A cycle of period up to 64 is found on 94.5 % of the pixels that do not escape. Right of $\operatorname{Re}\gamma = 3$ the fate of 95.4 % is set by a capture or an escape; over the whole right half ($\operatorname{Re}\gamma > 0$) it is 72.6 %. Capture at $10^{-20}$ is a strict test: most of the blue region of period 3 near the origin has a $z_2$ that is small without being that small.
# - **Neighbouring strips look alike and never repeat.** This was left open in P3. The escaping mask of strips 0 to 40 has a vertical autocorrelation of 0.75 at one sheet, falling slowly to 0.61 at eight, and $-0.56$ at half sheets: a strong rhythm of one sheet. But the escape index of strip $k$ and strip $k + 1$ differs on 27 % of the pixels at $k = 0$ and still on 7.5 % at $k = 39$, and strip $k$ differs from strip 0 on 27 % to 50 %. The escaping share climbs from 12 % on strip 0 to 45 % on strip 40. For comparison (E6): 0.77 for $z^\varphi + c$, 0.06 for $z^{5/2} + c$.
#
# ### Results 3: three charts of one picture

# %%
# Three charts of one picture. kappa = log gamma: the family v -> exp(v) + kappa.
N_C = 400
kap, ext_kap = sl.grid_gamma((-3.0, 3.6), (-math.pi, math.pi), 900, 856)
gam_k = np.exp(kap)
res_kap = sl.exp_escape(gam_k, N_C)
mu_k, n_k = sl.kappa_escape(kap, N_C)
E7["kappa_chart"] = {"pixels": int(kap.size), "levels": N_C, "matched_bailout_index_differs": int((n_k != res_kap["n"]).sum()), "plain_bailout": {}}
print("kappa chart, %d x %d px, %d levels: sl.kappa_escape (bailout 46 + Re kappa) against sl.exp_escape(exp kappa): index differs on %d of %d pixels"
      % (kap.shape[1], kap.shape[0], N_C, E7["kappa_chart"]["matched_bailout_index_differs"], kap.size))
for b in (46.0, 20.0, 10.0):
    n_b = sl.kappa_escape(kap, N_C, bailout=b)[1]
    E7["kappa_chart"]["plain_bailout"][str(b)] = {"index_equal": float((n_b == res_kap["n"]).mean()), "escaping": float((n_b > 0).mean())}
    print("   with the plain bailout Re v > %.0f: index equal on %.2f %%; escaping %.2f %% (matched: %.2f %%)"
          % (b, 100 * (n_b == res_kap["n"]).mean(), 100 * (n_b > 0).mean(), 100 * (res_kap["n"] > 0).mean()))
# the tetration kernel of E1, fed c = exp(exp kappa)
with np.errstate(over="ignore", invalid="ignore"):
    c_k = np.exp(gam_k)
mu_tk, n_tk = sl.tetration_escape(c_k, N_C)
inside = np.abs(gam_k.imag) < math.pi
k_of = np.round(gam_k.imag / TWO_PI)
res_fold = sl.exp_escape(gam_k - TWO_PI * 1j * k_of, N_C, full=False)       # branch 0 at the same c
E7["kappa_chart"].update({
    "inside_pixels": int(inside.sum()), "inside_index_differs": int((n_tk != res_kap["n"])[inside].sum()),
    "outside_index_equal": float((n_tk == res_kap["n"])[~inside].mean()),
    "outside_equal_to_branch_0_at_the_same_c": float((n_tk == res_fold["n"])[~inside].mean()),
    "share_of_the_chart_on_branch": {str(int(k)): float((k_of == k).mean()) for k in range(-3, 4)}})
print("sl.tetration_escape(exp(exp kappa)) against the kappa picture: inside |Im e^kappa| < pi the index differs on %d of %d pixels; "
      "outside it is equal on %.1f %%" % (E7["kappa_chart"]["inside_index_differs"], inside.sum(), 100 * E7["kappa_chart"]["outside_index_equal"]))
print("   outside, the tetration kernel shows branch 0 at the same c: equal on %.2f %%" % (100 * E7["kappa_chart"]["outside_equal_to_branch_0_at_the_same_c"]))
print("   share of this chart that is branch k of c^z: " + ", ".join("%d: %.1f %%" % (k, 100 * (k_of == k).mean()) for k in range(-3, 4)))

fig, ax = plt.subplots(figsize=(9.6, 9.1))
ax.imshow(atlas_rgb(res_kap), origin="lower", extent=ext_kap, interpolation="bilinear")
ax.contour(kap.real, kap.imag, gam_k.imag / math.pi, levels=[-5, -3, -1, 1, 3, 5], colors="w", linewidths=0.8, linestyles="-")
ax.set_xlabel(r"Re $\kappa$"); ax.set_ylabel(r"Im $\kappa$")
ax.set_title(r"one period of the family exp(v) + $\kappa$, with the curves Im e$^\kappa$ = (2k+1)$\pi$: between them, branch k of c$^z$", fontsize=9)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_kappa")

# %%
# The side-by-side of the chat: a square of the kappa chart, and the square of the c-plane that the linear map dc/dkappa = c gamma makes of it.
N_P, NX_P = 1500, 340
K0 = 0.66 + 1.46j


def chart_pair(k0, h):
    kp, kext = sl.grid_gamma((k0.real - h / 2, k0.real + h / 2), (k0.imag - h / 2, k0.imag + h / 2), NX_P, NX_P)
    g0 = cmath.exp(k0)
    c0 = cmath.exp(g0)
    a = c0 * g0                                                    # dc / dkappa at kappa_0: a turn and a scale
    r_exp = sl.exp_escape(np.exp(kp), N_P, tol=1e-6)               # exp(v) + kappa
    r_tet = sl.exp_escape(np.log(c0 + a * (kp - k0)), N_P, tol=1e-6)   # tetration, principal branch, on the turned square
    cls = r_exp["n"].astype(np.int64) * 1000 + r_exp["per"]
    calm = np.ones(cls.shape, bool)                               # pixels whose 3 x 3 neighbourhood is one class
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            calm &= np.roll(np.roll(cls, dy, 0), dx, 1) == cls
    calm[0, :] = calm[-1, :] = calm[:, 0] = calm[:, -1] = False
    shift_px = 0.5 * abs(g0 + 1.0) * (h / math.sqrt(2.0)) ** 2 / (h / NX_P)      # second-order term at a corner, in pixels
    return kext, r_exp, r_tet, float((~same_class(r_exp, r_tet)).mean()), float((~same_class(r_exp, r_tet))[calm].mean()), float(calm.mean()), a, shift_px


g0_, c0_ = cmath.exp(K0), cmath.exp(cmath.exp(K0))
print("centre kappa_0 = %.2f%+.2fi: gamma_0 = %.3f%+.3fi, c_0 = %.3f%+.3fi; dc/dkappa = c gamma: scale %.3f, turn %.1f degrees"
      % (K0.real, K0.imag, g0_.real, g0_.imag, c0_.real, c0_.imag, abs(c0_ * g0_), math.degrees(cmath.phase(c0_ * g0_))))
E7["side_by_side"] = {"kappa_0": K0, "gamma_0": g0_, "c_0": c0_, "scale": abs(c0_ * g0_), "turn_degrees": math.degrees(cmath.phase(c0_ * g0_)), "rows": []}
print("side in kappa   side in c   pixels that differ   among calm pixels   calm share   shift at a corner (px)")
shown = {}
for h in (1.6, 0.8, 0.4, 0.2, 0.1, 0.05, 0.0125, 0.003125):
    kext, r_exp, r_tet, mis, mis_calm, calm, a, shift_px = chart_pair(K0, h)
    E7["side_by_side"]["rows"].append({"side_kappa": h, "side_c": abs(a) * h, "mismatch": mis, "mismatch_calm": mis_calm, "calm_share": calm,
                                       "corner_shift_px": shift_px})
    print("   %-8g     %-8.4g      %.3f              %.4f            %.3f           %.2f" % (h, abs(a) * h, mis, mis_calm, calm, shift_px))
    if h in (1.6, 0.4, 0.1):
        shown[h] = (kext, r_exp, r_tet, mis_calm, a)
fig, axes = plt.subplots(2, 3, figsize=(13.2, 9.0))
for j, h in enumerate((1.6, 0.4, 0.1)):
    kext, r_exp, r_tet, mis_calm, a = shown[h]
    axes[0, j].imshow(atlas_rgb(r_tet), origin="lower", interpolation="bilinear")
    axes[0, j].set_title("tetration c$^z$: a square of side %.3g of the c-plane" % (abs(a) * h), fontsize=9)
    axes[0, j].set_xticks([]); axes[0, j].set_yticks([])
    axes[1, j].imshow(atlas_rgb(r_exp), origin="lower", extent=kext, interpolation="bilinear")
    axes[1, j].set_title(r"exp(v) + $\kappa$: side %.3g of the $\kappa$-plane; %.1f %% of the calm pixels differ" % (h, 100 * mis_calm), fontsize=9)
    axes[1, j].tick_params(labelsize=7)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_side_by_side")

# %% [markdown]
# - **The same orbit in the third chart (P2).** `sl.kappa_escape`, which iterates $v \mapsto e^v + \kappa$ and knows nothing of tetration, gives the escape index of the lifted tetration kernel on all but 113 of 770,400 pixels. The bailout has to match: $\operatorname{Re}v > 46 + \operatorname{Re}\kappa$. With the usual fixed bailout the index is equal on 99.92 % (bailout 46), 96.5 % (20) and 91.6 % (10).
# - **The tetration picture is a part of it.** Fed $c = \exp(\exp\kappa)$, E1's kernel agrees with the $\kappa$-picture on all but 37 of the 558,312 pixels inside $\lvert\operatorname{Im}e^\kappa\rvert < \pi$. Outside it agrees on 78.6 %: there it draws branch 0 at the same $c$ (equal on 99.98 %), which is another point of the chart.
# - **Where the branches are.** The white curves $\operatorname{Im}e^\kappa = (2k+1)\pi$ cut one period of the $\kappa$-plane into the branches of $c^z$. Of this window 72.5 % is branch 0, 7.5 % each branch $\pm1$, 3.0 % each $\pm2$, 1.7 % each $\pm3$. The whole left half plane (cream, period 1) belongs to branch 0; the other branches are the bands between the curves on the right, which get thinner like $e^{-\operatorname{Re}\kappa}$.
# - **The side-by-side.** The lower row is $e^v + \kappa$ on a square around $\kappa_0 = 0.66 + 1.46i$. The upper row is tetration on the square of the c-plane that the linear map $dc/d\kappa = c\gamma$ makes of it: turned by $-166°$ and 2.4 times larger. At a side of 1.6 the two differ plainly. At 0.1 they are the same picture to the eye, and that is the situation of the chat.
# - **In numbers.** Pixel for pixel the two still differ on 45 % at a side of 0.1, because half of that window is dust, where a shift of one pixel changes the class. Among calm pixels (the 3 × 3 neighbourhood is one class) the difference falls from 32 % at a side of 1.6 to 15 % at 0.1, 0.09 % at 0.0125 and none at 0.003. It follows the second-order shift of the map, which is 309 px at a corner for the largest window, 19 px at 0.1 and 0.6 px for the smallest.
#
# So the two pictures of the chat are alike because they are one picture in two conformal charts, $c = \exp(\exp\kappa)$. A conformal map keeps shapes and changes sizes and directions, so any small window of one has a twin in the other. As wholes they are different: the c-plane shows one band of the $\kappa$-plane, folded twice. Which exponential picture Calibas posted cannot be read from the screenshot (the images are cut off), so this is the explanation the mathematics offers, not a comparison with his files.
#
# ### Results 4: a complex exponent under three rules

# %%
# Complex exponents: three rules in the c-plane, and what the lift does far out.
N_X = 200
CPLX = {"2+0.3i": 2 + 0.3j, "2+i": 2 + 1j}
CTEX = {"2+0.3i": "2 + 0.3i", "2+i": "2 + i"}


def clift(g, p, n=N_X, **kw):
    """The pointwise z-anchored lift with an exact sheet index (the real part of both exponents is 2)."""
    return sl.lifted_escape(g, p, n, backend="exact", **kw)


def cclasses(res, g, p, n=N_X):
    """0 body (not escaping, angle bounded), 1 radial escape, 2 stuck at c (z_N = c, |w_N| > 10^6), 3 angle run away but z_N not c."""
    with np.errstate(divide="ignore", invalid="ignore"):
        lnw = np.log(np.abs(res["b"])) + (n - 1) * math.log(abs(p))          # ln|w_N|
    away = lnw > math.log(1e6)
    at_c = np.abs(res["rho"] - g.real) < 1e-9
    return np.where(res["n"] > 0, 1, np.where(away & at_c, 2, np.where(away, 3, 0))).astype(np.uint8)


def cpicture(res, cls, p):
    """Lift: escape count from |w| (sl.lift_mu_modulus), body black, stuck at c grey."""
    img = sl.palette(sl.lift_mu_modulus(res, p), phase=0.3)
    img[cls == 2] = STUCK
    img[cls == 3] = OTHER
    return img


def direction_rule(g, p):
    """P6: escape iff |p|^m |gamma| cos(arg gamma + m arg p) > 46 for some m >= 0 before the direction passes +90 degrees."""
    argp, absp, a0, r0 = math.atan2(p.imag, p.real), abs(p), np.angle(g), np.abs(g)
    pred, level = np.zeros(g.shape, bool), np.zeros(g.shape, np.int32)
    for m in range(60):
        ang = a0 + m * argp
        hit = (ang < math.pi / 2) & (absp ** m * r0 * np.cos(ang) > sl.ESCAPE_RHO) & ~pred
        level[hit] = m + 1
        pred |= hit
    return pred, level


E7["complex"] = {}
c_X, ext_X = sl.grid_c(0j, 4.0, 600)
c_X2, _ = sl.grid_c(0j, 4.0, 1200)
g_X, g_X2 = np.log(c_X), np.log(c_X2)
g_F, ext_F = sl.grid_gamma((0.0, 9.0), (-math.pi, math.pi), 900, 628)
fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.4))
for row_ax, (name, p) in zip(axes, CPLX.items()):
    rl = clift(g_X, p)
    cls = cclasses(rl, g_X, p)
    mu_p, n_p = sl.principal_escape(c_X, p, N_X)
    rc = sl.lifted_escape(g_X, p, N_X, anchor="c")
    up, lo = c_X.imag > 0, c_X.imag < 0
    away = cls >= 2
    # does z_n settle on the body? the state at N against N + 1 .. N + 6
    per = np.full(c_X.shape, -1)
    for q in range(1, 7):
        r2 = clift(g_X, p, N_X + q)
        dt = rl["t"] - r2["t"]
        d = np.hypot(rl["rho"] - r2["rho"], TWO_PI * (dt - np.round(dt)))
        per[(per == -1) & (r2["n"] == 0) & (d < 1e-8)] = q
    rm = clift(np.conj(g_X), np.conj(p))                                   # the mirror law
    rl2 = clift(g_X2, p)
    m_p = sl.cut_metric(mu_p, sl.principal_escape(c_X2, p, N_X)[0])
    m_c = sl.cut_metric(rc["mu"], sl.lifted_escape(g_X2, p, N_X, anchor="c", full=False)["mu"])
    m_k = sl.cut_metric(rl["mu"], rl2["mu"])
    mu_a = sl.lift_mu_modulus(rl, p)
    m_a = sl.cut_metric(mu_a, sl.lift_mu_modulus(rl2, p))
    nn = rl["n"]
    band_edges = int((m_k["cut_h"] & (nn[:, 1:] != nn[:, :-1]) & (np.abs(mu_a[:, 1:] - mu_a[:, :-1]) < 0.05)).sum()
                     + (m_k["cut_v"] & (nn[1:, :] != nn[:-1, :]) & (np.abs(mu_a[1:, :] - mu_a[:-1, :]) < 0.05)).sum())
    rf = clift(g_F, p)
    cls_f = cclasses(rf, g_F, p)
    pred, lvl = direction_rule(g_F, p)
    esc_f = rf["n"] > 0
    by_re = []
    for a_, b_ in ((0, 1), (1, 2), (2, 3), (3, 5), (5, 9)):
        mk = (g_F.real >= a_) & (g_F.real < b_)
        by_re.append({"re_gamma": [a_, b_], "agree": float((esc_f == pred)[mk].mean()), "escaping": float(esc_f[mk].mean()),
                      "level_equal": float((rf["n"] == lvl)[mk & esc_f & pred].mean())})
    E7["complex"][name] = {
        "p": p, "abs_p": abs(p), "arg_p_degrees": math.degrees(math.atan2(p.imag, p.real)),
        "escaping_share": {"principal": float((n_p > 0).mean()), "lift": float((rl["n"] > 0).mean()), "c_anchored": float((rc["n"] > 0).mean())},
        "lift_classes_body_radial_stuck_other": [float((cls == k).mean()) for k in range(4)], "lift_unresolved": int((rl["nu"] > 0).sum()),
        "non_escaping_upper_lower": {"lift": [float((rl["n"][up] == 0).mean()), float((rl["n"][lo] == 0).mean())],
                                     "principal": [float((n_p[up] == 0).mean()), float((n_p[lo] == 0).mean())],
                                     "c_anchored": [float((rc["n"][up] == 0).mean()), float((rc["n"][lo] == 0).mean())]},
        "angle_ran_away_pixels": int(away.sum()), "of_which_at_c": int((cls == 2).sum()),
        "body_pixels": int((cls == 0).sum()), "body_z_periodic_share": float((per[cls == 0] > 0).mean()),
        "mirror_law_pixels_differ": int((rm["n"] != rl["n"]).sum()),
        "cut_edges": {"principal": int(m_p["cut_edges"]), "c_anchored": int(m_c["cut_edges"]), "lift_kernel_mu": int(m_k["cut_edges"]),
                      "lift_mu_modulus": int(m_a["cut_edges"]), "lift_band_edges_among_kernel_cut_edges": band_edges,
                      "lift_eligible_edges": [int(m_k["eligible_edges"]), int(m_a["eligible_edges"])]},
        "direction_rule": {"window_re_gamma": [0.0, 9.0], "kernel_escaping": float(esc_f.mean()), "rule_escaping": float(pred.mean()),
                           "agree": float((esc_f == pred).mean()), "by_re_gamma": by_re,
                           "classes_body_radial_stuck_other": [float((cls_f == k).mean()) for k in range(4)]}}
    d = E7["complex"][name]
    print("p = %s  (|p| = %.4f, arg p = %.2f degrees), c-plane of width 4, %d levels" % (name, abs(p), d["arg_p_degrees"], N_X))
    print("   escaping share: principal %.1f %%, lift %.1f %%, c-anchored %.1f %%; lift pixels out of limbs: %d"
          % (100 * d["escaping_share"]["principal"], 100 * d["escaping_share"]["lift"], 100 * d["escaping_share"]["c_anchored"], d["lift_unresolved"]))
    print("   not escaping, upper / lower half plane: lift %.1f / %.1f %%, principal %.1f / %.1f %%, c-anchored %.1f / %.1f %%"
          % tuple(100 * v for key in ("lift", "principal", "c_anchored") for v in d["non_escaping_upper_lower"][key]))
    print("   lift classes: body %.1f %%, radial escape %.1f %%, stuck at c %.1f %%, angle run away but not at c %.1f %%"
          % tuple(100 * v for v in d["lift_classes_body_radial_stuck_other"]))
    print("   of the %d pixels that do not escape and whose angle has run away, z_N = c (to 1e-9 in ln|z|) on %d; "
          "on the body z_n is periodic (period up to 6) on %.1f %% of %d pixels" % (away.sum(), (cls == 2).sum(), 100 * d["body_z_periodic_share"], d["body_pixels"]))
    print("   mirror law: the escape index of (conj c, conj p) differs from that of (c, p) on %d pixels" % d["mirror_law_pixels_differ"])
    print("   cut edges: principal %d, c-anchored %d, lift %d with the kernel's count and %d with the count from |w|; "
          "%d of the %d are band edges" % (m_p["cut_edges"], m_c["cut_edges"], m_k["cut_edges"], m_a["cut_edges"], band_edges, m_k["cut_edges"]))
    print("   direction rule on 0 < Re gamma < 9 (principal strip): the kernel escapes on %.1f %%, the rule on %.1f %%, they agree on %.2f %%"
          % (100 * esc_f.mean(), 100 * pred.mean(), 100 * (esc_f == pred).mean()))
    print("      by Re gamma: " + "; ".join("[%d, %d) %.2f %%" % (r_["re_gamma"][0], r_["re_gamma"][1], 100 * r_["agree"]) for r_ in by_re)
          + "; escape level equal where both escape, last three intervals: " + ", ".join("%.2f %%" % (100 * r_["level_equal"]) for r_ in by_re[2:]))
    row_ax[0].imshow(sl.palette(mu_p, phase=0.3), origin="lower", extent=ext_X, interpolation="bilinear")
    row_ax[0].set_title("p = %s, principal rule" % CTEX[name], fontsize=9)
    row_ax[1].imshow(cpicture(rl, cls, p), origin="lower", extent=ext_X, interpolation="bilinear")
    row_ax[1].set_title("lift (grey: z = c for ever)", fontsize=9)
    row_ax[2].imshow(sl.palette(rc["mu"], phase=0.3), origin="lower", extent=ext_X, interpolation="bilinear")
    row_ax[2].set_title("c-anchored rule", fontsize=9)
    row_ax[3].imshow(cpicture(rf, cls_f, p), origin="lower", extent=ext_F, aspect="auto", interpolation="bilinear")
    row_ax[3].contour(g_F.real, g_F.imag, pred.astype(float), levels=[0.5], colors="w", linewidths=0.7)
    row_ax[3].set_title(r"lift far out, $\gamma$-plane (1 < |c| < 8100); white: border of the direction rule", fontsize=9)
    row_ax[3].set_xlabel(r"Re $\gamma$", fontsize=8); row_ax[3].set_ylabel(r"Im $\gamma$", fontsize=8)
    for ax in row_ax:
        ax.tick_params(labelsize=7)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_complex_rules")

# %% [markdown]
# Each row of the figure is one exponent: the principal rule, the lift, the c-anchored rule, and the lift far out in the $\gamma$-plane.
#
# - **Three rules, three sets.** For $2 + 0.3i$ the escaping share of the window is 84.0 % (principal), 51.9 % (lift), 81.2 % (c-anchored); for $2 + i$ it is 60.7 %, 27.3 %, 60.4 %. All three are lopsided. Under the lift 94.7 % of the upper half plane does not escape and 1.5 % of the lower ($2 + 0.3i$); 99.9 % and 45.6 % for $2 + i$.
# - **Stuck at $c$.** Under the lift 39.1 % of the window ($2 + 0.3i$) and 43.0 % ($2 + i$) is a class that real exponents do not have: the angle has run away, $\lvert z^p\rvert = e^{\operatorname{Re}p\,\rho - \operatorname{Im}p\,\Theta}$ is zero, and $z_n = c$ for ever. Of the 140,642 and 154,946 pixels that do not escape and whose angle has run away, every one has $z_N = c$ to $10^{-9}$. There is no pixel whose angle runs away while $z$ wanders. E3 called this region winding; it is a fixed point.
# - **The body.** The pixels whose angle stays bounded are 9.0 % and 29.7 % of the window, and on 92.8 % and 96.3 % of them $z_n$ is periodic with a period up to 6.
# - **The direction rule (P6).** On $0 < \operatorname{Re}\gamma < 9$ the rule built from $w_n \approx p^{\,n-1}\gamma$ alone agrees with the kernel on 99.28 % of the pixels for $2 + 0.3i$ and 99.84 % for $2 + i$, and on 100.00 % beyond $\operatorname{Re}\gamma = 5$. Where both escape, the level is equal on 98 % to 100 % beyond $\operatorname{Re}\gamma = 2$. For $2 + i$ the direction turns by 26.6° per level, and only 7.0 % of that far field escapes: between $\lvert c\rvert = 1$ and $\lvert c\rvert = 8100$ almost every orbit is turned past 90° before it is large enough.
# - **The mirror law (P8).** The picture of $(\bar c, \bar p)$ is that of $(c, p)$: 0 pixels differ.
# - **The smooth count (P10).** The kernel divides $\ln\operatorname{Re}w_n$ by $\ln\lvert p\rvert$, and $\operatorname{Re}w$ turns. With that count the lift has 895 cut edges for $2 + 0.3i$ (the number of E3) and 599 for $2 + i$. Of these 716 and 493 are edges of escape bands at which the count from $\lvert w\rvert$ is continuous. With `sl.lift_mu_modulus` the lift has 207 and 85 cut edges. The principal rule has 4,992 and 6,678, the c-anchored rule 2,692 and 4,348.
#
# ### Results 5: a complex exponent on the sheets

# %%
# Complex exponents on the sheets: the tilted band, the arm into the origin, the c-anchored period.
RE_S, R_S = (-8.0, 6.0), 192
fig, axes = plt.subplots(2, 1, figsize=(13.6, 9.6))
for ax, (name, p) in zip(axes, CPLX.items()):
    g, ext = sl.sheet_grid(RE_S, (-3, 3), 420, R_S)
    res = clift(g, p)
    cls = cclasses(res, g, p)
    lam = (p - 1.0) * g                                                   # Lambda = (p - 1) gamma = log lambda
    pred = np.where(lam.imag < -math.pi, 1, np.where(lam.imag > math.pi, 2, 0))
    d = E7["complex"][name]
    d["sheets"] = {"re_gamma": list(RE_S), "rows": [], "band_prediction": [], "unresolved": int((res["nu"] > 0).sum())}
    print("p = %s, sheets -3 .. 3, %g < Re gamma < %g" % (name, RE_S[0], RE_S[1]))
    print("   sheet:        " + "       ".join("%+d" % k for k in range(-3, 4)))
    for q, label in ((0, "body    "), (1, "radial  "), (2, "stuck   ")):
        vals = [float((cls[(k + 3) * R_S:(k + 4) * R_S] == q).mean()) for k in range(-3, 4)]
        d["sheets"]["rows"].append({"class": label.strip(), "share_by_sheet": vals})
        print("   %s   " % label + "   ".join("%.3f" % v for v in vals))
    for cut in (-2.0, -4.0, -8.0):
        m = lam.real < cut
        d["sheets"]["band_prediction"].append({"re_lambda_below": cut, "pixels": int(m.sum()), "wrong": int((pred[m] != cls[m]).sum())})
        print("   tilted band, Re (p-1) gamma < %g: the class predicted from Im (p-1) gamma is wrong on %d of %d pixels" % (cut, (pred[m] != cls[m]).sum(), m.sum()))
    # sheets -8 .. 8
    g_w, _ = sl.sheet_grid((-4.0, 4.0), (-8, 8), 160, 96)
    sh = (clift(g_w, p, full=False)["n"] > 0).reshape(17, 96, 160).mean(axis=(1, 2))
    d["sheets"]["escaping_share_sheets_-8_to_8"] = [float(v) for v in sh]
    print("   escaping share on sheets -8 .. 8 (-4 < Re gamma < 4): " + " ".join("%.2f" % v for v in sh))
    # centres of level 2, and z_2 on a sheet
    d["level_2_centres"] = []
    for j in (-2, -1, 0, 1):
        gj = 1j * math.pi * (2 * j + 1) / (p - 1.0)
        z2 = abs(cmath.exp(p * gj) + cmath.exp(gj))
        d["level_2_centres"].append({"j": j, "gamma": gj, "sheet": int(round(gj.imag / TWO_PI)), "abs_c": math.exp(gj.real), "abs_z2": z2})
    print("   level-2 centres gamma_j = i pi (2j+1) / (p-1), j = -2 .. 1: |c| = " + ", ".join("%.4g" % v["abs_c"] for v in d["level_2_centres"])
          + "; on sheets " + ", ".join("%d" % v["sheet"] for v in d["level_2_centres"]) + "; |z_2| there at most %.1e" % max(v["abs_z2"] for v in d["level_2_centres"]))
    g0, _ = sl.sheet_grid((-2.0, 2.0), (0, 0), 60, 48)
    errs = {}
    for k in (-2, 1, 3):
        wk = sl.lift_orbit_np(g0 + TWO_PI * 1j * k, p, 2)[0]
        want = cmath.exp(TWO_PI * 1j * p * k) * np.exp(p * g0) + np.exp(g0)
        errs[k] = (float(np.max(np.abs(np.exp(wk[1]) - want) / np.abs(want))), abs(cmath.exp(TWO_PI * 1j * p * k)))
    d["z2_identity"] = {str(k): {"max_relative_error": v[0], "modulus_factor": v[1]} for k, v in errs.items()}
    print("   z_2 = e^(2 pi i p k) c^p + c on sheets -2, 1, 3: relative error at most %.1e; |e^(2 pi i p k)| = %s"
          % (max(v[0] for v in errs.values()), ", ".join("%.3g" % v[1] for v in errs.values())))
    # the arm into the origin: escaping share of the circle |c| = r on the principal sheet
    th = (np.arange(720) + 0.5) / 720 * TWO_PI - math.pi
    slope = p.imag / (p.real - 1.0)
    d["circles"] = []
    print("   circle |c| = r, principal sheet, escaping share:   ln r     lift    principal   c-anchored   predicted wedge")
    for lr in (-1.0, -2.0, -3.0, -4.0, -5.0, -6.0, -8.0, -12.0, -16.0, -21.0, -25.0):
        gg = (lr + 1j * th)[None, :]
        a = float((clift(gg, p, full=False)["n"] > 0).mean())
        b = float((sl.principal_escape(np.exp(gg), p, N_X)[1] > 0).mean())
        cc = float((sl.lifted_escape(gg, p, N_X, anchor="c", full=False)["n"] > 0).mean())
        wedge = min(1.0, max(0.0, -slope * lr / TWO_PI))
        d["circles"].append({"ln_r": lr, "lift": a, "principal": b, "c_anchored": cc, "predicted": wedge})
        print("                                                     %6.1f    %.3f     %.3f       %.3f        %.3f" % (lr, a, b, cc, wedge))
    d["whole_circle_escapes_below_ln_r"] = -TWO_PI * (p.real - 1.0) / p.imag
    # P9: the c-anchored rule and the period 2 pi i / (p - 1)
    T = TWO_PI * 1j / (p - 1.0)
    g_c, _ = sl.grid_gamma((-3.0, 3.0), (-math.pi, 3 * math.pi), 300)
    ra, rb = sl.lifted_escape(g_c, p, N_X, anchor="c"), sl.lifted_escape(g_c + T, p, N_X, anchor="c")
    r2pi = sl.lifted_escape(g_c + TWO_PI * 1j, p, N_X, anchor="c", full=False)
    both = (ra["n"] > 0) & (rb["n"] > 0)
    a6, b6 = sl.lifted_escape(g_c, p, 6, anchor="c"), sl.lifted_escape(g_c + T, p, 6, anchor="c")
    live = (a6["n"] == 0) & (b6["n"] == 0)
    dz = np.hypot((a6["rho"] - g_c.real) - (b6["rho"] - (g_c + T).real), TWO_PI * (((a6["t"] - g_c.imag / TWO_PI) - (b6["t"] - (g_c + T).imag / TWO_PI) + 0.5) % 1.0 - 0.5))
    d["c_anchored_period"] = {"T": T, "pixels": int(g_c.size), "index_differs_at_T": int((ra["n"] != rb["n"]).sum()),
                              "max_abs_dmu_where_both_escape": float(np.nanmax(np.abs(ra["mu"][both] - rb["mu"][both]))),
                              "index_differs_share_at_2_pi_i": float((ra["n"] != r2pi["n"]).mean()),
                              "log_zeta_6_max_difference": float(dz[live].max()), "pixels_compared_at_level_6": int(live.sum())}
    print("   c-anchored rule at gamma + T, T = 2 pi i / (p-1) = %.4f%+.4fi: log(z_6 / c) differs by at most %.1e (%d pixels); the escape index differs on "
          "%d of %d pixels (largest |d mu| %.2f where both escape); at gamma + 2 pi i it differs on %.1f %%"
          % (T.real, T.imag, dz[live].max(), live.sum(), (ra["n"] != rb["n"]).sum(), g_c.size, d["c_anchored_period"]["max_abs_dmu_where_both_escape"],
             100 * (ra["n"] != r2pi["n"]).mean()))
    ax.imshow(side(cpicture(res, cls, p)), origin="lower", extent=(ext[2] / math.pi, ext[3] / math.pi, ext[0], ext[1]), aspect=1.0 / math.pi,
              interpolation="bilinear")
    x = np.linspace(RE_S[0], RE_S[1], 50)
    for sgn in (-1, 1):
        ax.plot((sgn * math.pi - p.imag * x) / (p.real - 1.0) / math.pi, x, "w--", lw=0.9)
    yy = np.linspace(ext[2], ext[3], 50)
    ax.plot(yy / math.pi, p.imag * yy / (p.real - 1.0), "w:", lw=0.9)
    ax.plot([v["gamma"].imag / math.pi for v in d["level_2_centres"]], [v["gamma"].real for v in d["level_2_centres"]], "o", ms=4, mfc="none", mec="w")
    ax.set_xlim(ext[2] / math.pi, ext[3] / math.pi); ax.set_ylim(RE_S)
    ax.set_xlabel(r"Im $\gamma$ / $\pi$"); ax.set_ylabel(r"Re $\gamma$")
    ax.set_title(r"lift, p = %s, sheets -3 to 3. Dashed: Im (p-1)$\gamma$ = $\pm\pi$; dotted: Re (p-1)$\gamma$ = 0; circles: level-2 centres. Grey: z = c for ever"
                 % CTEX[name], fontsize=9)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_complex_sheets")

# %%
# The origin under the lift and under the principal rule, p = 2 + i: four windows, each ten times smaller.
p = CPLX["2+i"]
fig, axes = plt.subplots(2, 4, figsize=(16.0, 8.1))
ARM = {}
for j, width in enumerate((4.0, 0.4, 0.04, 0.004)):
    c, cx = sl.grid_c(0j, width, 400)
    gg = np.log(c)
    r = clift(gg, p)
    img = cpicture(r, cclasses(r, gg, p), p)
    ARM[width] = img
    n_pr = sl.principal_escape(c, p, N_X)
    axes[0, j].imshow(img, origin="lower", extent=cx, interpolation="bilinear")
    axes[0, j].set_title("lift, width %g: %.1f %% escape" % (width, 100 * (r["n"] > 0).mean()), fontsize=9)
    axes[1, j].imshow(sl.palette(n_pr[0], phase=0.3), origin="lower", extent=cx, interpolation="bilinear")
    axes[1, j].set_title("principal rule: %.1f %% escape" % (100 * (n_pr[1] > 0).mean()), fontsize=9)
    E7["complex"]["2+i"].setdefault("origin_zoom", []).append({"width": width, "lift_escaping": float((r["n"] > 0).mean()), "principal_escaping": float((n_pr[1] > 0).mean())})
    for ax in axes[:, j]:
        ax.tick_params(labelsize=6)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_origin")

# %% [markdown]
# - **The sheets are graded (P8).** On seven sheets the lift's picture goes from all escape to all stuck. For $2 + 0.3i$: sheets $-3$ to $-1$ escape on 100 %; sheet 0 is 41 % body, 48 % escape, 11 % stuck; sheet 1 is 88 % stuck; sheets 2 and 3 are stuck on 100 %. For $2 + i$ the change takes the sheets 0 to 2. The escaping share on sheets $-8 \dots 8$ is 1 on every sheet below 0 and 0 on every sheet above. The cause is the factor $e^{-2\pi\operatorname{Im}p\,k}$ in $\lvert c^p\rvert$ on sheet $k$: 43, 0.15, 0.0035 for $k = -2, 1, 3$ and $2 + 0.3i$; $2.9 \times 10^5$, 0.0019, $6.5 \times 10^{-9}$ for $2 + i$. The identity $z_2 = e^{2\pi i p k}c^p + c$ holds to $7 \times 10^{-15}$.
# - **The band is tilted (P7).** In the figure the black body lies between the dashed lines $\operatorname{Im}(p-1)\gamma = \pm\pi$, grey above, escape below, and the level-2 centres sit on the dotted line $\operatorname{Re}(p-1)\gamma = 0$ where the dashed lines cross it. For $\operatorname{Re}(p-1)\gamma < -2$ the class read from $\operatorname{Im}(p-1)\gamma$ alone is wrong on 44 of 242,465 pixels ($2 + 0.3i$) and 74 of 269,405 ($2 + i$); below $-8$ on none. For a real exponent this is the horizontal band $\lvert\operatorname{Im}\gamma\rvert < \pi/(p-1)$ of E3. The natural coordinate is $\Lambda = (p-1)\gamma = \log c^{\,p-1}$, and a complex $p$ turns it against the sheets.
# - **An escaping arm reaches the origin.** On a small circle $\lvert c\rvert = r$ of the principal sheet the lift escapes on the share $-\operatorname{Im}p\,\ln r/(2\pi(\operatorname{Re}p-1))$: 0.239, 0.382, 0.764 measured against 0.239, 0.382, 0.764 predicted at $\ln r = -5, -8, -16$ for $2 + 0.3i$, and 0.637, 0.796, 0.956 against 0.637, 0.796, 0.955 at $\ln r = -4, -5, -6$ for $2 + i$. The whole circle should escape below $\ln r = -20.9$ and $-6.28$; it does at $-21$ and at $-8$ (95.6 % at $-6$ for $2 + i$). The second figure shows it for $2 + i$: the escaping share of the window grows from 27.3 % at a width of 4 to 99.9 % at 0.004, where the principal rule has none. Under the principal rule and the c-anchored rule a circle with $\ln r \le -5$ does not escape at all.
# - **The c-anchored rule has a slanted period, but its picture has not quite (P9).** Shifted by $T = 2\pi i/(p-1)$ the orbit of $\zeta = z/c$ is the same: $\log(z_6/c)$ agrees to $2 \times 10^{-12}$ on 160,000 pixels. The escape index nevertheless differs on 4,436 of 188,400 pixels ($2 + 0.3i$) and 5,173 ($2 + i$), with a smooth count that differs by at most 0.13 and 0.32. The escape test is on $\lvert z\rvert = \lvert c\rvert\lvert\zeta\rvert$, and $T$ has a real part, so $\lvert c\rvert$ changes by $e^{1.73}$ and $e^{3.14}$. For a real exponent $T$ is imaginary and the period is exact (E3). At $\gamma + 2\pi i$ the index differs on 41.5 % and 28.2 %.
#
# ### Results 6: seams around a centre

# %%
# Seams around a centre of z_2: the arms of level 3, followed from r = e^-14 to e^-4.
def arms_at(p, g_star, s, nphi=14400):
    """Angles on the circle gamma* + e^(s + i phi) where arg X_2 crosses +-pi with |X_2| >= 1 (a seam of level 3 of the lift),
    and the angles where w_2 itself jumps (the seam of level 2)."""
    phi = (np.arange(nphi) + 0.5) / nphi * TWO_PI - math.pi
    g = g_star + np.exp(s + 1j * phi)
    w2 = sl.lift_orbit_np(g, p, 2)[0][1]
    g_pr = g.real + 1j * (g.imag - TWO_PI * np.ceil((g.imag - math.pi) / TWO_PI))
    dlog = g_pr - p * w2                                             # log X_2 on some sheet
    a = dlog.imag - TWO_PI * np.ceil((dlog.imag - math.pi) / TWO_PI)
    jump = np.abs(np.diff(np.concatenate([a, a[:1]]))) > math.pi
    lvl2 = np.abs(np.diff(np.concatenate([w2.imag, w2.imag[:1]]))) > math.pi
    return phi[jump & (dlog.real > 0) & ~lvl2], phi[lvl2]


def follow_arms(p, g_star, s_vals):
    first, l2 = arms_at(p, g_star, s_vals[0])
    paths, l2_angles = [[v] for v in first], [l2]
    for s in s_vals[1:]:
        cur, l2 = arms_at(p, g_star, s)
        l2_angles.append(l2)
        for path in paths:
            if path[-1] is None or len(cur) == 0:
                path.append(None)
                continue
            dd = np.angle(np.exp(1j * (cur - path[-1])))
            path.append(path[-1] + dd[np.argmin(np.abs(dd))] if np.abs(dd).min() < 0.5 else None)
    return paths, l2_angles


S_VALS = np.linspace(-14.0, -4.0, 81)
E7["seam_spirals"] = []
print("exponent     arms of level 3   d phi / d ln r of each arm (largest deviation from a straight line, rad)     predicted   level-2 seam: spread of its angle")
for name, p in (("2 + 0.3i", 2 + 0.3j), ("2 + i", 2 + 1j), ("2.5 + 0.5i", 2.5 + 0.5j), ("3 + 2i", 3 + 2j), ("2.5", 2.5 + 0j)):
    g_star = -1j * math.pi / (p - 1.0)                                # the level-2 centre j = -1, on the principal sheet
    paths, l2_angles = follow_arms(p, g_star, S_VALS)
    slopes, devs = [], []
    for path in paths:
        ok = np.array([v is not None for v in path])
        if ok.sum() < 40:
            continue
        ph, ss = np.array([v for v in path if v is not None]), S_VALS[ok]
        sl_, ic = np.polyfit(ss, ph, 1)
        slopes.append(float(sl_)); devs.append(float(np.abs(ph - sl_ * ss - ic).max()))
    spread = float(np.ptp([v[0] for v in l2_angles])) if all(len(v) == 1 for v in l2_angles) else float("nan")
    E7["seam_spirals"].append({"p": p, "centre": g_star, "arms": len(paths), "slopes": slopes, "largest_deviation_rad": devs,
                               "predicted": -p.imag / p.real, "level_2_seam_angle_spread": spread})
    print("%-12s       %d           %-62s  %+.4f      %.1e"
          % (name, len(paths), ", ".join("%+.4f (%.3f)" % sd for sd in zip(slopes, devs)), -p.imag / p.real, spread))

# the same in a picture: a log-polar chart at the centre, p = 2 + i
p = CPLX["2+i"]
g_star = -1j * math.pi / (p - 1.0)
S_, PH_ = np.meshgrid(np.linspace(-9.0, -0.5, 640), (np.arange(480) + 0.5) / 480 * TWO_PI - math.pi)
g_lp = g_star + np.exp(S_ + 1j * PH_)
r_lp = clift(g_lp, p)
mu_lp, n_lp = sl.principal_escape(np.exp(g_lp), p, N_X)
fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.6))
axes[0].imshow(cpicture(r_lp, cclasses(r_lp, g_lp, p), p), origin="lower", extent=(-9, -0.5, -180, 180), aspect="auto", interpolation="bilinear")
ss = np.linspace(-9.0, -3.2, 10)
axes[0].plot(ss, -150.0 - math.degrees(0.5) * (ss + 2.8), "w:", lw=1.0)
axes[0].set_title("lift, p = 2 + i, around the level-2 centre c = -0.208i. Dotted: slope -Im p / Re p", fontsize=9)
axes[1].imshow(sl.palette(mu_lp, phase=0.3), origin="lower", extent=(-9, -0.5, -180, 180), aspect="auto", interpolation="bilinear")
axes[1].set_title("principal rule, the same chart", fontsize=9)
for ax in axes:
    ax.set_xlabel("ln r (distance from the centre, in the $\\gamma$-plane)"); ax.set_ylabel("direction $\\phi$ (degrees)"); ax.tick_params(labelsize=7)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_seam_spirals")
E7["seam_spirals_chart"] = {"p": p, "centre": g_star, "lift_escaping": float((r_lp["n"] > 0).mean()), "principal_escaping": float((n_lp > 0).mean())}
print("log-polar chart, p = 2 + i: under the lift %.1f %% of the chart escapes, under the principal rule %.1f %%"
      % (100 * (r_lp["n"] > 0).mean(), 100 * (n_lp > 0).mean()))

# %% [markdown]
# - **The seams of the next level are logarithmic spirals (P11).** Around the level-2 centre on the principal sheet two or three seams of level 3 run in. Followed over ten e-folds of the radius ($r = e^{-14}$ to $e^{-4}$) each is a straight line in the log-polar chart, to 0.03 rad at worst, with the slope $-\operatorname{Im}p/\operatorname{Re}p$: $-0.1493$ and $-0.1507$ for $2 + 0.3i$ (predicted $-0.1500$), $-0.5008$ and $-0.4992$ for $2 + i$ ($-0.5$), $-0.2000$ and $-0.1990$ for $2.5 + 0.5i$ ($-0.2$), three arms near $-0.666$ for $3 + 2i$ ($-0.6667$), and $+0.0012$ and $-0.0007$ for the real exponent 2.5.
# - **The seam of the centre's own level is a straight ray** for every exponent: it has the same direction on all 81 circles.
# - **In the picture.** The left panel is the lift's escape count around the centre $c = -0.208i$ of $2 + i$, in the chart $(\ln r, \phi)$. The slanted edges are the two seams of level 3; the dotted line has the predicted slope. The horizontal edge at 135° is the seam of level 2. A full turn of a spiral takes a factor $e^{4\pi} = 2.9 \times 10^5$ in the radius for $2 + i$ and $e^{42}$ for $2 + 0.3i$, so in an ordinary picture the arms look bent, not coiled. Under the lift all of this chart escapes: the centre lies in the arm of Results 5. Under the principal rule 2.9 % of it does, and its cuts are the straight rays $z_n \in \mathbb{R}^-$.
#
# ### Results 7: every branch in one picture

# %%
# Views: every branch of tetration in one picture (the spiral view of E6), and the hand-over files.
X0_V, DX_V, N_V = -2.8, 5.0, 600
zeta, ext_z = sl.grid_c(0j, 2.0, 800)
g_V, turn_V = sl.spiral_gamma(zeta, X0_V + DX_V, X0_V, DX_V)
res_V = sl.exp_escape(g_V, N_V, tol=1e-6)
img_V = atlas_rgb(res_V)
E7["spiral_view"] = {"x0": X0_V, "dx": DX_V, "gamma_a": X0_V + DX_V, "levels": N_V, "turns": [int(turn_V.min()), int(turn_V.max())],
                     "strips": [float(np.nanmin(g_V.imag) / TWO_PI), float(np.nanmax(g_V.imag) / TWO_PI)],
                     "escaping": float((res_V["n"] > 0).mean()), "no_cycle": float(((res_V["n"] == 0) & (res_V["per"] == 0)).mean())}
print("spiral view of tetration: strip %.1f <= Re gamma < %.1f, turns %d .. %d, Im gamma from %.1f to %.1f sheets; escaping %.1f %%, no cycle found %.1f %%"
      % (X0_V, X0_V + DX_V, turn_V.min(), turn_V.max(), E7["spiral_view"]["strips"][0], E7["spiral_view"]["strips"][1],
         100 * E7["spiral_view"]["escaping"], 100 * E7["spiral_view"]["no_cycle"]))
fig, ax = plt.subplots(figsize=(8.6, 8.6))
ax.imshow(img_V, origin="lower", extent=ext_z, interpolation="bilinear")
ax.set_title(r"tetration, all branches: the strip %.1f $\leq$ Re $\gamma$ < %.1f wrapped with its sheets (sl.spiral_gamma)" % (X0_V, X0_V + DX_V), fontsize=9)
ax.tick_params(labelsize=7)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E7_spiral")


def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


PERIOD_NOTE = "escaping pixels by the smooth count (sl.palette, period 8, 'ember'); the others by the period of their cycle (atlas_rgb in entry E7)"
sl.add_candidate("E7_tetration_spiral", "E7",
                 {"map": "tetration", "view": "spiral (sl.spiral_gamma)", "x0": X0_V, "dx": DX_V, "gamma_a": X0_V + DX_V, "zeta_center": [0.0, 0.0],
                  "zeta_width": 2.0, "max_iter": N_V, "kernel": "sl.exp_escape(gamma, 600, tol=1e-6)", "backend": "float64 (the map is entire)",
                  "colouring": PERIOD_NOTE},
                 thumb(img_V, "E7_cand_tetration_spiral", (480, 480)),
                 "Every branch of c^z in one picture: the convergent power tower (cream) sits on the principal branch only, and each turn "
                 "inwards is the next branch, with its own fingers.")
strip_img = side(atlas_rgb(res_T))
sl.add_candidate("E7_exp_atlas", "E7",
                 {"map": "tetration", "view": "gamma (unrolled, shown on its side)", "re": list(RE_T), "sheets": [-2, 2], "max_iter": N_T,
                  "kernel": "sl.exp_escape", "grid": "sl.sheet_grid(re, sheets, 400, 256)", "colouring": PERIOD_NOTE},
                 thumb(strip_img, "E7_cand_exp_atlas", (1280, int(round(1280 * strip_img.shape[0] / strip_img.shape[1])))),
                 "Five branches of tetration side by side, coloured by the period of the tower: an atlas of the exponential family. "
                 "Neighbouring strips look alike and never repeat.")
sl.add_candidate("E7_kappa_chart", "E7",
                 {"map": "exp(v) + kappa (tetration in the chart kappa = log log c)", "view": "kappa", "re": [-3.0, 3.6], "im": ["-pi", "pi"],
                  "max_iter": N_C, "kernel": "sl.exp_escape(np.exp(kappa), 400) or sl.kappa_escape", "colouring": PERIOD_NOTE,
                  "overlay": "curves Im e^kappa = (2k+1) pi, the borders of the branches of c^z"},
                 thumb(atlas_rgb(res_kap), "E7_cand_kappa_chart", (480, int(round(480 * kap.shape[0] / kap.shape[1])))),
                 "One period of the exponential family: the tetration picture of the chat is the part of it between the two innermost white curves.")
sl.add_candidate("E7_complex_arm", "E7",
                 {"map": "power", "p": "2+i", "view": "c", "center": [0.0, 0.0], "width": 0.4, "max_iter": N_X, "branch": "z-anchored lift, pointwise",
                  "backend": "exact", "colouring": "sl.palette(sl.lift_mu_modulus(res, p), phase=0.3); body black; z = c for ever grey"},
                 thumb(ARM[0.4], "E7_cand_complex_arm", (480, 480)),
                 "A complex exponent under the lift: the body of the set is cut off by a logarithmic spiral, and an escaping arm winds into c = 0. "
                 "Plain, but it is the picture of the tilted band.")
E7["defaults"] = {"tetration_kernel": "sl.exp_escape(gamma, max_iter) on any strip of gamma; float64, no sheet arithmetic",
                  "exponential_chart": "kappa = log gamma: sl.exp_escape(np.exp(kappa), n), or sl.kappa_escape(kappa, n)",
                  "interior_colouring": "period of the cycle (per) shaded by ln|multiplier| (lam)",
                  "complex_p_smooth_count": "sl.lift_mu_modulus(res, p)", "complex_p_backend": "exact (rational Re p) or fixed"}
sl.save_result("E7", E7)
print("wrote results/E7.json and four gallery candidates")

# %% [markdown]
# The spiral view of E6 works for tetration as it stands: `sl.spiral_gamma` hands out $\gamma$, and the kernel takes any $\gamma$. The strip $-2.8 \le \operatorname{Re}\gamma < 2.2$ is wrapped with its sheets; $\operatorname{Im}\gamma$ runs from $-1.0$ to 1.9 sheets in the picture (turns $-1$ to 1). The cream heart is the convergent tower, on the turn of the principal branch and nowhere else. The hard arc through the picture is the edge of the spiral, where the right end of the strip meets the left end one sheet lower. 21 % of the picture escapes and 5 % has no cycle up to period 64.
#
# **Verdict.**
#
# **Why do the tetration and exponential pictures look alike? Because they are one picture in two charts.**
#
# - $c^z = e^{\gamma z}$ with $\gamma = \log c$, and with $\kappa = \log\gamma$ the lifted orbit is the singular orbit of $v \mapsto e^v + \kappa$. A kernel written for that family returns the escape index of the tetration kernel on all but 113 of 770,400 pixels, and E1's tetration kernel fed $c = \exp(\exp\kappa)$ returns the $\kappa$-picture on all but 37 of 558,312.
# - The map between the charts is conformal, so small windows match up to a turn and a scale (none of the calm pixels differ at a side of 0.003, 0.09 % at 0.0125). Whole pictures do not match: 32 % of the calm pixels differ at a side of 1.6.
# - This explains the remark in the chat as far as the mathematics goes. The two posted pictures are cut off in the screenshot and were not compared.
#
# **What do the other branches look like?**
#
# - Branch $k$ of $c^z$ is strip $k$ of $\gamma$, a different parameter of the same family. No branch but the principal one has a convergent tower. A branch $k \ne 0$ is lopsided (period 3 on one side of the real axis, stripes of escape and period 4 on the other), shows its seam on the negative real axis, and is the mirror image of branch $-k$.
# - Neighbouring strips look alike (autocorrelation 0.75 at one sheet) and no two are equal (7.5 % to 30 % of the pixels differ between neighbours).
#
# **What is different about exponentials?**
#
# - The lifted map $w \mapsto \gamma e^w$ is entire. The sheet index of $z_n$ can be read off and reaches $10^{21}$, but the map does not use it. So there is nothing to continue, no horizon in float64 (0 of 1,180,800 pixels flagged), and no winding class: an orbit that swings far out is captured near zero and starts again (139,916 of 139,916 captured pixels have the period $n + 1$).
# - The power map feeds the index back, multiplied by $p$. An integer $p$ sends whole turns to whole turns, and nothing shows. A real non-integer $p$ leaves a fraction of a turn: the twists of E6. A complex $p$ also leaves a factor in the modulus.
#
# **A complex exponent.**
#
# - The sheet changes the modulus of $c^p$ by $e^{-2\pi\operatorname{Im}p}$ per sheet. Under the lift the sheets run from all escape to all stuck at $c$, the trapped band is tilted ($\lvert\operatorname{Im}(p-1)\gamma\rvert < \pi$), an escaping arm reaches $c = 0$, and far out a simple rule on the direction of $w$ decides (99.3 % and 99.8 %). The seams around a centre are logarithmic spirals of slope $-\operatorname{Im}p/\operatorname{Re}p$.
# - The lift is the wrong rule for a picture of a complex exponent: 39 % to 43 % of the usual window is the flat class "stuck at $c$". The principal rule and the c-anchored rule keep the angle bounded and draw a torn Multibrot set.
#
# **Claims.**
#
# | Clause of C7 and of the E7 prediction | Outcome |
# |---|---|
# | Tetration $z \mapsto c^z$ is $z \mapsto e^{\gamma z}$, single-valued in $\gamma$ | Confirmed. On the cover it is $w \mapsto \gamma e^w$, entire. The kernel on $\gamma = \operatorname{Log}c$ is E1's kernel on all but 62 of 360,000 pixels |
# | The c-plane picture is the image under $\exp$ of one strip of the exponential family's parameter plane | Confirmed: 37 of 558,312 pixels differ inside the strip; outside it the picture is another one (78.6 % equal) |
# | The other strips are its other branches | Confirmed, and drawn: no fixed point off the principal strip (0 pixels on four strips), lopsided, seam visible on 175 to 186 of 210 pixel pairs |
# | With $\kappa = \log\gamma$ it is also $z \mapsto e^z + \kappa$ | Confirmed: 113 of 770,400 pixels differ with the matched bailout $46 + \operatorname{Re}\kappa$; 99.92 % equal with the fixed bailout 46 |
# | This is why the two pictures in the chat look alike | Supported. Small windows match (0 calm pixels differ at a side of 0.003); the chat's own pictures could not be compared |
# | For complex $p$ the sheet index changes the modulus and the picture becomes strongly asymmetric | Confirmed for all three rules. Under the lift: 94.7 % against 1.5 % of the two half planes do not escape ($2 + 0.3i$), and the sheets run from all escape to all stuck |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | The lift is entire; the sheet index is an output; no horizon | Confirmed: `mpmath` 200 of 200; 0 of 1,180,800 pixels flagged, with sheet indices up to $1.6 \times 10^{21}$ |
# | P2 | $w_n = E_\kappa^{\,n}(\kappa) - \kappa$; branch $k$ is a band of the $\kappa$-plane | Confirmed: 113 of 770,400 and 37 of 558,312 pixels differ |
# | P3 | $z_2$ gains $e^{2\pi i k c}$; mirror pairs; visible seam; no period | Confirmed ($1.6 \times 10^{-14}$; 0 of 25,600; 186 of 210). Not predicted: a rhythm of one sheet, autocorrelation 0.75, and neighbours that grow alike (27 % down to 7.5 %) |
# | P4 | No period 1 off the principal strip; period 2 where $\lvert\gamma\rvert^2\lvert c\rvert < 1$ | Confirmed (0 pixels; largest $\lvert\operatorname{Im}\gamma\rvert$ 1.90 against the bound 2.107). The period-2 estimate is right on 92.5 % to 99.7 % of its region and 5 % of the rest |
# | P5 | Capture gives the period $n + 1$; far out the first large $\lvert\operatorname{Re}w\rvert$ decides; no winding class | Confirmed where it can be measured: 139,916 of 139,916; 95.4 % decided right of $\operatorname{Re}\gamma = 3$. A cycle is found on 94.5 % of the pixels that do not escape; the other 5.5 % are undecided at period 64 |
# | P6 | The direction rule; every runaway orbit that does not escape ends at $z = c$ | Confirmed: 99.28 % and 99.84 %; 140,642 of 140,642 and 154,946 of 154,946 |
# | P7 | Tilted band; an escaping arm into the origin | Confirmed: 44 of 242,465 and 74 of 269,405 pixels wrong; wedge shares to three decimals from $\ln r = -5$ on; the whole circle escapes at $\ln r = -21$ and $-8$ (predicted from $-20.9$ and $-6.28$) |
# | P8 | $z_2 = e^{2\pi i p k}c^p + c$; monotone in $k$; centres; mirror law | Confirmed ($7 \times 10^{-15}$; 1 below sheet 0 and 0 above it; 0 pixels) |
# | P9 | The c-anchored picture has the period $2\pi i/(p-1)$: 0 pixels differ | Refuted as stated. The orbit of $z/c$ has that period ($2 \times 10^{-12}$); the escape index differs on 2.4 % and 2.7 % of the pixels, because the test is on $\lvert z\rvert$ and the period has a real part |
# | P10 | The kernel's count steps at band edges; the count from $\lvert w\rvert$ does not | Confirmed: 895 → 207 and 599 → 85 cut edges; 716 and 493 were band edges |
# | P11 | Seams spiral with the slope $-\operatorname{Im}p/\operatorname{Re}p$ | Confirmed for four complex exponents and one real one, to 0.002 in the slope |
#
# **Refuted and abandoned along the way.**
#
# - *P9 as stated.* A period of the orbit is a period of the picture only if it leaves $\lvert c\rvert$ alone.
# - *"Winding" as the name of the lift's large non-escaping region for $2 + 0.3i$* (E3). The angle does run away, but $z_n$ is $c$ exactly: a fixed point, the complex-exponent relative of the Pisot effect of E6.
# - *The kernel's `nw` flag as the class of a pixel for a complex exponent.* It tests the horizontal band $\lvert\Theta\rvert \le \pi/(\operatorname{Re}p - 1)$, and the band is tilted. Classes are read from $\lvert w_N\rvert$ and $\rho_N$.
# - *The escape count from $\operatorname{Re}w$ as the smooth count of the lift for a complex exponent.* Four fifths of its cut edges are band edges.
# - *Capture as the bulk of the interior of scene D.* On the principal strip period 3 alone fills 23 % and the captured pixels of every period together 17 %; near the origin $z_2$ is small, not zero.
# - *Pixel-for-pixel difference as the measure of likeness in the side-by-side.* In dust it stays near 40 % at every magnification. Replaced by calm pixels.
# - *A first centre for the side-by-side inside the cream region* (nothing to compare), and 400 levels there (a wide grey band beside the cream region; 1,500 levels and a tolerance of $10^{-6}$ are used).
# - *Following the arms of a centre by sorting their angles.* It breaks where an arm passes $\phi = \pm\pi$ (slope $+0.10$ instead of $-0.50$ for $2 + i$ in exploration). Replaced by a tracker that follows each arm.
# - *The palette of E3 for the lift's far field.* Low escape counts came out the colour of the non-escaping class. A phase shift of 0.3 and a grey class are used.
# - *Not run:* the stretch goal $z \mapsto z^z + c$; an orbit-trap colouring like the one of the chat; Julia sets of the exponential family; a rule anchored to a reference orbit for tetration (E5's pattern), which has nothing to choose after the strip; a kernel with complex twists for the sheets of a complex exponent (the exact lift draws them as they are); Rychveldir's remark on $\sin$ and $\cos$.
#
# **Carried forward.**
#
# - **The tools.** `sl.exp_escape(gamma, max_iter)` for tetration on any strip, in float64; `sl.kappa_escape` for the chart $\kappa$; `sl.exp_orbit_mp` as reference; `sl.lift_mu_modulus(res, p)` for a complex exponent. `atlas_rgb`, `cclasses`, `cpicture` and `direction_rule` live in this entry.
# - **For the final solution (F1).** Tetration and the exponential family need no continuation mode. Their only branch parameter is the strip $k$, and the view is one of three charts ($c$, $\gamma$, $\kappa$). For a complex exponent the lift is not a usable picture; the principal or the c-anchored rule is, with cuts that cannot be removed (E2, E4). The scoreboard line for C7: confirmed in every clause, the last one supported. C5 gets one more reading: for a complex exponent a runaway angle ends in a fixed point at $c$ or in escape, never in a bounded wandering orbit. The one-sentence theory can say what the trouble is: the sheet index is fed back through a multiplication by a non-integer.
# - **For E8.** Tetration gives a twist that depends on the place, $e^{2\pi i k c}$ at level 2, and nothing after it: the sheet index is not fed back, so there is no hash along $n$ in it. The sheet index as an output (the external address, up to $10^{21}$) is periodic on every cycle. A complex exponent is the member of the twist family whose twists have a modulus: $e^{2\pi i p^n k}$ scales $c$ as well as turning it.
# - **For E9.** An interior worth colouring: the period of the cycle, shaded by $\ln\lvert\text{multiplier}\rvert$ (`per` and `lam` of `sl.exp_escape`; `atlas_rgb` here). For a complex exponent use `sl.lift_mu_modulus` under the lift, and give the class "stuck at $c$" a colour of its own.
# - **Gallery candidates:** `E7_tetration_spiral` (every branch of $c^z$ in one picture), `E7_exp_atlas` (five strips coloured by period), `E7_kappa_chart` (one period of the exponential family with the borders of the branches), `E7_complex_arm` (the lift of $z^{2+i} + c$ at the origin). The side-by-side of Results 3 at a side of 0.1 would make a pair.
