# %% [markdown]
# ## E3 — Lifted iteration and the precision horizon
#
# **Question.** Rychveldir asks in screenshot 0.1 for branch consistency. The plan's answer (section 1.3) is to stop choosing a branch at every step: keep $w = \log z$ with its unwrapped angle, so that the power $z^p = e^{p w}$ is never cut. Does that fix the cuts that E1 measured? And since the unwrapped angle grows like $p^{\,n}$, how deep can float64 be trusted (section 1.5)?
#
# **Prediction** (claims C2, C3, C5, copied from the plan before running): the cut metric falls sharply against E1; the cuts that remain are arcs between the centres of E2; float64 fails near $28 / \ln\lvert p\rvert$ iterations.
#
# - *C2.* For integer $p$ the lifted iteration reproduces the classic set exactly and does not depend on the sheet of $\gamma$; $B$ is the classical Böttcher coordinate.
# - *C3.* For non-integer $p$ the z-anchored lift is the true analytic continuation on the exterior region connected to $\operatorname{Re}\gamma \to +\infty$. Its cuts are short arcs from zeros of $z_{n+1}$ to zeros of $z_n$; none run to infinity.
# - *C5.* $\Theta_{n+1} = p\,\Theta_n + \alpha_n$ with $\lvert\alpha_n\rvert < \pi$. Outside the band $\lvert\Theta\rvert \le \pi/(p-1)$ the unwrapped angle grows like $p^{\,n}$ even when $\lvert z\rvert$ stays bounded ("winding escape"). Every attracting cycle of the lifted system lies inside the band.
#
# Six sharper predictions were derived on paper at the start of this session, before anything in this entry was computed:
#
# 1. **Q1, where the lift is cut.** Exactly where $X_n = c / z_n^{\,p}$ lies in $(-\infty, -1]$, that is where $1 + X_n = z_{n+1} / z_n^{\,p}$ is negative real. Such a seam joins a zero of $z_{n+1}$ ($X_n = -1$) to a zero of $z_n$ ($X_n = -\infty$), so the seams form trees rooted at $c = 0$.
# 2. **Q2, a seam-free radius.** A seam needs $\lvert z_n\rvert^{p} \le \lvert c\rvert$. For $\lvert c\rvert \ge 2^{1/(p-1)}$ induction gives $\lvert z_n\rvert \ge \lvert c\rvert$ for every $n$, so there is no seam at any depth. The radius is 1.587 for $p = 2.5$, 3.07 for $\varphi$ and 2 for $p = 2$.
# 3. **Q3, the c-anchored variant.** It keeps $\Theta_n$ within $\pi$ of $\operatorname{Im}\gamma$. It is therefore the principal rule with the cut of the z-plane turned to the ray opposite $c$; its cuts are $z_n / c \in \mathbb{R}^-$ and reach infinity (level 2 along $\operatorname{Im}\gamma = (2j+1)\pi/(p-1)$); it has no winding escape and no horizon. No gain over E1 is expected.
# 4. **Q4, the trapped band.** As $\operatorname{Re}\gamma \to -\infty$ the orbits that stay in the band are exactly those with $\lvert\operatorname{Im}\gamma\rvert < \pi/(p-1)$: the sector $\lvert\arg c\rvert < 120^\circ$ for $p = 2.5$, $291^\circ$ for $\varphi$, exactly the principal sheet for $p = 2$. Outside it the orbit stays near $c$ while its sheet index grows like $p^{\,n}$.
# 5. **Q5, the horizon is per pixel.** Float64 loses the phase when $2^{-53}\,\lvert p\,\Theta_n\rvert$ passes the tolerance, about $30 / \ln p$ levels after the orbit leaves the band. Orbits that stay in the band, and orbits that escape radially soon, have no horizon. Every false escape of section 1.8 is a pixel of the first kind.
# 6. **Q6, noise.** For non-integer $p$ the region that is winding-escaped but radially bounded, outside $\lvert c\rvert = c^*(p)$, is not interior: exact arithmetic gives pixel-scale noise in the escape count there, and float64 gives different noise with the same statistics. For integer $p$ the same region is true interior and only float64 leaks.
#
# What was already known when these were written: the loci of the principal rule (E1), the centres under both rules and the number of seams the lift meets on five circles up to level 8 (E2: 28, 8, 0, 0, 0), the continuation routine of E2, and the false escapes of the float64 reference (section 1.8). No lifted picture had been rendered.
#
# Decisions taken on paper, because the plan left them open.
#
# - **The level of a seam** is the index $m$ of the $w_m$ that jumps by $2\pi i$ across it. $z_m$ itself is continuous there; for non-integer $p$ it is $z_{m+1}$ that jumps. With this convention the locus "$z_m \in \mathbb{R}^-$" of E1 is also a seam of level $m$.
# - **The sheet index** is kept as $\Theta / 2\pi = k + t$ with $k$ an integer of unlimited size (limbs of 30 bits) and $t$ a float in $(-\tfrac12, \tfrac12]$. For $p = a/b$ write $a\,k = Q\,b + R$: the phase needs only $R/b$, and $Q$ carries forward. This is option 1 of section 1.5.
# - **The plan's stretch goal for irrational $p$** was built as a third backend: $p$ as a fixed-point number with as many bits as the depth needs, and $p\,k$ as a multi-limb product. Double-double was not attempted, because the fixed-point backend covers everything it would.
# - **"Unresolved" is decided per pixel, not per depth**: a pixel is flagged at the first level at which the phase of $X_n$ is needed ($\lvert X_n\rvert \ge e^{-36}$) while $\lvert p\,\Theta_n\rvert$ exceeds `THETA_SAFE` $= e^{28}$.
#
# **Method.**
#
# 1. Build `lifted_escape` with three backends (float64, exact rational, fixed point) and two rules (z-anchored, c-anchored). Check the backends against `mpmath` beyond the float64 horizon, and against the classic iteration for $p = 2, 3$ (C2).
# 2. Measure the horizon: float64 against `mpmath` on a small grid for $p = 2.5$ and $\varphi$.
# 3. Look at scene A under every rule.
# 4. Map the seams of the lift, test Q1 at every centre of E2, test Q2 on circles, and repeat the pre-check of section 1.6.
# 5. Score every rule with the cut metric of E1 on scenes A to C, and count the seams themselves.
# 6. Identify the c-anchored rule.
# 7. Compare the lift with the continuation of E2 along rays from infinity (C3).
# 8. Classify pixels into radial escape, trapped and winding escape (C5), and look at the winding region (Q6).

# %%
sl.show_source(sl.lifted_escape_kernel, sl.lifted_escape_exact_kernel)

# %% [markdown]
# Both kernels follow section 1.3. The first keeps $w$ as a complex float and counts on the unresolved flag. The second keeps the angle as $k + t$: each step multiplies the integer $k$ by $p$ exactly (`_limbs_mul_small` and `_limbs_divmod_small` for $p = a/b$, `_limbs_mul_fixed` for any other real $p$), forms the phase of $X_n$ from the fractional part alone, and folds the integer part of the new angle back into $k$. `sl.lifted_escape(gamma, p, max_iter, anchor, backend, exact_p)` wraps them and returns, per pixel: `mu` and `n` (radial escape, as in E1), `nw` (first level outside the band, 0 if none), `nu` (0 if resolved, otherwise the level at which the pixel stopped being), `b` $= w_n / p^{\,n-1}$ at the last level, and `rho`, `t` ($\ln\lvert z_n\rvert$ and the angle of $z_n$ in turns, at that level).
#
# ### Results 1: three backends, and the integer case (C2)
#
# The reference is `sl.lift_orbit_mp`, the pointwise rule in `mpmath` with 80 digits. The depths (60 to 120 levels) are beyond the float64 horizon, so agreement here cannot be an accident of rounding.

# %%
from fractions import Fraction

import mpmath as mp
from scipy import ndimage

P = 2.5
TWO_PI = 2.0 * math.pi
R0 = 2.0 ** (1.0 / (P - 1.0))                      # prediction Q2: no seam of the lift outside this radius
E3 = {"session": "E3", "date": "2026-12-18"}       # everything that goes to results/E3.json


def mp_final(gamma, p, depth, dps=80):
    """mpmath reference: escape index, ln|z| and angle / 2 pi mod 1 at the last level reached."""
    ws = sl.lift_orbit_mp(gamma, p, depth, dps=dps)
    with mp.workdps(dps):
        n = len(ws) if ws[-1].real > sl.ESCAPE_RHO else 0
        t = ws[-1].imag / (2 * mp.pi)
        t = t - mp.ceil(t - mp.mpf(1) / 2)
        return n, float(ws[-1].real), float(t)


# (a) The backends against mpmath, at depths beyond the float64 horizon. 300 random points with
# |c| between 0.22 and 1.35 on the sheets k = 0 and 1 (Im gamma between -pi and 3 pi).
rng = np.random.default_rng(3)
sample = (rng.uniform(-1.5, 0.3, 300) + 1j * rng.uniform(-math.pi, 3 * math.pi, 300))[None, :]
with mp.workdps(80):
    cases = (("5/2", "exact", 2.5, None, mp.mpf(5) / 2, 70), ("5/2", "fixed", 2.5, None, mp.mpf(5) / 2, 70),
             ("7/3", "exact", 7 / 3, Fraction(7, 3), mp.mpf(7) / 3, 70), ("7/3", "fixed", 7 / 3, Fraction(7, 3), mp.mpf(7) / 3, 70),
             ("phi", "fixed", sl.PHI, "phi", "phi", 120), ("2 + 0.3i", "exact", 2 + 0.3j, None, mp.mpc(2, mp.mpf(3) / 10), 60),
             ("5/2", "float", 2.5, None, mp.mpf(5) / 2, 70), ("phi", "float", sl.PHI, None, mp.mpf(sl.PHI), 120))
backend_rows = []
print("backends against mpmath (80 digits), 300 points")
print("   p         backend  levels  same escape index  ran to the end   max |d ln|z||   max |d angle| / 2 pi   flagged")
for name, backend, p, exact_p, pm, depth in cases:
    res = sl.lifted_escape(sample, p, depth, backend=backend, exact_p=exact_p)
    same = bounded = 0
    worst_rho = worst_t = 0.0
    for i in range(sample.shape[1]):
        n, rho, t = mp_final(sample[0, i], pm, depth)
        if n == res["n"][0, i]:
            same += 1
            if n == 0:
                bounded += 1
                dt = abs(t - res["t"][0, i])
                worst_rho = max(worst_rho, abs(rho - res["rho"][0, i]))
                worst_t = max(worst_t, min(dt, 1.0 - dt))
    backend_rows.append({"p": name, "backend": backend, "levels": depth, "same_escape_index": same, "points": 300,
                         "bounded": bounded, "max_d_rho": worst_rho, "max_d_t": worst_t,
                         "flagged": int((res["nu"] > 0).sum())})
    print("  %-9s %-7s %5d      %3d / 300         %3d          %9.1e        %9.1e          %3d"
          % (name, backend, depth, same, bounded, worst_rho, worst_t, backend_rows[-1]["flagged"]))
E3["backends_against_mpmath"] = backend_rows

# (b) Claim C2: integer p. The lift against the classic iteration on the full view, 600 px, 200 levels.
c2_rows = []
print("\nC2: lift against classic z^p + c, |Re c|, |Im c| < 2, 600 x 600 px, 200 levels")
print("  p  backend   same escape index   median / 99.9 % / max |d mu|     false escapes (flagged)  other mismatch (flagged)  flagged")
for p in (2, 3):
    c, extent = sl.grid_c(0j, 4.0, 600)
    g = np.log(c)
    mu0, n0 = sl.principal_escape(c, p, 200)
    for backend in ("exact", "fixed", "float"):
        r = sl.lifted_escape(g, p, 200, backend=backend)
        same = r["n"] == n0
        d = np.abs(r["mu"] - mu0)[same & (n0 > 0)]
        false_esc = (n0 == 0) & (r["n"] > 0)
        other = ~same & ~false_esc
        flagged = r["nu"] > 0
        c2_rows.append({"p": p, "backend": backend, "pixels": int(same.size), "same_escape_index": int(same.sum()),
                        "dmu_median": float(np.median(d)), "dmu_p999": float(np.percentile(d, 99.9)), "dmu_max": float(d.max()),
                        "false_escapes": int(false_esc.sum()), "false_escapes_flagged": int((false_esc & flagged).sum()),
                        "other_mismatch": int(other.sum()), "other_flagged": int((other & flagged).sum()),
                        "flagged": int(flagged.sum())})
        print("  %d  %-6s    %6d / %6d     %.1e / %.1e / %.1e      %6d (%6d)          %5d (%5d)         %6d"
              % (p, backend, same.sum(), same.size, np.median(d), np.percentile(d, 99.9), d.max(), false_esc.sum(),
                 (false_esc & flagged).sum(), other.sum(), (other & flagged).sum(), flagged.sum()))
    ref = sl.lifted_escape(g, p, 200, backend="exact")
    sheets_same = all((sl.lifted_escape(g + 2j * math.pi * k, p, 200, backend="exact")["n"] == ref["n"]).all()
                      for k in (-2, -1, 1, 2, 3, 4))
    cls = sl.lift_classify(ref)
    cls1 = sl.lift_classify(sl.lifted_escape(g + 2j * math.pi, p, 200, backend="exact"))
    c2_rows[-3]["sheets_minus2_to_4_same_escape_index"] = bool(sheets_same)
    c2_rows[-3]["interior_trapped_winding_sheet0"] = [int((cls == 0).sum()), int((cls == 2).sum())]
    c2_rows[-3]["interior_trapped_winding_sheet1"] = [int((cls1 == 0).sum()), int((cls1 == 2).sum())]
    print("     sheets k = -2 .. 4: same escape index on every pixel: %s.  Interior pixels trapped / winding: sheet 0 %d / %d, sheet 1 %d / %d"
          % (sheets_same, (cls == 0).sum(), (cls == 2).sum(), (cls1 == 0).sum(), (cls1 == 2).sum()))
E3["c2_integer_p"] = c2_rows


# (c) The sample of section 1.8 (2000 random |c| < 2, seed 1), now with the compiled kernels.
def disc(n, radius, seed):
    r = np.random.default_rng(seed)
    return radius * np.sqrt(r.random(n)) * np.exp(2j * np.pi * r.random(n))


s0_rows = []
print("\nthe sample of section 1.8: points whose classic orbit stays bounded but whose lifted orbit escapes")
print("  p  levels   float64: false escapes (first at, flagged)   pixels flagged   exact: false escapes")
for p, depth in ((2, 23), (3, 14), (2, 60), (3, 60), (2, 100), (3, 100), (2, 200), (3, 200)):
    c = disc(2000, 2.0, 1)
    n0 = sl.principal_escape(c, p, depth)[1]
    fl = sl.lifted_escape(np.log(c), p, depth)
    ex = sl.lifted_escape(np.log(c), p, depth, backend="exact")
    fe = (n0 == 0) & (fl["n"] > 0)
    s0_rows.append({"p": p, "levels": depth, "float_false_escapes": int(fe.sum()),
                    "first_at": int(fl["n"][fe].min()) if fe.any() else 0,
                    "float_false_flagged": int((fe & (fl["nu"] > 0)).sum()), "float_flagged": int((fl["nu"] > 0).sum()),
                    "float_any_mismatch": int((fl["n"] != n0).sum()),
                    "float_mismatch_unflagged": int(((fl["n"] != n0) & (fl["nu"] == 0)).sum()),
                    "exact_mismatch": int((ex["n"] != n0).sum())})
    r = s0_rows[-1]
    print("  %d   %4d              %4d (%2d, %4d)                      %4d                 %d"
          % (p, depth, r["float_false_escapes"], r["first_at"], r["float_false_flagged"], r["float_flagged"], r["exact_mismatch"]))
E3["s0_sample"] = s0_rows

# (d) Speed: 1200 x 1200 px, 200 levels, p = 2.5 (and phi for the fixed-point backend).
c, _ = sl.grid_c(0j, 4.0, 1200)
g = np.log(c)
timing = {}
for label, fn in (("principal", lambda: sl.principal_escape(c, P, 200)),
                  ("z-lift float64", lambda: sl.lifted_escape(g, P, 200, full=False)),
                  ("z-lift exact (5/2)", lambda: sl.lifted_escape(g, P, 200, backend="exact", full=False)),
                  ("z-lift fixed (5/2)", lambda: sl.lifted_escape(g, P, 200, backend="fixed", full=False)),
                  ("z-lift fixed (phi)", lambda: sl.lifted_escape(g, sl.PHI, 200, backend="fixed", exact_p="phi", full=False)),
                  ("z-lift float64 (phi)", lambda: sl.lifted_escape(g, sl.PHI, 200, full=False)),
                  ("c-anchored", lambda: sl.lifted_escape(g, P, 200, anchor="c", full=False))):
    fn()
    t0 = time.time()
    fn()
    timing[label] = time.time() - t0
print("\nseconds for 1200 x 1200 px, 200 levels:  " + ",  ".join("%s %.2f" % kv for kv in timing.items()))
E3["seconds_1200px_200_levels"] = timing

# (e) p = 2: is B = w_n / 2^(n-1) the Boettcher coordinate?
rng = np.random.default_rng(1)
pts = rng.uniform(0.75, 1.4, 500) + 1j * rng.uniform(-3.1, 3.1, 500)       # Re gamma > ln 2: no seam there (Q2)


def b_of(x, p=2):
    return sl.lifted_escape(x[None, :], p, 400, backend="exact")["b"][0]


h_fd = 1e-5
d_re = (b_of(pts + h_fd) - b_of(pts - h_fd)) / (2 * h_fd)
d_im = (b_of(pts + 1j * h_fd) - b_of(pts - 1j * h_fd)) / (2j * h_fd)
z = np.exp(pts)
pot = np.zeros(pts.shape)
for n in range(1, 60):
    big = np.abs(z) > 1e30
    pot = np.where((pot == 0) & big, np.log(np.abs(z)) / 2.0 ** (n - 1), pot)
    z = np.where(big, z, z * z + np.exp(pts))
boettcher = {"cauchy_riemann_residual_max": float(np.abs(d_re - d_im).max()),
             "re_b_minus_potential_max": float(np.abs(b_of(pts).real - pot).max()),
             "im_b_positive_real_axis": b_of(np.log(np.array([0.3, 0.5, 1.0, 3.0, 10.0])) + 0j).imag.tolist(),
             "im_b_negative_real_axis": b_of(np.log(np.array([2.5, 4.0, 10.0])) + 1j * (math.pi - 1e-9)).imag.tolist()}
print("\np = 2, B = w_n / 2^(n-1) on 500 points with Re gamma > 0.75:")
print("  Cauchy-Riemann residual |dB/dx - dB/(i dy)|: at most %.1e;  Re B against ln|z_n| / 2^(n-1): at most %.1e"
      % (boettcher["cauchy_riemann_residual_max"], boettcher["re_b_minus_potential_max"]))
print("  Im B for c = 0.3, 0.5, 1, 3, 10: %s;  for c = -2.5, -4, -10 (from above): %s"
      % (boettcher["im_b_positive_real_axis"], np.round(boettcher["im_b_negative_real_axis"], 9).tolist()))
# Seams of w for p = 2: they cut Im B, by 2 pi / 2^(m-1) at level m, and they do not cut mu.
out2 = {}
for nx in (600, 1200):
    g2, ext2 = sl.grid_gamma((-1.2, 1.4), (-math.pi, math.pi), nx, 1450 * nx // 600)
    out2[nx] = sl.lifted_escape(g2, 2, 400, backend="exact", n_codes=12 if nx == 600 else 0, full=nx == 600)
m2 = sl.cut_metric(out2[600]["mu"], out2[1200]["mu"])
lvl_h, lvl_v = sl.first_crossing_level(out2[600]["codes"])
g2 = sl.grid_gamma((-1.2, 1.4), (-math.pi, math.pi), 600, 1450)[0]
n2 = out2[600]["n"]
ext_h, ext_v = (n2[:, :-1] > 0) & (n2[:, 1:] > 0), (n2[:-1, :] > 0) & (n2[1:, :] > 0)
p2_rows = []
print("  seams of w_m between escaping pixels: level m, edges, of them resolved (eligible), median |d Im B| / (2 pi / 2^(m-1))")
for m in range(2, 12):
    on_h, on_v = ext_h & (lvl_h == m), ext_v & (lvl_v == m)
    jb = np.concatenate([np.abs(np.diff(out2[600]["b"].imag, axis=1))[on_h], np.abs(np.diff(out2[600]["b"].imag, axis=0))[on_v]])
    if jb.size:
        p2_rows.append({"level": m, "edges": int(jb.size), "eligible": int((on_h & m2["elig_h"]).sum() + (on_v & m2["elig_v"]).sum()),
                        "median_jump_ratio": float(np.median(jb) / (TWO_PI / 2 ** (m - 1)))})
        print("     %2d   %5d   %d   %.4f" % (m, jb.size, p2_rows[-1]["eligible"], p2_rows[-1]["median_jump_ratio"]))
seam2 = sl.edge_pixels(lvl_h > 0, lvl_v > 0) & (n2 > 0)
boettcher.update({"seams_by_level": p2_rows, "cut_edges_mu": m2["cut_edges"], "eligible_edges": m2["eligible_edges"],
                  "rightmost_seam_re_gamma": float(g2.real[seam2].max()), "bound_ln2": math.log(2.0)})
print("  cut edges of mu: %d of %d eligible.  Rightmost seam at Re gamma = %.4f; bound ln 2 = %.4f"
      % (m2["cut_edges"], m2["eligible_edges"], boettcher["rightmost_seam_re_gamma"], math.log(2.0)))
E3["boettcher_p2"] = boettcher
del out2, m2

# %% [markdown]
# Reading the tables:
#
# - **The exact and fixed-point backends are right.** At 70 levels ($5/2$, $7/3$), 120 levels ($\varphi$) and 60 levels ($2 + 0.3i$) they give the escape index of `mpmath` at 300 of 300 points. Where the orbit ran to the end, $\ln\lvert z\rvert$ agrees to $4 \times 10^{-14}$ or better for the rational exponents and to $1.2 \times 10^{-9}$ for $\varphi$ at 120 levels, and the angle to $1.1 \times 10^{-14}$ and $1.2 \times 10^{-10}$ of a turn. Float64 at the same depths gives a wrong escape index at 10 and 39 points, values that are wrong by order one, and flags 85 and 64 points.
# - **C2 holds, and the exact lift is the classic iteration.** For $p = 2$ and $p = 3$ the escape index is the same on 360,000 of 360,000 pixels at 200 levels. The smooth count differs by 0 in the median, by $1.2 \times 10^{-9}$ and $1.6 \times 10^{-9}$ at the 99.9th percentile, and by $1.4 \times 10^{-4}$ and $2.6 \times 10^{-2}$ at the worst pixel, which sits at the boundary where any rounding is amplified. The sheets $k = -2 \dots 4$ give the same escape index on every pixel.
# - **Float64 does not.** At 200 levels it lets 18,022 interior pixels escape for $p = 2$ and 20,600 for $p = 3$, and gets 1,332 and 1,246 further pixels wrong. Every one of them is flagged.
# - **The interior splits in two under the lift, also for integer $p$.** On the principal sheet 15,564 interior pixels of $p = 2$ keep their angle in the band and 18,804 wind away; on sheet 1 all 34,368 wind. For integer $p$ this cannot be seen in $z$. It is the reason float64 fails there: the winding pixels are the ones whose angle outgrows the mantissa.
# - **The sample of section 1.8 is reproduced exactly**: 5 false escapes at 60 levels for $p = 2$ (first at level 59), 143 for $p = 3$ (first at 38), 104 at 100 levels. All are flagged, and the exact backend has none at any depth.
# - **Speed.** Every kernel takes about a second or less for $1200^2$ pixels and 200 levels on this machine. The exact backend costs about as much as the principal-branch kernel, the fixed-point one a little more. Exactness is close to free.
# - **$B$ is the Böttcher coordinate where the lift has no seam.** For $p = 2$ and $\operatorname{Re}\gamma > 0.75$: $B$ satisfies the Cauchy-Riemann equations to $2.4 \times 10^{-9}$, $\operatorname{Re} B$ is the potential to $4 \times 10^{-16}$, and $\operatorname{Im} B$ is 0 on $c > \tfrac14$ and $\pi$ on $c < -2$, the external angles 0 and $\tfrac12$. Nearer the set the pointwise rule has seams also for $p = 2$. They do not show in $z$ or in the escape count (0 cut edges among 1,130,630 resolved pairs), but across a seam of level $m$ the value of $\operatorname{Im} B$ jumps by exactly $2\pi / 2^{\,m-1}$ (ratio 1.0000 at every level from 3 to 11). That is the known failure of the product formula for the Böttcher map close to the Mandelbrot set. The outermost seam lies at $\operatorname{Re}\gamma = 0.579$, inside the bound $\ln 2 = 0.693$ of Q2. None of these seams lies between resolved pixels at 600 px.
#
# ### Results 2: the precision horizon
#
# For each point of a small grid the float64 pointwise lift is compared, level by level, with `mpmath` at 60 digits (same binary exponent, so the difference is arithmetic only). The horizon of a point is the first level at which the unwrapped angle is off by more than $10^{-3}$.

# %%
def horizon(gamma, p, n_levels, dps=60, tol=1e-3):
    """Float64 pointwise lift against mpmath, point by point.

    Returns h (first level at which |Theta_float - Theta_mp| > tol, 0 = never), the mpmath escape index,
    and the arrays err[n], |Theta_n| (NaN after the escape level).
    """
    wf, _ = sl.lift_orbit_np(gamma, p, n_levels)
    h = np.zeros(gamma.shape, dtype=np.int32)
    n_mp = np.zeros(gamma.shape, dtype=np.int32)
    err = np.full((n_levels,) + gamma.shape, np.nan)
    theta = np.full((n_levels,) + gamma.shape, np.nan)
    pm = mp.mpf(p)                                   # the binary number the float kernel uses
    for idx in np.ndindex(gamma.shape):
        ws = sl.lift_orbit_mp(gamma[idx], pm, n_levels, dps=dps)
        if ws[-1].real > sl.ESCAPE_RHO:
            n_mp[idx] = len(ws)
        with mp.workdps(dps):
            for n, w in enumerate(ws):
                v = wf[(n,) + idx].imag
                e = float(abs(mp.mpf(float(v)) - w.imag)) if np.isfinite(v) else float("inf")
                err[(n,) + idx] = e
                theta[(n,) + idx] = float(abs(w.imag))
                if h[idx] == 0 and e > tol:
                    h[idx] = n + 1
    return h, n_mp, err, theta


HORIZON = {}
horizon_rows = []
for label, p, grid, extent, n_levels, exact_p in (
        ("2.5", P, np.log(sl.grid_c(0j, 4.0, 48)[0]), (-2, 2, -2, 2), 80, None),
        ("phi", sl.PHI, sl.grid_gamma((-2.5, 1.5), (-math.pi, 3 * math.pi), 32, 50)[0], (-2.5, 1.5, -1, 3), 140, None)):
    t0 = time.time()
    h, n_mp, err, theta = horizon(grid, p, n_levels)
    fl = sl.lifted_escape(grid, p, n_levels)
    ex = sl.lifted_escape(grid, p, n_levels, backend="fixed", exact_p=exact_p)
    nw, nu = ex["nw"], fl["nu"]
    hit = h > 0
    ok = np.isfinite(err) & (theta > 1e3) & (err < 1.0)
    ratio = err[ok] / (2.0 ** -53 * theta[ok])
    before = []                                      # |p Theta| one level before the error passes 1e-3
    for idx in np.ndindex(grid.shape):
        if h[idx] > 1:
            before.append(abs(p) * theta[(h[idx] - 2,) + idx])
    # outside the band the angle can only grow: check it on the mpmath orbits
    band = sl.band_half_width(p)
    a, b = theta[:-1], theta[1:]
    out_band = np.isfinite(b) & (a > band)
    late = out_band & (a > 1e3)
    row = {"p": label, "points": int(grid.size), "levels": n_levels, "seconds_mpmath": time.time() - t0,
           "bounded_in_mpmath": int((n_mp == 0).sum()),
           "float_escape_index_wrong": int((fl["n"] != n_mp).sum()), "exact_escape_index_wrong": int((ex["n"] != n_mp).sum()),
           "horizon_points": int(hit.sum()), "horizon_points_without_winding": int((hit & (nw == 0)).sum()),
           "horizon_level_min_median_max": [int(h[hit].min()), float(np.median(h[hit])), int(h[hit].max())],
           "horizon_minus_winding_min_median_max": [int((h - nw)[hit].min()), float(np.median((h - nw)[hit])), int((h - nw)[hit].max())],
           "predicted_30_over_ln_p": 30.0 / math.log(p), "plan_28_over_ln_p": 28.0 / math.log(p),
           "err_over_eps_theta_median_p99": [float(np.median(ratio)), float(np.percentile(ratio, 99))],
           "p_theta_before_error_passes_min": float(min(before)), "theta_safe": sl.THETA_SAFE,
           "flagged": int((nu > 0).sum()), "wrong_and_unflagged": int(((fl["n"] != n_mp) & (nu == 0)).sum()),
           "flag_later_than_horizon": int((hit & ((nu == 0) | (nu > h))).sum()),
           "steps_outside_band": int(out_band.sum()), "steps_outside_band_that_shrink": int((out_band & (b <= a)).sum()),
           "growth_ratio_median": float(np.median((b / a)[late])), "safe_depth": sl.lift_safe_depth(p)}
    horizon_rows.append(row)
    HORIZON[label] = (h, n_mp, err, theta, nw, extent, p)
    print("p = %s: %d points, %d levels (mpmath: %.0f s); %d stay bounded" % (label, grid.size, n_levels, row["seconds_mpmath"], row["bounded_in_mpmath"]))
    print("  escape index wrong: float64 %d, exact %d" % (row["float_escape_index_wrong"], row["exact_escape_index_wrong"]))
    print("  phase error passes 1e-3 at %d points, all of them winding (%d without).  Level: min %d, median %.0f, max %d  (28 / ln p = %.1f)"
          % (row["horizon_points"], row["horizon_points_without_winding"], *row["horizon_level_min_median_max"], row["plan_28_over_ln_p"]))
    print("  levels between leaving the band and the horizon: min %d, median %.0f, max %d  (30 / ln p = %.1f)"
          % (*row["horizon_minus_winding_min_median_max"], row["predicted_30_over_ln_p"]))
    print("  error / (2^-53 |Theta|): median %.2f, 99 %% %.2f.  Smallest |p Theta| one level before the error passes 1e-3: %.1e  (THETA_SAFE = %.2e)"
          % (*row["err_over_eps_theta_median_p99"], row["p_theta_before_error_passes_min"], sl.THETA_SAFE))
    print("  flag `nu`: %d points; wrong escape index but not flagged: %d; flagged later than the horizon or never: %d"
          % (row["flagged"], row["wrong_and_unflagged"], row["flag_later_than_horizon"]))
    print("  outside the band: %d steps, the angle shrinks in %d of them; |Theta_(n+1)| / |Theta_n| for |Theta| > 1000: median %.6f"
          % (row["steps_outside_band"], row["steps_outside_band_that_shrink"], row["growth_ratio_median"]))
E3["horizon"] = horizon_rows
safe = {str(p): sl.lift_safe_depth(p) for p in (2, 2.5, 3, 3.7)}
safe.update({"phi": sl.lift_safe_depth(sl.PHI), "plastic": sl.lift_safe_depth(sl.PLASTIC), "7/3": sl.lift_safe_depth(7 / 3)})
print("\nsafe depth of the float64 lift for any start angle within the principal sheet (lift_safe_depth): %s" % safe)
E3["float64_safe_depth"] = safe

fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.6))
for row, label in enumerate(("2.5", "phi")):
    h, n_mp, err, theta, nw, extent, p = HORIZON[label]
    name = "2.5" if label == "2.5" else r"\varphi"
    ax = axes[row, 0]
    im = ax.imshow(np.where(h > 0, h, np.nan), origin="lower", extent=extent, cmap="viridis", interpolation="nearest")
    ax.set_facecolor("0.8")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    ax.set_title(r"$p = %s$: level at which the phase error passes $10^{-3}$" % name, fontsize=9)
    ax.set_xlabel("Re c" if row == 0 else r"Re $\gamma$")
    ax.set_ylabel("Im c" if row == 0 else r"Im $\gamma$ / $\pi$")
    ax = axes[row, 1]
    idxs = [idx for idx in np.ndindex(h.shape) if h[idx] > 0][::max(1, int((h > 0).sum()) // 30)]
    for idx in idxs:
        e = err[(slice(None),) + idx]
        ax.semilogy(np.arange(1, e.size + 1), np.where(e > 0, e, np.nan), color="C0", lw=0.6, alpha=0.6)
        ax.semilogy(np.arange(1, e.size + 1), 2.0 ** -53 * theta[(slice(None),) + idx], color="C1", lw=0.6, alpha=0.4)
    ax.axhline(1e-3, color="k", lw=0.8, ls="--")
    ax.set_ylim(1e-17, 1e3)
    ax.set_xlabel("level n")
    ax.set_title(r"error of $\Theta_n$ (blue) and $2^{-53}|\Theta_n|$ (orange), %d orbits" % len(idxs), fontsize=9)
    ax = axes[row, 2]
    hit = h > 0
    jitter = np.random.default_rng(0).uniform(-0.25, 0.25, int(hit.sum()))
    ax.plot(nw[hit] + jitter, h[hit], ".", ms=3, color="C0")
    xs_line = np.array([0, nw[hit].max() + 1])
    ax.plot(xs_line, xs_line + 30.0 / math.log(p), "k--", lw=0.8, label=r"$n_w + 30 / \ln p$")
    ax.set_xlabel(r"level $n_w$ at which the orbit leaves the band")
    ax.set_ylabel("horizon level")
    ax.legend(fontsize=8)
    ax.set_title("horizon against winding level", fontsize=9)
fig.tight_layout()
sl.save_fig(fig, "E3_horizon")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the figure and the table:
#
# - **The horizon belongs to winding orbits only.** The phase error passes $10^{-3}$ at 40 of 2,304 points for $p = 2.5$ and at 309 of 1,600 for $\varphi$, and every one of them had left the band first. No orbit that stays in the band, and no orbit that escapes radially early, reaches it.
# - **It comes a fixed number of levels after the orbit leaves the band**: 31 to 34 levels later for $p = 2.5$ (median 33; predicted $30 / \ln p = 32.7$) and 56 to 64 for $\varphi$ (median 60; predicted 62.3). In absolute terms the earliest failure is at level 33 for $p = 2.5$, where the plan's $28 / \ln p$ is 30.6, and at level 57 for $\varphi$, where it is 58.2. The second comes before the plan's figure: that grid includes a second sheet, on which the angle starts larger. A depth alone is therefore not a safe rule; the count from the band is.
# - **The error is the rounding of the angle and nothing else.** It follows $2^{-53}\,\lvert\Theta_n\rvert$ with a factor of 0.59 and 0.46 in the median and 3.5 and 2.7 at the 99th percentile (middle column of the figure).
# - **The flag is safe with a factor of three to spare.** The smallest $\lvert p\,\Theta\rvert$ one level before the error passes $10^{-3}$ is $4.6 \times 10^{12}$; `THETA_SAFE` is $1.45 \times 10^{12}$. The flag marks 40 and 309 points, the same number as have a horizon. No point has a wrong escape index without being flagged (float64 gets 4 and 102 wrong, the exact backend none), and no flag comes after the horizon.
# - **C5, the growth outside the band.** In 14,526 and 46,053 steps taken outside the band by the `mpmath` orbits the angle never shrinks, and for large angles the ratio $\lvert\Theta_{n+1}\rvert / \lvert\Theta_n\rvert$ is 2.500000 and 1.618034.
# - **Safe depth.** `sl.lift_safe_depth(p)` is the depth to which float64 can be run blindly for any start angle on the principal sheet: 37 for $p = 2$, 28 for 2.5, 24 for 3, 53 for $\varphi$, 90 for the plastic number. Beyond it float64 is still right on every pixel that is not flagged.
#
# Q5 is confirmed.
#
# ### Results 3: what the lift looks like
#
# Scene A under the three rules, with $\gamma = \operatorname{Log} c$. The class map separates the pixels that never escape radially into those whose angle stays in the band (trapped) and those whose angle left it (winding).

# %%
CLASS_COLOURS = np.array([[0.05, 0.05, 0.08], [0.85, 0.85, 0.80], [0.95, 0.45, 0.10], [0.2, 0.6, 1.0]])
SCENE_BACKEND = {"A": ("exact", None), "B": ("exact", None), "C": ("fixed", "phi")}
RULES = ("principal", "z-lift float64", "z-lift exact", "c-anchored")
N_CODES = 40


def scene_fields(name, rule, nx, codes=0, full=False):
    """One benchmark scene under one rule. Returns a dict with mu and n (and nw, nu, codes for the lifts)."""
    sc = sl.SCENES[name]
    grid, _ = sl.scene_grid(name, nx)
    if rule == "principal":
        mu, n = sl.principal_escape(np.exp(grid) if sc["view"] == "gamma" else grid, sc["p"], sc["max_iter"])
        return {"mu": mu, "n": n}
    g = grid if sc["view"] == "gamma" else np.log(grid)
    if rule == "z-lift float64":
        return sl.lifted_escape(g, sc["p"], sc["max_iter"], full=full, n_codes=codes)
    if rule == "z-lift exact":
        backend, exact_p = SCENE_BACKEND[name]
        return sl.lifted_escape(g, sc["p"], sc["max_iter"], backend=backend, exact_p=exact_p, full=full, n_codes=codes)
    return sl.lifted_escape(g, sc["p"], sc["max_iter"], anchor="c", full=full, n_codes=codes)


# Scene A under every rule, 600 px.
VIEW_A = {rule: scene_fields("A", rule, 600, full=rule != "principal") for rule in RULES}
extent_a = sl.scene_grid("A", 600)[1]
cls_exact = sl.lift_classify(VIEW_A["z-lift exact"])
cls_float = sl.lift_classify(VIEW_A["z-lift float64"])
fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.3))
for ax, img, title in ((axes[0, 0], sl.palette(VIEW_A["principal"]["mu"]), "principal branch (E1)"),
                       (axes[0, 1], sl.palette(VIEW_A["z-lift exact"]["mu"]), "z-anchored lift, exact sheet index"),
                       (axes[0, 2], sl.palette(VIEW_A["c-anchored"]["mu"]), "c-anchored lift"),
                       (axes[1, 0], sl.palette(VIEW_A["z-lift float64"]["mu"]), "z-anchored lift, float64, nothing masked"),
                       (axes[1, 1], CLASS_COLOURS[cls_exact], "exact: black trapped, grey radial escape, orange winding"),
                       (axes[1, 2], CLASS_COLOURS[cls_float], "float64: blue = flagged as unresolved")):
    ax.imshow(img, origin="lower", extent=extent_a, interpolation="nearest")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("Re c")
axes[0, 0].set_ylabel("Im c")
axes[1, 0].set_ylabel("Im c")
fig.suptitle(r"Scene A: $z^{2.5} + c$, 200 levels, $\gamma = \mathrm{Log}\, c$", fontsize=11)
fig.tight_layout()
sl.show_as_jpeg(fig, "E3_scene_A")
shares = {rule: float((VIEW_A[rule]["n"] > 0).mean()) for rule in RULES}
print("share of the picture that escapes radially: " + ", ".join("%s %.4f" % kv for kv in shares.items()))
print("z-lift exact: trapped %.4f, radial escape %.4f, winding %.4f.  float64: flagged %.4f, of the flagged pixels %.4f escape in float64 and %.4f in exact arithmetic"
      % ((cls_exact == 0).mean(), (cls_exact == 1).mean(), (cls_exact == 2).mean(), (cls_float == 3).mean(),
         (VIEW_A["z-lift float64"]["n"] > 0)[cls_float == 3].mean(), (VIEW_A["z-lift exact"]["n"] > 0)[cls_float == 3].mean()))
agree = (VIEW_A["z-lift float64"]["n"] == VIEW_A["z-lift exact"]["n"])
print("float64 and exact give the same escape index on %d of %d pixels that are not flagged, and on %d of %d flagged ones"
      % (agree[cls_float != 3].sum(), (cls_float != 3).sum(), agree[cls_float == 3].sum(), (cls_float == 3).sum()))
E3["scene_A_view"] = {"radial_escape_share": shares,
                      "exact_classes_trapped_radial_winding": [float((cls_exact == k).mean()) for k in range(3)],
                      "float_flagged_share": float((cls_float == 3).mean()),
                      "float_exact_same_n_unflagged": [int(agree[cls_float != 3].sum()), int((cls_float != 3).sum())],
                      "float_exact_same_n_flagged": [int(agree[cls_float == 3].sum()), int((cls_float == 3).sum())]}

# %% [markdown]
# Reading the figure:
#
# - **The lift is not the principal picture with its cuts repaired. It is a different picture.** 95.0 % of scene A escapes under the lift, against 88.1 % under the principal rule. The two bulbs at $\pm 120^\circ$ and the decorations around them are gone. What does not escape is a bow-tie: a trapped part (3.65 % of the picture) and a winding part to its left (1.33 %).
# - **The cuts that ran out of the picture are gone, and new ones have appeared near the set.** In the upper left the escape count is divided into fans by sharp lines that start at $c = e^{\pm 2\pi i/3}$. Results 4 shows that these are the seams of the lift.
# - **This agrees with E2**: under the principal rule every centre is the centre of a component, under the lift almost none is. The components that hang on principal-rule centres do not exist on the lift.
# - **Float64 without the mask is wrong in the winding part and nowhere else.** It gives the escape index of the exact backend on all 352,878 pixels that are not flagged. On the 7,122 flagged pixels (1.98 %) it agrees on 5,342.
# - **The c-anchored picture** looks like a cleaner relative of the principal one: the same bulbs, placed symmetrically, and no cut that the eye finds at this scale. Results 6 explains why.
#
# ### Results 4: the seams of the lift
#
# `sl.lift_side_codes` records, per pixel and level, on which side of its cut the logarithm $\operatorname{Log}(1 + X_n)$ lies. Two neighbouring pixels on opposite sides are separated by a seam, and `sl.first_crossing_level` gives its level. The figure shows one tree, in the unrolled plane above the centre of level 2 at $\gamma = 2\pi i/3$.

# %%
LEVEL_COLOURS = {2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0),
                 6: (0.3, 0.9, 1.0), 7: (1.0, 1.0, 1.0)}
CENTRE_SETS = {s["id"]: s for s in sl.load_result("E2_centres")["sets"]}
A_LIFT = {int(k): np.array([complex(a, b) for a, b in v]) for k, v in CENTRE_SETS["A_lift"]["centres"].items()}

# (a) One seam tree, in the unrolled plane above the level-2 centre gamma = 2 pi i / 3.
WINDOW = ((-0.75, 0.55), (1.35, 3.05))
g, extent = sl.grid_gamma(WINDOW[0], WINDOW[1], 700)
r = sl.lifted_escape(g, P, 200, backend="exact", n_codes=30)
lvl_h, lvl_v = sl.first_crossing_level(r["codes"])
seam_px = np.zeros(g.shape, dtype=np.int32)
for level in range(29, 1, -1):
    seam_px[sl.edge_pixels(lvl_h == level, lvl_v == level)] = level
base = sl.palette(r["mu"])
base[sl.lift_classify(r) == 2] = (0.35, 0.18, 0.05)
overlay = 0.4 * base
for level in range(2, 8):
    overlay[seam_px == level] = LEVEL_COLOURS[level]
overlay[seam_px >= 8] = (0.6, 0.6, 0.6)
w4, _ = sl.lift_orbit_np(g, P, 4)
fig, axes = plt.subplots(1, 3, figsize=(13.5, 6.4))
axes[0].imshow(base, origin="lower", extent=extent, interpolation="nearest")
axes[0].set_title("escape count of the lift (brown: winding)", fontsize=9)
axes[1].imshow(overlay, origin="lower", extent=extent, interpolation="nearest")
for level in range(7, 1, -1):
    cs = A_LIFT[level]
    axes[1].plot(cs.real, cs.imag, "o", ms=10 - level, mfc=LEVEL_COLOURS[level], mec="k", mew=0.6, ls="none")
axes[1].set_title("seams by level (2 red, 3 yellow, 4 green, 5 magenta, 6 cyan,\n7 white, deeper grey) and the centres of E2", fontsize=9)
axes[2].imshow(sl.phase_rgb(w4[3].real, w4[3].imag), origin="lower", extent=extent, interpolation="nearest")
axes[2].set_title(r"phase of $z_4$", fontsize=9)
for ax in axes:
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_xlabel(r"Re $\gamma$")
axes[0].set_ylabel(r"Im $\gamma$")
fig.tight_layout()
sl.show_as_jpeg(fig, "E3_seam_tree")

# (b) Q1 at every centre of the lift (set A_lift of E2, levels 2 to 7): a ring of radius 1e-4, levels up to m + 8.
ring_rows = []
print("ring census: seams met on a circle of radius 1e-4 around each centre of level m, by the level of the w that jumps")
print("  m   centres   one seam of level m   2 or 3 of level m + 1   some deeper seam   a seam of a lower level (and not 2 or 3)")
for m in range(2, 8):
    own, nxt, deeper, lower = [], [], [], []
    for g0 in A_LIFT[m]:
        ring = g0 + 1e-4 * np.exp(2j * np.pi * (np.arange(720) + 0.5) / 720)
        ring = np.concatenate([ring, ring[:1]])
        lvl = sl.first_crossing_level(sl.lift_side_codes(ring[None, :], P, m + 8))[0][0]
        own.append(int((lvl == m).sum()))
        nxt.append(int((lvl == m + 1).sum()))
        deeper.append(int((lvl > m + 1).sum()))
        lower.append(int(((lvl > 0) & (lvl < m)).sum()))
    own, nxt, deeper, lower = map(np.array, (own, nxt, deeper, lower))
    ring_rows.append({"level": m, "centres": int(own.size), "one_own_level_seam": int((own == 1).sum()),
                      "two_or_three_next_level": int(((nxt == 2) | (nxt == 3)).sum()), "next_level_counts": np.bincount(nxt).tolist(),
                      "with_deeper_seams": int((deeper > 0).sum()), "with_lower_level_seam": int((lower > 0).sum()),
                      "not_two_or_three_and_lower_level_seam": int(((nxt != 2) & (nxt != 3) & (lower > 0)).sum())})
    r_ = ring_rows[-1]
    print("  %d    %4d          %4d                 %4d                 %4d                %4d (%d)"
          % (m, r_["centres"], r_["one_own_level_seam"], r_["two_or_three_next_level"], r_["with_deeper_seams"], r_["with_lower_level_seam"],
             r_["not_two_or_three_and_lower_level_seam"]))
E3["ring_census"] = ring_rows

# (c) Q2: how far out do the seams reach? Window of the A_lift set, 900 px, levels up to 40.
g, extent = sl.grid_gamma((-1.5, 1.1), (-math.pi, math.pi), 900)
r = sl.lifted_escape(g, P, 200, backend="exact", n_codes=N_CODES, full=False)
lvl_h, lvl_v = sl.first_crossing_level(r["codes"])
reach_rows = []
print("\nrightmost seam by level (900 px, exact, levels up to %d):   bound ln 2 / (p - 1) = %.4f, |c| = %.4f" % (N_CODES, math.log(R0), R0))
for level in range(2, 13):
    px = sl.edge_pixels(lvl_h == level, lvl_v == level)
    if px.any():
        reach_rows.append({"level": level, "seam_pixels": int(px.sum()), "max_re_gamma": float(g.real[px].max()),
                           "max_abs_c": float(math.exp(g.real[px].max()))})
        print("  level %2d: %5d pixels, largest Re gamma %.4f (|c| = %.4f)" % (level, px.sum(), g.real[px].max(), math.exp(g.real[px].max())))
E3["seam_reach"] = {"bound_abs_c": R0, "by_level": reach_rows}
del r

# (d) The pre-check of section 1.6, repeated: circles |c| = r, 60 levels.
circle_rows = []
print("\ncircles |c| = r, 60 levels: jumps of mu larger than 0.05 between neighbouring samples, and true seams of the lift")
print("    r     samples   principal   lift float64 (masked)   lift exact   seams of the lift   of the jumps of the exact lift, on a seam")
for radius in (1.30, 1.45, 1.55, 1.58, 1.60, 1.70, 2.2):
    for m in (20000, 200000):
        theta = -math.pi + TWO_PI * (np.arange(m) + 0.5) / m
        gc = (math.log(radius) + 1j * theta)[None, :]
        mu_p = sl.principal_escape(radius * np.exp(1j * theta), P, 60)[0]
        fl = sl.lifted_escape(gc, P, 60, full=False)
        ex = sl.lifted_escape(gc, P, 60, backend="exact", n_codes=60, full=False)
        lvl = sl.first_crossing_level(ex["codes"])[0][0]
        jump = np.abs(np.diff(ex["mu"][0])) > 0.05
        with np.errstate(invalid="ignore"):
            row = {"r": radius, "samples": m, "principal": int((np.abs(np.diff(mu_p)) > 0.05).sum()),
                   "lift_float": int((np.abs(np.diff(fl["mu"][0])) > 0.05).sum()),
                   "lift_float_masked": int((np.abs(np.diff(np.where(fl["nu"][0] > 0, np.nan, fl["mu"][0]))) > 0.05).sum()),
                   "lift_exact": int(jump.sum()), "seams": int((lvl > 0).sum()), "jumps_on_a_seam": int((jump & (lvl > 0)).sum()),
                   "seam_levels": sorted(set(lvl[lvl > 0].tolist()))}
        circle_rows.append(row)
        print("  %.2f   %6d     %5d          %5d (%5d)         %5d          %3d                %3d"
              % (radius, m, row["principal"], row["lift_float"], row["lift_float_masked"], row["lift_exact"], row["seams"], row["jumps_on_a_seam"]))
E3["circles"] = circle_rows
# the same bound for other exponents: seams on circles just inside and just outside 2^(1/(p-1)), 200000 samples, 60 levels
bound_rows = []
print("\nseams of the lift on circles around the bound 2^(1/(p-1)):")
for label, p, backend, exact_p in (("2", 2, "exact", None), ("2.5", 2.5, "exact", None), ("7/3", 7 / 3, "exact", Fraction(7, 3)),
                                   ("3.7", 3.7, "fixed", None), ("phi", sl.PHI, "fixed", "phi")):
    bound = 2.0 ** (1.0 / (p - 1.0))
    counts = []
    for factor in (0.90, 0.97, 1.001, 1.05):
        theta = -math.pi + TWO_PI * (np.arange(200000) + 0.5) / 200000
        codes = sl.lift_side_codes((math.log(bound * factor) + 1j * theta)[None, :], p, 60, backend=backend, exact_p=exact_p)
        counts.append(int((sl.first_crossing_level(codes)[0][0] > 0).sum()))
    bound_rows.append({"p": label, "bound": bound, "seams_at_0.90_0.97_1.001_1.05": counts})
    print("  p = %-4s bound %.4f: %5d at 0.90, %5d at 0.97, %d at 1.001, %d at 1.05 times the bound" % (label, bound, *counts))
E3["seam_bound_other_exponents"] = bound_rows

# (e) Sheets: gamma + 2 pi i k at a fixed c.
sheet_rows = []
ks = np.arange(-4, 9)
print("\nescape index n and smooth count on the sheets k = -4 .. 8 of a fixed c (exact, 300 levels)")
for c0 in (1.3 * cmath.exp(1.0j), 0.9 * cmath.exp(2.0j)):
    ex = sl.lifted_escape((cmath.log(c0) + 2j * math.pi * ks)[None, :], P, 300, backend="exact")
    sheet_rows.append({"c": c0, "k": ks.tolist(), "n": ex["n"][0].tolist(), "mu": ex["mu"][0].tolist()})
    print("  c = %.3f%+.3fi:  n  = %s" % (c0.real, c0.imag, ex["n"][0].tolist()))
    print("                     mu = %s" % np.round(ex["mu"][0], 3).tolist())
# at which level does sheet k part from sheet 0? (a bounded orbit, |c| = 0.2, so that every level exists)
g_in = cmath.log(0.2 * cmath.exp(1.0j))
part = {}
for k in (1, 2, 3, 4, 6, 8, 12, 16, 32, 64):
    first = 0
    for m in range(2, 12):
        a = sl.lifted_escape(np.array([[g_in]]), P, m, backend="exact")
        b = sl.lifted_escape(np.array([[g_in + 2j * math.pi * k]]), P, m, backend="exact")
        za = cmath.exp(complex(a["rho"][0, 0], TWO_PI * a["t"][0, 0]))
        zb = cmath.exp(complex(b["rho"][0, 0], TWO_PI * b["t"][0, 0]))
        if abs(za - zb) > 1e-9:
            first = m
            break
    part[k] = first
print("  first level at which z_n on sheet k differs from sheet 0 (c = 0.2 e^i): %s" % part)
E3["sheets"] = {"fixed_c": sheet_rows, "first_level_that_differs_from_sheet_0": part}

# %% [markdown]
# Reading the figure and the tables:
#
# - **The seams form a tree (Q1).** The seam of level 2 is the horizontal line $\operatorname{Im}\gamma = 2\pi/3$, from $\operatorname{Re}\gamma = -\infty$ (that is $c = 0$) to the centre of level 2. Two seams of level 3 leave that centre and end at two centres of level 3; seams of level 4 leave those, and so on. The escape count is torn along every one of them, which gives the fans of Results 3. The phase of $z_4$ shows the same lines as jumps of hue.
# - **At every centre: one seam in, two or three out.** On a ring around each of the 444 centres of the lift, exactly one seam of the centre's own level is met (444 of 444), and two or three of the next level (442 of 444; the two exceptions are centres of level 7 whose ring is crossed by a seam of a lower level). Two or three is $\lfloor p\rfloor$ or $\lceil p\rceil$: around a zero of $z_m$ the argument of $X_m$ turns $p$ times.
# - **Deeper seams can end at a shallow centre.** 60 centres are also met by seams two or more levels deeper, among them both centres of level 2 (the magenta lines in the figure are of level 5). The reason is in the rule. At $c = e^{2\pi i/3}$, $z_2 = 0$ is followed by $z_3 = c$ with $w_3 = \gamma + 2\pi i k$, and then $z_4 = c\,(e^{2\pi i p k}\,c^{\,p-1} + 1) = c\,(1 - e^{2\pi i p k})$, which is zero when $p\,k$ is an integer. E2 found $w_3$ on sheets 2, 3, 1, 2 around this centre. In the two sectors with $k = 2$ the centre is a zero of $z_4$ as well, and seams of level 5 leave it.
# - **No seam outside $\lvert c\rvert = 2^{1/(p-1)}$ (Q2).** In the window of the picture the outermost seam of each level lies at $\lvert c\rvert = 0.998$ (level 2), 1.444, 1.535, 1.5525 (level 5, the largest), 1.530, 1.535, 1.465, and below 1.47 for levels 9 to 12; the bound is 1.5874. On circles there is no seam at 60 levels for $\lvert c\rvert = 1.58, 1.60, 1.70, 2.2$, and 2 at 1.55. For $p = 2,\ 2.5,\ 7/3,\ 3.7$ and $\varphi$ there is none at 1.001 and 1.05 times the bound. For all but $\varphi$ there are seams at 0.97 times the bound, so the bound is nearly sharp there; for $\varphi$ it is not (none at 0.90 either).
# - **The pre-check of section 1.6, repeated.** With 20,000 samples the principal branch has 786, 480, 2 and 0 jumps above 0.05 on the circles 1.30, 1.45, 1.70 and 2.2 (pre-check: 790, 492, 2, 0), and the lift 78, 130, 0, 0, exactly the pre-check's numbers. Float64 and the exact backend agree here, so the worry that 60 levels were past the horizon was unfounded for these circles: their orbits escape first. But the number is not a count of cuts. With 200,000 samples it becomes 152 and 98 for the lift and 2,508 and 1,610 for the principal branch. The true seams of the lift number 8 and 8 (14 and 10 at the finer sampling, which resolves thin slivers), and each of them is among the jumps.
# - **Sheets.** At $c = 0.702 + 1.094i$ the escape index is 7 on all thirteen sheets and the smooth count repeats with period 4 to two decimals, as the pre-check saw, and with period 8 to three. Inside the seam radius, at $c = -0.375 + 0.818i$, the index runs from 7 to 15 with period 8, broken at $k = 8$. The exact rule for $p = 5/2$: sheet $k$ first differs from sheet 0 at level $2 + v_2(k)$, where $2^{v_2(k)}$ is the largest power of two dividing $k$ (measured for ten values of $k$ up to 64).
#
# ### Results 5: the cut metric, and what it does not see
#
# Every rule is scored with `sl.cut_metric` at its defaults (600 and 1200 px), as E1 scored the principal branch. Beside the cut edges the table counts the seams themselves, from the side codes up to level 40: pixel pairs that both escape and are separated by a seam, how many of those lie in the resolved part of the picture, and how many of the resolved ones the metric sees (a jump of the escape count above 0.25).

# %%
def edge_values(field, mask_h, mask_v):
    """Absolute jumps of a field on the flagged 4-neighbour edges."""
    return np.concatenate([np.abs(np.diff(field, axis=1))[mask_h], np.abs(np.diff(field, axis=0))[mask_v]])


metric_rows = []
SCENE_VIEWS = {}
print("cut metric (sl.cut_metric, defaults, 600 / 1200 px) and seams (levels up to %d) per scene and rule" % N_CODES)
print("scene  rule                     cut edges   eligible   exterior   fraction   unresolved px   seam edges (exterior / eligible / seen by the metric)   cut edges on a seam   s")
for name in ("A", "B", "C"):
    sc = sl.SCENES[name]
    for rule in ("principal", "z-lift float64, unmasked", "z-lift float64, masked", "z-lift exact", "c-anchored"):
        t0 = time.time()
        base_rule = "z-lift float64" if rule.startswith("z-lift float64") else rule
        want_codes = N_CODES if (name != "C" and rule in ("z-lift exact", "c-anchored")) else 0
        lo = scene_fields(name, base_rule, 600, codes=want_codes, full=(name != "C" and base_rule != "principal"))
        hi = scene_fields(name, base_rule, 1200)
        mu_lo, mu_hi = lo["mu"], hi["mu"]
        unresolved = 0
        if base_rule == "z-lift float64":
            unresolved = int((lo["nu"] > 0).sum())
            if rule.endswith(", masked"):
                mu_lo = np.where(lo["nu"] > 0, np.nan, mu_lo)
                mu_hi = np.where(hi["nu"] > 0, np.nan, mu_hi)
        m = sl.cut_metric(mu_lo, mu_hi)
        row = {"scene": name, "rule": rule, "cut_edges": m["cut_edges"], "eligible_edges": m["eligible_edges"],
               "exterior_edges": m["exterior_edges"], "cut_fraction": m["cut_fraction"], "unresolved_pixels": unresolved,
               "escaped_share": float(np.isfinite(mu_lo).mean())}
        seam_text = "        -"
        if name != "C" and rule in ("principal", "z-lift exact", "c-anchored"):
            if rule == "principal":
                lvl_h, lvl_v = sl.principal_loci(sl.scene_grid(name, 600)[0], sc["p"], lo["n"], N_CODES)
            else:
                lvl_h, lvl_v = sl.first_crossing_level(lo["codes"])
            n = lo["n"]
            ext_h, ext_v = (n[:, :-1] > 0) & (n[:, 1:] > 0), (n[:-1, :] > 0) & (n[1:, :] > 0)
            el_h, el_v = m["elig_h"] & (lvl_h > 0), m["elig_v"] & (lvl_v > 0)
            jm = edge_values(mu_lo, el_h, el_v)
            by_level = {}
            for cut, lvl in ((m["cut_h"], lvl_h), (m["cut_v"], lvl_v)):
                for v in lvl[cut]:
                    by_level[int(v)] = by_level.get(int(v), 0) + 1
            row.update({"seam_edges_exterior": int(((lvl_h > 0) & ext_h).sum() + ((lvl_v > 0) & ext_v).sum()),
                        "seam_edges_eligible": int(jm.size), "seam_edges_seen": int((jm > 0.25).sum()),
                        "seam_edges_jump_below_0.05": int((jm < 0.05).sum()), "seam_median_jump": float(np.median(jm)),
                        "cut_edges_on_a_seam": int((m["cut_h"] & (lvl_h > 0)).sum() + (m["cut_v"] & (lvl_v > 0)).sum()),
                        "cut_edges_by_seam_level": dict(sorted(by_level.items()))})
            if rule == "z-lift exact":                       # the angle: Im B across seam edges and elsewhere
                off = edge_values(lo["b"].imag, m["elig_h"] & (lvl_h == 0), m["elig_v"] & (lvl_v == 0))
                on = edge_values(lo["b"].imag, el_h, el_v)
                thr = float(np.percentile(off, 99.9))
                row.update({"im_b_jump_off_seams_median_p999": [float(np.median(off)), thr],
                            "im_b_jump_on_seams_median": float(np.median(on)), "seam_edges_above_p999_in_im_b": int((on > thr).sum())})
            seam_text = "%6d / %6d / %6d                 %4d" % (row["seam_edges_exterior"], row["seam_edges_eligible"],
                                                                 row["seam_edges_seen"], row["cut_edges_on_a_seam"])
        row["seconds"] = time.time() - t0
        metric_rows.append(row)
        print("  %s    %-24s %7d   %8d   %8d   %.5f      %7d        %-58s %5.1f"
              % (name, rule, row["cut_edges"], row["eligible_edges"], row["exterior_edges"], row["cut_fraction"], unresolved,
                 seam_text, row["seconds"]))
        if name == "C" and rule in ("principal", "z-lift exact", "c-anchored"):
            SCENE_VIEWS[rule] = lo
        del lo, hi, mu_lo, mu_hi, m
E3["metric"] = {"baselines_E1": {"A": 159, "B": 1753, "C": 9552}, "seam_levels_up_to": N_CODES, "rows": metric_rows}
for r_ in metric_rows:
    if "seam_median_jump" in r_:
        print("  %s %-12s resolved seam edges: %5d, seen by the metric %5.2f %%, jump of mu below 0.05 at %5d, median jump %.3f"
              % (r_["scene"], r_["rule"], r_["seam_edges_eligible"], 100.0 * r_["seam_edges_seen"] / r_["seam_edges_eligible"],
                 r_["seam_edges_jump_below_0.05"], r_["seam_median_jump"]))
for r_ in metric_rows:
    if "cut_edges_by_seam_level" in r_ and r_["rule"] != "principal":
        print("  %s %-12s cut edges by level of the seam they lie on (0 = on none): %s" % (r_["scene"], r_["rule"], r_["cut_edges_by_seam_level"]))
for r_ in metric_rows:
    if "im_b_jump_on_seams_median" in r_:
        print("  %s z-lift exact, |d Im B| between neighbours: off seams median %.1e, 99.9 %% %.1e; on seams median %.1e; %d of %d seam edges are above the 99.9 %% level (the escape count sees %d)"
              % (r_["scene"], *r_["im_b_jump_off_seams_median_p999"], r_["im_b_jump_on_seams_median"], r_["seam_edges_above_p999_in_im_b"],
                 r_["seam_edges_eligible"], r_["seam_edges_seen"]))

# The stress case of E1: p = 2 + 0.3i on the full view.
stress_rows = []
print("\np = 2 + 0.3i, |Re c|, |Im c| < 2, 200 levels")
STRESS = {}
for rule in ("principal", "z-lift exact", "c-anchored"):
    fields = []
    for nx in (600, 1200):
        c, extent_s = sl.grid_c(0j, 4.0, nx)
        if rule == "principal":
            fields.append({"mu": sl.principal_escape(c, 2 + 0.3j, 200)[0]})
        elif rule == "z-lift exact":
            fields.append(sl.lifted_escape(np.log(c), 2 + 0.3j, 200, backend="exact", full=False))
        else:
            fields.append(sl.lifted_escape(np.log(c), 2 + 0.3j, 200, anchor="c", full=False))
    m = sl.cut_metric(fields[0]["mu"], fields[1]["mu"])
    STRESS[rule] = fields[0]
    stress_rows.append({"rule": rule, "cut_edges": m["cut_edges"], "eligible_edges": m["eligible_edges"],
                        "exterior_edges": m["exterior_edges"], "escaped_share": float(np.isfinite(fields[0]["mu"]).mean())})
    print("  %-13s cut edges %5d, eligible %7d, exterior %7d, radially escaping share %.4f"
          % (rule, m["cut_edges"], m["eligible_edges"], m["exterior_edges"], stress_rows[-1]["escaped_share"]))
cls_s = sl.lift_classify(STRESS["z-lift exact"])
upper = sl.grid_c(0j, 4.0, 600)[0].imag > 0
stress_rows.append({"z_lift_classes_trapped_radial_winding": [float((cls_s == k).mean()) for k in range(3)],
                    "winding_share_upper_half": float((cls_s[upper] == 2).mean()), "winding_share_lower_half": float((cls_s[~upper] == 2).mean()),
                    "mu_range": [float(np.nanmin(STRESS["z-lift exact"]["mu"])), float(np.nanmax(STRESS["z-lift exact"]["mu"]))]})
print("  z-lift: trapped %.4f, radial %.4f, winding %.4f; winding share of the upper half plane %.4f, of the lower %.4f; smooth count from %.1f to %.1f"
      % (*stress_rows[-1]["z_lift_classes_trapped_radial_winding"], stress_rows[-1]["winding_share_upper_half"],
         stress_rows[-1]["winding_share_lower_half"], *stress_rows[-1]["mu_range"]))
E3["stress_complex_p"] = stress_rows

# Scene C on its side: the three rules and the class map of the lift.
extent_c = sl.scene_grid("C", 600)[1]
side = (extent_c[2] / math.pi, extent_c[3] / math.pi, extent_c[0], extent_c[1])
cls_c = sl.lift_classify(SCENE_VIEWS["z-lift exact"])
fig, axes = plt.subplots(4, 1, figsize=(13.5, 10.4))
for ax, img, title in ((axes[0], sl.palette(SCENE_VIEWS["principal"]["mu"]), "principal branch: the same picture on every sheet"),
                       (axes[1], sl.palette(SCENE_VIEWS["z-lift exact"]["mu"]), "z-anchored lift, fixed-point sheet index"),
                       (axes[2], CLASS_COLOURS[cls_c], "classes of the lift: black trapped, grey radial escape, orange winding"),
                       (axes[3], sl.palette(SCENE_VIEWS["c-anchored"]["mu"]), r"c-anchored lift: period $2\pi / (p - 1) = 3.24\,\pi$")):
    ax.imshow(np.transpose(img, (1, 0, 2)), origin="lower", extent=side, aspect="auto", interpolation="nearest")
    ax.set_title(title, fontsize=9)
    ax.set_ylabel(r"Re $\gamma$")
axes[2].axvline(sl.band_half_width(sl.PHI) / math.pi, color="c", lw=0.8, ls="--")
axes[3].set_xlabel(r"Im $\gamma$ / $\pi$   (one sheet per 2 units)")
fig.suptitle(r"Scene C: $z^{\varphi} + c$, unrolled, four sheets, 200 levels", fontsize=11)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E3_scene_C")

# %% [markdown]
# Reading the tables and the figure:
#
# | Scene | Principal (E1) | z-lift, exact | z-lift, float64 masked | z-lift, float64 unmasked | c-anchored |
# |---|---|---|---|---|---|
# | A | 159 | 813 | 822 | 814 | 17 |
# | B | 1,753 | 307 | 307 | 307 | 200 |
# | C | 9,552 | 1,893 | 1,906 | 6,726 | 1,480 |
#
# - **The prediction "the cut metric falls sharply" holds for B and C and fails for A.** The lift has 5.7 times fewer cut edges than the principal branch in scene B and 5.0 times fewer in scene C, and 5.1 times more in scene A.
# - **The seam counts explain it.** In scene A the principal rule has 56,363 seam edges between escaping pixels. 34,570 of them lie in the resolved part, and the metric sees 159 of those, 0.5 %. The lift has 6,277 seam edges, nine times fewer. Only 928 are resolved, because its seams lie near the set, and the metric sees 807 of those, 87 %, with a median jump of 1.9 in the escape count. So the lift has far fewer seams, and nearly all of them are visible. The principal rule has many, nearly all invisible in the escape count, because they lie where E1 found the jump of the count to die out.
# - **The cut edges are the seams.** 798 of the 813 cut edges of the lift in scene A lie on a seam, and 296 of 307 in scene B; they belong to levels 2 to 12 and 5 to 9. For the c-anchored rule it is 17 of 17 and 200 of 200.
# - **The angle sees a little more than the count.** Taking $\operatorname{Im} B$ instead of the escape count, and as threshold the jump that 0.1 % of the ordinary pixel pairs exceed, 870 of the 928 resolved seam edges of scene A are found (the count: 807), and 344 of 345 in scene B (296). No quantity tested finds all of them; the side codes do by construction.
# - **Scene B is almost empty under the lift.** Every pixel escapes. The decorations that the principal branch shows there, and that its level-2 cut slices, are not part of the lift's picture; the 307 cut edges come from seams of levels 5 to 9 in one corner.
# - **The mask does its job.** The masked float64 picture scores within about 1 % of the exact one (822 against 813, 1,906 against 1,893). Unmasked, scene C has 6,726 cut edges: 732,719 of its pixels, 32 %, are beyond the horizon.
# - **The c-anchored rule has the lowest score on every scene, and the most seams**: 101,801 seam edges between escaping pixels in scene A, of which the metric sees 17 of 79,684 resolved ones. Its score is low for the reason the principal rule's is, only more so.
# - **Complex exponent.** For $p = 2 + 0.3i$ the lift has 895 cut edges against 4,992, but only 52 % of the picture escapes: 78.5 % of the upper half plane is winding and none of the lower. With complex $p$ the modulus depends on the sheet, $\lvert z^p\rvert = e^{\operatorname{Re}p\cdot\rho - \operatorname{Im}p\cdot\Theta}$, so an angle that grows positive crushes $z^p$ to zero and the orbit sits at $c$ for ever. The lift and the principal picture have little in common here. This is E7's subject.
# - **Scene C.** The principal picture is the same on every sheet. The lift's is not: no two sheets agree, and the seam of level 2 is the vertical line at $\operatorname{Im}\gamma = \pi\varphi = 1.618\,\pi$, which is also the edge of the band (dashed in the class map). The c-anchored picture repeats, with the period $3.24\,\pi$ that Results 6 derives.
#
# ### Results 6: the c-anchored rule is a family in $\lambda = c^{\,p-1}$
#
# The c-anchored rule is $w' = \gamma + \operatorname{Log}(1 + e^{p w - \gamma})$. Put $\zeta_n = z_n / c$. Then $w_n - \gamma$ is the principal logarithm of $\zeta_n$, and the rule reads
#
# $$\zeta_{n+1} = \lambda\,\zeta_n^{\,p} + 1, \qquad \zeta_1 = 1, \qquad \lambda = e^{(p-1)\gamma} = c^{\,p-1},$$
#
# with the principal power. The sheet of $\gamma$ enters through $\lambda$ only. This was noticed after the first metric table, not predicted; the cell below tests it.

# %%
# The c-anchored rule depends on gamma only through lambda = exp((p - 1) gamma) = c^(p-1).
rng = np.random.default_rng(4)
gs = rng.uniform(-1.5, 1.0, 4000) + 1j * rng.uniform(-math.pi, 9 * math.pi, 4000)
lambda_rows = []
for label, p in (("2.5", 2.5), ("phi", sl.PHI), ("7/3", 7 / 3)):
    a = sl.lifted_escape(gs[None, :], p, 60, anchor="c")
    b = sl.lifted_escape((gs + 2j * math.pi / (p - 1))[None, :], p, 60, anchor="c")
    lam = np.exp((p - 1) * gs)
    zeta = np.ones(gs.shape, dtype=np.complex128)
    n_direct = np.zeros(gs.shape, dtype=np.int32)
    with np.errstate(all="ignore"):
        for n in range(1, 61):                           # zeta = z / c, principal power
            n_direct[(n_direct == 0) & (gs.real + np.log(np.abs(zeta)) > sl.ESCAPE_RHO)] = n
            zeta = np.where(n_direct == 0, lam * np.exp(p * np.log(zeta)) + 1.0, zeta)
    esc = (a["n"][0] > 0) & (a["n"][0] == b["n"][0])
    lambda_rows.append({"p": label, "points": int(gs.size), "same_n_after_shift": int((a["n"] == b["n"]).sum()),
                        "max_d_mu_after_shift": float(np.abs(a["mu"] - b["mu"])[0][esc].max()),
                        "same_n_as_zeta_iteration": int((n_direct == a["n"][0]).sum()), "winding": int((a["nw"] > 0).sum()),
                        "flagged": int((a["nu"] > 0).sum())})
    r_ = lambda_rows[-1]
    print("p = %-4s 4000 points on five sheets: gamma and gamma + 2 pi i / (p - 1) give the same escape index at %d, max |d mu| %.1e; "
          "zeta -> lambda zeta^p + 1 with the principal power gives the same index at %d; flagged %d"
          % (label, r_["same_n_after_shift"], r_["max_d_mu_after_shift"], r_["same_n_as_zeta_iteration"], r_["flagged"]))

# The lambda-plane: one picture per exponent, no sheets.
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.9))
LAMBDA_VIEW = {"center": -0.4 + 0j, "width": 5.0}
for ax, (label, p, name) in zip(axes, (("2.5", 2.5, "2.5"), ("phi", sl.PHI, r"\varphi"), ("2", 2.0, "2"))):
    fields = []
    for nx in (600, 1200):
        lam, extent_l = sl.grid_c(LAMBDA_VIEW["center"], LAMBDA_VIEW["width"], nx)
        fields.append(sl.lifted_escape(np.log(lam) / (p - 1), p, 200, anchor="c", n_codes=N_CODES if nx == 600 else 0, full=False))
    m = sl.cut_metric(fields[0]["mu"], fields[1]["mu"])
    lvl_h, lvl_v = sl.first_crossing_level(fields[0]["codes"])
    n = fields[0]["n"]
    seams = int(((lvl_h > 0) & (n[:, :-1] > 0) & (n[:, 1:] > 0)).sum() + ((lvl_v > 0) & (n[:-1, :] > 0) & (n[1:, :] > 0)).sum())
    lambda_rows.append({"p": label, "lambda_plane_cut_edges": m["cut_edges"], "eligible_edges": m["eligible_edges"],
                        "exterior_edges": m["exterior_edges"], "seam_edges_exterior": seams})
    ax.imshow(sl.palette(fields[0]["mu"]), origin="lower", extent=extent_l, interpolation="nearest")
    ax.set_title(r"$\zeta \mapsto \lambda\zeta^{%s} + 1$: %d cut edges, %d seam edges" % (name, m["cut_edges"], seams), fontsize=9)
    ax.set_xlabel(r"Re $\lambda$")
axes[0].set_ylabel(r"Im $\lambda$")
fig.tight_layout()
sl.show_as_jpeg(fig, "E3_lambda_plane")
for r_ in lambda_rows[3:]:
    print("lambda plane, p = %-4s cut edges %4d of %d eligible; seam edges between escaping pixels %d (levels up to %d)"
          % (r_["p"], r_["lambda_plane_cut_edges"], r_["eligible_edges"], r_["seam_edges_exterior"], N_CODES))
E3["c_anchored_lambda_family"] = lambda_rows

# %% [markdown]
# Reading the output:
#
# - **The identity holds.** At 4,000 random points on five sheets, for $p = 2.5,\ \varphi$ and $7/3$: shifting $\gamma$ by $2\pi i/(p-1)$ changes no escape index and changes the smooth count by at most $7 \times 10^{-9}$, and the direct iteration of $\zeta \mapsto \lambda\zeta^{p} + 1$ gives the same escape index at all of them.
# - **So the c-anchored rule has no sheets.** Its picture in the unrolled plane has the vertical period $2\pi/(p-1)$: $240^\circ$ for $p = 2.5$, which is why the c-plane picture of Results 3 repeats its bulbs around the origin, and $3.24\,\pi$ for $\varphi$. All of it is one picture in the $\lambda$-plane, shown above. For $p = 2$ that picture is the Mandelbrot set, with $\lambda = c$.
# - **Its cuts are those of the principal power of $\zeta$**: $\zeta_n \in \mathbb{R}^-$, which is $z_n / c \in \mathbb{R}^-$, as Q3 said. The seam of level 2 is the negative real axis beyond $\lambda = -1$; the picture is symmetric under $\lambda \mapsto \bar\lambda$, so the escape count does not see it. The $\lambda$-plane pictures have 30 cut edges for $p = 2.5$ and 163 for $\varphi$, among about 640,000 resolved pairs, and 85,160 and 94,636 seam edges between escaping pixels. ($p = 2$ has 86,208 seams of $w$ too, and 0 cut edges: there they do not touch $z$.)
# - **Q3 is half right.** The rule is what Q3 said it is, and its cuts do reach infinity. "No gain" was wrong as far as the escape count goes: it has the lowest score of the three rules on every scene. It is not branch consistent in any stronger sense: it has the most seams, and a colouring that uses the angle will show them (E9).
#
# ### Results 7: the lift against continuation from infinity (C3)
#
# `sl.continue_along_path` (E2) follows a branch along a path with an adaptive step. Here it runs along horizontal rays from $\operatorname{Re}\gamma = 3$ inward, and reports where the branch it carries stops being the pointwise lift.

# %%
# Horizontal rays from Re gamma = 3 inward: the continuation of E2 against the pointwise lift.
def ray_departures(p, ys, n_levels, x_end, samples=1801):
    """For each ray Im gamma = y: where the continued branch stops being the pointwise lift (NaN = nowhere)."""
    xs = np.linspace(3.0, x_end, samples)
    depart = np.full(ys.size, np.nan)
    gave_up = np.zeros(ys.size, dtype=bool)
    worst, substeps, missed = 0.0, 0, 0
    for j, y in enumerate(ys):
        path = xs + 1j * y
        w, info = sl.continue_along_path(path, p, n_levels, max_substeps=20000)
        changed = np.nonzero((info["itin"] != 0).any(axis=1) | ~info["ok"])[0]
        upto = changed[0] if changed.size else xs.size
        gave_up[j] = bool((~info["ok"]).any()) and not (info["itin"][: upto + 1] != 0).any()
        if changed.size:
            depart[j] = xs[upto]
            seen = np.nonzero(sl.first_crossing_level(sl.lift_side_codes(path[None, :], p, n_levels))[0][0] > 0)[0]
            missed += int(seen.size == 0 or seen[0] > upto + 1)    # side codes at this sampling see no seam there
        wl, _ = sl.lift_orbit_np(path[:upto], p, n_levels)
        with np.errstate(all="ignore"):
            d = np.abs(w[:upto] - wl.T) / (1.0 + np.abs(wl.T))
        worst = max(worst, float(np.nanmax(np.where(np.isfinite(d), d, 0.0))) if upto else 0.0)
        substeps += int(info["substeps"].sum())
    return xs, depart, worst, substeps, gave_up, missed


ray_rows = []
RAYS = {}
for label, p, ys, n_levels, x_end, window in (
        ("2.5", P, -math.pi + TWO_PI * (np.arange(360) + 0.5) / 360, 28, -1.5, ((-1.5, 1.1), (-math.pi, math.pi))),
        ("phi", sl.PHI, -math.pi + 8 * math.pi * (np.arange(240) + 0.5) / 240, 40, -2.5, ((-2.5, 1.5), (-math.pi, 7 * math.pi)))):
    t0 = time.time()
    xs, depart, worst, substeps, gave_up, missed = ray_departures(p, ys, n_levels, x_end)
    bound = math.log(2.0) / (p - 1.0)
    g, extent = sl.grid_gamma(window[0], window[1], 500)
    backend, exact_p = ("exact", None) if label == "2.5" else ("fixed", "phi")
    r = sl.lifted_escape(g, p, 200, backend=backend, exact_p=exact_p)
    edge = np.interp(g.imag[:, 0], ys, np.where(np.isfinite(depart), depart, x_end))
    esc = r["n"] > 0
    outside = (g.real > edge[:, None]) & esc
    ray_rows.append({"p": label, "rays": int(ys.size), "samples_per_ray": int(xs.size), "levels": n_levels, "seconds": time.time() - t0,
                     "substeps": substeps, "max_relative_difference_before_departure": worst,
                     "rays_that_depart": int(np.isfinite(depart).sum()), "rays_given_up_before_departure": int(gave_up.sum()),
                     "departures_not_seen_by_side_codes_at_this_sampling": missed,
                     "rightmost_departure_re_gamma": float(np.nanmax(depart)), "bound_re_gamma": bound,
                     "share_of_escaping_pixels_before_departure": float(outside.sum() / esc.sum())})
    RAYS[label] = (ys, depart, r, extent, bound)
    r_ = ray_rows[-1]
    print("p = %s: %d rays, %d levels, %d substeps, %.0f s.  Before the ray leaves the lift: max relative |w_cont - w_lift| = %.1e"
          % (label, r_["rays"], n_levels, substeps, r_["seconds"], worst))
    print("   rays on which the continuation stops being the pointwise lift: %d (given up before that: %d); rightmost at Re gamma = %.4f, |c| = %.4f; bound %.4f"
          % (r_["rays_that_depart"], r_["rays_given_up_before_departure"], r_["rightmost_departure_re_gamma"],
             math.exp(r_["rightmost_departure_re_gamma"]), bound))
    print("   escaping pixels of the window that their ray reaches while it is still the lift: %.4f" % r_["share_of_escaping_pixels_before_departure"])
    print("   rays on which side codes at the %d samples of the ray show no seam where the continuation leaves the lift: %d" % (xs.size, missed))
E3["rays"] = ray_rows

fig, axes = plt.subplots(2, 1, figsize=(13.5, 7.4))
for ax, label in zip(axes, ("2.5", "phi")):
    ys, depart, r, extent, bound = RAYS[label]
    img = sl.palette(r["mu"])
    img[sl.lift_classify(r) == 2] = (0.35, 0.18, 0.05)
    ax.imshow(np.transpose(img, (1, 0, 2)), origin="lower", aspect="auto", interpolation="nearest",
              extent=(extent[2] / math.pi, extent[3] / math.pi, extent[0], extent[1]))
    ax.plot(ys / math.pi, depart, ".", ms=3.5, color="#ffe000", label="where the ray from the right stops being the lift")
    ax.axhline(bound, color="w", lw=0.9, ls="--", label=r"bound $\ln 2 / (p - 1)$")
    if label == "2.5":
        for level in range(4, 1, -1):
            cs = A_LIFT[level]
            ax.plot(cs.imag / math.pi, cs.real, "o", ms=10 - level, mfc=LEVEL_COLOURS[level], mec="k", mew=0.6, ls="none")
    ax.set_ylabel(r"Re $\gamma$")
    ax.set_title(r"$p = %s$, z-anchored lift (brown: winding); rays run downwards from Re $\gamma$ = 3" % ("2.5" if label == "2.5" else r"\varphi"), fontsize=9)
    ax.legend(fontsize=7, loc="upper right")
axes[1].set_xlabel(r"Im $\gamma$ / $\pi$")
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E3_rays")

# %% [markdown]
# Reading the figure and the numbers:
#
# - **Up to its first seam, the lift is the continuation.** Along 360 rays for $p = 2.5$ (28 levels) and 240 rays for $\varphi$ (40 levels), the continued branch and the pointwise lift agree to $1.9 \times 10^{-15}$ and $8.6 \times 10^{-16}$ (relative) at every sample before the ray leaves the lift.
# - **Every ray leaves it somewhere**, because every ray runs into a seam tree or into the set. The points where this happens (yellow) trace the outer edge of the trees and then the boundary of the non-escaping set. The outermost is at $\operatorname{Re}\gamma = 0.425$ ($\lvert c\rvert = 1.53$) for $p = 2.5$ and at 0.9375 ($\lvert c\rvert = 2.55$) for $\varphi$, inside the bounds 0.462 and 1.12 of Q2.
# - **Share of the picture.** 74.9 % of the escaping pixels of the window for $p = 2.5$, and 90.4 % for $\varphi$, are reached by their ray while it still carries the lift.
# - **C3 is confirmed, with two corrections.** "None run to infinity" is true and can be said exactly: no seam outside $\lvert c\rvert = 2^{1/(p-1)}$. "Short arcs" is not the right picture: the arcs join up into trees that reach from $c = 0$ out to that radius. Beyond a seam the ray's branch and the lift are different branches (E2: they differ by the monodromy of the centre the ray passed). Away from its seams the lift is still a composition of analytic functions, so on the connected seam-free region that reaches infinity it is the continuation along paths that go around the trees. Whether that region is all of the escaping set was not tested.
#
# ### Results 8: trapped, radial, winding (C5), and whether the winding region is noise (Q6)
#
# The three classes are read from `lifted_escape`: a pixel with `n > 0` escapes radially; of the rest, `nw > 0` means the angle left the band (winding) and `nw = 0` that it never did (trapped).

# %%
# (a) The band. Prediction Q4: at small |c| the trapped set is exactly |Im gamma| < pi / (p - 1).
band_rows = []
print("p = 2.5, circles |c| = r, 3600 samples, 400 levels (band: |arg c| < %.2f deg)" % math.degrees(sl.band_half_width(P)))
for radius in (0.05, 0.15, 0.25, 0.32, 0.40, 0.50):
    theta = -math.pi + TWO_PI * (np.arange(3600) + 0.5) / 3600
    cls = sl.lift_classify(sl.lifted_escape((math.log(radius) + 1j * theta)[None, :], P, 400, backend="exact"))[0]
    inside = np.abs(theta) < sl.band_half_width(P)
    band_rows.append({"r": radius, "inside_band": int(inside.sum()), "inside_trapped": int((cls[inside] == 0).sum()),
                      "inside_radial": int((cls[inside] == 1).sum()), "outside_band": int((~inside).sum()),
                      "outside_winding": int((cls[~inside] == 2).sum()), "outside_radial": int((cls[~inside] == 1).sum()),
                      "outside_trapped": int((cls[~inside] == 0).sum())})
    r_ = band_rows[-1]
    print("  r = %.2f: inside the band %d samples, trapped %d, radial %d;  outside %d samples, winding %d, radial %d, trapped %d"
          % (radius, r_["inside_band"], r_["inside_trapped"], r_["inside_radial"], r_["outside_band"], r_["outside_winding"],
             r_["outside_radial"], r_["outside_trapped"]))
print("  c* = (p - 1) / p^(p / (p - 1)) = %.4f" % ((P - 1) / P ** (P / (P - 1))))
g_c = sl.scene_grid("C", 600)[0]
col = cls_c[:, 5]
trapped_im = g_c.imag[:, 5][col == 0]
per_sheet = []
for k in range(4):
    rows_k = (g_c.imag > (2 * k - 1) * math.pi) & (g_c.imag <= (2 * k + 1) * math.pi)
    per_sheet.append([float((cls_c[rows_k] == v).mean()) for v in range(3)])
print("p = phi, scene C: at Re gamma = %.3f the trapped pixels span Im gamma = %.4f .. %.4f (band edge %.4f, lower edge of the scene %.4f)"
      % (g_c.real[0, 5], trapped_im.min(), trapped_im.max(), sl.band_half_width(sl.PHI), -math.pi))
print("   per sheet k = 0 .. 3, trapped / radial / winding: " + ";  ".join("%.3f / %.3f / %.3f" % tuple(v) for v in per_sheet))
E3["band"] = {"p_2.5_circles": band_rows, "c_star_2.5": (P - 1) / P ** (P / (P - 1)),
              "phi_trapped_im_gamma_range_at_left_edge": [float(trapped_im.min()), float(trapped_im.max())],
              "phi_band_edge": sl.band_half_width(sl.PHI), "phi_classes_per_sheet_trapped_radial_winding": per_sheet}

# (b) B = lim w_n / p^(n-1) in the three classes (scene A, 600 px).
g_a = np.log(sl.scene_grid("A", 600)[0])
b_rows = []
print("\nscene A, B_N = w_N / p^(N-1) at the last level N:")
for depth in (20, 60, 200):
    ex = sl.lifted_escape(g_a, P, depth, backend="exact")
    cls = sl.lift_classify(ex)
    wind, trap = cls == 2, cls == 0
    b_rows.append({"levels": depth, "winding_pixels": int(wind.sum()), "trapped_pixels": int(trap.sum()),
                   "winding_abs_im_b_median_max": [float(np.median(np.abs(ex["b"].imag[wind]))), float(np.abs(ex["b"].imag[wind]).max())],
                   "winding_abs_re_b_max": float(np.abs(ex["b"].real[wind]).max()), "trapped_abs_b_max": float(np.abs(ex["b"][trap]).max())})
    r_ = b_rows[-1]
    print("  N = %3d: winding (%5d px): |Im B| median %.3f, max %.3f, |Re B| at most %.1e;  trapped (%5d px): |B| at most %.1e"
          % (depth, r_["winding_pixels"], *r_["winding_abs_im_b_median_max"], r_["winding_abs_re_b_max"], r_["trapped_pixels"], r_["trapped_abs_b_max"]))
E3["b_by_class"] = b_rows

# (c) The frontier of the winding region. Is the field there noise (C8, Q6)?
FRONTIER = {"center": -0.42 + 0j, "width": 0.36}
c_f, extent_f = sl.grid_c(FRONTIER["center"], FRONTIER["width"], 700)
g_f = np.log(c_f)
frontier_rows = []
panels = []
for depth in (200, 1000, 2000):
    ex = sl.lifted_escape(g_f, P, depth, backend="exact")
    cls = sl.lift_classify(ex)
    img = sl.palette(ex["mu"])
    img[cls == 2] = (0.35, 0.18, 0.05)
    panels.append(img)
    frontier_rows.append({"levels": depth, "radial": float((cls == 1).mean()), "winding": float((cls == 2).mean()),
                          "trapped": float((cls == 0).mean())})
    print("frontier window, %4d levels: radial escape %.4f, winding %.4f, trapped %.4f" % (depth, *[frontier_rows[-1][k] for k in ("radial", "winding", "trapped")]))
fl_f = sl.lifted_escape(g_f, P, 200)
t40 = sl.lifted_escape(g_f, P, 40, backend="exact")
fig, axes = plt.subplots(2, 2, figsize=(11.5, 11.2))
axes[0, 0].imshow(panels[0], origin="lower", extent=extent_f, interpolation="nearest")
axes[0, 0].set_title("exact, 200 levels (brown: winding, never escaped)", fontsize=9)
axes[0, 1].imshow(panels[2], origin="lower", extent=extent_f, interpolation="nearest")
axes[0, 1].set_title("exact, 2000 levels", fontsize=9)
axes[1, 0].imshow(sl.palette(fl_f["mu"]), origin="lower", extent=extent_f, interpolation="nearest")
axes[1, 0].set_title("float64, 200 levels, nothing masked (black: not escaped)", fontsize=9)
axes[1, 1].imshow(t40["t"], origin="lower", extent=extent_f, cmap="twilight", vmin=-0.5, vmax=0.5, interpolation="nearest")
axes[1, 1].set_title(r"exact: $\Theta_{40} / 2\pi$ mod 1 (the angle of $z_{40}$)", fontsize=9)
for ax in axes.ravel():
    ax.set_xlabel("Re c")
axes[0, 0].set_ylabel("Im c")
axes[1, 0].set_ylabel("Im c")
fig.tight_layout()
sl.show_as_jpeg(fig, "E3_winding_frontier")

# neighbour statistics on the pixels of scene A that are still winding (never escaped) at 200 levels
ex200 = sl.lifted_escape(g_a, P, 200, backend="exact")
wind = sl.lift_classify(ex200) == 2
pair = wind[:, :-1] & wind[:, 1:]
noise_rows = []
print("\nscene A, the %d pixels that are winding at 200 levels (%d neighbouring pairs), at level N:" % (wind.sum(), pair.sum()))
print("    N    coherence of the angle between neighbours   |d ln|z|| between neighbours: median, 99 %   float64 equals exact (|dz| < 1e-6)")
for depth in (10, 20, 30, 40, 100, 200):
    ex = sl.lifted_escape(g_a, P, depth, backend="exact")
    fl = sl.lifted_escape(g_a, P, depth)
    zz = np.exp(2j * np.pi * ex["t"])
    coherence = float(abs(np.mean(zz[:, :-1][pair] * np.conj(zz[:, 1:][pair]))))
    d_rho = np.abs(np.diff(ex["rho"], axis=1))[pair]
    dz = np.abs(np.exp(ex["rho"] + 2j * np.pi * ex["t"]) - np.exp(fl["rho"] + 2j * np.pi * fl["t"]))[wind]
    noise_rows.append({"levels": depth, "neighbour_coherence_of_angle": coherence,
                       "neighbour_d_rho_median_p99": [float(np.median(d_rho)), float(np.percentile(d_rho, 99))],
                       "float_equals_exact_share": float((dz < 1e-6).mean())})
    print("  %4d                 %.4f                              %.1e, %.1e                         %.4f"
          % (depth, coherence, np.median(d_rho), np.percentile(d_rho, 99), noise_rows[-1]["float_equals_exact_share"]))
E3["winding_region"] = {"frontier_window": {"center": FRONTIER["center"], "width": FRONTIER["width"]},
                        "frontier_classes_by_depth": frontier_rows, "neighbour_statistics_scene_A": noise_rows}

# %% [markdown]
# Reading the tables and the figure:
#
# - **The band is exact at small $\lvert c\rvert$ (Q4).** For $p = 2.5$ and $\lvert c\rvert = 0.05,\ 0.15,\ 0.25,\ 0.32$, all 2,400 samples with $\lvert\arg c\rvert < 120^\circ$ are trapped and all 1,200 others are winding; none escapes. These radii are below $c^* = 0.3257$. At $\lvert c\rvert = 0.40$ the first samples escape (114 inside the band, 80 outside), and at 0.50 no winding sample is left. For $\varphi$ the trapped pixels at the left edge of scene C end at $\operatorname{Im}\gamma = 5.0815$; the band edge is 5.0832 and a pixel is 0.0067. Sheet 0 is 40.7 % trapped, sheet 1 9.7 % (its part below $1.618\,\pi$), sheets 2 and 3 not at all: there 44 % of the picture is winding.
# - **$B$ separates the three classes (C5).** For the winding pixels of scene A, $\operatorname{Re} B$ is 0 (about $10^{-78}$ at 200 levels) and $\lvert\operatorname{Im} B\rvert$ is not: median 3.43, at most 3.45. For the trapped pixels $B = 0$ to the same accuracy. So $\operatorname{Re} B > 0$ is radial escape, $\operatorname{Re} B = 0 \ne \operatorname{Im} B$ is winding escape, and $B = 0$ is neither. The angle grows like $p^{\,n}$ while $\lvert z\rvert$ stays bounded, as C5 says; that every attracting cycle lies in the band then follows, because outside it the angle never comes back (Results 2).
# - **The winding region is not noise (Q6 and C8 refuted in their plain form).** On the 4,786 pixels of scene A that are still winding at 200 levels, the angle of $z_N$ is coherent between neighbours at every depth: 0.997 at $N = 10$ and $N = 40$, 0.987 at $N = 200$, where 1 means equal and 0 means unrelated. $\ln\lvert z_N\rvert$ differs between neighbours by 0.02 to 0.03 in the median. The last panel of the figure shows it: $\Theta_{40}$ mod $2\pi$ is smooth across the brown region. The reason is that the sheet index $k_n$, a number of about $10^{15}$ at level 40 and $10^{79}$ at level 200, is *the same integer* for a whole patch of pixels: it changes only across a seam. Its digits look random along $n$; they are not random across the picture.
# - **The noise is at the frontier.** Where the winding region meets the escaping one, the patches of constant itinerary become small, and the picture breaks into shards and then into dust. The frontier also moves: in the window of the figure the escaping share is 42.5 % at 200 levels, 50.1 % at 1,000 and 52.0 % at 2,000. Pixels leak out of the winding region slowly, and none of the pictures here is converged there.
# - **Float64 draws a different frontier.** Unmasked, it shows other shards in other places (lower left panel). On the persistent winding pixels it equals the exact orbit at 100 % of the pixels at level 20, at 2.5 % at level 30, at 0.04 % at level 40 and at none at level 100. Q6 said float64 would give "different noise with the same statistics"; what it gives is a different, equally sharp picture, which is worse, because nothing about it looks wrong.

# %%
# Hand-over files.
from PIL import Image

# class maps for E8: scenes A and C at 600 px, exact arithmetic, the scenes' own depth
ex_a = sl.lifted_escape(g_a, P, 200, backend="exact", full=False)
np.savez_compressed(str(sl.RESULTS / "E3_classes.npz"),
                    A_class=sl.lift_classify(ex_a), A_nw=ex_a["nw"].astype(np.int16), A_n=ex_a["n"].astype(np.int16),
                    C_class=cls_c, C_nw=SCENE_VIEWS["z-lift exact"]["nw"].astype(np.int16),
                    C_n=SCENE_VIEWS["z-lift exact"]["n"].astype(np.int16))
E3["classes_file"] = {"file": "results/E3_classes.npz",
                      "arrays": "A_class, A_nw, A_n (scene A, 600 x 600, gamma = Log c) and C_class, C_nw, C_n (scene C, 3770 x 600)",
                      "class_codes": {"0": "trapped", "1": "radial escape", "2": "winding escape", "3": "unresolved (none here)"},
                      "note": "row 0 is the bottom of the picture; nw is the first level outside the band, n the radial escape index"}
E3["defaults"] = {"backend_rational_p": "exact", "backend_other_real_p": "fixed", "backend_c_anchored": "float",
                  "theta_safe": sl.THETA_SAFE, "float64_safe_depth": E3["float64_safe_depth"],
                  "seam_free_radius": "2^(1/(p-1))"}


def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


g_t, _ = sl.grid_gamma(WINDOW[0], WINDOW[1], 520)
r_t = sl.lifted_escape(g_t, P, 200, backend="exact", full=False)
img = sl.palette(r_t["mu"])
img[sl.lift_classify(r_t) == 2] = (0.35, 0.18, 0.05)
sl.add_candidate("E3_seam_tree", "E3",
                 {"map": "power", "p": 2.5, "view": "gamma (unrolled)", "re": list(WINDOW[0]), "im": list(WINDOW[1]),
                  "max_iter": 200, "branch": "z-anchored lift", "backend": "exact", "colouring": "smooth escape count"},
                 thumb(img, "E3_cand_seam_tree", (390, 510)),
                 "The seam tree above the level-2 centre: the escape count of the lift is torn into fans that meet at the "
                 "centres. The honest picture of what the lift leaves near the set.")
lam_t, _ = sl.grid_c(LAMBDA_VIEW["center"], LAMBDA_VIEW["width"], 600)
r_t = sl.lifted_escape(np.log(lam_t) / (P - 1), P, 200, anchor="c", full=False)
sl.add_candidate("E3_lambda_plane", "E3",
                 {"map": "power", "p": 2.5, "view": "lambda = c^(p-1)", "center": [-0.4, 0.0], "width": 5.0, "max_iter": 200,
                  "branch": "c-anchored lift (zeta -> lambda zeta^p + 1, principal power)", "backend": "float",
                  "colouring": "smooth escape count"},
                 thumb(sl.palette(r_t["mu"]), "E3_cand_lambda_plane", (480, 480)),
                 "The whole c-anchored picture of z^2.5 + c in its own parameter: one sheet, no period, a level-2 seam "
                 "hidden by mirror symmetry.")
sl.add_candidate("E3_winding_frontier", "E3",
                 {"map": "power", "p": 2.5, "view": "c", "center": [-0.42, 0.0], "width": 0.36, "max_iter": 2000,
                  "branch": "z-anchored lift", "backend": "exact (needed: float64 gives a different picture here)",
                  "colouring": "smooth escape count, winding region flat"},
                 thumb(panels[2], "E3_cand_winding_frontier", (480, 480)),
                 "Where the winding region meets the escaping one: tiles of constant sheet itinerary that break up into dust.")
sl.add_candidate("E3_unrolled_lift", "E3",
                 {"map": "power", "p": "phi", "view": "gamma (unrolled, shown on its side)", "re": [-2.5, 1.5], "im": ["-pi", "7pi"],
                  "max_iter": 200, "branch": "z-anchored lift", "backend": "fixed", "colouring": "smooth escape count"},
                 thumb(np.transpose(sl.palette(SCENE_VIEWS["z-lift exact"]["mu"]), (1, 0, 2)), "E3_cand_unrolled_lift", (900, 144)),
                 "Scene C under the lift: four sheets of z^phi + c, none like another; beside it the c-anchored picture "
                 "repeats with period 2 pi / (p - 1).")
sl.save_result("E3", E3)
size = (sl.RESULTS / "E3_classes.npz").stat().st_size
print("wrote results/E3.json, results/E3_classes.npz (%.0f kB) and four gallery candidates" % (size / 1e3))

# %% [markdown]
# **Verdict.**
#
# **Does keeping the state on the cover fix the cuts? It moves them, it does not fix them, and the picture it gives is another one.**
#
# - *The cuts that run to infinity are gone, in the orbit and not just in the escape count.* The z-anchored lift has no seam outside $\lvert c\rvert = 2^{1/(p-1)}$ at any depth, and up to its first seam it is the continuation from infinity to $2 \times 10^{-15}$. This is the part of C3 that holds, and it holds exactly.
# - *Inside that radius the seams form trees* that join the centres of E2 to each other and to $c = 0$: one seam of its own level into each of 444 centres, two or three of the next level out. The lift has nine times fewer seam edges than the principal branch in scene A, but 87 % of the resolved ones tear the escape count, against 0.5 %.
# - *So the cut metric does not simply fall.* A: 159 for the principal branch, 813 for the lift. B: 1,753 and 307. C: 9,552 and 1,893. The plan's prediction holds for B and C and fails for A.
# - *The lifted picture is not the repaired principal picture.* Its non-escaping set is a different set (95.0 % of scene A escapes against 88.1 %), scene B is empty under it, and for a complex exponent most of a half plane changes class.
# - *The c-anchored variant scores lowest* (17, 200, 1,480) and turns out to be a rule without sheets: the principal-branch iteration of $\zeta \mapsto \lambda\zeta^{p} + 1$ in $\lambda = c^{\,p-1}$. It has the most seams, hidden from the escape count by symmetry and by distance.
#
# **How deep can float64 be trusted? Per pixel, until $\lvert p\,\Theta_n\rvert$ passes $e^{28}$; with an exact sheet index, to any depth.**
#
# - The phase is lost 33 levels ($p = 2.5$) and 60 levels ($\varphi$) after an orbit leaves the band, and only then. `nu` flags every such pixel before the error reaches $10^{-3}$; no pixel with a wrong escape index was found unflagged in any test here.
# - The exact backend (rational $p$) and the fixed-point backend (any real $p$) agree with `mpmath` at 70 to 120 levels and cost about as much as the principal-branch kernel.
#
# **Claims.**
#
# | Claim | Outcome |
# |---|---|
# | C2 | Confirmed: 360,000 of 360,000 pixels at 200 levels for $p = 2$ and $p = 3$, on seven sheets. $B$ is the Böttcher coordinate wherever the lift has no seam; across a seam of level $m$ it is off by $2\pi i / 2^{\,m-1}$ |
# | C3 | Confirmed with corrections: no seam outside $2^{1/(p-1)}$, and the lift is the continuation up to its first seam. The seams are trees, not short arcs. "Principal-branch cuts run to infinity" was settled in E1 |
# | C5 | Confirmed: the angle never shrinks outside the band (0 of 60,579 steps), grows by the factor $p$, and $B$ has $\operatorname{Re} B = 0 \ne \operatorname{Im} B$ on the winding set |
# | C8, the part given to E3 | Refuted as stated: the winding region is not hash noise. Coherence between neighbours is 0.99. Only its frontier breaks up |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | Q1 | Seams where $1 + X_n \in \mathbb{R}^-$, joining zeros of $z_{n+1}$ to zeros of $z_n$, in trees | Confirmed at 444 of 444 centres. Not predicted: a centre is also a zero of deeper levels in some sectors, so deeper seams end there too (60 centres) |
# | Q2 | No seam for $\lvert c\rvert \ge 2^{1/(p-1)}$ | Confirmed for five exponents at 60 levels. Nearly sharp for $p \ge 2$ (largest seam radius 1.5525 against 1.5874), not sharp for $\varphi$ |
# | Q3 | c-anchored is the principal rule turned to $-c$; no gain | Identification confirmed and sharpened ($\lambda$ family). "No gain" refuted for the escape count: lowest score on every scene |
# | Q4 | Trapped band $\lvert\operatorname{Im}\gamma\rvert < \pi/(p-1)$ at small $\lvert c\rvert$ | Confirmed: every one of 9,600 samples inside the band at four radii, none of 4,800 outside; edge at 5.0815 against 5.0832 for $\varphi$ |
# | Q5 | The horizon is per pixel, about $30/\ln p$ levels after leaving the band | Confirmed: median 33 against 32.7, and 60 against 62.3; winding orbits only |
# | Q6 | The winding region outside $c^*$ is noise, and float64 gives noise of the same kind | Refuted. It is smooth within patches of constant sheet itinerary; float64 gives a different sharp picture |
#
# **Refuted and abandoned along the way.**
#
# - *"The cut metric falls sharply"* as a general statement. It rises fivefold in scene A.
# - *The lift as a repair of the principal picture.* It is a different picture; scene B, chosen in E1 for its sliced decorations, has no decorations under the lift. The candidate "before and after" pair of E1 does not exist.
# - *"No gain from the c-anchored rule"* (Q3), and with it the idea that a low cut metric means few seams.
# - *The winding region as hash noise* (Q6, C8).
# - *Jumps of the escape count above 0.05 on a circle as a count of cuts* (the pre-check of section 1.6). The number depends on the sampling (78 or 152, 130 or 98); the seams number 8.
# - *A single safe depth as the horizon.* It is a property of the pixel: 28 levels is the blind limit for $p = 2.5$, while most of the picture is right at any depth. Replaced by the flag `nu`.
# - *Side codes at fixed sampling as the detector of the first seam on a ray.* At 1,801 samples per ray they show no seam at the place where the continuation leaves the lift on 108 of 360 rays for $p = 2.5$ and on 89 of 240 for $\varphi$; the adaptive continuation of E2 is the detector used above.
# - *The two ends of a connected seam component as its end points.* Seams of one level meet at centres, so a component is several arcs. Replaced by the ring census.
# - *Resolved pixel pairs as the place to measure the seams of $p = 2$.* None of its seams lies in the resolved part at 600 px; they were measured between escaping pixels instead.
# - *Double-double arithmetic.* Not attempted; the fixed-point backend covers its use.
#
# **Carried forward.**
#
# - **`sl.lifted_escape(gamma, p, max_iter, anchor="z", backend="float", exact_p=None)`** is the renderer for the lift. Use `backend="exact"` for rational $p$ (pass `exact_p=Fraction(a, b)` unless $p$ is a short binary fraction such as 2.5) and `backend="fixed"` for any other real $p$ (`exact_p="phi"` or `"plastic"`). Float64 is for the c-anchored rule, which has no horizon, or for pixels with `nu == 0`. `sl.lift_classify` gives the class map, `sl.lift_side_codes` with `sl.first_crossing_level` the seams, `sl.lift_orbit_mp` the reference, `sl.lift_safe_depth(p)` the blind limit of float64.
# - **Three rules, three trades.** Principal: many seams, to infinity, mostly invisible in the escape count. z-anchored lift: few seams, none outside $2^{1/(p-1)}$, strong, and a different non-escaping set. c-anchored: the most seams, the lowest cut metric, no sheets. F1 has to choose with this in mind; the cut metric alone ranks them wrongly.
# - **For E4.** There is nothing to continue outside $\lvert c\rvert = 2^{1/(p-1)}$: the lift already is the continuation there. The work is inside, at the trees. A ray from infinity leaves the lift at the tree's outer edge (the yellow points), and 75 % of the escaping pixels of the scene A window lie before that.
# - **For E5.** Take reference orbits from the exact backend. A float64 reference in the winding region is wrong from about 30 levels on without looking wrong.
# - **For E6.** For $p = 5/2$ sheet $k$ parts from sheet 0 at level $2 + v_2(k)$. The lift's picture does not repeat; the c-anchored one has period $2\pi/(p-1)$ and is a single picture in $\lambda = c^{\,p-1}$. The band cuts the sheets unequally: for $\varphi$ the trapped set lives on sheet 0 and the lower part of sheet 1.
# - **For E7.** With complex $p$ the lift turns most of a half plane into winding pixels, and the smooth count loses its meaning there. Treat the three rules separately.
# - **For E8.** The class maps of scenes A and C are in `results/E3_classes.npz`. The winding region is not white: the angle is coherent between neighbours (0.99), because the sheet index is constant on patches. The randomness is along $n$, in the digits of $k_n$ under $k \mapsto \lfloor p\,k\rfloor + m$, and at the frontier, where the patches shrink below a pixel. Look for the hash there.
# - **For E9.** $B$ is a colour field with meaning in all three classes: potential, winding rate, zero. The seams are available as a mask. The $\lambda$-plane is a view of its own. Four gallery candidates are recorded: `E3_seam_tree`, `E3_lambda_plane`, `E3_winding_frontier`, `E3_unrolled_lift`.
