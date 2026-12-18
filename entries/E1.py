# %% [markdown]
# ## E1 — Baseline: principal-branch cuts, scenes, cut metric
#
# **Question.** What exactly goes wrong today? This is Rychveldir's starting point in screenshot 0.1: "functions that have branch cuts" show cuts in the picture. Before anything is repaired, this entry draws the damage, says where it lies and why, and builds the yardstick that every later entry is measured with.
#
# **Prediction** (claim C3, copied from the plan before running): the cuts of the ordinary iteration $z \leftarrow \exp(p \operatorname{Log} z) + c$ are the curves where some $z_n(c)$ is negative real; they run out to infinity; integer $p$ has none.
#
# Four sharper predictions were derived on paper at the start of this session, before any picture was drawn:
#
# 1. **Mirror symmetry hides the first seam.** For real $p$ the iteration commutes with complex conjugation, so $\mu(\bar c) = \mu(c)$. The seam of level 1 (the negative real axis, where $\operatorname{Log} c$ jumps) therefore cannot show in the smooth count $\mu$. For $p = 2 + 0.3i$ the symmetry is gone and the seam should show, with a jump that fades only like $1/\ln\lvert c\rvert$.
# 2. **Tetration has one seam and hides it the same way.** $z \leftarrow \exp(z \operatorname{Log} c)$ contains a single branch choice, $\operatorname{Log} c$, and is also mirror-symmetric. The cut metric on the tetration scene should be near zero.
# 3. **Where the cuts start.** For $p = 2.5$ the level-2 cuts start at the zeros of $z_2 = c\,(c^{1.5} + 1)$, which are $c = e^{\pm 2\pi i/3}$, and leave towards infinity in the directions $\pm 180^\circ / p = \pm 72^\circ$.
# 4. **Cuts reach infinity as jumps of the orbit, not of the colour.** Across a level-$m$ cut $z_m^p$ is multiplied by $e^{\pm 2\pi i p}$, at any distance. The escape count only sees $\lvert z\rvert$, and far out $z_{m+1} = z_m^p + c$ is dominated by $z_m^p$, so the jump in $\mu$ should decay like $\lvert c\rvert^{\,1 - p^m} / \ln\lvert c\rvert$.
#
# What was already known when these were written: an in-memory probe during planning had counted cut edges under the metric of the plan (122 for $p = 2.5$, none for $p = 2$ and $p = 3$). No picture, no locus and no far-field number had been seen.
#
# **Method.**
#
# 1. Render the principal branch for $p \in \{2,\ 2.5,\ \varphi,\ 3.7,\ 2 + 0.3i\}$ and principal-branch tetration.
# 2. Compute the predicted cut loci directly from their definition. `principal_side_codes` records, for each pixel and each level $n$, on which side of the negative real axis $z_n$ lies. `first_crossing_level` then finds, for each pair of neighbouring pixels, the first level at which the two lie on opposite sides. Up to that level the orbit is continuous along the edge, so that level is the one that creates the cut.
# 3. Follow the loci outward on circles $\lvert c\rvert = r$ and compare the measured jump of $\mu$ with a one-step prediction that has no free parameter.
# 4. Implement the cut metric, test it on integer $p$ (where every cut it reports is false) and on a planted step (where every cut is known).
# 5. Freeze benchmark scenes A to D and record their baseline.

# %%
sl.show_source(sl.principal_side_codes, sl.first_crossing_level)

# %% [markdown]
# ### Results 1: the six maps on the principal branch
#
# The same window for the five power maps (centre 0, width 4) and a wider one for tetration (centre 0, width 8). 200 iterations, escape at $\lvert z\rvert > 10^{20}$, coloured by the smooth count, black where the orbit has not escaped.

# %%
MAPS = [("$p = 2$", 2), ("$p = 2.5$", 2.5), (r"$p = \varphi$", sl.PHI),
        ("$p = 3.7$", 3.7), ("$p = 2 + 0.3i$", 2 + 0.3j), ("tetration $c^z$", None)]

fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.3))
for ax, (label, p) in zip(axes.ravel(), MAPS):
    if p is None:
        c, extent = sl.grid_c(0j, 8.0, 480)
        mu, n = sl.tetration_escape(c, 200)
    else:
        c, extent = sl.grid_c(0j, 4.0, 480)
        mu, n = sl.principal_escape(c, p, 200)
    ax.imshow(sl.palette(mu, period=12), origin="lower", extent=extent, interpolation="nearest")
    ax.set_title("%s, principal branch (%.0f%% escaped)" % (label, 100 * (n > 0).mean()))
    ax.set_xlabel("Re c")
    ax.set_ylabel("Im c")
fig.tight_layout()
sl.save_fig(fig, "E1_six_maps")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the panels:
#
# - $p = 2$ is the Mandelbrot set, with no cut anywhere.
# - $p = 2.5$: two straight-looking tears leave the upper and lower antennae towards the upper right and lower right. Decorations on one side of each tear have no partner on the other.
# - $p = \varphi$: two long tears run to the upper left and lower left corners and are visible all the way to the edge of the window; more tears sit close to the set.
# - $p = 3.7$ looks clean at this scale. Its cuts exist (57 cut edges in the last table of this entry) but are too faint to see here.
# - $p = 2 + 0.3i$: the exterior is cut into shards, and the negative real axis is a hard edge.
# - Tetration: mirror-symmetric, and only about a tenth of the window escapes at all.
#
# ### Results 2: the predicted loci
#
# The overlay marks every pixel edge on which $z_n$ crosses the negative real axis for the first time at level $n$, for $n = 1 \dots 5$, as long as neither pixel has escaped by then (an escaped $z_n$ is never raised to the power $p$, so its sign no longer matters). Nothing in the overlay is fitted to the picture.

# %%
LEVEL_COLOURS = {1: (1.0, 1.0, 1.0), 2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0)}


def loci(c, p, n, levels):
    """First crossing level per pixel edge, kept only where it precedes the escape of both pixels."""
    lvl_h, lvl_v = sl.first_crossing_level(sl.principal_side_codes(c, p, levels))
    alive = np.where(n == 0, 10 ** 6, n)
    lvl_h = np.where(lvl_h < np.minimum(alive[:, :-1], alive[:, 1:]), lvl_h, 0)
    lvl_v = np.where(lvl_v < np.minimum(alive[:-1, :], alive[1:, :]), lvl_v, 0)
    return lvl_h, lvl_v


fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.9))
for ax, (label, p) in zip(axes, [MAPS[1], MAPS[2], MAPS[4]]):
    c, extent = sl.grid_c(0j, 4.0, 640)
    mu, n = sl.principal_escape(c, p, 200)
    rgb = sl.palette(mu, period=12)
    lvl_h, lvl_v = loci(c, p, n, 5)
    for level in (5, 4, 3, 2, 1):
        rgb[sl.edge_pixels(lvl_h == level, lvl_v == level)] = LEVEL_COLOURS[level]
    ax.imshow(rgb, origin="lower", extent=extent, interpolation="nearest")
    ax.set_title("%s: loci $z_n \\in \\mathbb{R}^-$, $n = 1 \\dots 5$" % label)
    ax.set_xlabel("Re c")
axes[0].set_ylabel("Im c")
fig.tight_layout()
sl.save_fig(fig, "E1_loci")
display(fig)
plt.close(fig)
print("level 1 white, 2 red, 3 yellow, 4 green, 5 magenta")
for label, p in (("p = 2.5", 2.5), ("p = phi", sl.PHI)):
    print("%s: zeros of z_2 on the principal sheet at arg c = +-%.1f deg%s; level-2 asymptote +-%.1f deg"
          % (label, 180 / (p - 1), "" if 180 / (p - 1) <= 180 else " (none: beyond 180 deg)", 180 / p))

# %% [markdown]
# Reading the overlay:
#
# - Every tear visible in Results 1 lies on a predicted locus. For $p = 2.5$ the red level-2 curve starts inside the period-2 bulb at $c = e^{2\pi i/3} \approx -0.5 + 0.87i$, passes the antenna and leaves towards $72^\circ$, exactly where the tear is. For $p = \varphi$ the zeros of $z_2$ would sit at $\pm 291^\circ$, off the principal sheet, so the red curve has no end point there and runs on into the origin.
# - Most loci are invisible in the picture. The plane is covered by them (dozens at level 5), yet only a few show. Results 3 explains why.
# - The loci pass through the interior of the set as well, where there is no escape count for them to disturb.
# - For $p = 2 + 0.3i$ the loci are no longer mirror-symmetric, and nearly every one of them is visible.
#
# ### Results 3: do the cuts run out to infinity?
#
# Walk around the circle $\lvert c\rvert = r$ with 200,000 samples and stop at every crossing of level $m \le 3$. Three numbers are recorded there:
#
# - the measured jump of $\mu$ between the two neighbouring samples,
# - a prediction for it: take $z_m$ on the negative real axis, form $z_{m+1}$ once with $z_m^p = \lvert z_m\rvert^p e^{+i\pi p}$ and once with $e^{-i\pi p}$, and convert the difference of $\ln\lvert z_{m+1}\rvert$ into a difference of $\mu$ by dividing by $\ln\lvert z_{m+1}\rvert \cdot \ln\lvert p\rvert$ (later iterations multiply both by the same factor),
# - the jump of the orbit itself, $\lvert \Delta z_{m+1}\rvert / \lvert z_{m+1}\rvert$, which should equal $\lvert 1 - e^{2\pi i p}\rvert$ at every radius.

# %%
def circle_jumps(p, r, samples=200000, levels=6, max_iter=200):
    """Crossings of level <= 3 on the circle |c| = r.

    Returns (rows, floor). rows: (level, angle, mu jump, predicted, orbit jump). The mu jump is the
    difference between the two samples either side of the locus, minus the smooth change per sample
    estimated from the next pair on each side. floor: median of the same quantity where there is
    no locus, that is the typical size of rounding noise in the measurement.
    """
    theta = (np.arange(samples) + 0.5) * (2 * np.pi / samples)        # the seam at 180 deg is interior
    c = r * np.exp(1j * theta)
    mu, n = sl.principal_escape(c, p, max_iter)
    z = sl.principal_orbit_np(c, p, levels)
    lvl = sl.first_crossing_level(sl.principal_side_codes(c[None, :], p, levels))[0][0]
    alive = np.where(n == 0, 10 ** 6, n)
    step = np.diff(mu)
    jump = np.full(step.shape, np.nan)
    jump[1:-1] = np.abs(step[1:-1] - 0.5 * (step[:-2] + step[2:]))
    crossing = (lvl > 0) & (lvl < np.minimum(alive[:-1], alive[1:]))
    quiet = ~crossing & np.isfinite(jump)
    quiet[1:] &= ~crossing[:-1]
    quiet[:-1] &= ~crossing[1:]
    rows = []
    for i in np.nonzero(crossing & (lvl <= 3))[0]:
        m = int(lvl[i])
        ln_zm = math.log(abs(0.5 * (z[m - 1, i] + z[m - 1, i + 1])))
        c_mid = 0.5 * (c[i] + c[i + 1])
        rho_plus = math.log(abs(cmath.exp(p * complex(ln_zm, math.pi)) + c_mid))
        rho_minus = math.log(abs(cmath.exp(p * complex(ln_zm, -math.pi)) + c_mid))
        predicted = abs(rho_plus - rho_minus) / (0.5 * (rho_plus + rho_minus) * math.log(abs(p)))
        za, zb = z[m, i], z[m, i + 1]
        rows.append((m, math.degrees(theta[i]), float(jump[i]), predicted,
                     abs(za - zb) / max(abs(za), abs(zb))))
    return rows, float(np.median(jump[quiet]))


RADII = (1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0)
far = []
floors = {}
for label, p in (("2.5", 2.5), ("phi", sl.PHI), ("2+0.3i", 2 + 0.3j)):
    for r in RADII:
        rows, floor = circle_jumps(p, r)
        floors[(label, r)] = floor
        for m, deg, dmu, pred, orbit in rows:
            far.append({"p": label, "r": r, "level": m, "angle_deg": deg, "dmu": dmu, "dmu_predicted": pred,
                        "orbit_jump": orbit})
noise_floor = max(floors.values())

fig, ax = plt.subplots(figsize=(9, 5.2))
styles = {("2.5", 2): ("C0", "o"), ("2.5", 3): ("C0", "s"), ("phi", 2): ("C1", "o"), ("phi", 3): ("C1", "s"),
          ("2+0.3i", 1): ("C2", "^"), ("2+0.3i", 2): ("C2", "o")}
print("largest jump of mu at each level, measured / predicted, and the orbit jump at r = 100")
print("  p       level    r=1.5              r=3                r=10               r=100            orbit jump")
for (label, m), (colour, marker) in styles.items():
    xs, measured, predicted, orbit = [], [], [], []
    for r in RADII:
        sel = [f for f in far if f["p"] == label and f["level"] == m and f["r"] == r and np.isfinite(f["dmu"])]
        if sel:
            best = max(sel, key=lambda f: f["dmu"])
            xs.append(r)
            measured.append(best["dmu"])
            predicted.append(best["dmu_predicted"])
            orbit.append(best["orbit_jump"])
    ax.loglog(xs, predicted, "-", color=colour, lw=1, alpha=0.7)
    ax.loglog(xs, measured, marker, color=colour, ms=6, mfc="none" if m == 3 else colour,
              label="p = %s, level %d" % (label, m))
    cells = ["%.1e / %.1e" % (measured[xs.index(r)], predicted[xs.index(r)]) if r in xs else "      -          "
             for r in (1.5, 3.0, 10.0, 100.0)]
    print("  %-7s %d      %s   %.3f" % (label, m, "  ".join(cells), orbit[-1]))
ax.axhline(0.25, color="k", ls="--", lw=0.8)
ax.text(1.55, 0.03, "metric threshold 0.25", fontsize=8)
ax.axhspan(1e-15, noise_floor, color="0.85")
ax.text(1.55, noise_floor * 0.2, "rounding noise of the measurement", fontsize=8, color="0.35")
ax.set_ylim(1e-14, 1e3)
ax.set_xlabel(r"radius $|c|$")
ax.set_ylabel(r"jump of $\mu$ across the cut")
ax.set_title("Markers: measured. Lines: one-step prediction, no free parameter")
ax.legend(fontsize=8, ncol=3, loc="upper right")
fig.tight_layout()
sl.save_fig(fig, "E1_far_field")
display(fig)
plt.close(fig)

print("\nrounding noise (median of the same statistic away from every locus), largest over all circles: %.1e"
      % noise_floor)
print("orbit jump expected, |1 - exp(2 pi i p)|: 2.5 -> %.3f, phi -> %.3f, 2+0.3i -> %.3f"
      % tuple(abs(1 - cmath.exp(2j * math.pi * p)) for p in (2.5, sl.PHI, 2 + 0.3j)))
print("\ndirection of the level-2 crossings, against the asymptote 180/p:")
for label, p in (("2.5", 2.5), ("phi", sl.PHI)):
    found = []
    for r in (100.0, 1e4):
        angles = [min(deg, 360 - deg) for m, deg, _, _, _ in circle_jumps(p, r)[0] if m == 2]
        found.append("r = %g: +-%.2f deg (%d crossings)" % (r, min(angles), len(angles)))
    print("  p = %-4s %s; asymptote +-%.2f deg" % (label, "; ".join(found), 180 / p))

# %% [markdown]
# The loci are still there at $r = 100$, and the orbit jumps across them by the same factor $\lvert 1 - e^{2\pi i p}\rvert$ as close to the set. Their direction settles on the predicted asymptote: $72.02^\circ$ at $r = 100$ and $72.00^\circ$ at $r = 10^4$ for $p = 2.5$. The jump of the escape count does not survive the trip:
#
# - $p = 2.5$, level 2: 0.24 at $r = 1.5$, then about two orders of magnitude lost per doubling of the radius, down to $2 \times 10^{-12}$ at $r = 100$. Measurement and prediction agree to two digits over eleven orders of magnitude. Level 3 falls faster still, as $r^{1 - p^3}$.
# - $p = \varphi$, level 2: the exponent is only $1 - \varphi^2 = -1.62$, which is why its tear was visible to the edge of the window.
# - $p = 2 + 0.3i$: here $\lvert z^p\rvert = e^{\operatorname{Re} p \cdot \rho - \operatorname{Im} p \cdot \theta}$ depends on the angle, so the modulus itself jumps by $e^{2\pi \operatorname{Im} p} \approx 6.6$ across every cut. The jump of $\mu$ falls only logarithmically: for level 1, the negative real axis, it is still 0.32 at $r = 100$. The one-step prediction is within about 10 % from $r = 10$ outward. Close to the set ($r \le 3$) it is off by up to a factor of 8, because later crossings add their own jumps.
#
# ### Results 4: the cut metric
#
# The plan (section 7.2) defined a **cut edge** as a pair of neighbouring pixels at 600 px, both escaped, whose jump $J$ exceeds 0.25 and persists at 1200 px (a true discontinuity keeps its size under refinement, a resolved gradient halves), with pixels above the scene's 90th percentile of the escape count excluded so that legitimate boundary detail is not counted.
#
# That last rule did not survive testing, and is replaced here. The control is simple: for integer $p$ there is no branch at all, so every cut edge the metric reports is false. On the full view the percentile rule passes. In zoomed windows it fails badly, because the 90th percentile of a window full of boundary detail lies deep inside that detail. The replacement is a local test of whether the picture is resolved around the edge, shown below as `roughness`: the share of fine pixels in a 12 × 12 neighbourhood whose jump to a neighbour exceeds $J_\text{min}/2$. A single cut through that neighbourhood marks about a tenth of it; unresolved detail or a steep gradient marks nearly all of it. Edges are eligible where the roughness is below 0.25.

# %%
sl.show_source(sl.roughness, sl.cut_metric)

# %%
CONTROL_WINDOWS = [("full view", 0j, 4.0, 200), ("scene B window", -0.15 + 1.10j, 0.5, 300),
                   ("antenna of p = 2.5", -0.02 + 1.30j, 0.5, 300), ("bulb edge of p = 2.5", -0.2 + 0.98j, 0.3, 300),
                   ("seahorse valley", -0.75 + 0.1j, 0.1, 500), ("mini-set at -1.76", -1.76 + 0j, 0.08, 500)]


def fields(p, centre, width, max_iter):
    lo = sl.principal_escape(sl.grid_c(centre, width, 600)[0], p, max_iter)[0]
    hi = sl.principal_escape(sl.grid_c(centre, width, 1200)[0], p, max_iter)[0]
    return lo, hi


t0 = time.time()
control_fields = {}
controls = []
print("false cut edges for integer p (every reported edge is false)")
print("  window                  p   exterior edges   percentile rule (7.2)   roughness rule")
for name, centre, width, max_iter in CONTROL_WINDOWS:
    for p in (2, 3):
        lo, hi = fields(p, centre, width, max_iter)
        control_fields[(name, p)] = (lo, hi)
        old = sl.cut_metric(lo, hi, rough_max=None, pct=90)
        new = sl.cut_metric(lo, hi)
        controls.append({"window": name, "centre": centre, "width": width, "max_iter": max_iter, "p": p,
                         "exterior_edges": new["exterior_edges"], "percentile_rule": old["cut_edges"],
                         "roughness_rule": new["cut_edges"], "eligible_edges": new["eligible_edges"]})
        print("  %-22s  %d   %10d   %8d (%6.3f%%)     %6d" % (name, p, new["exterior_edges"], old["cut_edges"],
                                                              100 * old["cut_fraction"], new["cut_edges"]))
print("  total over %d fields: percentile rule %d, roughness rule %d   (%.0f s)"
      % (len(controls), sum(r["percentile_rule"] for r in controls), sum(r["roughness_rule"] for r in controls),
         time.time() - t0))

# Positive control: plant a step of 0.5 along a circle in the p = 2 full view and look for it.
planted = {}
for nx in (600, 1200):
    c, extent = sl.grid_c(0j, 4.0, nx)
    inside = np.abs(c + 0.3) < 1.9
    planted[nx] = (control_fields[("full view", 2)][0 if nx == 600 else 1] + 0.5 * inside, inside)
found = sl.cut_metric(planted[600][0], planted[1200][0])
inside = planted[600][1]
want_h = (inside[:, :-1] != inside[:, 1:]) & found["elig_h"]
want_v = (inside[:-1, :] != inside[1:, :]) & found["elig_v"]
positive = {"step": 0.5, "edges_across_the_step": int(want_h.sum() + want_v.sum()),
            "found": int((found["cut_h"] & want_h).sum() + (found["cut_v"] & want_v).sum()),
            "reported_elsewhere": int((found["cut_h"] & ~want_h).sum() + (found["cut_v"] & ~want_v).sum())}
print("\nplanted step of 0.5 on a circle in the p = 2 picture: %d eligible edges cross it, %d found, %d reported elsewhere"
      % (positive["edges_across_the_step"], positive["found"], positive["reported_elsewhere"]))

# %%
# Sensitivity: change one parameter at a time. Signal = scenes A and B (p = 2.5), noise = the 12 control fields.
signal_fields = {"A": fields(2.5, 0j, 4.0, 200), "B": fields(2.5, -0.15 + 1.10j, 0.5, 300)}
SETTINGS = [("default", {}), ("rough_max 0.15", {"rough_max": 0.15}), ("rough_max 0.35", {"rough_max": 0.35}),
            ("rough_win 8", {"rough_win": 8}), ("rough_win 24", {"rough_win": 24}),
            ("j_min 0.15", {"j_min": 0.15}), ("j_min 0.40", {"j_min": 0.40}),
            ("persist 0.6", {"persist": 0.6}), ("persist 0.8", {"persist": 0.8}),
            ("no roughness, no cap", {"rough_max": None})]
sensitivity = []
print("setting                 A (p=2.5)   B (p=2.5 zoom)   false, all 12 controls   worst control")
for name, kw in SETTINGS:
    a = sl.cut_metric(*signal_fields["A"], **kw)["cut_edges"]
    b = sl.cut_metric(*signal_fields["B"], **kw)["cut_edges"]
    false = [sl.cut_metric(lo, hi, **kw)["cut_edges"] for lo, hi in control_fields.values()]
    sensitivity.append({"setting": name, "A": a, "B": b, "false_total": int(sum(false)), "false_worst": int(max(false))})
    print("%-22s  %8d   %10d   %16d   %12d" % (name, a, b, sum(false), max(false)))

# The failure of the percentile rule, seen: p = 3 has no cuts, in the window next to the bulb of p = 2.5.
name, centre, width, max_iter = CONTROL_WINDOWS[3]
lo, hi = control_fields[(name, 3)]
extent = sl.grid_c(centre, width, 600)[1]
old = sl.cut_metric(lo, hi, rough_max=None, pct=90)
new = sl.cut_metric(lo, hi)
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.8))
for ax, res, title in ((axes[0], old, "percentile rule: %d false cut edges" % old["cut_edges"]),
                       (axes[1], new, "roughness rule: %d cut edges" % new["cut_edges"])):
    rgb = sl.palette(lo, period=12)
    rgb[sl.edge_pixels(res["cut_h"], res["cut_v"])] = (0.0, 1.0, 0.0)
    ax.imshow(rgb, origin="lower", extent=extent, interpolation="nearest")
    ax.set_title("$p = 3$, " + title)
    ax.set_xlabel("Re c")
im = axes[2].imshow(np.where(np.isfinite(lo), new["rough"], np.nan), origin="lower", extent=extent,
                    cmap="magma", vmin=0, vmax=1, interpolation="nearest")
centres = sl.grid_c(centre, width, 600)[0]
axes[2].contour(centres.real[0], centres.imag[:, 0], new["rough"], levels=[0.25], colors="c", linewidths=0.8)
axes[2].set_title("roughness (eligible where below 0.25, cyan line)")
axes[2].set_xlabel("Re c")
fig.colorbar(im, ax=axes[2], fraction=0.046, pad=0.02)
axes[0].set_ylabel("Im c")
fig.tight_layout()
sl.save_fig(fig, "E1_metric_validation")
display(fig)
plt.close(fig)

# %% [markdown]
# The metric as frozen: $J_\text{min} = 0.25$, persistence 0.7, roughness window 12 fine pixels, roughness limit 0.25, measured at 600 px against 1200 px. With these values it reports no false cut on any of the twelve integer-$p$ fields, finds the planted step completely, and its count on scenes A and B moves by a modest amount when any single parameter is changed while the controls stay at zero. The last row of the sensitivity table is the reason some eligibility rule is needed at all.
#
# ### Results 5: the benchmark scenes and their baseline
#
# | Scene | Map | View | Window | Iterations |
# |---|---|---|---|---|
# | A | $z^{2.5} + c$ | c-plane | centre 0, width 4 | 200 |
# | B | $z^{2.5} + c$ | c-plane, zoom on the level-2 cut where it slices the decorations beside the upper antenna | centre $-0.15 + 1.10i$, width 0.5 | 300 |
# | C | $z^{\varphi} + c$ | unrolled γ-plane, four sheets | $\operatorname{Re}\gamma \in [-2.5, 1.5]$, $\operatorname{Im}\gamma \in [-\pi, 7\pi]$ | 200 |
# | D | tetration $c^z$ | c-plane | centre 0, width 8 | 200 |
#
# A, C and D are as the plan proposed. B was chosen among six candidate zooms as the one where cuts cross well-resolved structure and the baseline is large. The scenes live in `sl.SCENES`; `sl.scene_grid` and `sl.scene_principal` turn a name into a grid and its principal-branch baseline.

# %%
from scipy.ndimage import binary_dilation

baseline = {}
shown = {}
print("scene   pixels        escaped   exterior edges   eligible   cut edges   cut fraction   percentile rule   on a predicted crossing")
for name in ("A", "B", "C", "D"):
    sc = sl.SCENES[name]
    t0 = time.time()
    lo, n, extent = sl.scene_principal(name, 600)
    hi = sl.scene_principal(name, 1200)[0]
    res = sl.cut_metric(lo, hi)
    old = sl.cut_metric(lo, hi, rough_max=None, pct=90)
    row = {"definition": sc, "shape": list(lo.shape), "escaped_share": float((n > 0).mean()),
           "exterior_edges": res["exterior_edges"], "eligible_edges": res["eligible_edges"],
           "cut_edges": res["cut_edges"], "cut_fraction": res["cut_fraction"],
           "percentile_rule_cut_edges": old["cut_edges"], "percentile_rule_cap": old["cap"]}
    predicted_text = "n/a (one seam, see below)"
    if sc["map"] == "power":
        grid = sl.scene_grid(name, 600)[0]
        c = np.exp(grid) if sc["view"] == "gamma" else grid
        lvl_h, lvl_v = loci(c, sc["p"], n, 30)
        levels = np.concatenate([lvl_h[res["cut_h"]], lvl_v[res["cut_v"]]])
        row["on_predicted_crossing"] = int((levels > 0).sum())
        row["by_level"] = {int(k): int(v) for k, v in zip(*np.unique(levels, return_counts=True))}
        predicted_text = "%d of %d" % (row["on_predicted_crossing"], res["cut_edges"])
    row["seconds"] = time.time() - t0
    baseline[name] = row
    shown[name] = (lo, extent, res)
    print("  %s   %4d x %-4d   %5.1f%%   %12d   %6.1f%%   %8d   %10.4f%%   %12d      %s"
          % (name, lo.shape[1], lo.shape[0], 100 * row["escaped_share"], res["exterior_edges"],
             100.0 * res["eligible_edges"] / res["exterior_edges"], res["cut_edges"], 100 * res["cut_fraction"],
             old["cut_edges"], predicted_text))

print("\ncut edges by the level of the crossing they lie on (0 = no crossing found up to level 30):")
for name in ("A", "B", "C"):
    print("  %s: %s" % (name, baseline[name]["by_level"]))

fig = plt.figure(figsize=(13.5, 7.6))
grid_spec = fig.add_gridspec(2, 3, height_ratios=[4.3, 2.3])
for k, name in enumerate(("A", "B", "D")):
    lo, extent, res = shown[name]
    rgb = sl.palette(lo, period=12)
    rgb[binary_dilation(sl.edge_pixels(res["cut_h"], res["cut_v"]))] = (0.0, 1.0, 0.0)
    ax = fig.add_subplot(grid_spec[0, k])
    ax.imshow(rgb, origin="lower", extent=extent, interpolation="nearest")
    ax.set_title("scene %s: %d cut edges" % (name, res["cut_edges"]))
    ax.set_xlabel("Re c")
    ax.set_ylabel("Im c")
lo, extent, res = shown["C"]
rgb = sl.palette(lo, period=12)
rgb[binary_dilation(sl.edge_pixels(res["cut_h"], res["cut_v"]), iterations=2)] = (0.0, 1.0, 0.0)
ax = fig.add_subplot(grid_spec[1, :])
ax.imshow(np.transpose(rgb, (1, 0, 2))[:, ::2], origin="lower", aspect="equal",
          extent=(extent[2] / math.pi, extent[3] / math.pi, extent[0], extent[1]), interpolation="nearest")
ax.set_aspect(1 / math.pi)
ax.set_title("scene C, shown on its side: %d cut edges. The principal branch ignores the sheet, so the four sheets are copies"
             % res["cut_edges"])
ax.set_xlabel(r"Im $\gamma$ / $\pi$")
ax.set_ylabel(r"Re $\gamma$")
fig.tight_layout()
sl.save_fig(fig, "E1_scenes")
display(fig)
plt.close(fig)

# %%
# Mirror symmetry (predictions 1 and 2) and the seam on the negative real axis.
symmetry = {}
print("map            cut edges across the negative real axis / exterior edges there   largest jump there   max |mu(c) - mu(conj c)| on eligible pixels")
for label, name, p in (("p = 2.5 (A)", "A", None), ("tetration (D)", "D", None), ("p = 2+0.3i", None, 2 + 0.3j)):
    if name is not None:
        lo, extent, res = shown[name]
        c = sl.scene_grid(name, 600)[0]
    else:
        c = sl.grid_c(0j, 4.0, 600)[0]
        lo, hi = fields(p, 0j, 4.0, 200)
        res = sl.cut_metric(lo, hi)
    row = c.shape[0] // 2 - 1                              # rows `row` and `row + 1` straddle the real axis
    left = c[row].real < 0
    jump = np.abs(lo[row] - lo[row + 1])
    eligible = (res["rough"] < 0.25) & (res["rough"][::-1] < 0.25) & np.isfinite(lo) & np.isfinite(lo[::-1])
    symmetry[label] = {"seam_cut_edges": int((res["cut_v"][row] & left).sum()),
                       "seam_exterior_edges": int((np.isfinite(jump) & left).sum()),
                       "seam_max_jump": float(np.nanmax(jump[left])),
                       "mirror_max_difference": float(np.abs(lo - lo[::-1])[eligible].max()),
                       "cut_edges": res["cut_edges"]}
    s = symmetry[label]
    print("%-14s %6d / %-6d %36.2e %30.2e" % (label, s["seam_cut_edges"], s["seam_exterior_edges"],
                                              s["seam_max_jump"], s["mirror_max_difference"]))

# What the cut edges of the tetration scene are: refine 10,000 times across each of them.
lo, extent, res = shown["D"]
c = sl.scene_grid("D", 600)[0]
kinds = {"continuous": 0, "non_escaping_points_between": 0, "still_a_jump": 0}
for mask, dj, di in ((res["cut_h"], 0, 1), (res["cut_v"], 1, 0)):
    for j, i in zip(*np.nonzero(mask)):
        a, b = c[j, i], c[j + dj, i + di]
        mu_line = sl.tetration_escape(a + (b - a) * np.linspace(0.0, 1.0, 10001), 200)[0]
        if np.isnan(mu_line).any():
            kinds["non_escaping_points_between"] += 1
        elif np.abs(np.diff(mu_line)).max() < 0.05:
            kinds["continuous"] += 1
        else:
            kinds["still_a_jump"] += 1
print("\nscene D, its %d cut edges refined 10,000 x: %d continuous (a cliff, no jump), %d with non-escaping points "
      "between the two pixels, %d still a jump" % (res["cut_edges"], kinds["continuous"],
                                                   kinds["non_escaping_points_between"], kinds["still_a_jump"]))

# The five exponents on the common window, for the record.
per_p = {}
print("\nexponent     cut edges   cut fraction   on a predicted crossing")
for label, p in (("2", 2), ("2.5", 2.5), ("phi", sl.PHI), ("3", 3), ("3.7", 3.7), ("2+0.3i", 2 + 0.3j)):
    c = sl.grid_c(0j, 4.0, 600)[0]
    lo, hi = fields(p, 0j, 4.0, 200)
    n = sl.principal_escape(c, p, 200)[1]
    res = sl.cut_metric(lo, hi)
    lvl_h, lvl_v = loci(c, p, n, 30)
    hit = int((lvl_h[res["cut_h"]] > 0).sum() + (lvl_v[res["cut_v"]] > 0).sum())
    per_p[label] = {"cut_edges": res["cut_edges"], "exterior_edges": res["exterior_edges"],
                    "cut_fraction": res["cut_fraction"], "on_predicted_crossing": hit}
    print("  %-8s %9d   %10.4f%%   %8d" % (label, res["cut_edges"], 100 * res["cut_fraction"], hit))

# Gallery candidate: scene B is the place where a repaired picture has the most to show.
from PIL import Image

thumb = (255 * sl.palette(shown["B"][0], period=12)[::-1]).astype(np.uint8)
Image.fromarray(thumb).resize((300, 300), Image.LANCZOS).save(str(sl.FIG / "E1_cand_sceneB.png"))
sl.add_candidate("E1_sceneB", "E1", {"map": "power", "p": 2.5, "view": "c", "center": [-0.15, 1.10], "width": 0.5,
                                     "max_iter": 300, "branch": "principal (the before picture)"},
                 "results/fig/E1_cand_sceneB.png",
                 "Decorations beside the upper antenna of z^2.5 + c, sliced by the level-2 cut. "
                 "Worth rendering again once the cut is gone, as a before/after pair.")

sl.save_result("E1", {
    "session": "E1", "date": "2026-12-17",
    "metric": {"j_min": 0.25, "persist": 0.7, "rough_tau": 0.125, "rough_win": 12, "rough_max": 0.25,
               "resolution": [600, 1200], "denominator": "exterior edges (both pixels escaped)"},
    "validation": {"controls": controls, "positive_control": positive, "sensitivity": sensitivity},
    "scenes": baseline, "per_exponent_full_view": per_p, "symmetry": symmetry,
    "tetration_cut_edges_refined": kinds, "far_field": far,
})
print("\nwrote results/E1.json and one gallery candidate")

# %% [markdown]
# Reading the tables:
#
# - **The detected cuts are the predicted ones.** In scenes A, B and C together 11,451 of 11,464 cut edges (99.9 %) lie on an edge where some $z_n$ crosses the negative real axis before either pixel escapes. On the full view the same holds for $\varphi$ (1,536 of 1,536), 3.7 (57 of 57) and $2 + 0.3i$ (4,991 of 4,992). Integer $p$ gives none.
# - **Level 2 does most of the damage, deeper levels the rest.** In scene A 84 of 159 cut edges are level 2 and 53 level 3. In the zoom B levels 4 to 16 contribute more than half.
# - **The seam on the negative real axis.** For $p = 2.5$ not one of the 169 exterior edges across it is a cut edge, and $\mu(c)$ equals $\mu(\bar c)$ to $4 \times 10^{-14}$ wherever the picture is resolved. For tetration: none of 86. For $p = 2 + 0.3i$: 122 of 145.
# - **Scene D's 51 cut edges are not branch cuts.** Refined 10,000 times, 38 of them turn out to be continuous: cliffs where $\ln\lvert z_n\rvert = \operatorname{Re}(z_{n-1} \operatorname{Log} c)$ falls from an astronomically large value to the escape threshold within a fraction of a pixel. The other 13 have non-escaping points between the two pixels. This is a property of exponential maps under an escape test on $\lvert z\rvert$ (a huge $\lvert z\rvert$ can be followed by a tiny one), and it sets a floor for the metric on that scene.
#
# **Verdict: C3, the part tested here, is confirmed with one correction.**
#
# - *Cuts are the curves where some $z_n(c)$ is negative real.* Confirmed: every visible tear lies on a predicted locus and 99.9 % of the detected cut edges do.
# - *Integer $p$ has none.* Confirmed: 0 cut edges for $p = 2$ and $p = 3$, on the full view and in five zooms.
# - *They run out to infinity.* True of the orbit, not of the picture. The loci continue outward for as long as $z_n$ is still inside the escape radius, and the orbit jumps across them by the fixed factor $\lvert 1 - e^{2\pi i p}\rvert$. The jump of the smooth escape count decays like $\lvert c\rvert^{1 - p^m} / \ln\lvert c\rvert$, so for real $p$ the visible tears are a phenomenon of the neighbourhood of the set. The plan's wording did not make this distinction.
#
# The four sharper predictions:
#
# | # | Prediction | Outcome |
# |---|---|---|
# | 1 | Mirror symmetry hides the level-1 seam for real $p$; complex $p$ shows it, fading like $1 / \ln\lvert c\rvert$ | Confirmed: 0 of 169 against 122 of 145; jump 0.71 at $r = 10$, 0.32 at $r = 100$ |
# | 2 | Tetration has one seam, hidden by symmetry; its metric is near zero | Half right. The seam is hidden (0 of 86). The metric is not zero (51) because of the cliffs described above |
# | 3 | For $p = 2.5$ level-2 cuts start at $e^{\pm 2\pi i/3}$ and leave at $\pm 72^\circ$ | Direction confirmed ($72.00^\circ$ at $r = 10^4$). The starting point agrees with the picture; the exact check belongs to E2 |
# | 4 | The jump of $\mu$ decays like $\lvert c\rvert^{1 - p^m} / \ln\lvert c\rvert$ while the orbit jump stays fixed | Confirmed to two digits from 0.24 down to $2 \times 10^{-12}$ |
#
# **Refuted and abandoned along the way.**
#
# - *The 90th-percentile cap of plan section 7.2.* It gives no false cut on the full view, which is all the plan asked for, but 103,757 false cut edges over the twelve integer-$p$ control fields, up to 19 % of all exterior edges in one window. It cannot be used on a zoom, and scene B is a zoom.
# - *No eligibility rule at all:* 382,758 false cut edges on the controls.
# - *A "smooth on both sides" filter* (tried in the planning probe: require the two edges next to a candidate to carry less than half its jump). It cut the false edges for $p = 2$ about fifteenfold but still left 886, and removed most true ones. Dropped.
# - *The expectation that scene A would give a large baseline.* It gives 159 cut edges. Most of what the eye sees as damage near the set lies where the picture is not resolved at 600 px, and a metric that must stay at zero for integer $p$ cannot count it. Scene B, the zoom, carries that measurement with 1,753.
#
# **What the metric is, and is not.** It counts resolved, visible tears: jumps above 0.25 in a neighbourhood that is otherwise smooth at 1200 px. It is blind to cuts in unresolved regions (7 to 15 % of the exterior edges of scenes A to C are not eligible) and to the many loci whose jump is below the threshold. It is a lower bound on the damage, with a false-positive count of zero on every control tried. One caveat for complex $p$: the smooth count divides by $\ln\lvert p\rvert$ although $\ln\lvert z\rvert$ grows by the factor $\operatorname{Re} p$, which leaves a step of at most 0.03 at each escape-band edge for $p = 2 + 0.3i$ (measured on five rays). That is far below the threshold.
#
# **Carried forward.**
#
# - **Scenes A to D are frozen** in `sl.SCENES`; use `sl.scene_grid(name, nx)` and `sl.scene_principal(name, nx)`.
# - **The metric is `sl.cut_metric(mu_600, mu_1200)` with its defaults.** Baselines to beat: A 159, B 1,753, C 9,552 cut edges. Report `eligible_edges` next to `cut_edges`, because a method that changes the picture also changes where it is resolved. Scene D has a floor of 51 that no change of branch will remove.
# - **The escape count cannot certify branch consistency.** It only sees $\lvert z\rvert$, and most cuts leave $\lvert z\rvert$ almost unchanged. E3 to E5 should also test a quantity that carries the angle (the lifted $w$ itself, or $\operatorname{Im} B$) for continuity across neighbouring pixels.
# - **Colouring decides how much of the damage shows.** Any colouring that uses the angle (stripes, binary decomposition, orbit traps, as Calibas used for the tetration picture) will expose every locus out to the escape radius, not just the ones near the set. The repair matters most for those colourings (E9).
# - **Complex exponents are the hardest case.** The modulus jumps by $e^{2\pi \operatorname{Im} p}$ across every cut, 4,992 cut edges on the standard window. The numbers for the five exponents on the common window are in `results/E1.json` under `per_exponent_full_view` (E7).
# - **Tools for E2:** `sl.principal_side_codes` and `sl.first_crossing_level` give every locus with its level; the centres that E2 looks for are where these curves end.
# - **Tetration smooth count:** $\mu = n - \ln(\rho_n / 46) / \ln(\rho_n / \rho_{n-1})$, the form of the power-map count that needs no exponent. `sl.tetration_escape` uses it (E7).
