# %% [markdown]
# ## E2 — Branch points and monodromy
#
# **Question.** In screenshot 0.1 `claude` answers Rychveldir's wish for branch consistency with an objection: the cuts end at critical points, the preimages of those points are probably dense in the boundary, and so the cuts cannot be made to go away. Is that right? E1 showed where the cuts of the ordinary iteration lie. This entry looks at where they end, and asks whether such an end point is an obstruction that no choice of branch can remove.
#
# **Prediction** (claim C4, copied from the plan before running): centres, the zeros of $z_n$, are branch points. A loop around one changes $z_N$; a loop around none does not. Exact check: the zeros of $z_2 = c\,(c^{p-1} + 1)$ lie at $c = 0$ and at $\arg c = (2j+1)\pi/(p-1)$, so at $\pm 120^\circ$ for $p = 2.5$. The centres accumulate on the boundary. Cuts can be moved but not removed.
#
# Seven sharper predictions were derived on paper at the start of this session, before anything in this entry was computed:
#
# 1. **P1, exact positions.** In the unrolled plane the zeros of $z_2 = e^{p\gamma} + e^{\gamma}$ are $\gamma = i\pi(2j+1)/(p-1)$ for every integer $j$. For $p = 2.5$ the principal sheet holds two, $c = e^{\pm 2\pi i/3}$. For $p = \varphi$ it holds none: the first are at $\pm 291^\circ$, on the neighbouring sheets.
# 2. **P2, one turn around a centre of level $m$.** Write $w_n = \log z_n$, followed continuously. Then $\Delta w_j = 0$ for $j < m$, $\Delta w_m = 2\pi i$, and exactly $\Delta z_{m+1} = (e^{2\pi i p} - 1)\, e^{p\, w_m}$, so every $z_N$ with $N > m$ comes back changed. For integer $p$ the same turn gives $\Delta w_m = 2\pi i$ and no change in any $z_n$.
# 3. **P3, order.** For $p = a/b$ in lowest terms, $b$ turns undo the change (2 turns for $5/2$, 3 for $7/3$). For $p = \varphi$ no number of turns does, and after $k$ turns the phase is the rotation $\operatorname{fract}(k\varphi)$.
# 4. **P4, no centre inside.** Every $\Delta w_j$ is zero, to rounding.
# 5. **P5, zero and infinity.** On a small circle around $c = 0$ every $z_n$ returns after $b$ turns. On a large circle $z_n$ returns only after $b^{\,n-1}$ turns, having wound $a^{\,n-1}$ times around zero. The difference is the centres in between; at level 2 that is $5 - 2 = 3$ zeros of $z_2$ per $4\pi$ of $\operatorname{Im}\gamma$ for $p = 5/2$.
# 6. **P6, how many.** The number of centres grows roughly like $p^{\,n-1}$ per level, and the distance from a boundary point to the nearest centre of level $\le n$ shrinks geometrically with $n$.
# 7. **P7, moving the cut.** A branch followed continuously on a disc around a centre must be slit somewhere. Turning the slit moves the seam; the seam always ends at the centre, and the jump across it is $\lvert 1 - e^{2\pi i p}\rvert\,\lvert z_m\rvert^{p}$ at level $m + 1$.
#
# What was already known when these were written: the results of E1 (the loci of the principal branch and how their visibility decays) and the planning pre-check of section 1.6 (different sheets give different escape counts). No centre had been located and no continuation had been run.
#
# Two decisions were also taken on paper, because the plan left them open.
#
# - **Which $z_n$?** For $n \ge 3$ the function $z_n$ has many branches, and each branch has its own zeros. Two rules are used here. The *principal rule* is the ordinary iteration of E1, in the c-plane. The *z-anchored lift* is the pointwise rule of section 1.3, in the unrolled $\gamma$-plane; it is what E3 will render. At level 2 both have the same centres.
# - **What to keep continuous.** The plan asked for a continuation "that keeps every $w_j$ nearest its previous value". That is correct but cannot be run: after escape $w_n$ changes by about $p^{\,n}$ times the step, so the step would have to shrink like $p^{-n}$. Write $w_{n+1} = p\,w_n + L_n$. Then $L_n$ is a logarithm of $1 + X_n$ with $X_n = e^{\gamma - p w_n}$, and it is the only part that can jump. After escape $\lvert X_n\rvert$ is tiny and $L_n$ hardly moves. The routine below keeps every $L_n$ continuous.
#
# **Method.**
#
# 1. Locate centres up to level 7 by Newton iteration, under both rules, and check the finder on integer $p$, where the number of zeros is known exactly.
# 2. Draw the centres over the escape-time pictures of E1 and over phase portraits of $z_n$, which show the cuts of each rule directly.
# 3. Build `continue_along_path`, the continuation of a branch along a path, with an `mpmath` twin, and check one against the other.
# 4. Measure the monodromy: loops around a centre, beside one, far outside, around $c = 0$ and around infinity, for $p = 5/2,\ 7/3,\ \varphi$ and the controls $p = 2, 3$.
# 5. Slit a disc around a centre in three directions and compare.
# 6. Count the centres per level and measure how closely they approach the boundary.

# %%
sl.show_source(sl._lift_state, sl.continue_kernel)

# %% [markdown]
# `_lift_state` evaluates the whole branch at one point: for each level it forms $X_n$, takes the principal logarithm of $1 + X_n$ and moves it to the sheet nearest the previous $L_n$. `continue_kernel` walks along the path. It accepts a step only if $\lvert dL_n/d\gamma\rvert \cdot \lvert\text{step}\rvert \le 0.25$ at both ends, for every level, and $L_n$ moved by at most 0.5; otherwise it halves the step. A path that runs into a centre cannot satisfy this, and the result is flagged from there on.
#
# ### Results 1: finding the centres
#
# `find_centres` seeds a Newton iteration at every pixel that has not escaped by level $n$ and whose Newton step for $z_n$ is shorter than 1.5 pixels, keeps the iterations that converge, and merges duplicates. A centre is recorded at its lowest level only.
#
# The control is integer $p$: there $z_n(c)$ is a polynomial of degree $p^{\,n-1}$ whose zeros are all simple, so the finder must return exactly that many. For non-integer $p$ no such count exists; the check there is that two grid resolutions give the same set.

# %%
from scipy.ndimage import minimum_filter
from scipy.spatial import cKDTree

P = 2.5
TWO_PI = 2.0 * math.pi
LEVEL_COLOURS = {2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0),
                 6: (0.3, 0.9, 1.0), 7: (1.0, 1.0, 1.0), 8: (0.6, 0.6, 0.6)}


def counts(res, key="centres"):
    return [len(res[key][n]) for n in range(1, res["n_max"] + 1)]


def same_points(a, b, tol=1e-6):
    """How many points of a have a partner in b."""
    if len(a) == 0 or len(b) == 0:
        return 0
    return int((np.abs(np.asarray(a)[:, None] - np.asarray(b)[None, :]).min(axis=1) < tol).sum())


t0 = time.time()
print("control: integer p, zeros of z_1 .. z_n found (expected p^(n-1) each)")
control = []
for p_int, n_max, centre in ((2, 8, -0.5 + 0j), (3, 6, 0j)):
    for nx in (600, 1200):
        res = sl.find_centres(sl.grid_c(centre, 4.0, nx)[0], p_int, n_max)
        found = counts(res, "zeros")
        expected = [p_int ** (n - 1) for n in range(1, n_max + 1)]
        control.append({"p": p_int, "nx": nx, "zeros_found": found, "expected": expected,
                        "new_per_level": counts(res)})
        print("  p = %d, %4d px: %s  %s" % (p_int, nx, found, "all found" if found == expected else "EXPECTED %s" % expected))
print("  p = 2, centres by exact period: %s (known: 1, 3, 6, 15, 27, 63, 120 for periods 2 to 8)"
      % control[1]["new_per_level"][1:])

# The centre sets used in the rest of the entry: each is computed at two resolutions.
SET_DEFS = [
    ("A_principal", P, "principal", lambda nx: sl.grid_c(0j, 4.0, nx)[0], 7, (1200, 2400),
     "scene A window, c-plane"),
    ("B_principal", P, "principal", lambda nx: sl.scene_grid("B", nx)[0], 8, (1200, 2400),
     "scene B window, c-plane"),
    ("phi_principal", sl.PHI, "principal", lambda nx: sl.grid_c(0j, 4.0, nx)[0], 8, (1200, 2400),
     "centre 0, width 4, c-plane"),
    ("A_lift", P, "lift", lambda nx: sl.grid_gamma((-1.5, 1.1), (-math.pi, math.pi), nx)[0], 7, (1200, 2400),
     "principal strip, Re gamma in [-1.5, 1.1]"),
    ("B_lift", P, "lift", lambda nx: sl.grid_gamma((-0.20, 0.38), (1.42, 2.06), nx)[0], 8, (1200, 2400),
     "gamma-rectangle that covers scene B"),
    ("C_lift", sl.PHI, "lift", lambda nx: sl.scene_grid("C", nx)[0], 8, (600, 1200),
     "scene C, four sheets"),
]
SETS = {}
print("\ncentres by level 2 .. n (finer grid), and the highest level up to which both grids give the same set")
for name, p, rule, grid_fn, n_max, (nx_lo, nx_hi), note in SET_DEFS:
    lo = sl.find_centres(grid_fn(nx_lo), p, n_max, rule=rule)
    hi = sl.find_centres(grid_fn(nx_hi), p, n_max, rule=rule)
    agree = 1
    for n in range(2, n_max + 1):
        a, b = lo["centres"][n], hi["centres"][n]
        if len(a) == len(b) and same_points(a, b) == len(a):
            agree = n
        else:
            break
    SETS[name] = {"p": p, "rule": rule, "note": note, "n_max": n_max, "agree_to": agree, "res": hi,
                  "nx": (nx_lo, nx_hi), "seeds": [hi["n_seeds"][n] for n in range(2, n_max + 1)],
                  "converged": [hi["n_converged"][n] for n in range(2, n_max + 1)]}
    print("  %-14s %-9s %s  same on %d and %d px up to level %d"
          % (name, rule, counts(hi)[1:], nx_lo, nx_hi, agree))
print("  (%.0f s)" % (time.time() - t0))

# P1: the level-2 centres against their closed form.
p1 = {}
got = SETS["A_principal"]["res"]["centres"][2]
p1["p2.5_principal"] = max(np.abs(got - cmath.exp(s * 2j * math.pi / 3)).min() for s in (1, -1))
got = SETS["A_lift"]["res"]["centres"][2]
p1["p2.5_lift"] = max(np.abs(got - s * 2j * math.pi / 3).min() for s in (1, -1))
got = SETS["C_lift"]["res"]["centres"][2]
want = [1j * math.pi * (2 * j + 1) / (sl.PHI - 1) for j in (0, 1)]
p1["phi_lift"] = max(np.abs(got - v).min() for v in want)
print("\nP1, level 2: p = 2.5 principal rule %d centres, largest distance from exp(+-2 pi i/3): %.1e"
      % (len(SETS["A_principal"]["res"]["centres"][2]), p1["p2.5_principal"]))
print("             p = 2.5 lift, principal strip %d centres, from +-2 pi i/3: %.1e"
      % (len(SETS["A_lift"]["res"]["centres"][2]), p1["p2.5_lift"]))
print("             p = phi lift, scene C %d centres at Im gamma = %s pi, from i pi (2j+1)/(phi-1): %.1e"
      % (len(got), np.round(np.sort(got.imag) / math.pi, 4), p1["phi_lift"]))
print("             p = phi principal rule, centres at levels 2, 3, 4 on the principal sheet: %s"
      % counts(SETS["phi_principal"]["res"])[1:4])

# The plan said "Newton from grid minima". Compare: local minima of |z_n| as the only seeds.
grid_a, extent_a = sl.grid_c(0j, 4.0, 1200)
h_a = 4.0 / 1200
z_a, _ = sl.principal_orbit_d_np(grid_a, P, 7)
minima_rows = []
print("\nseeds from grid minima alone (1200 px, p = 2.5, principal rule), against the zeros found above")
for n in range(2, 8):
    with np.errstate(all="ignore"):
        a = np.abs(z_a[n - 1])
    a = np.where(np.isfinite(a), a, np.inf)
    seeds = grid_a[(a == minimum_filter(a, size=3)) & (a < math.exp(sl.ESCAPE_RHO))]
    x, last = sl.polish_centres(seeds, P, n, max_step=3 * h_a, max_drift=12 * h_a)
    roots = sl.merge_points(x[last < 1e-10], 1e-7)
    ref = SETS["A_principal"]["res"]["zeros"][n]
    minima_rows.append({"level": n, "minima": int(seeds.size), "zeros_found": same_points(ref, roots),
                        "zeros_reference": int(len(ref)), "not_in_reference": int(len(roots) - same_points(roots, ref))})
    print("  level %d: %5d minima -> %3d of %3d zeros, %d zeros the reference does not have"
          % (n, seeds.size, minima_rows[-1]["zeros_found"], len(ref), minima_rows[-1]["not_in_reference"]))
gap = np.abs(ref[:, None] - ref[None, :])                 # level 7: how close is the next zero of z_7?
np.fill_diagonal(gap, np.inf)
found = np.abs(ref[:, None] - roots[None, :]).min(axis=1) < 1e-6
minima_gap = {"missed_median_px": float(np.median(gap.min(axis=1)[~found]) / h_a),
              "missed_max_px": float(gap.min(axis=1)[~found].max() / h_a),
              "found_median_px": float(np.median(gap.min(axis=1)[found]) / h_a)}
print("  level 7, distance to the nearest other zero of z_7: missed zeros median %.1f px (largest %.1f), found zeros median %.1f px"
      % (minima_gap["missed_median_px"], minima_gap["missed_max_px"], minima_gap["found_median_px"]))
del z_a

# %% [markdown]
# Reading the tables:
#
# - **The finder is complete where that can be checked.** For $p = 2$ it returns 1, 2, 4, …, 128 zeros of $z_1 \dots z_8$, and for $p = 3$ it returns 1, 3, 9, …, 243, on both grids. Sorted by their lowest level the $p = 2$ centres number 1, 3, 6, 15, 27, 63, 120, which are the known numbers of components of the Mandelbrot set of periods 2 to 8.
# - **For non-integer $p$ the sets are stable up to level 7.** Each set was computed on two grids. Only the levels on which both grids agree are used below: up to 7 for scene A, up to 8 for the zoom B and for $\varphi$. One level deeper the coarser grid starts to miss centres.
# - **P1 holds to rounding.** The two level-2 centres of $p = 2.5$ are $e^{\pm 2\pi i/3}$ to $2 \times 10^{-16}$ under both rules. For $\varphi$ the principal sheet has no centre at levels 2, 3 and 4, and in the unrolled plane the level-2 centres sit at $\operatorname{Im}\gamma = 1.618\pi$ and $4.854\pi$, as the formula says.
# - **Grid minima, the seeds the plan named, are not enough.** With the local minima of $\lvert z_n\rvert$ as the only seeds, 46 of the 317 zeros of $z_7$ are missed at 1200 px, and one each at levels 5 and 6. The missed zeros have another zero of $z_7$ a median 0.9 px away, against 6.2 px for the ones that were found: two zeros share one minimum. Seeding by the length of the Newton step found every zero the minima found, and the rest.
#
# ### Results 2: centres and the cuts of E1

# %%
# Centres over the escape-time pictures of E1, with the loci of E1 (levels 2 to 5).
tests = {}
fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.9))
for ax, scene, set_name in ((axes[0], "A", "A_principal"), (axes[1], "B", "B_principal")):
    grid, extent = sl.scene_grid(scene, 1200)
    mu, n_esc, _ = sl.scene_principal(scene, 1200)
    res = SETS[set_name]["res"]
    rgb = 0.55 * sl.palette(mu, period=12) + 0.1
    rgb[~np.isfinite(mu)] = 0.0
    lvl_h, lvl_v = sl.principal_loci(grid, P, n_esc, 7)
    for level in (5, 4, 3, 2):
        rgb[sl.edge_pixels(lvl_h == level, lvl_v == level)] = LEVEL_COLOURS[level]
    ax.imshow(rgb, origin="lower", extent=extent, interpolation="lanczos")
    for level in range(7, 1, -1):
        cs = res["centres"][level]
        ax.plot(cs.real, cs.imag, "o", ms=max(2.0, 8.5 - level), mfc=LEVEL_COLOURS[level], mec="k", mew=0.6,
                ls="none", label="level %d (%d)" % (level, len(cs)))
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_title("scene %s, principal rule: centres (dots) and loci of E1 (lines)" % scene)
    ax.set_xlabel("Re c")
    ax.legend(fontsize=7, loc="lower right", title="centres")
    if scene == "A":
        boundary_a = (grid, extent, n_esc, lvl_h, lvl_v)
    else:
        boundary_b = (grid, extent, n_esc)
axes[0].set_ylabel("Im c")
fig.tight_layout()
sl.save_fig(fig, "E2_centres")
display(fig)
plt.close(fig)

# Three tests on every centre of scene A (principal rule).
res = SETS["A_principal"]["res"]
print("level   centres   bounded at the centre   radius of the bounded disc around it     its own cut leaves it   a lower cut within 1e-7")
print("                  (2000 iterations)       median       smallest    above 1 px")
centre_rows = []
for level in range(2, 8):
    cs = res["centres"][level]
    bounded = int((sl.principal_escape(cs, P, 2000)[1] == 0).sum())
    radius = np.zeros(cs.size)
    own = lower = 0
    for k, c0 in enumerate(cs):
        r = 1e-9
        while r < 1.0:                               # largest circle (factor 2) on which 16 points stay bounded
            ring = c0 + r * np.exp(2j * np.pi * (np.arange(16) + 0.37) / 16)
            if (sl.principal_escape(ring, P, 2000)[1] != 0).any():
                break
            r *= 2.0
        radius[k] = 0.5 * r
        ring = c0 + min(1e-7, 0.5 * radius[k]) * np.exp(2j * np.pi * np.arange(257) / 256)
        codes = sl.principal_side_codes(ring[None, :], P, level)[:, 0, :].astype(int)
        cross = (codes[:, :-1] * codes[:, 1:]) == -1
        own += bool(cross[level - 1].any())
        lower += bool(cross[:level - 1].any())
    centre_rows.append({"level": level, "centres": int(cs.size), "bounded_at_centre": bounded,
                        "disc_radius_median": float(np.median(radius)), "disc_radius_min": float(radius.min()),
                        "disc_above_one_pixel": float((radius > h_a).mean()), "own_cut_leaves": own,
                        "lower_cut_inside": lower})
    print("  %d     %4d        %4d                  %.1e      %.1e      %3.0f%%            %4d                  %d"
          % (level, cs.size, bounded, np.median(radius), radius.min(), 100 * (radius > h_a).mean(), own, lower))
tests["centres_scene_A"] = centre_rows

# The same question at picture resolution: is there a locus pixel of the centre's own level next to it?
grid, extent, n_esc, lvl_h, lvl_v = boundary_a
locus_rows = []
print("\nscene A at 1200 px: centres with a locus pixel of their own level within 2 px")
for level in range(2, 8):
    cs = res["centres"][level]
    lp = grid[sl.edge_pixels(lvl_h == level, lvl_v == level)]
    d = cKDTree(np.column_stack([lp.real, lp.imag])).query(np.column_stack([cs.real, cs.imag]))[0] / h_a
    locus_rows.append({"level": level, "centres": int(cs.size), "within_2px": int((d < 2).sum()), "max_px": float(d.max())})
    print("  level %d: %3d of %3d, the farthest is %.1f px away" % (level, (d < 2).sum(), cs.size, d.max()))
in_a = sum(same_points(SETS["B_principal"]["res"]["centres"][level], res["centres"][level]) for level in range(2, 8))
n_b = sum(len(SETS["B_principal"]["res"]["centres"][level]) for level in range(2, 8))
print("consistency of two windows: %d of the %d centres found in scene B (levels 2 to 7) are in the scene A set" % (in_a, n_b))

# %% [markdown]
# Reading the figure and the tables:
#
# - **A cut leaves every centre.** In the picture each coloured line that does not run into another line stops at a dot of its own colour. The table makes this exact: on a circle of radius $10^{-7}$ around each of the 498 centres, $z_n$ of the centre's own level crosses the negative real axis, and no $z_m$ of a lower level does. At picture resolution the same test finds a locus pixel of the right level within 2 px for 466 of the 498. The other 32 are centres of levels 5 to 7 whose cut is not labelled with their level within 2 px at this resolution.
# - **Under the principal rule a centre is the centre of a component.** At all 498 the orbit stays bounded: it is periodic, because $z_n = 0$ is followed by $z_{n+1} = c$. A whole disc around each centre stays bounded as well. Its radius falls by about a factor of 5 per level, from 0.067 at level 2 to $1.6 \times 10^{-5}$ at level 7, where only 3 % of the discs are larger than a pixel.
# - So most of the points at which cuts end cannot be seen in the picture, and a cut starts at every one of them.
# - The two windows agree: all 45 centres found in scene B at levels up to 7 are in the scene A set.
#
# ### Results 3: the same points under the lift
#
# A phase portrait colours a complex number by its argument. A zero shows as a point where all hues meet, and a cut as a line across which the hue jumps. The top row is the ordinary iteration, the bottom row the z-anchored lift with $\gamma = \operatorname{Log} c$.

# %%
import io

from IPython.display import Image as EmbeddedImage
from matplotlib.colors import hsv_to_rgb


def show_as_jpeg(fig, name, quality=90):
    """Save the figure as PNG under results/fig and embed it in the notebook as JPEG.

    Phase portraits are full of fine colour stripes and take about four times the space as PNG.
    """
    sl.save_fig(fig, name)
    buf = io.BytesIO()
    fig.savefig(buf, format="jpeg", dpi=100, bbox_inches="tight", pil_kwargs={"quality": quality})
    display(EmbeddedImage(data=buf.getvalue(), format="jpeg"))
    plt.close(fig)


def phase_rgb(logabs, arg):
    """Phase portrait: hue is the argument, brightness steps at every doubling of the modulus."""
    hue = (np.asarray(arg) / TWO_PI) % 1.0
    la = np.asarray(logabs) / math.log(2.0)
    val = 0.62 + 0.38 * (la - np.floor(la))
    bad = ~np.isfinite(hue) | ~np.isfinite(val)
    rgb = hsv_to_rgb(np.dstack([np.where(bad, 0.0, hue), np.full(hue.shape, 0.9), np.where(bad, 0.0, val)]))
    rgb[bad] = 0.5
    return rgb


# The same window under both rules. For the lift, gamma = Log c (one sheet).
grid, extent = sl.grid_c(0j, 3.0, 900)
z, _ = sl.principal_orbit_d_np(grid, P, 5)
w, _ = sl.lift_orbit_np(np.log(grid), P, 5)
fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.2))
for col, level in enumerate((3, 4, 5)):
    with np.errstate(all="ignore"):
        axes[0, col].imshow(phase_rgb(np.log(np.abs(z[level - 1])), np.angle(z[level - 1])), origin="lower", extent=extent)
    axes[1, col].imshow(phase_rgb(w[level - 1].real, w[level - 1].imag), origin="lower", extent=extent)
    for row, set_name, to_c in ((0, "A_principal", lambda v: v), (1, "A_lift", np.exp)):
        for lv in range(2, level + 1):
            cs = to_c(SETS[set_name]["res"]["centres"][lv])
            new = lv == level
            axes[row, col].plot(cs.real, cs.imag, "o", ms=5 if new else 3.5, mfc="w" if new else "k",
                                mec="k" if new else "w", mew=0.8, ls="none")
        axes[row, col].set_xlim(extent[0], extent[1])
        axes[row, col].set_ylim(extent[2], extent[3])
        axes[row, col].set_title("%s: phase of $z_%d$" % ("principal rule" if row == 0 else "z-anchored lift", level))
        axes[row, col].set_xlabel("Re c")
    axes[0, 0].set_ylabel("Im c")
    axes[1, 0].set_ylabel("Im c")
fig.tight_layout()
show_as_jpeg(fig, "E2_phase_portraits")
print("white dots: zeros of the level shown; black dots: centres of lower levels")

# Scene C: the unrolled plane of p = phi, four sheets, shown on its side.
grid, extent = sl.scene_grid("C", 600)
w, _ = sl.lift_orbit_np(grid, sl.PHI, 8)
with np.errstate(all="ignore"):
    trap = np.nanmin(np.where(np.isfinite(w.real), w.real, np.nan), axis=0)
side = (extent[2] / math.pi, extent[3] / math.pi, extent[0], extent[1])
fig, axes = plt.subplots(2, 1, figsize=(13.5, 6.6))
axes[0].imshow(np.transpose(phase_rgb(w[4].real, w[4].imag), (1, 0, 2)), origin="lower", aspect="auto", extent=side)
axes[0].set_title(r"scene C, $p = \varphi$, z-anchored lift: phase of $z_5$, with the centres of levels 2 to 5")
axes[1].imshow(np.transpose(plt.cm.magma(np.clip((trap + 6.0) / 8.0, 0, 1))[..., :3], (1, 0, 2)), origin="lower",
               aspect="auto", extent=side)
axes[1].set_title(r"smallest $\ln|z_n|$ over $n \leq 8$, with the centres of levels 2 to 7")
for ax, top in ((axes[0], 5), (axes[1], 7)):
    for level in range(top, 1, -1):
        cs = SETS["C_lift"]["res"]["centres"][level]
        ax.plot(cs.imag / math.pi, cs.real, "o", ms=max(2.5, 8 - level), mfc=LEVEL_COLOURS[level], mec="k", mew=0.5,
                ls="none", label="level %d (%d)" % (level, len(cs)))
    ax.set_xlim(side[0], side[1])
    ax.set_ylim(side[2], side[3])
    ax.set_ylabel(r"Re $\gamma$")
axes[1].set_xlabel(r"Im $\gamma$ / $\pi$   (one sheet per 2 units)")
axes[1].legend(fontsize=7, ncol=6, loc="lower center")
fig.tight_layout()
show_as_jpeg(fig, "E2_unrolled")

# How much do the two rules have in common, and where do the lift's centres sit?
print("\np = 2.5, centres inside the window of scene A:  principal rule / z-anchored lift / common to both")
common_rows = []
for level in range(2, 8):
    a = SETS["A_principal"]["res"]["centres"][level]
    b = np.exp(SETS["A_lift"]["res"]["centres"][level])
    b = b[(np.abs(b.real) < 2) & (np.abs(b.imag) < 2)]
    common_rows.append({"level": level, "principal": int(len(a)), "lift": int(len(b)), "common": same_points(a, b)})
    print("  level %d: %4d / %4d / %d" % (level, len(a), len(b), common_rows[-1]["common"]))
per_sheet = {}
print("\np = phi, scene C: centres per sheet k = 0 .. 3")
for level in range(2, 9):
    im = SETS["C_lift"]["res"]["centres"][level].imag
    per_sheet[level] = [int(((im > (2 * k - 1) * math.pi) & (im <= (2 * k + 1) * math.pi)).sum()) for k in range(4)]
    print("  level %d: %s" % (level, per_sheet[level]))

def lift_seams(path, p, n_levels):
    """Seams of the pointwise z-anchored lift along a sampled path.

    The rule takes the principal logarithm of 1 + X_n, so L_n = w_(n+1) - p w_n has its imaginary part in
    (-pi, pi] and jumps by 2 pi where X_n crosses (-inf, -1). Returns (k, level): the sample intervals
    [k, k+1] with such a jump and the lowest level n + 1 of the w that is cut there.
    """
    w, _ = sl.lift_orbit_np(path, p, n_levels)
    with np.errstate(all="ignore"):
        jump = np.abs(np.diff((w[1:] - p * w[:-1]).imag, axis=1)) > math.pi
    k = np.nonzero(jump.any(axis=0))[0]
    return k, jump[:, k].argmax(axis=0) + 2


# Seams met on a circle |c| = r, one turn inside the principal sheet, levels up to 8. Principal rule:
# crossings of the negative real axis by z_n before escape. Lift: jumps of the pointwise rule. Last column:
# is the branch continued along the circle the pointwise lift everywhere (all sheet numbers `itin` zero)?
seam_rows = []
print("\nseams met on the circle |c| = r (20000 samples, levels up to 8, the seam of the view at 180 deg left out)")
print("    r      principal rule   z-anchored lift   lift = its own continuation along the circle")
for r in (1.2, 1.45, 2.0, 3.0, 10.0):
    theta = -math.pi + TWO_PI * (np.arange(20000) + 0.5) / 20000
    circle = r * np.exp(1j * theta)
    n_c = sl.principal_escape(circle, P, 200)[1]
    lvl = sl.first_crossing_level(sl.principal_side_codes(circle[None, :], P, 8))[0][0]
    alive = np.where(n_c == 0, 10 ** 6, n_c)
    n_principal = int(((lvl >= 2) & (lvl < np.minimum(alive[:-1], alive[1:]))).sum())
    n_lift = int(lift_seams(math.log(r) + 1j * theta, P, 8)[0].size)
    w_c, info_c = sl.continue_along_path(math.log(r) + 1j * theta, P, 8)
    same = bool(info_c["ok"].all() and (info_c["itin"] == 0).all())
    seam_rows.append({"r": r, "principal": n_principal, "lift": n_lift, "lift_is_continuation": same})
    print("  %5.2f   %8d         %8d           %s" % (r, n_principal, n_lift, same))

# Under the principal rule every centre is a periodic point. Under the lift?
DEPTH_SAFE = 28                                    # inside the float64 safe depth for p = 2.5
lift_rows = []
print("\nz-anchored lift, p = 2.5: a circle of radius 1e-4 around each centre, %d levels" % DEPTH_SAFE)
for level in range(2, 8):
    cs = SETS["A_lift"]["res"]["centres"][level]
    share = np.empty(cs.size)
    for k, g0 in enumerate(cs):
        ring = g0 + 1e-4 * np.exp(2j * np.pi * (np.arange(64) + 0.5) / 64)
        wr, _ = sl.lift_orbit_np(ring, P, DEPTH_SAFE)
        with np.errstate(all="ignore"):
            share[k] = (wr.real > sl.ESCAPE_RHO).any(axis=0).mean()
    lift_rows.append({"level": level, "centres": int(cs.size), "mean_escaping_share": float(share.mean()),
                      "fully_escaping": int((share == 1).sum()), "fully_bounded": int((share == 0).sum())})
    print("  level %d: %3d centres; circle escapes completely at %3d, not at all at %d; mean escaping share %.2f"
          % (level, cs.size, lift_rows[-1]["fully_escaping"], lift_rows[-1]["fully_bounded"], share.mean()))
tests["lift_centre_neighbourhoods"] = lift_rows

# %% [markdown]
# Reading the portraits and the tables:
#
# - **Principal rule (top row).** The cut of level 2 leaves the centre at $120^\circ$ and runs out of the window near $72^\circ$, as E1 found. Every further level adds cuts that reach the edge.
# - **z-anchored lift (bottom row).** The cut of level 2 is the straight segment from $c = 0$ to the centre at $120^\circ$. The later cuts are short pieces between centres. The negative real axis is a seam in both rows; in the bottom row it is the seam of the view, because $\gamma = \operatorname{Log} c$ shows one sheet only.
# - **Counted on circles.** Walking once around $\lvert c\rvert = r$, the principal rule meets 192, 188, 60, 60 and 22 seams at $r = 1.2,\ 1.45,\ 2,\ 3,\ 10$ (levels up to 8). The lift meets 28, 8, 0, 0 and 0, and from $r = 2$ outward it is its own continuation along the circle. This is a first look at claim C3; E3 tests it properly.
# - **The two rules have different centres.** They share the two centres of level 2 and one mirror pair at each further level. Everything else differs: of the 316 principal-rule centres of level 7, two are also centres of the lift.
# - **Sheets differ.** For $\varphi$ the four sheets of scene C hold 12, 20, 14 and 16 centres of level 7.
# - **Under the lift a centre is not the centre of a component.** A circle of radius $10^{-4}$ around a centre escapes completely within 28 levels at 406 of the 444 centres, and stays completely bounded at 6. The reason is in the rule. At a centre $z_m = 0$ and $z_{m+1} = c$. The lift must also say on which sheet $w_{m+1} = \log c$ lies, and it puts it at $\gamma + 2\pi i k$ with $k$ depending on the direction from which the centre is approached (Results 7 lists the values around one centre). Unless $pk$ is an integer, the orbit goes on as the orbit of a different sheet. Under the principal rule $k$ is always 0.
#
# ### Results 4: continuation along a path, and its check
#
# `continue_along_path(gammas, p, N, w0)` follows one branch $w_1 \dots w_N$ along a path. It starts from the z-anchored lift unless another start state is given. Its twin `continue_along_path_mp` runs the same algorithm in `mpmath`.

# %%
import mpmath as mp


def recurrence_residual(w, gammas, p):
    """Largest relative error of exp(w_{n+1}) = exp(p w_n) + c along a continued path."""
    worst = 0.0
    for k in range(len(gammas)):
        for n in range(w.shape[1] - 1):
            u = p * w[k, n]
            if (gammas[k] - u).real < -30.0:
                continue                                   # c is below rounding against z^p
            worst = max(worst, abs(cmath.exp(w[k, n + 1] - u) - (1.0 + cmath.exp(gammas[k] - u)))
                        / abs(1.0 + cmath.exp(gammas[k] - u)))
    return worst


VALIDATION_PATHS = [
    ("circle around the level-2 centre", sl.circle_path(2j * math.pi / 3, 0.035, 61, start=0.7), 12, 40),
    ("ray Re 3 -> 0.2 at Im 1.0", np.linspace(3.0 + 1.0j, 0.2 + 1.0j, 40), 12, 40),
    ("circle |c| = 1.3, one turn", math.log(1.3) + 1j * np.linspace(0.3, 0.3 + TWO_PI, 61), 12, 40),
    ("ray Re 3 -> -0.15 at Im 1.0, 40 levels",
     np.concatenate([np.linspace(3.0, 0.6, 7)[:-1], np.arange(0.6, -0.155, -0.01)]) + 1.0j, 40, 60),
    ("ray Re 3 -> -0.39 at Im 2.6, 40 levels",
     np.concatenate([np.linspace(3.0, 0.6, 7)[:-1], np.arange(0.6, -0.395, -0.01)]) + 2.6j, 40, 60),
]
validation = []
print("float64 continuation against its mpmath twin, p = 2.5")
print("  path                                     levels  digits  steps    ok     recurrence   largest relative   same sheets   deepest")
print("                                                                           residual     difference in w                  escape level")
for label, path, n_lev, dps in VALIDATION_PATHS:
    w, info = sl.continue_along_path(path, P, n_lev)
    wm, info_m = sl.continue_along_path_mp(path, P, n_lev, dps=dps)
    diff = max(abs(complex(wm[k][n]) - w[k, n]) / (1.0 + abs(w[k, n])) for k in range(len(path)) for n in range(n_lev))
    esc = (w.real > sl.ESCAPE_RHO)
    deepest = int((np.argmax(esc, axis=1) + 1)[esc.any(axis=1)].max())
    row = {"path": label, "levels": n_lev, "digits": dps, "steps": int(info["substeps"].sum()),
           "ok": bool(info["ok"].all()) and all(info_m["ok"]), "residual": recurrence_residual(w, path, P),
           "max_rel_difference": float(diff), "same_sheets": bool((info["itin"] == info_m["itin"]).all()),
           "deepest_escape_level": deepest}
    validation.append(row)
    print("  %-40s %4d    %4d  %5d   %-5s   %.1e      %.1e            %-5s         %d"
          % (label, n_lev, dps, row["steps"], row["ok"], row["residual"], diff, row["same_sheets"], deepest))

# Where the continuation stops by itself: the same ray, a little further in.
path = np.concatenate([np.linspace(3.0, 0.6, 7)[:-1], np.arange(0.6, -0.4, -0.01)]) + 1.0j
w, info = sl.continue_along_path(path, P, 40)
last = int(np.nonzero(info["ok"])[0][-1])
stop = {"last_ok_re": float(path[last].real), "steps_to_there": int(info["substeps"][:last + 1].sum()),
        "steps_on_next_segment": int(info["substeps"][last + 1])}
print("\nthe ray at Im 1.0 continued further: ok down to Re gamma = %.2f after %d steps; the next segment of 0.01 "
      "is given up after %d steps" % (stop["last_ok_re"], stop["steps_to_there"], stop["steps_on_next_segment"]))

# Why L_n and not w_n: the step a w_n-nearest rule would need at depth N, far outside.
w, info = sl.continue_along_path(np.array([3.0 + 1.0j, 2.9 + 1.0j]), P, 40)
naive = {n: float(abs(info["dw"][0, n - 1])) for n in (10, 20, 30, 40)}
print("far outside (Re gamma = 3): |dw_n/dgamma| = %s" % ", ".join("%.1e at n = %d" % (v, n) for n, v in naive.items()))
print("  keeping w_40 nearest its previous value would need steps below %.0e; keeping L_n continuous took %d step "
      "for a segment of 0.1" % (math.pi / naive[40], int(info["substeps"][1])))

# %% [markdown]
# Reading the table:
#
# - **The continuation is right where it says it is.** On all five paths it satisfies the recurrence $e^{w_{n+1}} = e^{p w_n} + c$ to $10^{-11}$, agrees with the 40- and 60-digit twin to $5 \times 10^{-15}$ in every $w_n$, and picks the same sheet for every $L_n$. Two of the paths are rays followed with 40 levels to points that escape as late as level 17.
# - **It stops by itself.** The ray at $\operatorname{Im}\gamma = 1$ needs 200 steps from $\operatorname{Re}\gamma = 3$ to $-0.15$. The next 0.01 is given up after 870 steps, and the result is flagged from there on. Near the set the step that keeps 40 levels continuous shrinks faster than the path advances.
# - **Why $L_n$ and not $w_n$.** Far outside $\lvert dw_n/d\gamma\rvert$ is $3.5 \times 10^{11}$ at $n = 30$ and $3.3 \times 10^{15}$ at $n = 40$. Keeping $w_{40}$ nearest its previous value would need steps below $10^{-15}$. Keeping $L_n$ continuous took one step for a segment of 0.1.
#
# ### Results 5: one turn around a centre
#
# Each loop below is followed once, with 8 levels. For every level it reports $\Delta w_n / 2\pi i$ and $\lvert z_n(\text{end})/z_n(\text{start}) - 1\rvert$. The circles lie in the $\gamma$-plane; their radius is a quarter of the distance to the nearest other centre.

# %%
N_LOOP = 8


def loop_change(path, p, n_levels=N_LOOP, w0=None):
    """Follow a branch once along a closed path. Returns (w, dw, rel, ok): rel = |z_n(end) / z_n(start) - 1|."""
    w, info = sl.continue_along_path(path, p, n_levels, w0=w0)
    d = w[-1] - w[0]
    with np.errstate(over="ignore"):
        rel = np.abs(np.expm1(d))
    return w, d, rel, bool(info["ok"].all())


def describe(label, path, p, n_levels=N_LOOP, w0=None, level=None):
    w, d, rel, ok = loop_change(path, p, n_levels, w0)
    row = {"loop": label, "p": p, "ok": ok, "winding": [float(v) for v in (d / (2j * math.pi)).real],
           "relative_change": [float(v) for v in rel]}
    print("  %s%s" % (label, "" if ok else "   NOT RESOLVED"))
    print("      dw_n / 2 pi i :  %s" % "  ".join("%8.4f" % v for v in row["winding"]))
    print("      |dz_n / z_n|  :  %s" % "  ".join("%8.1e" % v for v in row["relative_change"]))
    if level is not None:
        power = cmath.exp(p * w[0, level - 1])                    # z_m^p at the start
        factor = cmath.exp(2j * math.pi * p) - 1.0 if p != int(p) else 0.0
        measured = cmath.exp(w[-1, level]) - cmath.exp(w[0, level])
        row["dz_next_measured"] = measured
        row["dz_next_predicted"] = factor * power
        row["dz_next_error"] = abs(measured - factor * power) / abs(power)
        print("      dz_%d = %.6e%+.6ei, predicted (e^(2 pi i p) - 1) z_%d^p = %.6e%+.6ei, difference / |z_%d^p| = %.0e"
              % (level + 1, measured.real, measured.imag, level, (factor * power).real, (factor * power).imag,
                 level, row["dz_next_error"]))
    return row


# Loops in the gamma-plane for p = 2.5: pick the most isolated centre of the lift at levels 2, 3 and 5.
lift = SETS["A_lift"]["res"]["centres"]
all_lift = np.concatenate([lift[n] for n in range(2, 8)])


def isolation(x):
    d = np.abs(all_lift - x)
    return float(d[d > 1e-9].min())


picks = {}
for level in (2, 3, 5):
    iso = np.array([isolation(x) for x in lift[level]])
    picks[level] = (complex(lift[level][iso.argmax()]), float(iso.max()))
loops = []
print("one turn, p = 5/2, %d levels (columns n = 1 .. %d)" % (N_LOOP, N_LOOP))
for level, (g0, iso) in picks.items():
    loops.append(describe("around a centre of level %d, gamma = %.4f%+.4fi, radius %.4f" % (level, g0.real, g0.imag, 0.25 * iso),
                          sl.circle_path(g0, 0.25 * iso, 361, start=0.7), P, level=level))
g0, iso = picks[3]
nearest = all_lift[np.argsort(np.abs(all_lift - g0))[1]]
beside = g0 - 2.2 * 0.25 * iso * (nearest - g0) / abs(nearest - g0)
loops.append(describe("beside that level-3 centre, same radius, the centre is 1.2 radii outside the circle",
                      sl.circle_path(beside, 0.25 * iso, 361, start=0.7), P))
loops.append(describe("far outside, centre 1.5 + 0.5i, radius 0.3", sl.circle_path(1.5 + 0.5j, 0.3, 361), P))
c3 = complex(SETS["A_principal"]["res"]["centres"][3][0])
g3 = cmath.log(c3)
loops.append(describe("principal rule: around its level-3 centre c = %.4f%+.4fi, started on the principal branch" % (c3.real, c3.imag),
                      sl.circle_path(g3, 0.01, 361), P, w0=sl.lift_init(g3 + 0.01, P, N_LOOP, rule="principal"), level=3))
print("\ncontrols: integer p")
loops.append(describe("p = 2 around c = -1 (level 2)", sl.circle_path(1j * math.pi, 0.05, 361), 2, level=2))
cubic = sl.find_centres(sl.grid_gamma((-1.5, 1.1), (-math.pi, math.pi), 600)[0], 3, 3, rule="lift")["centres"][3]
loops.append(describe("p = 3 around a centre of level 3", sl.circle_path(complex(cubic[0]), 0.02, 361), 3, level=3))

# P3: how many turns undo the change?
print("\nturns around a centre of level 2: largest |dz_n / z_n| over n = 3 .. %d after k turns" % N_LOOP)
orders = {}
for label, p, turns in (("5/2", 2.5, 12), ("7/3", 7.0 / 3.0, 12), ("phi", sl.PHI, 34)):
    g0 = 1j * math.pi / (p - 1)
    w, info = sl.continue_along_path(sl.circle_path(g0, 0.05, 180 * turns + 1, turns=turns, start=0.7), p, N_LOOP)
    per_turn = w[::180]
    with np.errstate(over="ignore"):
        rel = np.abs(np.expm1(per_turn - per_turn[0]))[:, 2:].max(axis=1)
    power = cmath.exp(p * per_turn[0, 1])                          # z_2^p at the start
    dz3 = np.array([cmath.exp(per_turn[k, 2]) - cmath.exp(per_turn[0, 2]) for k in range(1, turns + 1)]) / power
    exact = float(np.abs(dz3 - (np.exp(2j * math.pi * p * np.arange(1, turns + 1)) - 1.0)).max())
    back = [k for k in range(1, turns + 1) if rel[k] < 1e-9]
    orders[label] = {"p": p, "turns": turns, "ok": bool(info["ok"].all()), "returns_at": back,
                     "change_after_k_turns": [float(v) for v in rel[1:]], "dz3_over_z2p": [float(abs(v)) for v in dz3],
                     "p2_formula_error": exact}
    if label == "phi":
        closest = [int(k) for k in np.argsort(rel[1:])[:5] + 1]
        print("  p = %-3s never within %d turns; closest at k = %s with %s; dz_3 = (e^(2 pi i p k) - 1) z_2^p to %.0e"
              % (label, turns, closest, np.array2string(rel[closest], precision=4), exact))
    else:
        print("  p = %-3s k = 1 .. %d: %s; back at k = %s; dz_3 = (e^(2 pi i p k) - 1) z_2^p to %.0e"
              % (label, turns, " ".join("%.0e" % v for v in rel[1:]), back, exact))

# %% [markdown]
# Reading the loops:
#
# - **P2 holds.** Around a centre of level $m$ nothing below level $m$ changes, $w_m$ gains exactly $2\pi i$, and $z_{m+1}$ comes back changed by $(e^{2\pi i p} - 1)\, z_m^{\,p}$, to $2 \times 10^{-13}$ of $\lvert z_m^{\,p}\rvert$ for the centres of levels 2, 3 and 5. Every later level is changed too, by 0.3 % to 45 %.
# - **P4 holds exactly.** The circle of the same size placed beside the level-3 centre, and the circle far outside, return every $w_n$ bit for bit.
# - **The principal rule is no different.** Started on the principal branch and followed around a centre of that rule, the orbit changes in the same way. What the principal rule adds is a fixed place for the jump.
# - **Integer $p$ is the control.** Around $c = -1$ for $p = 2$, $w_2$, $w_4$, $w_6$ and $w_8$ each gain $2\pi i$ (the point is a zero of all four) and every $z_n$ returns to $2 \times 10^{-14}$. The same for $p = 3$. A centre is a branch point of $\log z_m$ for every $p$. It becomes a branch point of the picture only when $e^{2\pi i p} \ne 1$.
# - **P3 holds.** For $5/2$ everything is back after 2, 4, 6, … turns, for $7/3$ after 3, 6, 9, … turns. For $\varphi$ nothing is back within 34 turns. It comes closest at $k = 34, 21, 13, 8$, the Fibonacci numbers, where $k\varphi$ is nearly an integer. After $k$ turns $\Delta z_3 = (e^{2\pi i p k} - 1)\, z_2^{\,p}$ to $2 \times 10^{-11}$ in all three cases.
#
# ### Results 6: around zero and around infinity
#
# A circle $\lvert c\rvert = r$ is a vertical line in the $\gamma$-plane, climbing one sheet per turn. The table counts the turns until $z_n$ is back at its starting value.

# %%
def turns_to_return(p, r, n_levels, max_turns, per_turn=90, theta0=0.3, eps=1e-6):
    """Walk around the circle |c| = r (a vertical line in gamma) and report, per level, after how many turns z_n is back."""
    path = math.log(r) + 1j * (theta0 + TWO_PI * np.arange(max_turns * per_turn + 1) / per_turn)
    w, info = sl.continue_along_path(path, p, n_levels)
    per = w[::per_turn]
    with np.errstate(over="ignore"):
        rel = np.abs(np.expm1(per - per[0]))
    first, wind = [], []
    for n in range(n_levels):
        hit = np.nonzero(rel[1:, n] < eps)[0]
        k = int(hit[0]) + 1 if hit.size else 0
        first.append(k)
        wind.append(int(round(((per[k, n] - per[0, n]) / (2j * math.pi)).real)) if k else None)
    return first, wind, rel, bool(info["ok"].all())


circles = []
print("circles |c| = r: turns until z_n is back (n = 1 .. N), and how often z_n wound around 0 in that time")
for label, p, n_levels, max_turns in (("5/2", 2.5, 7, 70), ("7/3", 7.0 / 3.0, 5, 90), ("2", 2, 7, 4), ("3", 3, 6, 4)):
    for r in (0.2, 10.0):
        first, wind, rel, ok = turns_to_return(p, r, n_levels, max_turns)
        circles.append({"p": label, "r": r, "ok": ok, "turns": first, "winding": wind})
        print("  p = %-3s |c| = %-4g turns %-26s winding %s" % (label, r, first, wind))
phi_rows = {}
for r in (0.2, 10.0):
    first, wind, rel, ok = turns_to_return(sl.PHI, r, 5, 144)
    closest = [int(k) for k in np.argsort(rel[1:, 1])[:5] + 1]
    phi_rows[r] = {"ok": ok, "returns": first, "closest_turns": closest,
                   "closest_change_z2": [float(v) for v in rel[closest, 1]]}
    print("  p = phi |c| = %-4g never back within 144 turns (z_2 .. z_5); z_2 comes closest at k = %s with |dz/z| = %s"
          % (r, closest, np.array2string(rel[closest, 1], precision=3)))

# In between: the same count as a function of the radius.
RADII = np.exp(np.linspace(math.log(0.2), math.log(4.0), 121))
stairs = {}
t0 = time.time()
print("\nin between: the same count against the radius (121 radii from 0.2 to 4)")
for label, p, n_levels, max_turns in (("5/2", 2.5, 6, 40), ("3/2", 1.5, 6, 40), ("7/2", 3.5, 6, 40),
                                      ("7/3", 7.0 / 3.0, 5, 90), ("5/3", 5.0 / 3.0, 5, 90)):
    rows = [turns_to_return(p, float(r), n_levels, max_turns) for r in RADII]
    stairs[label] = {"turns": np.array([row[0] for row in rows]), "ok": bool(all(row[3] for row in rows))}
    changes = [(float(RADII[k]), [int(v) for v in stairs[label]["turns"][k]]) for k in range(len(RADII))
               if k == 0 or list(stairs[label]["turns"][k]) != list(stairs[label]["turns"][k - 1])]
    stairs[label]["changes"] = changes
    print("  p = %s, all resolved: %s. Turns until z_1 .. z_%d are back, listed where they change:" % (label, stairs[label]["ok"], n_levels))
    print("      " + ";  ".join("from %.3f: %s" % (r, "/".join(str(v) for v in turns)) for r, turns in changes))
print("  (%.0f s)" % (time.time() - t0))

fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.6))
ax = axes[0, 0]
for key, label, colour, marker, shift in (("5/2", "5/2", "C0", "o", 0.0), ("7/3", "7/3", "C1", "s", 2.4), ("phi", r"\varphi", "C2", "^", 4.8)):
    k = np.arange(1, orders[key]["turns"] + 1)
    ax.plot(k, np.array(orders[key]["dz3_over_z2p"]) + shift, marker + "-", color=colour, ms=4, lw=0.8,
            label="$p = %s$" % label)
    ax.axhline(shift, color=colour, lw=0.5, ls=":")
for k in (5, 8, 13, 21, 34):
    ax.axvline(k, color="C2", lw=0.5, alpha=0.4)
ax.set_yticks([0, 2, 2.4, 4.4, 4.8, 6.8])
ax.set_yticklabels(["0", "2", "0", "2", "0", "2"])
ax.set_xlabel("whole turns k around a centre of level 2 (thin lines: Fibonacci numbers)")
ax.set_ylabel(r"$|z_3(k) - z_3(0)|\,/\,|z_2|^p$   (three scales, stacked)")
ax.set_title("A loop around a centre: after how many turns is $z_3$ back?")
ax.legend(fontsize=8, loc="center right")
ax = axes[0, 1]
for row, style in zip(loops, ("o-", "s-", "^-", "x:", "+:", "d-", "o--", "s--")):
    ax.semilogy(range(1, N_LOOP + 1), np.maximum(row["relative_change"], 1e-17), style, ms=5, lw=1,
                label=row["loop"].split(",")[0][:44])
ax.axhline(1e-17, color="k", lw=0.5)
ax.text(1.0, 2e-17, "exactly zero", fontsize=7)
ax.set_xlabel("level n")
ax.set_ylabel(r"$|z_n(\mathrm{end}) / z_n(\mathrm{start}) - 1|$ after one turn")
ax.set_title("What one turn changes, level by level")
ax.legend(fontsize=6.5, loc="center right", framealpha=0.9)
for ax, label, base in ((axes[1, 0], "5/2", 2), (axes[1, 1], "7/3", 3)):
    turns = stairs[label]["turns"]
    for n in range(2, turns.shape[1]):
        ax.step(RADII, turns[:, n] * (1.0 + 0.03 * (n - 3)), where="mid", lw=1.3, label="$z_%d$" % (n + 1))
    ax.set_xscale("log")
    ax.set_yscale("log", base=base)
    ax.axvline(1.0, color="k", lw=0.6, ls=":")
    ax.set_xlabel("radius $|c|$ of the circle")
    ax.set_ylabel("turns until $z_n$ is back")
    ax.set_title("$p = %s$: between zero and infinity" % label)
    ax.legend(fontsize=8)
fig.tight_layout()
sl.save_fig(fig, "E2_monodromy")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the table and the figure:
#
# - **P5 holds, with exact integers.** For $p = 5/2$ on $\lvert c\rvert = 0.2$ every $z_n$ is back after 2 turns, having wound twice around zero. On $\lvert c\rvert = 10$, $z_n$ needs 2, 4, 8, 16, 32, 64 turns for $n = 2 \dots 7$ and winds 5, 25, 125, 625, 3125, 15625 times. For $7/3$: 3 turns on the small circle, and 3, 9, 27, 81 turns with windings 7, 49, 343, 2401 on the large one. At level 2 the difference per two turns is $5 - 2 = 3$, the three zeros of $z_2$ per $4\pi$.
# - **Integer $p$:** one turn on both circles. The winding still differs (1 on the small circle, $p^{\,n-1}$ on the large one), but it is multiplied by an integer and so it does not matter.
# - **$\varphi$:** never back within 144 turns. The closest returns are at 144, 89, 55 and 34 turns.
# - **In between, the count changes only where the circle passes over a centre.** That is the argument principle: the winding of $z_n$ along the closed walk is an integer, and it can change only when a zero of $z_n$ crosses the walk. For $5/2$ nearly everything happens at $\lvert c\rvert = 1$, the radius of the level-2 centres. For $7/3$ and $5/3$ the count goes up and down many times between 0.6 and 2.6.
# - This was not predicted. Claim C6 gives the period $2\pi b^{\,n-1}$ without restriction. Followed along a circle, it holds on large circles. Near zero every level has the period $2\pi b$: for $\lvert c\rvert < 0.92$ with $5/2$ (six levels) and for $\lvert c\rvert < 0.63$ with $7/3$ (five levels).
# - Top left panel: the change of $z_3$ after $k$ whole turns around a centre, in units of $\lvert z_2\rvert^{p}$. It is $\lvert e^{2\pi i p k} - 1\rvert$: 2, 0, 2, 0 for $5/2$; 1.73, 1.73, 0 for $7/3$; never 0 for $\varphi$, with the dips at Fibonacci numbers.
#
# ### Results 7: moving the cut
#
# Take the disc of radius 0.12 around the level-2 centre $\gamma = 2\pi i/3$ of $p = 2.5$. No other centre of the lift up to level 7 lies in it. Start from the z-anchored lift at one point of the rim and continue: along the rim to a chosen direction, inward along that direction, and then once around every ring. The result is one branch on the disc, slit along the chosen direction. The top row shows it for three directions. The bottom row shows the two pointwise rules on the same disc, and the same construction on a disc almost four times as wide.

# %%
def slit_disc(centre, radius, slit, p, n_levels, base_angle=0.3, n_ring=200, n_ang=720):
    """A branch on the disc |gamma - centre| < radius, slit along the ray at angle `slit`.

    The branch is the z-anchored lift at the base point centre + radius e^(i base_angle). It is continued
    along the rim to the slit, down the slit, and then once around each of n_ring circles.
    Returns (w, ok, radii, slit): w[ring, k, level] at the angle slit + 2 pi k / n_ang, k = 0 .. n_ang.
    """
    while slit < base_angle:
        slit += TWO_PI
    rim = centre + radius * np.exp(1j * np.linspace(base_angle, slit, int(200 * (slit - base_angle)) + 2))
    w_rim, info_rim = sl.continue_along_path(rim, p, n_levels)
    radii = radius * np.arange(n_ring, 0, -1) / n_ring
    spoke = centre + radii * cmath.exp(1j * slit)
    w_spoke, info_spoke = sl.continue_along_path(spoke, p, n_levels, w0=w_rim[-1])
    out = np.empty((n_ring, n_ang + 1, n_levels), dtype=np.complex128)
    ok = bool(info_rim["ok"].all() and info_spoke["ok"].all())
    for k in range(n_ring):
        ring = centre + radii[k] * np.exp(1j * (slit + TWO_PI * np.arange(n_ang + 1) / n_ang))
        ring[0] = spoke[k]
        out[k], info = sl.continue_along_path(ring, p, n_levels, w0=w_spoke[k])
        ok = ok and bool(info["ok"].all())
    return out, ok, radii, slit


def disc_picture(field, radii, slit, radius, nx=420):
    """Resample a (ring, angle) field to a square picture of the disc (NaN outside)."""
    x = (np.arange(nx) + 0.5) / nx * 2 * radius - radius
    dx, dy = np.meshgrid(x, x)
    r = np.hypot(dx, dy)
    n_ring, n_ang1 = field.shape
    kr = np.clip(np.rint(n_ring - r / radius * n_ring).astype(int), 0, n_ring - 1)
    ka = np.clip(np.rint(((np.arctan2(dy, dx) - slit) % TWO_PI) / TWO_PI * (n_ang1 - 1)).astype(int), 0, n_ang1 - 1)
    return np.where(r <= radius, field[kr, ka], np.nan)


def smooth_count(w, p):
    """Smooth escape count of a continued orbit w[..., level]."""
    esc = w.real > sl.ESCAPE_RHO
    first = np.argmax(esc, axis=-1)
    rho = np.take_along_axis(w.real, first[..., None], axis=-1)[..., 0]
    with np.errstate(all="ignore"):
        mu = (first + 1) - np.log(rho / sl.ESCAPE_RHO) / math.log(p)
    return np.where(esc.any(axis=-1), mu, np.nan)


CENTRE2 = 2j * math.pi / 3                      # the level-2 centre c = exp(2 pi i / 3) of p = 2.5
R_DISC, SHOW = 0.12, 8
t0 = time.time()
fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.3))
ext = (-R_DISC, R_DISC, CENTRE2.imag - R_DISC, CENTRE2.imag + R_DISC)
moved = []
for ax, slit_deg in zip(axes[0], (180.0, 90.0, -30.0)):
    w, ok, radii, slit = slit_disc(CENTRE2, R_DISC, math.radians(slit_deg), P, 30)
    ax.imshow(phase_rgb(disc_picture(w[:, :, SHOW - 1].real, radii, slit, R_DISC),
                        disc_picture(w[:, :, SHOW - 1].imag, radii, slit, R_DISC)), origin="lower", extent=ext)
    ax.plot([0, R_DISC * math.cos(slit)], [CENTRE2.imag, CENTRE2.imag + R_DISC * math.sin(slit)], "w:", lw=1.0)
    ax.set_title("continued branch, slit at %.0f°: phase of $z_%d$" % (slit_deg, SHOW))
    seam = w[:, -1, :] - w[:, 0, :]                       # across the slit, ring by ring
    z2 = np.abs(np.exp(w[:, 0, 1]))
    measured = np.abs(np.exp(w[:, -1, 2]) - np.exp(w[:, 0, 2]))
    predicted = abs(cmath.exp(2j * math.pi * P) - 1.0) * z2 ** P
    mu = smooth_count(w, P)
    with np.errstate(over="ignore"):
        rel8 = np.abs(np.expm1(seam[:, SHOW - 1]))
    inner = slice(150, 199)
    moved.append({"slit_deg": slit_deg, "ok": ok, "radii": [float(radii[k]) for k in (0, 50, 100, 150, 190)],
                  "dz3_measured": [float(measured[k]) for k in (0, 50, 100, 150, 190)],
                  "dz3_over_predicted_min": float((measured / predicted).min()),
                  "dz3_over_predicted_max": float((measured / predicted).max()),
                  "dz3_slope_inner": float(np.polyfit(np.log(radii[inner]), np.log(measured[inner]), 1)[0]),
                  "rel_change_z8": [float(rel8[k]) for k in (0, 50, 100, 150, 190)],
                  "jump_of_mu": [float(abs(mu[k, -1] - mu[k, 0])) for k in (0, 50, 100, 150, 190)],
                  "jump_of_mu_max": float(np.nanmax(np.abs(mu[:, -1] - mu[:, 0]))),
                  "mu_range": [float(np.nanmin(mu)), float(np.nanmax(mu))], "escaped_share": float(np.isfinite(mu).mean())})
# the two pointwise rules on the same disc
x = (np.arange(420) + 0.5) / 420 * 2 * R_DISC - R_DISC
disc = CENTRE2 + x[None, :] + 1j * x[:, None]
outside = np.abs(disc - CENTRE2) > R_DISC
w_point, _ = sl.lift_orbit_np(disc, P, SHOW)
z_point, _ = sl.principal_orbit_d_np(np.exp(disc), P, SHOW)
for ax, la, ar, title in ((axes[1, 0], w_point[SHOW - 1].real, w_point[SHOW - 1].imag, "pointwise z-anchored lift"),
                          (axes[1, 1], np.log(np.abs(z_point[SHOW - 1])), np.angle(z_point[SHOW - 1]), "principal rule")):
    ax.imshow(phase_rgb(np.where(outside, np.nan, la), np.where(outside, np.nan, ar)), origin="lower", extent=ext)
    ax.set_title("%s: phase of $z_%d$" % (title, SHOW))
for ax in list(axes[0]) + [axes[1, 0], axes[1, 1]]:
    ax.plot([0.0], [CENTRE2.imag], "wo", mec="k", ms=5)
    ax.set_xlabel(r"Re $\gamma$")
    ax.set_ylabel(r"Im $\gamma$")
# the same construction on a disc almost four times as wide: other centres come inside
R_WIDE = 0.45
w, ok_wide, radii, slit = slit_disc(CENTRE2, R_WIDE, math.pi, P, 24)
mu_wide = smooth_count(w, P)
rgb = sl.palette(disc_picture(mu_wide, radii, slit, R_WIDE), period=6)
xw = (np.arange(420) + 0.5) / 420 * 2 * R_WIDE - R_WIDE
rgb[np.hypot(*np.meshgrid(xw, xw)) > R_WIDE] = 0.5
axes[1, 2].imshow(rgb, origin="lower", extent=(-R_WIDE, R_WIDE, CENTRE2.imag - R_WIDE, CENTRE2.imag + R_WIDE))
inside = SETS["A_lift"]["res"]["centres"]
for level in range(3, 8):
    cs = inside[level][np.abs(inside[level] - CENTRE2) < R_WIDE]
    axes[1, 2].plot(cs.real, cs.imag, "o", ms=3, mfc="none", mec="w", mew=0.6, ls="none")
axes[1, 2].plot([0.0], [CENTRE2.imag], "wo", mec="k", ms=5)
axes[1, 2].add_patch(plt.Circle((0.0, CENTRE2.imag), R_DISC, fill=False, ec="w", lw=0.8, ls=":"))
axes[1, 2].set_title("radius %.2f, slit at 180°: escape count of the continued branch" % R_WIDE)
axes[1, 2].set_xlabel(r"Re $\gamma$")
fig.tight_layout()
show_as_jpeg(fig, "E2_moved_cut")

print("the seam of the continued branch, ring by ring (disc of radius %.2f around the level-2 centre, %.0f s)" % (R_DISC, time.time() - t0))
for row in moved:
    print("  slit at %4.0f deg, all rings resolved: %s" % (row["slit_deg"], row["ok"]))
    print("      radius                   %s" % "  ".join("%9.4f" % v for v in row["radii"]))
    print("      |dz_3| across the seam   %s   = |1 - e^(2 pi i p)| |z_2|^p times %.9f .. %.9f; slope near the centre %.3f"
          % ("  ".join("%9.2e" % v for v in row["dz3_measured"]), row["dz3_over_predicted_min"],
             row["dz3_over_predicted_max"], row["dz3_slope_inner"]))
    print("      |dz_8 / z_8|             %s" % "  ".join("%9.2e" % v for v in row["rel_change_z8"]))
    print("      jump of the escape count %s   largest on any ring %.3f (count between %.2f and %.2f on the disc)"
          % ("  ".join("%9.2e" % v for v in row["jump_of_mu"]), row["jump_of_mu_max"], row["mu_range"][0], row["mu_range"][1]))
# the pointwise lift on a circle of radius 0.06 around the centre: its seams, and the sheet of w_3 between them
ring = sl.circle_path(CENTRE2, 0.06, 7201, start=0.3)
pos, lvl = lift_seams(ring, P, SHOW)
w3 = sl.lift_orbit_np(ring, P, 3)[0][2]
sheet3 = np.rint((w3 - ring).imag / TWO_PI).astype(int)
order = np.argsort((np.degrees(0.3 + TWO_PI * pos / 7200.0)) % 360)
pointwise = {"seams": int(pos.size),
             "angles_deg": [float(np.degrees(0.3 + TWO_PI * pos[k] / 7200.0) % 360) for k in order],
             "levels": [int(lvl[k]) for k in order],
             "sheet_of_w3": [int(v) for v in sheet3[np.concatenate([[0], np.nonzero(np.diff(sheet3))[0] + 1])]]}
print("pointwise lift on a circle of radius 0.06 around the centre, levels up to %d: %d seams, at %s"
      % (SHOW, pointwise["seams"], ", ".join("%.0f deg (level %d)" % v for v in zip(pointwise["angles_deg"], pointwise["levels"]))))
print("  w_3 - gamma is 2 pi i k with k = %s in the sectors between the seams of levels 2 and 3 (going round from 17 deg)"
      % pointwise["sheet_of_w3"])
wide = {"radius": R_WIDE, "ok": ok_wide, "escaped_share": float(np.isfinite(mu_wide).mean()),
        "lift_centres_inside": int(sum((np.abs(inside[level] - CENTRE2) < R_WIDE).sum() for level in range(3, 8)))}
print("wide disc: all rings resolved: %s; %d centres of the lift (levels 3 to 7) lie inside it"
      % (wide["ok"], wide["lift_centres_inside"]))

# %% [markdown]
# Reading the figure and the numbers:
#
# - **The seam moves with the slit and ends at the centre.** In the top row the three pictures agree except between the slit directions, and each has one line of mismatch, along the dotted line, from the rim to the centre.
# - **P7 holds.** Across the seam $\lvert\Delta z_3\rvert = \lvert 1 - e^{2\pi i p}\rvert\,\lvert z_2\rvert^{p}$ to $3 \times 10^{-8}$ on all 200 rings and for all three directions. It falls like $r^{2.46}$ to $r^{2.54}$ near the centre, where the prediction is $r^{2.5}$.
# - **The seam fades towards the centre and does not vanish.** The relative change of $z_8$ is 19 % to 53 % at the rim and 0.4 % at a twentieth of the radius. The jump of the escape count is at most 0.092 on any ring, below the 0.25 that the cut metric counts.
# - **Bottom left, the pointwise lift.** Five seams meet at the centre (levels 2, 3, 3, 5 and 7) and divide the disc into sectors with different pictures. Between the seams of levels 2 and 3, $w_3 = \gamma + 2\pi i k$ with $k = 2, 3, 1, 2$ in turn. Where $k$ is odd, $pk$ is not an integer and the orbit continues as that of another sheet. These are the sectors of Results 3.
# - **Bottom middle, the principal rule.** One of the many possible branches, with its seams where the rule puts them.
# - **Bottom right, the wide disc.** 60 further centres of the lift lie inside. The picture has an arc behind each centre it meets, from the centre round to the slit: rings just inside and just outside a centre pass it on different sides. Moving the slit moves the arcs. Every centre contributes one.
#
# ### Results 8: how many centres, and how close to the boundary

# %%
# P6: how many centres, and how close to the boundary?
growth = {}
print("centres by level, and the ratio from one level to the next")
for name in ("A_principal", "A_lift", "phi_principal", "C_lift"):
    s = SETS[name]
    cnt = counts(s["res"])[1:s["agree_to"]]
    ratios = [cnt[k + 1] / cnt[k] for k in range(len(cnt) - 1) if cnt[k] > 0]
    growth[name] = {"p": s["p"], "levels": list(range(2, s["agree_to"] + 1)), "counts": cnt,
                    "mean_ratio_last_three": float(np.exp(np.mean(np.log(ratios[-3:])))) if len(ratios) >= 3 else None}
    print("  %-14s p = %.4f  levels 2 .. %d: %s  mean ratio of the last three steps %.2f"
          % (name, s["p"], s["agree_to"], cnt, growth[name]["mean_ratio_last_three"]))
mandel = control[1]["new_per_level"][1:]
print("  control p = 2:                levels 2 .. 8: %s  mean ratio of the last three steps %.2f"
      % (mandel, math.exp(np.mean(np.log([mandel[k + 1] / mandel[k] for k in range(3, 6)])))))

accumulation = {}
print("\ndistance from the boundary pixels of the principal-branch picture (1200 px) to the nearest centre of level <= n")
for scene, data in (("A", boundary_a), ("B", boundary_b)):
    grid, extent, n_esc = data[0], data[1], data[2]
    inside = n_esc == 0
    edge = np.zeros_like(inside)
    edge[:, :-1] |= inside[:, :-1] & ~inside[:, 1:]
    edge[:, 1:] |= inside[:, 1:] & ~inside[:, :-1]
    edge[:-1, :] |= inside[:-1, :] & ~inside[1:, :]
    edge[1:, :] |= inside[1:, :] & ~inside[:-1, :]
    pts = grid[edge]
    pixel = (extent[1] - extent[0]) / grid.shape[1]
    rows = []
    acc = np.empty(0, dtype=np.complex128)
    print("  scene %s: %d boundary pixels, pixel size %.5f" % (scene, pts.size, pixel))
    for level in range(2, 9 if scene == "B" else 8):
        # centres of the whole scene-A window (scene B lies inside it); level 8 is known in scene B only
        more = SETS["A_principal"]["res"]["centres"][level] if level <= 7 else SETS["B_principal"]["res"]["centres"][level]
        acc = np.concatenate([acc, more])
        d = cKDTree(np.column_stack([acc.real, acc.imag])).query(np.column_stack([pts.real, pts.imag]))[0]
        rows.append({"level": level, "centres": int(acc.size), "median": float(np.median(d)),
                     "p90": float(np.percentile(d, 90)), "max": float(d.max())})
        print("      n = %d: %4d centres, median %.4f (%5.1f px), 90th percentile %.4f, largest %.4f"
              % (level, acc.size, np.median(d), np.median(d) / pixel, np.percentile(d, 90), d.max()))
    accumulation[scene] = rows

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))
ax = axes[0]
for name, marker in (("A_principal", "o-"), ("A_lift", "s-"), ("C_lift", "^-"), ("phi_principal", "v-")):
    g = growth[name]
    shown = [(lv, c) for lv, c in zip(g["levels"], g["counts"]) if c > 0]
    ax.semilogy([v[0] for v in shown], [v[1] for v in shown], marker, ms=5, lw=1,
                label="%s ($p$ = %.3f)" % (name.replace("_", ", "), g["p"]))
ax.semilogy(range(2, 9), mandel, "k.--", lw=0.8, label="$p$ = 2, exact periods")
lv = np.arange(2, 9)
ax.semilogy(lv, 2.5 ** (lv - 1.0), color="0.6", lw=0.8)
ax.semilogy(lv, 4 * sl.PHI ** (lv - 1.0), color="0.6", lw=0.8, ls=":")
ax.text(6.3, 2.5 ** 5.3 * 0.45, "$2.5^{n-1}$", fontsize=8, color="0.4")
ax.text(6.0, 4 * sl.PHI ** 5.0 * 0.5, r"$4\varphi^{n-1}$", fontsize=8, color="0.4")
ax.set_xlabel("level n")
ax.set_ylabel("centres of level n in the window")
ax.set_title("How many centres")
ax.legend(fontsize=6.5)
ax = axes[1]
for scene, colour in (("A", "C0"), ("B", "C3")):
    rows = accumulation[scene]
    ax.semilogy([r["level"] for r in rows], [r["median"] for r in rows], "o-", color=colour, ms=5, lw=1,
                label="scene %s, median" % scene)
    ax.semilogy([r["level"] for r in rows], [r["p90"] for r in rows], "s:", color=colour, ms=4, lw=1,
                label="scene %s, 90th percentile" % scene)
ax.set_xlabel("centres of level up to n")
ax.set_ylabel("distance boundary pixel to nearest centre")
ax.set_title("How close to the boundary")
ax.legend(fontsize=7)
ax = axes[2]
ax.semilogy([r["level"] for r in centre_rows], [r["disc_radius_median"] for r in centre_rows], "o-", ms=5, lw=1,
            label="median")
ax.semilogy([r["level"] for r in centre_rows], [r["disc_radius_min"] for r in centre_rows], "s:", ms=4, lw=1,
            label="smallest")
ax.axhline(h_a, color="k", lw=0.6, ls="--")
ax.text(2.1, h_a * 1.3, "one pixel at 1200 px", fontsize=7)
ax.set_xlabel("level n")
ax.set_ylabel("radius of the bounded disc around a centre")
ax.set_title("How small the components get (scene A)")
ax.legend(fontsize=7)
fig.tight_layout()
sl.save_fig(fig, "E2_density")
display(fig)
plt.close(fig)

# %%
# Hand-over files.
from PIL import Image


def as_pairs(points):
    return [[float(v.real), float(v.imag)] for v in points]


WINDOWS = {"A_principal": {"centre": [0.0, 0.0], "width": 4.0}, "B_principal": {"scene": "B"},
           "phi_principal": {"centre": [0.0, 0.0], "width": 4.0},
           "A_lift": {"re": [-1.5, 1.1], "im": [-math.pi, math.pi]}, "B_lift": {"re": [-0.20, 0.38], "im": [1.42, 2.06]},
           "C_lift": {"scene": "C"}}
centre_sets = []
for name, s in SETS.items():
    centre_sets.append({
        "id": name, "p": s["p"], "rule": s["rule"], "coordinate": "c" if s["rule"] == "principal" else "gamma",
        "window": WINDOWS[name], "note": s["note"], "grid_px": list(s["nx"]), "complete_to_level": s["agree_to"],
        "centres": {str(level): as_pairs(s["res"]["centres"][level]) for level in range(2, s["agree_to"] + 1)}})
sl.save_result("E2_centres", {
    "session": "E2", "date": "2026-12-18",
    "about": "Centres = zeros of z_n under a branch rule, listed at their lowest level as [re, im]. "
             "rule 'principal': coordinate c, the ordinary iteration. rule 'lift': coordinate gamma = log c, "
             "the pointwise z-anchored lift. Each set was found on two grids; levels above complete_to_level differed "
             "between them and are left out. c = 0 is a zero of every z_n under the principal rule and is not listed.",
    "sets": centre_sets})

grid, extent = sl.scene_grid("C", 600)
wc, _ = sl.lift_orbit_np(grid, sl.PHI, 6)
thumb = (255 * np.transpose(phase_rgb(wc[5].real, wc[5].imag), (1, 0, 2))[::-1]).astype(np.uint8)
Image.fromarray(thumb).resize((600, 160), Image.LANCZOS).save(str(sl.FIG / "E2_cand_phase_unrolled.png"))
sl.add_candidate("E2_phase_unrolled", "E2",
                 {"map": "power", "p": "phi", "view": "gamma (unrolled, shown on its side)", "re": [-2.5, 1.5],
                  "im": ["-pi", "7pi"], "branch": "z-anchored lift, pointwise", "colouring": "phase portrait of z_6"},
                 "results/fig/E2_cand_phase_unrolled.png",
                 "Phase portrait of z_6 for p = phi over four sheets: every centre is a point where all hues meet, "
                 "the seams of the lift run from each centre to Re gamma = -infinity, and no two sheets are alike.")

sl.save_result("E2", {
    "session": "E2", "date": "2026-12-18",
    "finder": {"control_integer_p": control, "grid_minima_only": minima_rows, "grid_minima_gap_level_7": minima_gap,
               "sets": {name: {"p": s["p"], "rule": s["rule"], "grid_px": list(s["nx"]), "complete_to_level": s["agree_to"],
                               "centres_by_level_from_2": counts(s["res"])[1:], "seeds": s["seeds"],
                               "converged_seeds": s["converged"]} for name, s in SETS.items()}},
    "p1_level_two_exact": p1, "centres_scene_A": centre_rows, "rules_in_common": common_rows,
    "seams_on_circles": seam_rows,
    "phi_per_sheet": per_sheet, "lift_centre_neighbourhoods": lift_rows,
    "continuation": {"validation": validation, "stops_by_itself": stop, "dw_far_outside": naive},
    "loops_one_turn": loops, "orders": orders, "circles": circles, "phi_circles": phi_rows,
    "staircases": {label: {"radii": [float(r) for r, _ in s["changes"]], "turns": [t for _, t in s["changes"]],
                           "all_resolved": s["ok"]} for label, s in stairs.items()},
    "moved_cut": {"centre": CENTRE2, "radius": R_DISC, "level_shown": SHOW, "slits": moved, "wide_disc": wide,
                  "pointwise_lift_around_centre": pointwise},
    "growth": growth, "accumulation": accumulation, "centres_on_loci": locus_rows,
})
print("wrote results/E2.json, results/E2_centres.json (%d sets) and one gallery candidate" % len(centre_sets))

# %% [markdown]
# Reading the last tables:
#
# - **Number.** From one level to the next the number of centres grows by a factor of about 2.8 (principal rule) and 2.7 (lift) for $p = 2.5$, and 1.7 for $\varphi$, over the last three levels. That is close to $p$, a little above it. The control $p = 2$ gives 2.00.
# - **Distance to the boundary.** In scene A the median distance from a boundary pixel to the nearest centre of level $\le n$ falls from 0.56 at $n = 2$ to 0.048 at $n = 7$, about a factor 0.6 per level. The 90th percentile falls from 1.10 to 0.13. The largest distance falls slowly, from 1.24 to 0.25. In the zoom B the median falls from 0.25 to 0.049 at $n = 8$, which is still 117 pixels of that picture.
#
# **Verdict: C4, the part tested here, is confirmed. The objection in the chat is right.**
#
# - *Centres are branch points with non-trivial monodromy.* Confirmed. One turn around a centre of level $m$ changes $z_{m+1}$ by exactly $(e^{2\pi i p} - 1)\, z_m^{\,p}$ (measured to $2 \times 10^{-13}$) and every later level with it. A loop with no centre inside changes nothing, bit for bit. For integer $p$ the same loop changes nothing in $z$. The order is $b$ for $p = a/b$ and infinite for $\varphi$.
# - *The cuts end there.* Confirmed for the principal rule: a cut of its own level leaves each of the 498 centres of scene A.
# - *Cuts can be moved but not removed.* Confirmed. Since $z_N$ comes back changed, no branch is continuous on a ring around a centre. Where the seam goes is free; that it reaches the centre is not. Its jump is fixed too: $\lvert 1 - e^{2\pi i p}\rvert\,\lvert z_m\rvert^{p}$ at level $m + 1$.
# - *They accumulate on the boundary.* Supported, not established. Up to level 7 the typical distance shrinks by 0.6 per level. At that depth the centres are still 14 pixels from the typical boundary pixel at 1200 px, and the largest gap closes slowly.
# - *Continuation along rays from infinity turns the cuts into radial slits behind each centre.* Not tested here; it belongs to E4. The ring construction of Results 7 shows the same thing in its own geometry: an arc behind every centre.
#
# The seven sharper predictions:
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | Level-2 centres at $\gamma = i\pi(2j+1)/(p-1)$ | Confirmed to $2 \times 10^{-15}$ |
# | P2 | $\Delta w_m = 2\pi i$ and $\Delta z_{m+1} = (e^{2\pi i p} - 1)\, e^{p w_m}$; integer $p$ unchanged | Confirmed to $2 \times 10^{-13}$; integer $p$ returns to $2 \times 10^{-14}$ |
# | P3 | $b$ turns undo it; never for $\varphi$ | Confirmed: 2 and 3 turns; $\varphi$ closest at Fibonacci numbers of turns |
# | P4 | No centre inside: no change | Confirmed, exactly zero |
# | P5 | $b$ turns around zero, $b^{\,n-1}$ around infinity, winding $a^{\,n-1}$ | Confirmed with exact integers up to $n = 7$. Not predicted: for $5/2$ the change happens almost entirely at $\lvert c\rvert = 1$ |
# | P6 | About $p^{\,n-1}$ centres per level; distance to the boundary shrinks geometrically | Partly. The growth factor is near $p$ (2.7 to 2.8 for 2.5, 1.7 for $\varphi$). The median distance shrinks by 0.6 per level, the largest distance hardly |
# | P7 | The seam ends at the centre; jump $\lvert 1 - e^{2\pi i p}\rvert\,\lvert z_m\rvert^{p}$ | Confirmed to $3 \times 10^{-8}$ on 200 rings, three slit directions |
#
# **Refuted and abandoned along the way.**
#
# - *"Keep every $w_j$ nearest its previous value"*, the wording of the plan. Correct in exact arithmetic and impossible to run: at 40 levels it needs steps below $10^{-15}$ far outside the set. Replaced by keeping $L_n = w_{n+1} - p\,w_n$ continuous.
# - *Newton from grid minima*, the seeding of the plan: misses 46 of 317 zeros at level 7.
# - *"The centres" as one set.* They depend on the rule. The principal rule and the lift share the level-2 centres and one mirror pair per level, nothing else.
# - *A centre is the centre of a component.* True under the principal rule (498 of 498). False under the lift: the neighbourhood of 406 of 444 centres escapes.
# - *The escape count as the picture of a moved cut.* On a disc with one centre the jump of the count is at most 0.09 and the seam cannot be seen. The phase of $z_8$ shows it.
# - *The window of scene B for its own statistics.* Centres just outside the window were missing from the nearest-centre distances. The scene A set, which contains the window, is used for both scenes.
# - *A gradual change from the count at zero to the count at infinity.* For $b = 2$ centres off the symmetry lines come in mirror pairs and cancel, so the change sits at $\lvert c\rvert = 1$.
#
# **Carried forward.**
#
# - **`sl.continue_along_path(gammas, p, N, w0=None)` is the ground truth for E3 to E5.** It returns the branch at every sample and `info`: `ok` (trust nothing after the first `False`), `substeps`, `dw` and `itin`. `itin` is the sheet of each $L_n$ relative to the pointwise z-anchored rule: where it is all zeros, the lift *is* the continuation. `sl.continue_along_path_mp` is the same in `mpmath`. `sl.lift_init(gamma, p, N, rule)` gives a start state for either rule.
# - **`results/E2_centres.json`** holds six sets: the principal rule on scenes A and B and for $\varphi$, the lift on the principal strip, on a rectangle covering scene B, and on scene C. Each lists centres by level, complete to the level stated in the file. `sl.find_centres(grid, p, n_max, rule)` makes more.
# - **For E3.** Up to level 8 the lift has no seam on the circles $\lvert c\rvert = 2, 3, 10$, against 60, 60 and 22 for the principal rule; it has 8 on $\lvert c\rvert = 1.45$ and 28 on $\lvert c\rvert = 1.2$. Near the set its seams run between centres. Its centres mostly lie in the escaping region, with several seams meeting at each. Expect sectors there.
# - **For E3 and E4: the metric can miss a seam.** A continued branch has a jump of at most 0.09 in the escape count near a centre, below the threshold of 0.25. Zero cut edges will not prove that there is no seam. Test $\lvert\Delta z\rvert$ or the angle as well.
# - **For E4.** The cost of continuation is in `info["substeps"]`: 200 steps to come in from $\operatorname{Re}\gamma = 3$ to $-0.15$ at 40 levels, after which the next 0.01 is given up at 870 steps. A branch continued over a region gets one seam behind every centre it contains.
# - **For E6.** Followed along a circle, the vertical period is $2\pi b^{\,n-1}$ on large circles and $2\pi b$ at every level near zero, and it changes wherever the circle passes a centre (for $5/2$ almost only at $\lvert c\rvert = 1$). The pointwise lift is not the continuation along a circle, so its period must be measured separately. For $\varphi$ the closest returns are at Fibonacci numbers of turns, which is the mechanism behind the Fibonacci-sheet claim.
# - **For E9.** A phase portrait of $z_n$ shows every centre and every seam of a rule at once. One gallery candidate is recorded (`E2_phase_unrolled`).
# - **For F1.** "Branch consistency" cannot mean a picture without seams. It can mean a rule for where they go and how large their jump is.
