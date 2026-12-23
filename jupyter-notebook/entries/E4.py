# %% [markdown]
# ## E4 — Neighbour continuation (Rychveldir's proposal)
#
# **Question.** In screenshot 0.1 Rychveldir proposes to get branch consistency by construction: *"force them to always use the same branch as the adjacent pixels, based on one reference pixel, so that cuts disappear"*, starting from a reference orbit and moving from one pixel to the next while *"keeping track of all adjacent branches at all iterations"*. He names two worries himself: *"in dense regions even that might not be feasible"*, and *"if iteration count jumps up, one would lack the necessary data"*, so that the reference would have to lie inside the fractal. Hence his suggestion: *"maybe do a DE first, then start inside and slowly move to higher distances"*. E3 showed what a rule applied pixel by pixel leaves behind: seam trees. Can propagation from pixel to pixel remove them, and is the feasibility worry justified?
#
# **Prediction** (claim C4, copied from the plan before running): seams move but do not vanish; from infinity they become radial slits behind centres; the cost explodes near the boundary.
#
# - *C4.* Zeros of $z_n(\gamma)$ ("centres") are true branch points with non-trivial monodromy, and they accumulate on the boundary. Cuts can be moved but not removed. Continuation along rays from infinity turns them into radial slits behind each centre.
#
# Five sharper predictions were written into the session plan before anything was computed, and a sixth during the session:
#
# 1. **P1, rays reproduce the lift at first.** A row of the unrolled plane marched from large $\operatorname{Re}\gamma$ carries the pointwise lift up to the first seam of the lift on that row, and a different branch after it.
# 2. **P2, slits.** One horizontal slit runs to the left from every centre of the *continued* branch, and it does not end. (Horizontal in $\gamma$ is radial in $c$.)
# 3. **P3, no tree is free of seams.** A way of propagating is a spanning tree over the pixels. An edge that is not in the tree closes a loop with it, and it is a seam exactly when that loop has non-trivial monodromy (E2). So the seams form a forest that joins the centres, and their number is bounded below, whatever the tree.
# 4. **P4, cost.** The number of sub-steps an edge of length $h$ needs is about $h\,D / \text{tol}$ with $D = \max_n \lvert dL_n/d\gamma\rvert$, and it grows geometrically with the escape index: the cost explodes near the boundary.
# 5. **P5, missing data.** Going outwards from a deep pixel no data is missing, because the neighbour always has more levels. Going inwards the levels beyond the neighbour's escape have to be invented; the z-anchored formula is the right invention wherever $\lvert X_n\rvert$ is small.
# 6. **P6, written after the first row march and before any flood was run.** None of the four variants will have fewer seam edges or fewer cut edges than the lift.
#
# What was known when these were written: the continuation routine of E2 along a path, the seam trees and the seam-free radius of E3, and that a ray from infinity leaves the lift at its first seam (E3, Results 7). No branch had been propagated over a grid.
#
# Decisions taken on paper, because the plan left them open.
#
# - **A branch on a grid is an itinerary.** A branch of the orbit at $\gamma$ is fixed by one integer per level: the sheet of $L_n = w_{n+1} - p\,w_n$ relative to the principal logarithm of the pointwise rule. The array `itin[j, i, n]` holds these integers; all zeros is the lift of E3. This is the "track of all branches at all iterations" of the proposal, in 27 bytes per pixel.
# - **A variant is a tree plus a step rule.** Every way of propagating is an order of visit and one parent per pixel. The four variants of the plan are four trees: 1 a flood from a deep pixel outwards, 2 each row from its right neighbour, 3 a flood from the exterior inwards, 4 the tree of 2 with a budget. The step from parent to child is either the adaptive step of E2 (*sub-stepped*), or one evaluation that copies each sheet from the neighbour (*naive*, the literal proposal).
# - **Correction to the plan's variant 2**, already made in E2: the sheet is chosen for $L_n$, not for $w_n$. The literal rule on $w_n$ is run once below, as a dead end to be measured.
# - **Where the decisions are taken and where the picture is made.** The sheets are decided in float64, for the levels $w_1 \dots w_{28}$. A level whose phase is needed after $\lvert p\,\Theta\rvert$ has passed $e^{24}$ is not decided: the itinerary is cut there and the pointwise rule takes over. The picture is then rendered to 200 levels with the exact sheet index of E3 and the itinerary applied.
# - **A seam of a stored branch** is an edge on which the branch stored at one pixel, continued along the edge, is not the branch stored at the other. Its level is that of the first $w_m$ that differs, as in E3. A seam is counted only if it is **in use**: its level is below the escape index of at least one of the two pixels, so that it changes something one of them computes.
# - **The cut metric needs one function at two resolutions.** For a marched branch the 1200 px field is the 600 px branch continued from each pixel to the four fine pixels inside it, not a second march.
#
# **Method.**
#
# 1. Build the marcher and check it: against `continue_along_path`, against `mpmath`, against the exact renderer, and on integer $p$ in the c-plane, where every tree must give the classic picture.
# 2. Variant 2: rows from infinity on the seam-tree window of E3. Test P1 and P2.
# 3. The naive rule, and how much of its error is missing data (P5).
# 4. Variant 1: inside-out from a deep pixel, breadth first and distance estimate first.
# 5. Variant 3: fast marching from the exterior, with an order fixed beforehand and with a key of the branch itself.
# 6. Variant 4: the hybrid with a step budget. Then score every rule: cut metric, seam edges, cost.
# 7. What it costs (P4): steps per edge, the budget, the depth.
# 8. Scene A in the c-plane.

# %%
sl.show_source(sl._edge_step, sl.march_kernel)

# %% [markdown]
# `_edge_step` is the adaptive step of `sl.continue_along_path` (E2) for one edge: it halves the step until every $L_n$ moves by at most $2\,\text{tol}$ and $\lvert dL_n/d\gamma\rvert \cdot \lvert\text{step}\rvert \le \text{tol}$ at both ends, with $\text{tol} = 0.25$. `march_kernel` walks a tree: it rebuilds the parent's state from the parent's itinerary, steps to the child, and stores the child's itinerary. Around these:
#
# - `sl.march_branch(gamma, p, n_levels, order, parent, rule, budget)` is the wrapper, with the trees from `sl.tree_sweep`, `sl.tree_bfs` and `sl.tree_priority`. A seed takes the pointwise lift. Every other pixel is put on the sheet of $\gamma$ nearest its parent's, so a grid of the c-plane is carried around the origin correctly.
# - `sl.march_flood(gamma, p, n_levels, seeds, key)` is fast marching proper: each flooded pixel offers its branch to its neighbours, and the pixel whose offered branch has the smallest key (escape count, or minus the distance estimate) is flooded next.
# - `sl.branch_escape(gamma, p, itin, max_iter)` renders a branch: the exact kernel of E3 with the itinerary added to the sheet index.
# - `sl.branch_seam_levels` finds the seams of a stored branch and `sl.seams_in_use` drops those that no pixel uses; `sl.refine_branch` continues a branch to a finer grid; `sl.lift_difficulty` returns $D = \max_n\lvert dL_n/d\gamma\rvert$ and a distance estimate.
#
# ### Results 1: the marcher, and its checks
#
# The test scene is the seam-tree window of E3: $\operatorname{Re}\gamma \in [-0.75, 0.55]$, $\operatorname{Im}\gamma \in [1.35, 3.05]$, $p = 2.5$, 600 × 785 px. Its right column lies at $\lvert c\rvert = 1.73$, outside the radius $2^{1/(p-1)} = 1.587$ beyond which the lift has no seam, so the lift is the correct seed there. Unless a budget is named, an edge may take up to 16,384 steps, which resolves every edge of this window.

# %%
import mpmath as mp
from PIL import Image
from scipy import ndimage

P = 2.5
TWO_PI = 2.0 * math.pi
N_C = 28                                           # levels w_1 .. w_28 carried by the continuation (float64)
MAX_ITER = 200                                     # depth of every picture, as in scene A
FULL = 1 << 14                                     # steps allowed per edge: enough to resolve every edge of the test window
WINDOW = ((-0.75, 0.55), (1.35, 3.05))             # the seam-tree window of section 7.1
BROWN = (0.35, 0.18, 0.05)
LEVEL_COLOURS = {2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0),
                 6: (0.3, 0.9, 1.0), 7: (1.0, 1.0, 1.0)}
E4 = {"session": "E4", "date": "2026-12-18", "levels": N_C, "max_iter": MAX_ITER, "full_budget": FULL,
      "window": {"re": list(WINDOW[0]), "im": list(WINDOW[1]), "p": P}}       # everything that goes to results/E4.json


def window_grid(nx):
    """The test window at nx pixels across: 600 x 785, and exact multiples of it."""
    return sl.grid_gamma(WINDOW[0], WINDOW[1], nx, 785 * nx // 600)


def classes(res):
    """0 bounded, 1 radial escape, 2 winding, read from B = w_n / p^(n-1) at the last level (E3: B separates the three).

    For the pointwise lift this is sl.lift_classify. On a continued branch an orbit can keep a bounded angle
    outside the band, so the band test of lift_classify does not apply: winding means B != 0 here.
    """
    return np.where(res["n"] > 0, 1, np.where(np.abs(res["b"]) > 1e-6, 2, 0)).astype(np.uint8)


def picture(res):
    """Smooth escape count; winding pixels brown, bounded pixels black."""
    img = sl.palette(res["mu"])
    img[classes(res) == 2] = BROWN
    return img


def edge_values(field, mask_h, mask_v):
    """Absolute jumps of a field on the flagged 4-neighbour edges."""
    return np.concatenate([np.abs(np.diff(field, axis=1))[mask_h], np.abs(np.diff(field, axis=0))[mask_v]])


def seam_pixels(se, lo=1):
    """Pixels that touch a seam edge of level lo or more."""
    return sl.edge_pixels(se["lvl_h"] >= lo, se["lvl_v"] >= lo)


def level_map(se, shape):
    """Per pixel, the lowest level of a seam edge it touches (0 = none)."""
    out = np.full(shape, 99, dtype=np.int32)
    for lvl, sl_a, sl_b in ((se["lvl_h"], (slice(None), slice(None, -1)), (slice(None), slice(1, None))),
                            (se["lvl_v"], (slice(None, -1), slice(None)), (slice(1, None), slice(None)))):
        v = np.where(lvl > 0, lvl, 99)
        out[sl_a] = np.minimum(out[sl_a], v)
        out[sl_b] = np.minimum(out[sl_b], v)
    return np.where(out == 99, 0, out)


def seam_overlay(base, se, every=None):
    """A dimmed picture with the seams drawn by level (colours of entry E3; level 8 and deeper grey).

    every: the seams before sl.seams_in_use; those that are not in use are drawn dark blue.
    """
    lv = level_map(se, base.shape[:2])
    out = 0.4 * base
    if every is not None:
        out[(level_map(every, base.shape[:2]) > 0) & (lv == 0)] = (0.16, 0.24, 0.5)
    out[lv >= 8] = (0.6, 0.6, 0.6)
    for level, colour in LEVEL_COLOURS.items():
        out[lv == level] = colour
    out[lv == 1] = (1.0, 0.55, 0.0)
    return out


def seam_table(gamma, itin, n_trust, res, parent=None, metric=None, se=None):
    """Seam edges of a branch: in use, of all sheets carried, between escaping pixels, on tree edges, against the cut metric.

    Returns (table, seams in use, all seams). A seam is IN USE when its level is below the escape index of at least
    one of its two pixels (sl.seams_in_use): only then does it change something that a pixel computes.
    """
    if se is None:
        se = sl.branch_seam_levels(gamma, P, itin, n_trust, budget=FULL)
    n = res["n"]
    used = sl.seams_in_use(se, n)
    ext_h, ext_v = (n[:, :-1] > 0) & (n[:, 1:] > 0), (n[:-1, :] > 0) & (n[1:, :] > 0)
    sh, sv = used["lvl_h"] > 0, used["lvl_v"] > 0
    out = {"seam_edges": int(sh.sum() + sv.sum()), "seam_edges_horizontal": int(sh.sum()), "seam_edges_vertical": int(sv.sum()),
           "seam_edges_exterior": int((sh & ext_h).sum() + (sv & ext_v).sum()),
           "seam_edges_where_no_z_differs": int((sh & (used["zl_h"] == 0)).sum() + (sv & (used["zl_v"] == 0)).sum()),
           "seam_edges_of_all_sheets": int((se["lvl_h"] > 0).sum() + (se["lvl_v"] > 0).sum()),
           "edges_not_classified": int((se["lvl_h"] < 0).sum() + (se["lvl_v"] < 0).sum())}
    if parent is not None:
        th, tv = sl.tree_edges(gamma.shape, parent)
        out["seams_on_tree_edges"] = int(((se["lvl_h"] > 0) & th).sum() + ((se["lvl_v"] > 0) & tv).sum())
    if metric is not None:
        el_h, el_v = metric["elig_h"] & sh, metric["elig_v"] & sv
        jm = edge_values(res["mu"], el_h, el_v)
        out.update({"seam_edges_eligible": int(jm.size), "seam_edges_seen": int((jm > 0.25).sum()),
                    "seam_median_jump": float(np.median(jm)) if jm.size else float("nan"),
                    "cut_edges_on_a_seam": int((metric["cut_h"] & sh).sum() + (metric["cut_v"] & sv).sum())})
    return out, used, se


RUNS = {}                                          # every variant on the test window at 600 px


def finish(tag, m, t0, parent):
    """Render a marched branch with the exact sheet index, find its seams, and keep it under `tag`."""
    m["seconds"] = time.time() - t0
    m["parent"] = parent
    m["res"] = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER)
    m["seams"], m["se"], m["se_all"] = seam_table(m["gamma"], m["itin"], m["n_trust"], m["res"], parent=parent)
    st = np.bincount(m["status"].ravel(), minlength=6)
    m["row"] = {"variant": tag, "seconds": m["seconds"], "evaluations_per_pixel": float(m["evals"].mean()),
                "unresolved_steps": int(st[sl.MARCH_UNRESOLVED]), "reset_pixels": int(st[sl.MARCH_RESET]),
                "share_not_the_lift": float((m["itin"] != 0).any(axis=2).mean()), "escaped_share": float((m["res"]["n"] > 0).mean()),
                "largest_sheet_offset": int(np.abs(m["itin"]).max()), "least_trusted_levels": int(m["n_trust"].min())}
    m["row"].update(m["seams"])
    RUNS[tag] = m
    return m


def run_tree(tag, tree, rule="substep", budget=FULL, **kw):
    """One variant: a tree (order, parent) and a step rule."""
    t0 = time.time()
    m = sl.march_branch(G6, P, N_C, tree[0], tree[1], rule=rule, budget=budget, **kw)
    m["order"] = tree[0]
    return finish(tag, m, t0, tree[1])


def run_flood(tag, seeds, key, budget=FULL):
    """Fast marching with a key of the branch itself."""
    t0 = time.time()
    m = sl.march_flood(G6, P, N_C, seeds, key=key, budget=budget)
    return finish(tag, m, t0, m["parent"])


def report(tag):
    r = RUNS[tag]["row"]
    print("  %-34s %5.1f s  %5.2f eval/px  unresolved %5d  not the lift on %.4f  escaping %.4f  seam edges in use %6d (h %6d, v %6d), of all sheets %6d, on tree edges %4d"
          % (tag, r["seconds"], r["evaluations_per_pixel"], r["unresolved_steps"], r["share_not_the_lift"], r["escaped_share"],
             r["seam_edges"], r["seam_edges_horizontal"], r["seam_edges_vertical"], r["seam_edges_of_all_sheets"], r["seams_on_tree_edges"]))


G6, EXT = window_grid(600)
G12, _ = window_grid(1200)
NY, NX = G6.shape
H = (EXT[1] - EXT[0]) / NX                          # pixel size in gamma
ZERO6 = np.zeros(G6.shape + (N_C - 1,), dtype=np.int8)
LIFT6 = sl.lifted_escape(G6, P, MAX_ITER, backend="exact")
LIFT12 = sl.lifted_escape(G12, P, MAX_ITER, backend="exact", full=False)
RIGHT = np.arange(NY) * NX + NX - 1                 # the right column: Re gamma = 0.549, outside the seam-free radius
print("test window: %d x %d px, pixel %.5f, right column at |c| = %.3f (no seam of the lift outside %.3f)"
      % (NX, NY, H, math.exp(G6[0, -1].real), 2.0 ** (1.0 / (P - 1.0))))
checks = {}

# (a) An all-zero itinerary must be the lift of E3, field by field.
g3, _ = window_grid(300)
ref = sl.lifted_escape(g3, P, MAX_ITER, backend="exact")
got = sl.branch_escape(g3, P, np.zeros(g3.shape + (N_C - 1,), dtype=np.int8), MAX_ITER)
checks["zero_itinerary_is_the_lift"] = {k: bool(np.array_equal(ref[k], got[k], equal_nan=True)) for k in ("mu", "n", "nw", "nu", "rho", "t", "b")}
print("(a) zero itinerary against sl.lifted_escape(backend='exact'), %d pixels, %d levels: identical fields: %s"
      % (g3.size, MAX_ITER, ", ".join(k for k, v in checks["zero_itinerary_is_the_lift"].items() if v)))

# (b) A row of the grid, marched from the right, must be continue_along_path of E2 on that row.
g1, _ = window_grid(120)
tree1 = sl.tree_sweep(g1.shape, "left")
m1 = sl.march_branch(g1, P, 12, tree1[0], tree1[1], budget=10 ** 6)
same = steps_same = compared = 0
for j in range(g1.shape[0]):
    w, info = sl.continue_along_path(g1[j, ::-1], P, 12)
    ok = info["ok"][::-1]
    compared += int(ok.sum())
    same += int((info["itin"][::-1][ok] == m1["itin"][j][ok]).all(axis=1).sum())
    steps_same += int((info["substeps"][::-1][ok] == m1["substeps"][j][ok]).sum())
checks["rows_against_continue_along_path"] = {"pixels": int(g1.size), "compared": compared, "same_itinerary": same,
                                              "same_number_of_steps": steps_same, "levels": 12}
print("(b) row march against sl.continue_along_path, %d px, 12 levels: same itinerary on %d of %d pixels, same number of steps on %d"
      % (g1.size, same, compared, steps_same))

# (c) Float64 against mpmath (50 digits), 28 levels, on a stretch of a row on which the branch leaves the lift.
# The row march itself is variant 2 below: every row continued from the right column, every edge resolved.
TREES = {"rows": sl.tree_sweep(G6.shape, "left")}
probe = run_tree("2 rows from infinity", TREES["rows"])
moved = (probe["itin"] != 0).any(axis=2)
first_off = np.where(moved.any(axis=1), NX - 1 - np.argmax(moved[:, ::-1], axis=1), -1)     # per row: first pixel off the lift, from the right
stretch_cost = np.array([probe["substeps"][j, f - 20:f + 21].sum() if 300 < f < NX - 21 else 10 ** 9 for j, f in enumerate(first_off)])
j_c = int(np.argmin(stretch_cost))                              # the cheapest such stretch right of the middle (mpmath is slow)
cols = np.arange(first_off[j_c] + 20, first_off[j_c] - 21, -1)
w0, _, _, _ = sl.branch_state(G6[j_c, cols[0]], P, probe["itin"][j_c, cols[0]])
wm, info_m = sl.continue_along_path_mp(G6[j_c, cols], P, N_C, w0=list(w0), dps=50)
agree = sum(1 for k, i in enumerate(cols) if info_m["ok"][k]
            and (info_m["itin"][k][: probe["n_trust"][j_c, i]] == probe["itin"][j_c, i][: probe["n_trust"][j_c, i]]).all())
checks["mpmath_twin"] = {"row": j_c, "pixels": int(cols.size), "levels": N_C, "resolved": int(sum(info_m["ok"])), "same_itinerary": int(agree),
                         "pixels_off_the_lift": int(moved[j_c, cols].sum())}
print("(c) mpmath twin on row %d, %d pixels of which %d are off the lift, %d levels: same itinerary on %d of %d"
      % (j_c, cols.size, moved[j_c, cols].sum(), N_C, agree, sum(info_m["ok"])))

# (d) The decisions are taken in float64 and the picture is rendered with the exact sheet index: same branch?
rng = np.random.default_rng(11)
sample = rng.choice(G6.size, 6000, replace=False)
depth_rows = []
for level in (12, 20, 24, 27):
    exact = sl.branch_escape(G6, P, probe["itin"], level)
    worst, used, mismatch = 0.0, 0, 0
    for q in sample:
        j, i = divmod(int(q), NX)
        if probe["n_trust"][j, i] < level - 1:
            continue
        w, _, _, _ = sl.branch_state(G6[j, i], P, probe["itin"][j, i])
        esc = np.nonzero(w.real[:level] > sl.ESCAPE_RHO)[0]
        at = int(esc[0]) + 1 if esc.size else level            # the level at which the exact kernel stops
        if exact["n"][j, i] != (at if esc.size else 0):
            mismatch += 1
            continue
        used += 1
        worst = max(worst, abs(w[at - 1].real - exact["rho"][j, i]) / (1.0 + abs(exact["rho"][j, i])))
        if w[at - 1].real < 40.0:
            worst = max(worst, abs((w[at - 1].imag / TWO_PI - exact["t"][j, i] + 0.5) % 1.0 - 0.5))
    depth_rows.append({"level": level, "pixels": used, "escape_level_mismatches": mismatch, "worst_difference": worst})
    print("(d) float64 state against the exact renderer at level %2d: %4d pixels, %d mismatches of the escape level, worst difference of ln|z| or angle / 2 pi %.1e"
          % (level, used, mismatch, worst))
checks["float_against_exact_renderer"] = depth_rows
checks["trusted_levels"] = {"fewest": int(probe["n_trust"].min()), "pixels_cut_short": int((probe["n_trust"] < N_C - 1).sum()),
                            "theta_safe": sl.MARCH_THETA_SAFE,
                            "escaping_pixels_of_the_lift_within_the_levels": float(((LIFT6["n"] > 0) & (LIFT6["n"] <= N_C)).sum() / (LIFT6["n"] > 0).sum())}
print("    itineraries are cut where float64 loses the phase: %d of %d pixels carry fewer than %d sheets, the fewest %d; %.1f %% of the lift's escaping pixels escape within %d levels"
      % (checks["trusted_levels"]["pixels_cut_short"], G6.size, N_C - 1, checks["trusted_levels"]["fewest"],
         100 * checks["trusted_levels"]["escaping_pixels_of_the_lift_within_the_levels"], N_C))

# (e) Integer p in the c-plane: every tree must give the classic picture, and no seam may touch z.
c_int, _ = sl.grid_c(0j, 4.0, 240)
gl_int = np.log(c_int)
border = np.zeros(c_int.shape, dtype=bool)
border[0, :] = border[-1, :] = border[:, 0] = border[:, -1] = True
seeds_int = np.nonzero(border.ravel())[0]
int_rows = []
print("(e) integer p in the c-plane, 240 x 240 px, |Re c|, |Im c| < 2, 24 levels carried, 200 rendered")
for p in (2, 3):
    mu0, n0 = sl.principal_escape(c_int, p, MAX_ITER)
    for name in ("sweep from the right", "breadth first from a corner", "flood ordered by the classic count", "fast marching, key = own count"):
        if name == "fast marching, key = own count":
            m = sl.march_flood(gl_int, p, 24, seeds_int, key="count")
        else:
            tree = (sl.tree_sweep(c_int.shape, "left") if name.startswith("sweep") else
                    sl.tree_bfs(c_int.shape, [0]) if name.startswith("breadth") else
                    sl.tree_priority(np.where(n0 > 0, mu0, 1e6), seeds_int))
            m = sl.march_branch(gl_int, p, 24, tree[0], tree[1])
        res = sl.branch_escape(m["gamma"], p, m["itin"], MAX_ITER, full=False)
        se = sl.branch_seam_levels(m["gamma"], p, m["itin"], m["n_trust"], budget=64)
        sheets = np.rint((m["gamma"].imag - gl_int.imag) / TWO_PI)
        row = {"p": p, "tree": name, "pixels": int(n0.size), "same_escape_index_as_classic": int((res["n"] == n0).sum()),
               "max_d_mu": float(np.nanmax(np.abs(res["mu"] - mu0))), "seam_edges_of_w": int((se["lvl_h"] > 0).sum() + (se["lvl_v"] > 0).sum()),
               "of_level_1": int((se["lvl_h"] == 1).sum() + (se["lvl_v"] == 1).sum()),
               "edges_where_z_differs": int((se["zl_h"] > 0).sum() + (se["zl_v"] > 0).sum()),
               "sheets_of_gamma": sorted(set(sheets[np.isfinite(sheets)].astype(int).ravel().tolist()))}
        int_rows.append(row)
        print("    p = %d, %-34s same escape index as classic %5d / %5d, max |d mu| %.0e; seam edges of w %5d (level 1: %3d), edges where some z differs %d; sheets of gamma %s"
              % (p, name, row["same_escape_index_as_classic"], row["pixels"], row["max_d_mu"], row["seam_edges_of_w"], row["of_level_1"],
                 row["edges_where_z_differs"], row["sheets_of_gamma"]))
checks["integer_p"] = int_rows
E4["checks"] = checks

# %% [markdown]
# Reading the output:
#
# - **An empty itinerary is the lift.** With all sheets zero, `branch_escape` returns the seven fields of `sl.lifted_escape(backend="exact")` bit for bit on 117,600 pixels at 200 levels.
# - **A marched row is the continuation of E2.** On a 120 px grid at 12 levels the itinerary of every one of 18,840 pixels equals that of `continue_along_path` along its row, with the same number of steps.
# - **Float64 is enough for the decisions, up to where it is cut.** On a stretch of 41 pixels on which the branch leaves the lift, `mpmath` with 50 digits gives the same 27 sheets at all 41. The float64 state and the exact renderer agree on the escape level at every sampled pixel, and on $\ln\lvert z\rvert$ and the angle to $4 \times 10^{-11}$ at level 12, $4 \times 10^{-8}$ at level 20 and $3 \times 10^{-6}$ at level 27.
# - **The depth has a limit, and it is stated per pixel.** 91,213 of the 471,000 pixels (19 %) carry fewer than 27 decided sheets, the fewest 24: these are winding orbits, whose phase float64 loses (E3). Beyond the cut the pointwise rule is used. 94.7 % of the lift's escaping pixels escape within 28 levels, so for them every sheet is decided by continuation. Results 4 measures what the limit costs.
# - **Integer $p$: every tree gives the classic picture.** For $p = 2$ and $p = 3$ in the c-plane, a sweep, a flood from a corner, a flood ordered by the escape count and fast marching all reproduce the classic escape index on 57,600 of 57,600 pixels. Each of these branches has thousands of seams in $w$ (3,169 to 22,351 edges, among them the seam of level 1, where $\gamma$ itself sits on two sheets), and on none of them does any $z_n$ differ. This is the control: the marcher does not create discontinuities of $z$ where the function has none.

# %%
# Variant 2: every row is marched from the right column to the left. In the c-plane these are rays from infinity.
TREES["columns"] = sl.tree_sweep(G6.shape, "up")
rows = RUNS["2 rows from infinity"]                             # made in the cell above
cols_up = run_tree("2' columns, from below", TREES["columns"])
print("sweeps, %d steps allowed per edge" % FULL)
for tag in ("2 rows from infinity", "2' columns, from below"):
    report(tag)

# the lift's own seams, found the same way (every edge resolved)
LIFT_SEAMS, LIFT_SE, LIFT_SE_ALL = seam_table(G6, ZERO6, None, LIFT6)
print("  the pointwise lift: seam edges in use %d (h %d, v %d; between escaping pixels %d), of all sheets %d, escaping %.4f"
      % (LIFT_SEAMS["seam_edges"], LIFT_SEAMS["seam_edges_horizontal"], LIFT_SEAMS["seam_edges_vertical"], LIFT_SEAMS["seam_edges_exterior"],
         LIFT_SEAMS["seam_edges_of_all_sheets"], (LIFT6["n"] > 0).mean()))

# P1: up to the first seam of the lift on its row, the marched branch is the lift
has_seam = (LIFT_SE_ALL["lvl_h"] != 0).any(axis=1)
first_seam = np.where(has_seam, NX - 2 - np.argmax((LIFT_SE_ALL["lvl_h"] != 0)[:, ::-1], axis=1), -1)     # the rightmost seam edge of the row
before = np.arange(NX)[None, :] > first_seam[:, None]
off_lift = (rows["itin"] != 0).any(axis=2)
p1 = {"pixels_before_the_first_seam": int(before.sum()), "of_which_not_the_lift": int((off_lift & before).sum()),
      "pixels_after_it": int((~before).sum()), "of_which_not_the_lift_after": int((off_lift & ~before).sum()),
      "share_of_escaping_pixels_before": float((before & (LIFT6["n"] > 0)).sum() / (LIFT6["n"] > 0).sum())}
print("P1: pixels that their row reaches before its first seam of the lift: %d (%.1f %% of the lift's escaping pixels); the marched branch differs from the lift on %d of them, and on %d of the %d others"
      % (p1["pixels_before_the_first_seam"], 100 * p1["share_of_escaping_pixels_before"], p1["of_which_not_the_lift"],
         p1["of_which_not_the_lift_after"], p1["pixels_after_it"]))

# P2: where a slit starts (or its level drops), going left along a pair of rows, there is a zero of z_m of the continued branch
lv = rows["se_all"]["lvl_v"]                                    # every sheet carried, in use or not: the structure of the branch
lv_used = rows["se"]["lvl_v"]
events = []
for j in range(NY - 1):
    a, b = lv[j, :-1], lv[j, 1:]                                # b lies to the right: the sweep saw it first
    for i in np.nonzero((a > 0) & (b >= 0) & ((b == 0) | (a < b)))[0]:
        events.append((j, int(i), int(a[i]), int(b[i])))
starts = sum(1 for e in events if e[3] == 0)
ends = int(((lv[:, 1:] > 0) & (lv[:, :-1] == 0)).sum())
alive = int((lv[:, 0] > 0).sum())
zeros, newton = [], []
for j, i, level, old in events:
    if level > 16:
        continue
    corner = 0.25 * (G6[j, i] + G6[j + 1, i] + G6[j, i + 1] + G6[j + 1, i + 1])
    w0, _, _, _ = sl.branch_state(G6[j, i + 1], P, rows["itin"][j, i + 1][: level - 1])
    w, info = sl.continue_along_path(np.array([G6[j, i + 1], corner]), P, level, w0=w0)
    x, state, good, step = corner, w[-1], bool(info["ok"][-1]), np.inf
    for _ in range(40):                                         # Newton for z_level = 0 along the continued branch
        step = -1.0 / info["dw"][-1][level - 1]
        if not np.isfinite(step) or abs(step) > 20 * H:
            good = False
            break
        if abs(step) < 1e-12:
            break
        w, info = sl.continue_along_path(np.array([x, x + step]), P, level, w0=state)
        x, state = x + step, w[-1]
    found = good and abs(step) < 1e-9
    newton.append((level, found, abs(x - corner) / H if found else np.nan, found and G6[j, 0].imag <= x.imag <= G6[j + 1, 0].imag))
    if found:
        zeros.append((level, x))
newton = np.array(newton, dtype=float)
slits = {"events": len(events), "slits_that_start": starts, "level_drops": len(events) - starts, "slits_that_end": ends,
         "row_pairs": NY - 1, "row_pairs_separated_at_the_left_edge": alive, "events_by_level": np.bincount([e[2] for e in events]).tolist(),
         "newton_tried": int(len(newton)), "newton_converged": int(newton[:, 1].sum()), "zero_within_1_px": int((newton[:, 2] < 1).sum()),
         "zero_within_2_px": int((newton[:, 2] < 2).sum()), "zero_between_the_two_rows": int(newton[:, 3].sum()),
         "slit_edges": int((lv > 0).sum()), "slit_edges_in_use": int((lv_used > 0).sum()),
         "row_pairs_with_a_seam_in_use_at_the_left_edge": int((lv_used[:, 0] > 0).sum())}
print("P2: along the %d pairs of neighbouring rows a slit starts at %d places and its level drops at %d; a slit ends at %d places; %d pairs are still separated at the left edge"
      % (NY - 1, starts, len(events) - starts, ends, alive))
print("    Newton for a zero of z_m of the continued branch from each of the %d places with m <= 16: converged at %d, within 1 px at %d, within 2 px at %d, between the two rows at %d"
      % (slits["newton_tried"], slits["newton_converged"], slits["zero_within_1_px"], slits["zero_within_2_px"], slits["zero_between_the_two_rows"]))
print("    of the %d edges along the slits, %d are in use (their level is below the escape index of a pixel beside them); at the left edge %d pairs are separated by a seam in use"
      % (slits["slit_edges"], slits["slit_edges_in_use"], slits["row_pairs_with_a_seam_in_use_at_the_left_edge"]))
print("    seam edges in use by level 2 .. 12: %s" % np.bincount(lv_used[lv_used > 0], minlength=13)[2:13].tolist())
E4["rows"] = {"P1": p1, "slits": slits, "lift_seams": LIFT_SEAMS, "seam_edges_in_use_by_level": np.bincount(lv_used[lv_used > 0]).tolist()}

fig, axes = plt.subplots(2, 3, figsize=(13.5, 11.6))
panels = ((axes[0, 0], picture(LIFT6), "pointwise lift (E3): the seam tree"),
          (axes[0, 1], picture(rows["res"]), "rows marched from the right edge (rays from infinity)"),
          (axes[0, 2], picture(cols_up["res"]), "columns marched from the bottom edge"),
          (axes[1, 0], seam_overlay(picture(LIFT6), LIFT_SE, LIFT_SE_ALL), "seams of the lift, by level"),
          (axes[1, 1], seam_overlay(picture(rows["res"]), rows["se"], rows["se_all"]), "seams of the row march; circles: zeros of $z_m$ found by Newton"),
          (axes[1, 2], seam_overlay(picture(cols_up["res"]), cols_up["se"], cols_up["se_all"]), "seams of the column march"))
for ax, img, title in panels:
    ax.imshow(img, origin="lower", extent=EXT, interpolation="nearest")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel(r"Re $\gamma$")
for level in range(7, 1, -1):
    pts = np.array([x for lev, x in zeros if lev == level])
    if pts.size:
        axes[1, 1].plot(pts.real, pts.imag, "o", ms=11 - level, mfc="none", mec=LEVEL_COLOURS[level], mew=1.0, ls="none")
pts = np.array([x for lev, x in zeros if lev >= 8])
axes[1, 1].plot(pts.real, pts.imag, "o", ms=2.5, mfc="none", mec="w", mew=0.5, ls="none")
for ax in axes.ravel():
    ax.set_xlim(EXT[0], EXT[1])
    ax.set_ylim(EXT[2], EXT[3])
axes[0, 0].set_ylabel(r"Im $\gamma$")
axes[1, 0].set_ylabel(r"Im $\gamma$")
fig.suptitle(r"$z^{2.5} + c$, unrolled plane, 200 levels. Seam levels: 2 red, 3 yellow, 4 green, 5 magenta, 6 cyan, 7 white, deeper grey; dark blue: not in use", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E4_rows")

# %% [markdown]
# Reading the figure and the numbers:
#
# - **P1 holds exactly.** 241,134 pixels (51.9 % of the lift's escaping pixels) are reached by their row before the row's first seam of the lift. The marched branch is the lift on every one of them. On every one of the 229,866 pixels behind a first seam it is another branch: once a ray has left the lift it does not come back.
# - **P2 holds: one slit behind each centre, and it does not end.** Between the 784 pairs of neighbouring rows a slit starts at 740 places, and at 536 further places its level drops. Not one slit ends: all 740 pairs that were ever separated are still separated at the left edge. Newton's method for a zero of $z_m$ of the continued branch, started at each of the 1,127 places with $m \le 16$, converges at 1,075, within 2 px of the place at 1,046, and between the two rows at 977. The circles in the middle panel are these zeros: they sit at the heads of the slits.
# - **The seams multiply.** The lift has 23,448 seam edges in this window, the row march 150,214, all of them between rows. Almost all are in use (150,214 of 151,844), so this is not an artefact of counting sheets nobody needs. Most slits are of levels 7 to 9 (22,623, 24,578 and 18,439 edges).
# - **They are faint, and they are everywhere.** The picture is torn into horizontal streaks behind every decoration. The streaks that the eye finds are the strong ones; the rest of the area to the left of the first decorations is striped below the visible threshold (Results 6: median jump of the escape count 0.009 across a seam).
# - **The picture is a different one again.** 99.77 % of the window escapes on this branch, against 98.62 % under the lift. Marching the columns from the bottom edge instead gives vertical slits (87,063 seam edges in use, 178,641 over all sheets) and 93.49 %.
# - **The direction of the slits is the direction of the sweep.** That is the whole content of "cuts can be moved": the slit behind a centre points away from where the propagation came from.
#
# The count for the lift is higher than E3's method gives on this window (17,351 by side codes up to level 40). Side codes see a seam only where both logarithms lie within $\pi/2$ of the cut; continuation along the edge finds the others too. All branches in this entry are counted the same way, by continuation.
#
# ### Results 3: the literal proposal, and the missing data
#
# The proposal as written takes one evaluation per pixel: each branch index is copied from the neighbour. Here that is the rule `naive`: every $L_n$ on the sheet nearest the neighbour's $L_n$, and the z-anchored formula from the neighbour's escape level on, where the neighbour has no data. It runs on the row tree, so the sub-stepped row march is the truth to compare with.

# %%
# The literal proposal: one evaluation per pixel, each branch index copied from the neighbour (no sub-steps).
print("one evaluation per pixel on the row tree (the sub-stepped row march is the reference)")
naive_rows = []
for tag, kw in (("2n naive, neighbour known to |z| = 1e20", dict(rule="naive")),
                ("2n naive, neighbour known to |z| = 2", dict(rule="naive", known_rho=math.log(2.0))),
                ("2n one step, all of the neighbour's levels", dict(budget=0)),
                ("2w naive on w itself", dict(rule="naive_w"))):
    m = run_tree(tag, TREES["rows"], **kw)
    same = (m["itin"] == rows["itin"]).all(axis=2)
    m["row"]["same_itinerary_as_the_row_march"] = float(same.mean())
    naive_rows.append(m["row"])
    report(tag)
    print("        wrong steps (a seam on a tree edge): %d of %d; same branch as the sub-stepped row march on %.1f %% of the pixels"
          % (m["row"]["seams_on_tree_edges"], G6.size - NY, 100 * same.mean()))

# "If the iteration count jumps up, one would lack the necessary data": count it on the sub-stepped row march.
n_branch = rows["res"]["n"].astype(np.int64)                    # escape index of each pixel on its own branch
n_parent = np.zeros_like(n_branch)
n_parent[:, :-1] = n_branch[:, 1:]                              # the parent is the right neighbour
tree_edge = np.zeros(G6.shape, dtype=bool)
tree_edge[:, :-1] = True
jumps_up = tree_edge & (n_parent > 0) & ((n_branch == 0) | (n_branch > n_parent))
level_index = np.arange(N_C - 1)[None, None, :]
beyond = (level_index >= n_parent[:, :, None] - 1) & (n_parent[:, :, None] > 0)       # sheets the parent never computed
needs_other = ((rows["itin"] != 0) & beyond).any(axis=2)
gap = np.where(n_branch > 0, n_branch - n_parent, 99)[jumps_up]
missing = {"tree_edges": int(tree_edge.sum()), "count_jumps_up": int(jumps_up.sum()),
           "of_which_by_one_level": int((gap == 1).sum()), "by_two_to_five": int(((gap >= 2) & (gap <= 5)).sum()),
           "by_more_or_never_escapes": int((gap > 5).sum()),
           "z_anchored_default_is_wrong": int((needs_other & jumps_up).sum()),
           "wrong_and_gap_is_one": int((needs_other & jumps_up & (n_branch - n_parent == 1)).sum())}
print("missing data: on %d of %d tree edges the child escapes later than its parent (by one level on %d, by two to five on %d, by more or never on %d)"
      % (missing["count_jumps_up"], missing["tree_edges"], missing["of_which_by_one_level"], missing["by_two_to_five"], missing["by_more_or_never_escapes"]))
print("              the sheets beyond the parent's last level are the z-anchored ones on all but %d of those edges (%d of them where the gap is one level)"
      % (missing["z_anchored_default_is_wrong"], missing["wrong_and_gap_is_one"]))
E4["naive"] = {"rows": naive_rows, "missing_data": missing}

# %% [markdown]
# Reading the output:
#
# - **One evaluation per pixel is wrong on 0.8 % of the steps, and that is enough.** The naive rule takes a wrong sheet on 3,991 of 470,215 edges. Each wrong step is a new seam on a tree edge, and every pixel further along the row inherits it: only 70.3 % of the pixels end on the branch of the sub-stepped march.
# - **Missing data is the smaller part of that.** With all of the neighbour's levels available, one step is still wrong on 3,771 edges. Cutting the neighbour's data at its escape ($\lvert z\rvert = 10^{20}$) adds 220, and cutting it at a classic bailout of $\lvert z\rvert = 2$ adds 639.
# - **How often is data missing at all?** On 22,673 of the 470,215 edges (4.8 %) the child escapes later than its parent, by one level on 15,868 of them. On all but 3,585 of the 22,673 the sheets beyond the parent's last level are the z-anchored ones, so the formula of E3 supplies exactly what is missing. Of the 3,585, 2,371 have a gap of one level, where the sheet in question belongs to a level the child no longer uses.
# - **So P5 holds, and the worry is answered.** *"If iteration count jumps up, one would lack the necessary data"*: one does, on one edge in twenty, and the lifted formula is the right substitute on 84 % of those. With a large escape radius the neighbour's orbit is already far out at its last level, and there the logarithm has no choice of sheet left.
# - **The rule on $w$ itself fails.** Keeping $w_n$ nearest the neighbour's $w_n$ is wrong on 43,533 edges (9.3 %), eleven times as many, and leaves 47.3 % of the pixels on the right branch. The angle of a winding orbit grows like $p^{\,n}$, so between neighbours it differs by many turns, and "nearest" means nothing. E2 made the same correction for the same reason.
#
# ### Results 4: variant 1, inside-out
#
# *"The reference orbit would have to lie inside the fractals to hit the max, then slowly move outward."* The reference is the trapped pixel that lies deepest inside the non-escaping set of the lift (the star in the figure, in the lower left corner). Two orders of visit: breadth first, and smallest distance estimate first (*"do a DE first, then start inside and slowly move to higher distances"*; the estimate is the lift's, computed beforehand).

# %%
# Variant 1: start from a deep pixel inside and move outwards.
cls_lift = classes(LIFT6)
assert np.array_equal(cls_lift, sl.lift_classify(LIFT6))                    # for the lift the two definitions agree
SEED_IN = int(np.argmax(ndimage.distance_transform_edt(cls_lift == 0)))      # the trapped pixel farthest from everything else
DIFF6 = sl.lift_difficulty(G6, P, N_C)                                       # of the pointwise lift: D, and the distance estimate
print("deep reference pixel: gamma = %.4f%+.4fi (|c| = %.3f), trapped, %d px from the nearest pixel that is not"
      % (G6.flat[SEED_IN].real, G6.flat[SEED_IN].imag, abs(cmath.exp(G6.flat[SEED_IN])), ndimage.distance_transform_edt(cls_lift == 0).flat[SEED_IN]))
TREES["inside, breadth first"] = sl.tree_bfs(G6.shape, [SEED_IN])
TREES["inside, by distance estimate"] = sl.tree_priority(np.where(np.isfinite(DIFF6["de"]), DIFF6["de"], 0.0), [SEED_IN])
inside_bfs = run_tree("1 inside-out, breadth first", TREES["inside, breadth first"])
inside_de = run_tree("1 inside-out, distance estimate first", TREES["inside, by distance estimate"])
inside_naive = run_tree("1n inside-out, breadth first, naive", TREES["inside, breadth first"], rule="naive")
mu_p, n_p = sl.principal_escape(np.exp(G6), P, MAX_ITER)
inside_rows = []
print("inside-out, %d steps allowed per edge" % FULL)
for tag in ("1 inside-out, breadth first", "1 inside-out, distance estimate first", "1n inside-out, breadth first, naive"):
    m = RUNS[tag]
    report(tag)
    cls = classes(m["res"])
    stays = m["res"]["n"] == 0
    row = {"variant": tag, "non_escaping_pixels": int(stays.sum()), "bounded_share": float((cls == 0).mean()), "winding_share": float((cls == 2).mean()),
           "bounded_pixels_that_start_outside_the_band": int(((cls == 0) & (np.abs(G6.imag) > sl.band_half_width(P))).sum()),
           "bounded_pixels_whose_angle_leaves_the_band": int(((cls == 0) & (m["res"]["nw"] > 0)).sum()),
           "same_escape_index_as_the_principal_rule": float((m["res"]["n"] == n_p).mean()),
           "non_escaping_also_under_the_principal_rule": float((stays & (n_p == 0)).sum() / max(1, stays.sum()))}
    inside_rows.append(row)
    print("        %d pixels do not escape: bounded %.4f, winding %.4f of the window; %d of the bounded ones have an angle outside the band |Theta| <= pi / (p - 1)"
          % (row["non_escaping_pixels"], row["bounded_share"], row["winding_share"], row["bounded_pixels_whose_angle_leaves_the_band"]))
    print("        same escape index as the principal rule on %.4f of the window (the lift: %.4f); of its non-escaping pixels, %.1f %% do not escape under the principal rule either"
          % (row["same_escape_index_as_the_principal_rule"], (LIFT6["n"] == n_p).mean(), 100 * row["non_escaping_also_under_the_principal_rule"]))

# How deep does the continuation have to go? Above it decides 28 levels and the pointwise rule takes over. Here it decides
# every level that float64 allows, up to all 200, on a coarser grid (200 x 261 px), and the same for the row march.
g_s, _ = window_grid(200)
lift_s = sl.lifted_escape(g_s, P, MAX_ITER, backend="exact")
n_p_s = sl.principal_escape(np.exp(g_s), P, MAX_ITER)[1]
tree_in_s = sl.tree_bfs(g_s.shape, [int(np.argmax(ndimage.distance_transform_edt(classes(lift_s) == 0)))])
tree_rows_s = sl.tree_sweep(g_s.shape, "left")
depth_rows, DEEP = [], {}
print("levels carried by the continuation, 200 x 261 px, pictures at %d levels" % MAX_ITER)
for name, tree, depths in (("inside-out, breadth first", tree_in_s, (N_C, MAX_ITER)), ("rows from infinity", tree_rows_s, (N_C, 60))):
    for n_lev in depths:
        t0 = time.time()
        m = sl.march_branch(g_s, P, n_lev, tree[0], tree[1], budget=FULL)
        res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER)
        cls = classes(res)
        DEEP[(name, n_lev)] = res
        depth_rows.append({"tree": name, "levels_carried": n_lev, "seconds": time.time() - t0, "evaluations_per_pixel": float(m["evals"].mean()),
                           "unresolved_steps": int((m["status"] == sl.MARCH_UNRESOLVED).sum()), "escaped_share": float((cls == 1).mean()),
                           "bounded_share": float((cls == 0).mean()), "winding_share": float((cls == 2).mean()),
                           "pixels_with_every_level_decided": float((m["n_trust"] == n_lev - 1).mean()),
                           "same_escape_index_as_the_principal_rule": float((res["n"] == n_p_s).mean())})
        r_ = depth_rows[-1]
        print("  %-26s %3d levels: %5.1f s, %5.1f eval/px, unresolved %2d; escaping %.4f, bounded %.4f, winding %.4f; every level decided on %.4f of the pixels; escape index of the principal rule on %.4f"
              % (name, n_lev, r_["seconds"], r_["evaluations_per_pixel"], r_["unresolved_steps"], r_["escaped_share"], r_["bounded_share"],
                 r_["winding_share"], r_["pixels_with_every_level_decided"], r_["same_escape_index_as_the_principal_rule"]))
deep_n, short_n = DEEP[("inside-out, breadth first", MAX_ITER)]["n"], DEEP[("inside-out, breadth first", N_C)]["n"]
let_go = (deep_n == 0) & (short_n > 0)                          # bounded when every level is continued, escaping when only 28 are
dropped = {"bounded_with_every_level": int((deep_n == 0).sum()), "of_which_escape_with_28_levels": int(let_go.sum()),
           "their_escape_index_min_median_p90": [int(short_n[let_go].min())] + [float(v) for v in np.percentile(short_n[let_go], [50, 90])],
           "share_above_the_band_edge": float((g_s.imag[let_go] > sl.band_half_width(P)).mean())}
print("  inside-out: of the %d pixels that are bounded with every level continued, %d escape when the pointwise rule takes over after level %d: at the level %d at the earliest, %d in the median; %.1f %% of them lie above Im gamma = 2 pi / 3"
      % (dropped["bounded_with_every_level"], dropped["of_which_escape_with_28_levels"], N_C, dropped["their_escape_index_min_median_p90"][0],
         dropped["their_escape_index_min_median_p90"][1], 100 * dropped["share_above_the_band_edge"]))
same_rows = bool(np.array_equal(DEEP[("rows from infinity", N_C)]["n"], DEEP[("rows from infinity", 60)]["n"]))
print("  rows from infinity: escape index with 60 levels carried equal to that with %d on every pixel: %s" % (N_C, same_rows))
print("  for comparison at this resolution: non-escaping under the principal rule %.4f, under the lift %.4f" % ((n_p_s == 0).mean(), (lift_s["n"] == 0).mean()))
E4["depth"] = {"grid": list(g_s.shape), "rows": depth_rows, "rows_from_infinity_same_escape_index_at_60_levels": same_rows, "let_go": dropped,
               "principal_non_escaping_share": float((n_p_s == 0).mean()), "lift_non_escaping_share": float((lift_s["n"] == 0).mean())}
E4["inside_out"] = {"seed_gamma": G6.flat[SEED_IN], "rows": inside_rows,
                    "principal_escaped_share": float((n_p > 0).mean()), "lift_escaped_share": float((LIFT6["n"] > 0).mean()),
                    "lift_trapped_share": float((cls_lift == 0).mean()), "lift_winding_share": float((cls_lift == 2).mean())}
print("  for comparison: escaping share under the principal rule %.4f, under the lift %.4f (bounded %.4f, winding %.4f; no bounded orbit outside the band)"
      % ((n_p > 0).mean(), (LIFT6["n"] > 0).mean(), (cls_lift == 0).mean(), (cls_lift == 2).mean()))

fig, axes = plt.subplots(2, 4, figsize=(13.5, 9.0))
prin_img = sl.palette(mu_p)
for ax, img, title in ((axes[0, 0], prin_img, "principal branch (E1)"), (axes[0, 1], picture(LIFT6), "pointwise lift (E3)"),
                       (axes[0, 2], picture(inside_bfs["res"]), "inside-out, breadth first, 28 levels continued"),
                       (axes[0, 3], picture(inside_de["res"]), "inside-out, distance estimate first, 28 levels"),
                       (axes[1, 2], seam_overlay(picture(inside_bfs["res"]), inside_bfs["se"], inside_bfs["se_all"]), "its seams"),
                       (axes[1, 3], seam_overlay(picture(inside_de["res"]), inside_de["se"], inside_de["se_all"]), "its seams")):
    ax.imshow(img, origin="lower", extent=EXT, interpolation="nearest")
    ax.set_title(title, fontsize=9)
axes[1, 0].imshow(picture(DEEP[("inside-out, breadth first", MAX_ITER)]), origin="lower", extent=EXT, interpolation="nearest")
axes[1, 0].set_title("breadth first, all 200 levels continued (200 px)", fontsize=9)
order_img = np.empty(G6.size)
order_img[TREES["inside, by distance estimate"][0]] = np.arange(G6.size) / G6.size
axes[1, 1].imshow(order_img.reshape(G6.shape), origin="lower", extent=EXT, cmap="viridis")
axes[1, 1].set_title("order of visit, distance estimate first (dark first)", fontsize=9)
for ax in axes.ravel():
    ax.plot([G6.flat[SEED_IN].real], [G6.flat[SEED_IN].imag], "w*", ms=9, mec="k", clip_on=False)
    ax.set_xlim(EXT[0], EXT[1])
    ax.set_ylim(EXT[2], EXT[3])
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E4_inside_out")

# %% [markdown]
# Reading the figure and the numbers:
#
# - **Starting inside brings the body of the set back.** With 28 levels continued, 13.8 % of the window does not escape (64,929 pixels), against 1.4 % under the lift. Every one of these pixels is non-escaping under the principal rule too. Deep inside, the lift, the principal rule and the continuation are one branch, the attracting fixed point near $z = c$, and continuation carries it outwards as far as it stays attracting.
# - **None of it is winding.** All 64,929 orbits have $B = 0$: their angle stays bounded. On 25,666 of them it leaves the band $\lvert\Theta\rvert \le \pi/(p-1)$ on the way and comes back.
# - **The straight upper edge of that body is an artefact of the depth.** In the two upper right panels the black region stops at the line $\operatorname{Im}\gamma = 2\pi/3$. Above that line the fixed point has its angle outside the band. The continued branch holds it there by taking $L_n$ on another sheet at every level. The pointwise rule, which takes over after level 28, cannot hold an orbit outside the band (C5, E3), and lets it go: of the 16,368 pixels of the coarse grid that stay bounded when every level is continued, 9,238 escape under the mixed rule, at level 36 at the earliest and 40 in the median, and 98.4 % of them lie above the line.
# - **With every level continued the body is more than twice as large.** The lower left panel is the same tree at 200 × 261 px with all 200 levels decided by continuation: 31.4 % of the window is bounded, against 13.7 % with 28 levels on the same grid, and the edge at $2\pi/3$ is gone. The escape index is that of the principal rule on 57.4 % of the window (28 levels: 39.7 %). The principal rule leaves 45.5 % non-escaping. So C5 is a statement about the pointwise rule, not about the map: a continued branch has bounded orbits outside the band.
# - **Depth has a price here, and only here.** Continuing 200 levels instead of 28 costs 42 orbit evaluations per pixel instead of 16 on this coarse grid, and 40 edges at the rim of the body stay unresolved with 16,384 steps. For the row march the depth changes nothing: with 60 levels carried the escape index equals that with 28 on every pixel. Every orbit that lives longer on that branch is a winding one, and float64 decides no sheet of a winding orbit past level 24 to 27.
# - **The exterior is combed.** Outside the body the picture is cut into strips along the order of visit: vertical for breadth first (the tree from a corner is a comb), curved for the distance estimate. With 28 levels there are 111,363 and 51,446 seam edges in use, five and two times the lift's.
# - **It is a third picture, not a repaired one.** The inside-out branch differs from the lift on 98.8 % of the pixels.
# - **The naive rule on this tree** takes a wrong sheet on 3,519 edges, about as many as on the rows.
# - **Was the reference needed inside?** No. The reason given for it was the missing data, and Results 3 shows that the data are not missing in any way that matters. What starting inside does is fix *which* branch the whole picture is on: the one of the body.
#
# ### Results 5: variant 3, fast marching from the exterior
#
# Seeds are the pixels of the right column. Two ways of ordering the flood. In **3a** the order is fixed beforehand from a field of the lift: its escape count (lowest first), or its distance estimate (largest first). In **3b** the key belongs to the branch being built: each flooded pixel offers its own branch to its neighbours, the offer is scored by the escape count (or distance estimate) the neighbour would have on it, and the best offer is flooded next.

# %%
# Variant 3: fast marching from the exterior inwards.
key_count = np.where(LIFT6["n"] > 0, LIFT6["mu"], 1e6)                       # the lift's escape count: an order fixed beforehand
key_de = -np.where(np.isfinite(DIFF6["de"]), DIFF6["de"], 0.0)               # the lift's distance estimate, largest first
TREES["flood, lift's count"] = sl.tree_priority(key_count, RIGHT)
TREES["flood, lift's distance estimate"] = sl.tree_priority(key_de, RIGHT)
print("fast marching from the right column, %d steps allowed per edge" % FULL)
run_tree("3a flood, order = the lift's count", TREES["flood, lift's count"])
run_tree("3a flood, order = the lift's distance estimate", TREES["flood, lift's distance estimate"])
run_flood("3b fast marching, key = own count", RIGHT, "count")
run_flood("3b fast marching, key = own distance estimate", RIGHT, "-de")
flood_tags = ("3a flood, order = the lift's count", "3a flood, order = the lift's distance estimate",
              "3b fast marching, key = own count", "3b fast marching, key = own distance estimate")
for tag in flood_tags:
    report(tag)
flood_rows = []
dist_lift = ndimage.distance_transform_edt(LIFT6["n"] > 0)
decor = (LIFT6["mu"] > np.nanpercentile(LIFT6["mu"], 90)) & (G6.real > -0.25)       # the lift's decorations: its highest counts, right of the main body
for tag in flood_tags:
    m = RUNS[tag]
    mu = m["res"]["mu"]
    row = {"variant": tag, "decoration_pixels_of_the_lift": int(decor.sum()),
           "median_count_there_lift": float(np.nanmedian(LIFT6["mu"][decor])), "median_count_there": float(np.nanmedian(mu[decor])),
           "pixels_with_a_lower_count_than_the_lift": float((mu < LIFT6["mu"] - 0.5).sum() / (LIFT6["n"] > 0).sum()),
           "pixels_with_a_higher_count_than_the_lift": float((mu > LIFT6["mu"] + 0.5).sum() / (LIFT6["n"] > 0).sum()),
           "non_escaping_pixels": int((m["res"]["n"] == 0).sum())}
    flood_rows.append(row)
    print("        on the lift's %d decoration pixels (top 10 %% of its count, Re gamma > -0.25) the median count is %.1f (lift %.1f); count lower than the lift's by 0.5 or more on %.1f %% of its escaping pixels, higher on %.1f %%; %d pixels do not escape (lift %d)"
          % (row["decoration_pixels_of_the_lift"], row["median_count_there"], row["median_count_there_lift"],
             100 * row["pixels_with_a_lower_count_than_the_lift"], 100 * row["pixels_with_a_higher_count_than_the_lift"], row["non_escaping_pixels"],
             (LIFT6["n"] == 0).sum()))
E4["floods"] = flood_rows

fig, axes = plt.subplots(2, 4, figsize=(13.5, 9.0))
for col, (tag, title) in enumerate(zip(flood_tags, ("order fixed beforehand: the lift's escape count", "order fixed beforehand: the lift's distance estimate",
                                                    "key = escape count of the branch itself", "key = distance estimate of the branch itself"))):
    m = RUNS[tag]
    axes[0, col].imshow(picture(m["res"]), origin="lower", extent=EXT, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=8.5)
    axes[1, col].imshow(seam_overlay(picture(m["res"]), m["se"], m["se_all"]), origin="lower", extent=EXT, interpolation="nearest")
    axes[1, col].set_title("its seams: where the fronts meet (%d edges in use)" % m["row"]["seam_edges"], fontsize=8.5)
fig.suptitle("Fast marching from the right edge inwards (variant 3). Seam levels coloured as before; dark blue: not in use", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E4_floods")

# %% [markdown]
# Reading the figure and the numbers:
#
# - **The seams are where the fronts meet.** The flood runs round each decoration on both sides, and the two fronts carry different branches when they close behind it. The seams are lines from the decorations to each other and to the edge of the window: a forest, as P3 says.
# - **An order taken from the lift imports the lift's seams (3a).** The lift's escape count is itself torn along the lift's seams, so the flood stops there and resumes on the other side later. The level-2 seam on $\operatorname{Im}\gamma = 2\pi/3$ reappears in the second panel, and the big arcs of the seam tree in the first. Seam edges in use: 17,115 and 15,167, against 23,448 for the lift.
# - **A key of the branch itself gives the fewest seams of any rule (3b):** 8,310 edges (count) and 7,710 (distance estimate), a third of the lift's.
# - **And it erases the fractal.** In the two right-hand pictures the decorations are almost gone. On the 759 pixels that carry the lift's decorations the median escape count is 12.3 and 8.5, against 22.3 under the lift. Only 161 and 124 pixels of the window do not escape, against 6,484. The escape count is lower than the lift's on 30.5 % and 39.4 % of the pixels, and higher on 0.7 % and 2.7 %.
# - **Why.** A decoration sits where some $z_m$ of the branch comes near zero. Which points those are depends on the branch beyond the first seam (E2: the centres depend on the rule). A pixel that can be reached round two sides of a centre has two branches on offer, and a flood ordered by the escape count takes the one on which nothing happens there. The order of propagation does not just place the seams. It selects the picture.
# - **So P6 is refuted, and the price is named.** A neighbour rule can have fewer seams than the lift, by a factor of three. It gets there by choosing, pixel by pixel, the branch with the least structure.
#
# ### Results 6: variant 4, the hybrid, and the scoreboard
#
# The hybrid is the row march with a budget of steps per edge. A pixel whose edge is not resolved within the budget is reset to the pointwise lift (`rule="hybrid"`), so an unresolved step cannot hand a random branch down the row.
#
# The table then scores every rule on the test window with the cut metric of E1 at its defaults. For the three pointwise rules the 1200 px field is the rule at 1200 px, as in E3. For a marched branch it is the same branch, continued by `sl.refine_branch`. "Seen" is the number of eligible seam edges across which the escape count jumps by more than 0.25.

# %%
# Variant 4: the row march with a step budget; a pixel whose edge is not resolved within it falls back to the lift.
print("hybrid: rows from infinity, reset to the pointwise lift when an edge needs more than `budget` steps")
for budget in (1, 4, 16, 64, 256):
    run_tree("4 hybrid, budget %d" % budget, TREES["rows"], rule="hybrid", budget=budget)
    report("4 hybrid, budget %d" % budget)
    print("        pixels reset to the lift: %d" % RUNS["4 hybrid, budget %d" % budget]["row"]["reset_pixels"])


# The scoreboard. For a marched branch the 1200 px field is the SAME branch, continued from each 600 px pixel to the four
# fine pixels inside it (sl.refine_branch): the cut metric must see one function at both resolutions.
def score(tag):
    m = RUNS[tag]
    fine = sl.refine_branch(m["gamma"], m["itin"], G12, P, n_trust_lo=m["n_trust"], budget=FULL)
    mu_hi = sl.branch_escape(fine["gamma"], P, fine["itin"], MAX_ITER, full=False)["mu"]
    metric = sl.cut_metric(m["res"]["mu"], mu_hi)
    st, _, _ = seam_table(m["gamma"], m["itin"], m["n_trust"], m["res"], parent=m["parent"], metric=metric, se=m["se_all"])
    m["row"].update(st)
    m["row"].update({"cut_edges": metric["cut_edges"], "eligible_edges": metric["eligible_edges"], "exterior_edges": metric["exterior_edges"],
                     "cut_fraction": metric["cut_fraction"]})
    m["metric"] = metric
    return m["row"]


def pointwise_row(tag, lo, hi, lvl_h, lvl_v):
    """A pointwise rule: fields at 600 and 1200 px, and its seams from side codes (levels up to 40, as in E3)."""
    metric = sl.cut_metric(lo["mu"], hi["mu"])
    n = lo["n"]
    ext_h, ext_v = (n[:, :-1] > 0) & (n[:, 1:] > 0), (n[:-1, :] > 0) & (n[1:, :] > 0)
    sh, sv = lvl_h > 0, lvl_v > 0
    jm = edge_values(lo["mu"], metric["elig_h"] & sh, metric["elig_v"] & sv)
    return {"variant": tag, "seconds": 0.0, "evaluations_per_pixel": 1.0, "escaped_share": float((n > 0).mean()),
            "cut_edges": metric["cut_edges"], "eligible_edges": metric["eligible_edges"], "exterior_edges": metric["exterior_edges"],
            "cut_fraction": metric["cut_fraction"], "seam_edges": int(sh.sum() + sv.sum()),
            "seam_edges_exterior": int((sh & ext_h).sum() + (sv & ext_v).sum()), "seam_edges_eligible": int(jm.size),
            "seam_edges_seen": int((jm > 0.25).sum()), "seam_median_jump": float(np.median(jm)),
            "cut_edges_on_a_seam": int((metric["cut_h"] & sh).sum() + (metric["cut_v"] & sv).sum())}


board = []
lo = {"mu": mu_p, "n": n_p}
hi = {"mu": sl.principal_escape(np.exp(G12), P, MAX_ITER)[0]}
board.append(pointwise_row("principal branch (E1)", lo, hi, *sl.principal_loci(np.exp(G6), P, n_p, 40)))
lo = sl.lifted_escape(G6, P, MAX_ITER, anchor="c", full=False, n_codes=40)
hi = sl.lifted_escape(G12, P, MAX_ITER, anchor="c", full=False)
board.append(pointwise_row("c-anchored (E3)", lo, hi, *sl.first_crossing_level(lo["codes"])))
lo = sl.lifted_escape(G6, P, MAX_ITER, backend="exact", full=False, n_codes=40)
by_codes = pointwise_row("pointwise lift (E3)", lo, LIFT12, *sl.first_crossing_level(lo["codes"]))
metric_lift = sl.cut_metric(LIFT6["mu"], LIFT12["mu"])
lift_row, _, _ = seam_table(G6, ZERO6, None, LIFT6, metric=metric_lift, se=LIFT_SE_ALL)        # the lift's seams, found as for the marched branches
lift_row.update({"variant": "pointwise lift (E3)", "seconds": 0.0, "evaluations_per_pixel": 1.0, "escaped_share": float((LIFT6["n"] > 0).mean()),
                 "cut_edges": metric_lift["cut_edges"], "eligible_edges": metric_lift["eligible_edges"],
                 "exterior_edges": metric_lift["exterior_edges"], "cut_fraction": metric_lift["cut_fraction"],
                 "seam_edges_by_side_codes_40_levels": by_codes["seam_edges"], "seam_edges_seen_by_side_codes": by_codes["seam_edges_seen"]})
board.append(lift_row)
del lo, hi
SCORED = ("2 rows from infinity", "2' columns, from below", "2n naive, neighbour known to |z| = 1e20",
          "1 inside-out, breadth first", "1 inside-out, distance estimate first") + flood_tags + (
          "4 hybrid, budget 1", "4 hybrid, budget 256")
t0 = time.time()
for tag in SCORED:
    board.append(score(tag))
print("\nscoreboard on the test window (600 px; cut metric of E1 with the 1200 px field of the same branch; scored in %.0f s)" % (time.time() - t0))
print("  %-46s cut edges   eligible   seam edges  of all sheets  between escaping  eligible   seen  median jump  escaping  eval/px" % "rule")
for r in board:
    print("  %-46s %7d   %8d     %7d      %7s        %7d      %6d  %6d      %6.3f    %.4f   %5.2f"
          % (r["variant"], r["cut_edges"], r["eligible_edges"], r["seam_edges"], r.get("seam_edges_of_all_sheets", "-"), r["seam_edges_exterior"],
             r["seam_edges_eligible"], r["seam_edges_seen"], r["seam_median_jump"], r["escaped_share"], r["evaluations_per_pixel"]))
print("  (seam edges: those in use. Principal and c-anchored rule: from side codes up to level 40, as in E3; all others by continuation at %d levels. By side codes the lift has %d)"
      % (N_C, by_codes["seam_edges"]))
E4["scoreboard"] = board
E4["variants"] = [RUNS[tag]["row"] for tag in RUNS]

# %% [markdown]
# Reading the table:
#
# - **The hybrid is the worst rule on the board.** With a budget of 1 it resets 13,325 pixels and has 10,401 cut edges, against 3,857 for the lift and 3,243 for the row march it is built from. Every reset is a step from one branch to another in the middle of a row, and that seam has the full strength of a seam of the lift (median jump 2.9). With a budget of 256 it resets 924 pixels and still has 5,387 cut edges.
# - **Seam edges and cut edges rank the rules differently, as in E3.** The row march has six times the seam edges of the lift (150,214 against 23,448) and fewer cut edges (3,243 against 3,857): its seams are many and faint (median jump 0.009), the lift's are few and strong (3.5). The principal branch and the c-anchored rule have the fewest cut edges of all (607 and 87) and over 110,000 seam edges each; they also leave 45 % of this window non-escaping, so they are scored on half the area.
# - **Among the rules that propagate, fast marching with its own key is best on both counts:** 925 and 1,059 cut edges, a quarter of the lift's, and a third of its seam edges.
# - **Inside-out is not better than the lift on either count**: 4,629 and 3,904 cut edges, 111,363 and 51,446 seam edges. These rows are the 28-level runs, with the pointwise rule beyond; all 200 levels at this resolution would take minutes per tree.
# - **The cost.** A marched pixel costs 5.4 to 8.8 orbit evaluations against 1 for a pointwise rule. The march is also sequential: 4 to 6 s for this window on one core in the run shown here, where the lift's kernel takes a fraction of a second on twelve.
#
# ### Results 7: what it costs
#
# Three measurements. First, a budget of steps per edge: how many edges stay unresolved, and how many pixels get their branch through one of them. Second, where the steps go. Third, how the need for steps depends on the number of levels carried.

# %%
# What it costs. (a) The budget: how many edges stay unresolved, and how many pixels inherit their branch through one.
budget_rows = []
print("steps allowed per edge against unresolved edges and the pixels that got their branch through one (share of all pixels)")
print("  tree                              budget   unresolved edges   handed down through one   evaluations / px      s")
for name, tree, full_tag in (("rows from infinity", TREES["rows"], "2 rows from infinity"),
                             ("flood, order = the lift's count", TREES["flood, lift's count"], "3a flood, order = the lift's count"),
                             ("inside-out, breadth first", TREES["inside, breadth first"], "1 inside-out, breadth first")):
    for budget in (0, 64, FULL):
        if budget == FULL:
            m = RUNS[full_tag]
            seconds = m["seconds"]
        else:
            t0 = time.time()
            m = sl.march_branch(G6, P, N_C, tree[0], tree[1], budget=budget)
            seconds = time.time() - t0
        unresolved = m["status"] == sl.MARCH_UNRESOLVED
        taint = sl.tree_inherit(tree[0], tree[1], unresolved)
        budget_rows.append({"tree": name, "budget": budget, "unresolved_edges": int(unresolved.sum()), "handed_down_share": float(taint.mean()),
                            "evaluations_per_pixel": float(m["evals"].mean()), "largest_number_of_steps": int(m["substeps"].max()),
                            "seconds": seconds})
        print("  %-32s %6d        %6d              %.4f                %5.2f         %5.1f"
              % (name, budget, unresolved.sum(), taint.mean(), m["evals"].mean(), seconds))
E4["budget"] = budget_rows

# (b) Where the steps go: D = max_n |dL_n / dgamma| of the marched branch, and the steps the row march took.
dif = sl.lift_difficulty(rows["gamma"], P, N_C, itin=rows["itin"])
predicted = np.maximum(1.0, H * dif["d"] / 0.25)
taken = rows["substeps"]
many = (rows["status"] == sl.MARCH_OK) & (taken >= 2)
ratio = taken[many] / predicted[many]
cost = {"edges_with_two_or_more_steps": int(many.sum()), "share_of_edges_with_one_step": float((taken[:, :-1] == 1).mean()),
        "steps_over_hD_over_tol_median_p10_p90": [float(np.median(ratio))] + [float(v) for v in np.percentile(ratio, [10, 90])],
        "log_correlation": float(np.corrcoef(np.log(taken[many]), np.log(predicted[many]))[0, 1]),
        "largest_number_of_steps_on_an_edge": int(taken.max()), "total_steps": int(taken.sum()), "pixels": int(G6.size)}
print("\nrow march: %.1f %% of the edges take one step; on the %d that take more, steps / (h D / tol): median %.2f (10 %% %.2f, 90 %% %.2f), correlation of the logarithms %.3f; most steps on one edge %d"
      % (100 * cost["share_of_edges_with_one_step"], many.sum(), *cost["steps_over_hD_over_tol_median_p10_p90"], cost["log_correlation"], taken.max()))
# D next to a centre: the logarithm of z_m has a pole of dw there
near_rows = []
for dist in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
    d = sl.lift_difficulty(np.array([[2j * math.pi / 3 + dist * cmath.exp(0.7j)]]), P, 4)["d"][0, 0]
    near_rows.append({"distance": dist, "D": float(d), "D_times_distance": float(d * dist)})
print("D at the distance r from the level-2 centre (4 levels): " + ",  ".join("r = %.0e: D r = %.3f" % (r_["distance"], r_["D_times_distance"]) for r_ in near_rows))
cost["near_the_level_2_centre"] = near_rows
# by escape index of the branch
by_index = []
n_b = rows["res"]["n"]
for lo_n in (8, 11, 14, 17, 20, 23, 26):
    sel = (n_b == lo_n) & np.isfinite(dif["d"])
    by_index.append({"escape_index": lo_n, "pixels": int(sel.sum()), "median_D": float(np.median(dif["d"][sel])),
                     "share_needing_more_than_1_step": float((H * dif["d"][sel] / 0.25 > 1).mean()),
                     "share_needing_more_than_64": float((H * dif["d"][sel] / 0.25 > 64).mean())})
print("by escape index n of the branch: " + ";  ".join("n = %d: median D %.1f, more than one step on %.1f %%" % (r_["escape_index"], r_["median_D"], 100 * r_["share_needing_more_than_1_step"]) for r_ in by_index))
cost["by_escape_index"] = by_index
# by depth, for the pointwise lift: share of the window whose edge needs more than B steps
depth_rows = []
print("share of the pixels whose edge needs more than B steps (h D_N / tol, pointwise lift), by the number N of levels carried")
print("    N     B = 1       4      16      64     256    1024")
for n_lev in (8, 12, 16, 20, 24, 28):
    d = sl.lift_difficulty(G6, P, n_lev)["d"]
    shares = [float((H * d / 0.25 > b).mean()) for b in (1, 4, 16, 64, 256, 1024)]
    depth_rows.append({"levels": n_lev, "share_above_1_4_16_64_256_1024": shares})
    print("   %2d   %s" % (n_lev, "  ".join("%.4f" % v for v in shares)))
cost["by_depth"] = depth_rows
d12 = sl.lift_difficulty(G12, P, N_C)["d"]
cost["resolution"] = {"share_above_1_at_600": float((H * DIFF6["d"] / 0.25 > 1).mean()), "share_above_1_at_1200": float((0.5 * H * d12 / 0.25 > 1).mean()),
                      "share_above_64_at_600": float((H * DIFF6["d"] / 0.25 > 64).mean()), "share_above_64_at_1200": float((0.5 * H * d12 / 0.25 > 64).mean())}
print("at twice the resolution (1200 px): more than one step on %.4f of the edges (600 px: %.4f), more than 64 on %.4f (%.4f)"
      % (cost["resolution"]["share_above_1_at_1200"], cost["resolution"]["share_above_1_at_600"], cost["resolution"]["share_above_64_at_1200"],
         cost["resolution"]["share_above_64_at_600"]))
del d12
# beyond the float64 horizon: |dL_n / dgamma| on winding orbits, with mpmath
wind = np.nonzero((cls_lift == 2).ravel())[0]
mp_rows = []
with mp.workdps(60):
    for q in np.random.default_rng(5).choice(wind, 6, replace=False):
        gm, pm = mp.mpc(G6.flat[q]), mp.mpf(5) / 2
        w, dw, size = gm, mp.mpc(1), {}
        for n in range(1, 81):
            x = mp.exp(gm - pm * w)
            dl = x / (1 + x) * (1 - pm * dw)
            size[n] = float(abs(dl))
            w, dw = pm * w + mp.log(1 + x), pm * dw + dl
        mp_rows.append({"gamma": complex(gm), "dL_at_10_20_40_60_80": [size[k] for k in (10, 20, 40, 60, 80)],
                        "largest_up_to_80": max(size.values())})
print("winding orbits of the lift, mpmath with 60 digits, |dL_n / dgamma| at n = 10, 20, 40, 60, 80 (the angle itself grows like 2.5^n):")
for r_ in mp_rows:
    print("    gamma = %.4f%+.4fi:  %s   largest up to 80: %.0f" % (r_["gamma"].real, r_["gamma"].imag, "  ".join("%7.1f" % v for v in r_["dL_at_10_20_40_60_80"]), r_["largest_up_to_80"]))
cost["winding_orbits_mpmath"] = mp_rows
E4["cost"] = cost

fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.6))
with np.errstate(divide="ignore"):
    im = axes[0].imshow(np.log2(np.maximum(taken, 1)), origin="lower", extent=EXT, cmap="magma", vmin=0, vmax=10, interpolation="nearest")
axes[0].set_title("row march: steps taken on the edge to each pixel ($\\log_2$)", fontsize=9)
fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.02)
with np.errstate(divide="ignore", invalid="ignore"):
    im = axes[1].imshow(np.log2(np.maximum(predicted, 1.0)), origin="lower", extent=EXT, cmap="magma", vmin=0, vmax=10, interpolation="nearest")
axes[1].set_title("predicted: $h\\,D / tol$, $D = \\max_n |dL_n/d\\gamma|$ ($\\log_2$)", fontsize=9)
fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.02)
for name, style in (("rows from infinity", "o-"), ("flood, order = the lift's count", "s-"), ("inside-out, breadth first", "^-")):
    pts = [r_ for r_ in budget_rows if r_["tree"] == name]
    axes[2].plot([max(r_["budget"], 0.5) for r_ in pts], [max(r_["handed_down_share"], 1e-6) for r_ in pts], style, label=name, ms=5)
axes[2].set_xscale("log")
axes[2].set_yscale("log")
axes[2].set_xlabel("steps allowed per edge (0 drawn at 0.5)")
axes[2].set_ylabel("share of pixels whose branch passed an unresolved edge (0 drawn at 1e-6)")
axes[2].set_title("where the unresolved edges sit in the tree", fontsize=9)
axes[2].legend(fontsize=7.5, loc="lower left")
axes[2].grid(alpha=0.3)
for ax in axes[:2]:
    ax.set_xlabel(r"Re $\gamma$")
axes[0].set_ylabel(r"Im $\gamma$")
fig.tight_layout()
sl.save_fig(fig, "E4_cost")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the tables and the figure:
#
# - **Every edge of the window can be resolved, and cheaply.** With 16,384 steps allowed no edge is left unresolved on any tree; the most that one edge took in the row march is 5,353. The whole march then costs 6.4 to 6.7 orbit evaluations per pixel, against 3.0 to 3.5 with a budget of 64. 93.0 % of the edges take a single step.
# - **The steps go to the centres, and the price of a near miss is logarithmic.** On the 32,768 edges of the row march that take more than one step, the number of steps is 1.66 times $h\,D/\text{tol}$ (median; 1.09 to 2.67 for the middle 80 %). Next to a centre $D\,r \to p$, $r$ being the distance (2.503 at $r = 10^{-3}$, 2.500 from $10^{-4}$ on): the derivative of $\log z_m$ has a simple pole there, and the next level multiplies it by $p$. One centre passed at the distance $\delta$ therefore costs about $(2p/\text{tol})\,\ln(h/\delta)$ steps, not $1/\delta$. An edge is expensive only where centres are dense along its whole length: the 5,353 steps of the most expensive one correspond to a centre within about 1/300 of a pixel all the way. The two maps in the figure show the same rings round the same centres.
# - **It grows with the depth, slowly, and levels off.** The share of pixels whose edge needs more than one step is 2.2 % with 8 levels carried, 4.9 % with 12, 6.4 % with 16 and 7.3 % with 24 and with 28. More than 64 steps: 0.02 % at 12 levels, 0.24 % at 28. By escape index the median $D$ rises from 3.7 at $n = 8$ to 47 at $n = 26$, about 15 % per level and not the factor $p$ per level that P4 assumed.
# - **Winding orbits do not make it explode either.** Their angle grows like $2.5^{\,n}$, but $\lvert dL_n/d\gamma\rvert$ does not: at six winding pixels it lies between 1 and 1,129 at the levels 10, 20, 40, 60 and 80, and its largest value at any level up to 80 is 12,308 (`mpmath`, 60 digits). This is the patch structure of E3 seen from another side: the sheet index is constant on a patch, so its derivative is zero there.
# - **Finer pixels help.** At 1200 px 4.4 % of the edges need more than one step, against 7.3 % at 600 px.
# - **What a budget spoils depends on the tree.** With 64 steps per edge 2,409 edges of the row tree stay unresolved, 2,503 of the flood and 1,644 of the inside-out tree: about the same. The pixels that get their branch *through* one of them are 25.2 %, 5.7 % and 67.6 %. From the inside every path to the exterior crosses the zone of dense centres first, and passes its error on to everything beyond; from the outside that zone comes last, and the error stays at the leaves of the tree.
# - **P4 is refuted, and so is the plan's "the cost explodes near the boundary", at this depth.** Depth is the open flank. The number of centres grows 2.7 times per level (E2), so the edges that pass close to one keep multiplying, while the steps per close pass do not. Results 4 has the one measurement beyond 28 levels: on the inside-out tree 200 levels cost 2.6 times the evaluations of 28 and leave 40 edges unresolved. On winding orbits no measurement is possible without a continuation step that keeps the sheet index exact.
#
# ### Results 8: scene A, in the c-plane
#
# The benchmark picture of E1 and E3: $\lvert\operatorname{Re} c\rvert,\ \lvert\operatorname{Im} c\rvert < 2$, 600 px. The seeds are the pixels on the border of the picture, which lies outside the seam-free radius. The marcher carries the sheet of $\gamma = \log c$ along the tree, so the flood closes round the origin wherever its fronts meet. The second panel is variant 2 in this view: the rows of an unrolled grid (500 × 1440, $0.2 < \lvert c\rvert < 1.82$) are marched from the outside, and each pixel of the c-plane looks its value up there.

# %%
# Scene A: the c-plane view, |Re c|, |Im c| < 2. The trees are seeded on the border of the picture, which lies outside
# the seam-free radius; the sheet of gamma = log c is carried along the tree, so the picture closes around the origin.
c_a, EXT_A = sl.scene_grid("A", 600)
c_a12, _ = sl.scene_grid("A", 1200)
g_a, g_a12 = np.log(c_a), np.log(c_a12)
lift_a = sl.lifted_escape(g_a, P, MAX_ITER, backend="exact", n_codes=40)
lift_a12 = sl.lifted_escape(g_a12, P, MAX_ITER, backend="exact", full=False)
border = np.zeros(c_a.shape, dtype=bool)
border[0, :] = border[-1, :] = border[:, 0] = border[:, -1] = True
SEEDS_A = np.nonzero(border.ravel())[0]
by_codes_a = pointwise_row("pointwise lift (E3)", lift_a, lift_a12, *sl.first_crossing_level(lift_a["codes"]))
metric_a = sl.cut_metric(lift_a["mu"], lift_a12["mu"])
lift_a_row, lift_a_se, lift_a_se_all = seam_table(g_a, np.zeros(g_a.shape + (N_C - 1,), dtype=np.int8), None, lift_a, metric=metric_a)
lift_a_row.update({"variant": "pointwise lift (E3)", "seconds": 0.0, "evaluations_per_pixel": 1.0, "escaped_share": float((lift_a["n"] > 0).mean()),
                   "cut_edges": metric_a["cut_edges"], "eligible_edges": metric_a["eligible_edges"], "exterior_edges": metric_a["exterior_edges"],
                   "cut_fraction": metric_a["cut_fraction"], "seam_edges_by_side_codes_40_levels": by_codes_a["seam_edges"],
                   "seam_edges_exterior_by_side_codes": by_codes_a["seam_edges_exterior"]})
scene_rows = [lift_a_row]
SCENE = {"pointwise lift (E3)": (lift_a, lift_a_se, lift_a_se_all)}
for tag in ("3a flood, order = the lift's count", "3b fast marching, key = own count"):
    t0 = time.time()
    if tag.startswith("3a"):
        tree = sl.tree_priority(np.where(lift_a["n"] > 0, lift_a["mu"], 1e6), SEEDS_A)
        m = sl.march_branch(g_a, P, N_C, tree[0], tree[1], budget=FULL)
        parent = tree[1]
    else:
        m = sl.march_flood(g_a, P, N_C, SEEDS_A, key="count", budget=FULL)
        parent = m["parent"]
    seconds = time.time() - t0
    res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER)
    fine = sl.refine_branch(m["gamma"], m["itin"], g_a12, P, n_trust_lo=m["n_trust"], budget=FULL)
    metric = sl.cut_metric(res["mu"], sl.branch_escape(fine["gamma"], P, fine["itin"], MAX_ITER, full=False)["mu"])
    st, se, se_all = seam_table(m["gamma"], m["itin"], m["n_trust"], res, parent=parent, metric=metric)
    sheets = np.rint((m["gamma"].imag - g_a.imag) / TWO_PI)
    row = {"variant": tag, "seconds": seconds, "evaluations_per_pixel": float(m["evals"].mean()), "escaped_share": float((res["n"] > 0).mean()),
           "cut_edges": metric["cut_edges"], "eligible_edges": metric["eligible_edges"], "exterior_edges": metric["exterior_edges"],
           "cut_fraction": metric["cut_fraction"], "unresolved_steps": int((m["status"] == sl.MARCH_UNRESOLVED).sum()),
           "seam_edges_of_level_1": int((se["lvl_h"] == 1).sum() + (se["lvl_v"] == 1).sum()),
           "level_1_seam_edges_cut": int((metric["cut_h"] & (se["lvl_h"] == 1)).sum() + (metric["cut_v"] & (se["lvl_v"] == 1)).sum()),
           "sheets_of_gamma": sorted(set(sheets[np.isfinite(sheets)].astype(int).ravel().tolist()))}
    row.update(st)
    scene_rows.append(row)
    SCENE[tag] = (res, se, se_all)
print("scene A (c-plane, 600 px, 200 levels)")
print("  %-40s cut edges   eligible   seam edges  between escaping  eligible   seen   escaping  eval/px" % "rule")
for r in scene_rows:
    print("  %-40s %7d   %8d     %7d        %7d      %6d  %6d    %.4f   %5.2f"
          % (r["variant"], r["cut_edges"], r["eligible_edges"], r["seam_edges"], r["seam_edges_exterior"], r["seam_edges_eligible"],
             r["seam_edges_seen"], r["escaped_share"], r["evaluations_per_pixel"]))
print("  (seams by continuation at %d levels; by side codes up to level 40, as in E3, the lift has %d seam edges, %d of them between escaping pixels)"
      % (N_C, by_codes_a["seam_edges"], by_codes_a["seam_edges_exterior"]))
for r in scene_rows[1:]:
    print("  %s: sheets of gamma used %s; seam edges of level 1 (gamma itself on two sheets): %d, of which cut edges %d; unresolved steps %d"
          % (r["variant"], r["sheets_of_gamma"], r["seam_edges_of_level_1"], r["level_1_seam_edges_cut"], r["unresolved_steps"]))

# rays from infinity in the c-plane: march the rows of an unrolled grid, then look each c-pixel up in it
N_RE, N_IM = 500, 1440                                           # 0.0044 per pixel both ways
g_ray, ext_ray = sl.grid_gamma((-1.6, 0.6), (-math.pi, math.pi), N_RE, N_IM)
t0 = time.time()
tree = sl.tree_sweep(g_ray.shape, "left")
m_ray = sl.march_branch(g_ray, P, N_C, tree[0], tree[1], budget=64)
res_ray = sl.branch_escape(m_ray["gamma"], P, m_ray["itin"], MAX_ITER)
se_ray_all = sl.branch_seam_levels(m_ray["gamma"], P, m_ray["itin"], m_ray["n_trust"], budget=64)
se_ray = sl.seams_in_use(se_ray_all, res_ray["n"])
jj = np.clip(np.floor((g_a.imag + math.pi) / (TWO_PI / N_IM)).astype(int), 0, N_IM - 1)
ii = np.floor((g_a.real + 1.6) / (2.2 / N_RE)).astype(int)
ring = (ii >= 0) & (ii < N_RE)                                   # 0.2 < |c| < 1.82: elsewhere the lift (no seam outside, nothing escapes inside)
ray_img = picture(lift_a)
ray_img[ring] = picture(res_ray)[jj[ring], ii[ring]]
ray_overlay = 0.4 * ray_img
ray_overlay[ring & seam_pixels(se_ray_all)[jj, np.clip(ii, 0, N_RE - 1)]] = (0.16, 0.24, 0.5)
ray_overlay[ring & seam_pixels(se_ray)[jj, np.clip(ii, 0, N_RE - 1)]] = (1.0, 1.0, 0.2)
ray_esc = np.where(ring, (res_ray["n"] > 0)[jj, np.clip(ii, 0, N_RE - 1)], lift_a["n"] > 0)
rays = {"grid": [N_RE, N_IM], "seconds": time.time() - t0, "budget": 64, "unresolved_steps": int((m_ray["status"] == sl.MARCH_UNRESOLVED).sum()),
        "seam_edges_on_the_unrolled_grid": int((se_ray["lvl_h"] > 0).sum() + (se_ray["lvl_v"] > 0).sum()),
        "seam_edges_of_all_sheets": int((se_ray_all["lvl_h"] > 0).sum() + (se_ray_all["lvl_v"] > 0).sum()),
        "of_which_between_rows": int((se_ray["lvl_v"] > 0).sum()), "row_pairs_separated_at_the_inner_edge": int((se_ray_all["lvl_v"][:, 0] > 0).sum()),
        "row_pairs": N_IM - 1, "escaped_share_in_the_c_plane": float(ray_esc.mean())}
print("rays from infinity: unrolled grid %d x %d (0.2 < |c| < 1.82), %.0f s; seam edges in use %d (of all sheets %d), of which between rows %d; %d of %d pairs of rays are on different branches at |c| = 0.2; escaping share of the c-plane picture %.4f"
      % (N_RE, N_IM, rays["seconds"], rays["seam_edges_on_the_unrolled_grid"], rays["seam_edges_of_all_sheets"], rays["of_which_between_rows"], rays["row_pairs_separated_at_the_inner_edge"], N_IM - 1, rays["escaped_share_in_the_c_plane"]))
E4["scene_A"] = {"rows": scene_rows, "rays": rays}

fig, axes = plt.subplots(2, 4, figsize=(13.5, 7.0))
for col, (title, img, over) in enumerate((
        ("pointwise lift (E3)", picture(lift_a), seam_overlay(picture(lift_a), lift_a_se, lift_a_se_all)),
        ("rays from infinity", ray_img, ray_overlay),
        ("flood, order = the lift's count", picture(SCENE["3a flood, order = the lift's count"][0]),
         seam_overlay(picture(SCENE["3a flood, order = the lift's count"][0]), *SCENE["3a flood, order = the lift's count"][1:])),
        ("fast marching, key = own count", picture(SCENE["3b fast marching, key = own count"][0]),
         seam_overlay(picture(SCENE["3b fast marching, key = own count"][0]), *SCENE["3b fast marching, key = own count"][1:])))):
    axes[0, col].imshow(img, origin="lower", extent=EXT_A, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=9)
    axes[1, col].imshow(over, origin="lower", extent=EXT_A, interpolation="nearest")
    axes[1, col].set_title("its seams" + (" (orange: level 1)" if col >= 2 else " (yellow: in use)" if col == 1 else ""), fontsize=9)
for ax in axes.ravel():
    ax.set_xlim(-1.7, 1.3)
    ax.set_ylim(-1.5, 1.5)
fig.suptitle(r"Scene A: $z^{2.5} + c$ in the c-plane (the part $-1.7 < $ Re $c < 1.3$, $|$Im $c| < 1.5$ of it)", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E4_scene_A")

# %% [markdown]
# Reading the figure and the table:
#
# - **Radial slits behind every centre.** This is the picture that the prediction describes. Continued along rays from infinity, each decoration casts a slit towards the origin, and the slits of the deeper centres fill the space between. On the unrolled grid 392,436 edges between neighbouring rays are seams in use, and at $\lvert c\rvert = 0.2$ all but one of the 1,439 pairs of neighbouring rays are on different branches. 96.1 % of the picture escapes (lift: 95.0 %). (This grid was marched with 64 steps per edge to keep the run short; 5,112 of its 720,000 edges stay unresolved.)
# - **The floods have no more to offer here than on the test window.** Cut edges: 813 for the lift, 796 for the flood in the lift's order, 761 for fast marching with its own key. Seam edges in use between escaping pixels: 10,618, 9,301 and 5,044. In this picture most of the lift's seams lie in the unresolved rim of the set, so there is little for the metric to gain.
# - **A seam of level 1 appears, and it has to.** For non-integer $p$ one turn round $c = 0$ changes $z_2 = c^{\,p} + c$. A branch that is continuous along every tree edge must therefore be cut once between the origin and infinity. The flood in the lift's order is mirror symmetric and puts that cut on the negative real axis (450 edges, none of them a cut edge: the symmetry of E1 hides it). Fast marching breaks its ties arbitrarily, and its cut wanders through the upper half plane (1,276 edges, 402 of them cut edges). The lift has the same cut in the same hidden place: it is the cut of $\operatorname{Log} c$ itself.
# - **Fast marching erases the decorations here too**: the two groups at the upper and lower left are gone from the fourth panel, and the non-escaping set is a round blob.

# %%
# Hand-over files.
def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


sl.add_candidate("E4_radial_slits", "E4",
                 {"map": "power", "p": 2.5, "view": "c", "center": [-0.2, 0.0], "width": 3.0, "max_iter": 200,
                  "branch": "continuation along rays from infinity (sl.march_branch on the rows of an unrolled grid, tree_sweep 'left')",
                  "levels_carried": N_C, "backend": "exact", "colouring": "smooth escape count"},
                 thumb(ray_img[75:525, 45:495], "E4_cand_radial_slits", (480, 480)),
                 "Branch consistency along every ray from infinity: a radial slit behind each centre, down to the origin. "
                 "What 'follow your neighbour' does when the neighbour is the next pixel outwards.")
sl.add_candidate("E4_inside_out", "E4",
                 {"map": "power", "p": 2.5, "view": "gamma (unrolled)", "re": list(WINDOW[0]), "im": list(WINDOW[1]), "max_iter": 200,
                  "branch": "continued from a trapped pixel outwards, smallest distance estimate first (sl.tree_priority, sl.march_branch)",
                  "levels_carried": N_C, "backend": "exact", "colouring": "smooth escape count, winding brown"},
                 thumb(picture(inside_de["res"]), "E4_cand_inside_out", (390, 510)),
                 "The same window as E3_seam_tree, on the branch of a pixel deep inside: the body of the set comes back, "
                 "and the exterior is combed by the order of visit.")
sl.add_candidate("E4_erased", "E4",
                 {"map": "power", "p": 2.5, "view": "gamma (unrolled)", "re": list(WINDOW[0]), "im": list(WINDOW[1]), "max_iter": 200,
                  "branch": "fast marching from the right edge, key = escape count of the branch itself (sl.march_flood, key='count')",
                  "levels_carried": N_C, "backend": "exact", "colouring": "smooth escape count"},
                 thumb(picture(RUNS["3b fast marching, key = own count"]["res"]), "E4_cand_erased", (390, 510)),
                 "The same window again, each pixel on the branch that lets it escape soonest: the fewest seams of any rule, "
                 "and almost no fractal left.")
E4["defaults"] = {"levels_carried": N_C, "tolerance": 0.25, "full_budget": FULL, "theta_safe": sl.MARCH_THETA_SAFE,
                  "renderer": "sl.branch_escape (exact sheet index, the itinerary applied, the pointwise rule beyond it)",
                  "fine_field_for_the_cut_metric": "sl.refine_branch"}
sl.save_result("E4", E4)
print("wrote results/E4.json and three gallery candidates")

# %% [markdown]
# **Verdict.**
#
# **Can propagating branches from pixel to pixel remove what E3 leaves? No. It moves the seams, and the picture goes with them.**
#
# - *No tree is free of seams.* Eight trees were run on the test window with every edge resolved. The fewest seam edges in use are 7,710 (fast marching with its own key), the most 150,214 (rays from infinity); the lift has 23,448. This is C4: around every centre the continuation has non-trivial monodromy (E2), so a branch that is continuous along a tree must break on some edge of every loop round a centre.
# - *From infinity the seams become slits behind the centres.* Between 784 pairs of neighbouring rays a slit starts at 740 places and ends at none. Its head is a zero of $z_m$ of the continued branch (within 2 px at 1,046 of 1,127 places). In the c-plane the slits are radial and fill the picture inside the first decorations.
# - *The picture depends on the order.* The share of the window that escapes is 54.5 % under the principal rule, 68.6 % continued from the inside (86.2 % if the continuation stops after 28 levels), 98.6 % under the lift, 99.8 % along rays from infinity and 99.97 % under fast marching. These are five pictures of one map on one window. A decoration exists on a branch where some $z_m$ comes near zero, and beyond the first seam that depends on the branch. A flood ordered by the escape count takes, wherever it has a choice, the branch without the decoration.
# - *For integer $p$ none of this happens*: every tree gives the classic picture on 57,600 of 57,600 pixels, with thousands of seams in $w$ and none in $z$. The trouble is not in the method.
#
# **Is the feasibility worry justified? Not as a matter of cost, and not for the missing data. It is justified as a matter of order.**
#
# - *"In dense regions even that might not be feasible."* At 28 levels every edge of the window resolves, at 6.4 to 8.8 orbit evaluations per pixel. The steps an edge needs are $1.7\,h\,D/\text{tol}$ with $D = p/r$ near a centre, so a near miss costs a logarithm. The share of edges that need more than one step levels off at 7.3 %.
# - *"If iteration count jumps up, one would lack the necessary data."* It jumps up on 4.8 % of the edges. The z-anchored formula of E3 is the right substitute on 84 % of those, and the missing data account for 220 of the 3,991 wrong steps of the naive rule.
# - *"Start inside and slowly move to higher distances."* This is the one choice that does harm. With a budget of 64 steps, 67.6 % of the pixels get their branch through an unresolved step when the march starts inside, 25.2 % along rays from infinity, 5.7 % for a flood from the exterior. And the branch it selects is the one of the body of the set, with the exterior combed along the order of visit.
# - *What does limit it:* one evaluation per pixel is not enough (0.8 % wrong steps leave 30 % of the pixels on another branch); the march is sequential and its result depends on the grid; and depth. Float64 decides only 24 to 27 levels on a winding orbit, and a bounded orbit outside the band has to be continued at every level, or the pointwise rule drops it.
#
# **Claims.**
#
# | Claim | Outcome |
# |---|---|
# | C4, "cuts can be moved but not removed" | Confirmed on eight trees: none without seams, between 7,710 and 150,214 edges. The direction of a slit is the direction the propagation came from |
# | C4, "continuation along rays from infinity turns them into radial slits behind each centre" | Confirmed: 740 slits between 784 pairs of rays, heads at zeros of $z_m$ of the continued branch, none ends |
# | C4, "they accumulate on the boundary" | Not tested here; as E2 left it (supported to level 7) |
# | The plan's "the cost explodes near the boundary" | Refuted at 28 levels: 6.4 to 8.8 evaluations per pixel resolve every edge |
# | C5, "every attracting cycle of the lifted system lies inside the band" (E3) | Holds for the pointwise lift only. Continued from the inside, 31.4 % of the window is bounded, against 13.7 % when the pointwise rule takes over after level 28 |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | A ray carries the lift up to its first seam, another branch after it | Confirmed on 241,134 of 241,134 pixels before, and 229,866 of 229,866 after |
# | P2 | One slit behind each centre of the continued branch, without end | Confirmed: 740 starts, 0 ends, 1,046 of 1,127 heads within 2 px of a zero |
# | P3 | No tree is free of seams; the seams form a forest that joins the centres | Confirmed for every tree. Every seam lies on a non-tree edge in the eight sub-stepped runs. The "exactly when" was not tested loop by loop |
# | P4 | Steps per edge about $h\,D/\text{tol}$, growing geometrically with the escape index | First half confirmed (factor 1.66). Second half refuted: $D$ is $p/r$ near a centre and grows 15 % per level in the median |
# | P5 | Outwards no data is missing; inwards the z-anchored formula is right where $\lvert X_n\rvert$ is small | Confirmed: right on 19,088 of 22,673 edges on which the count jumps up |
# | P6 | No variant has fewer seam edges or cut edges than the lift | Refuted: fast marching has a third of the seam edges and a quarter of the cut edges, and loses the decorations |
#
# **Refuted and abandoned along the way.**
#
# - *"The cost explodes near the boundary"*, and with it the guess that the derivative grows like $p^{\,n}$ on winding orbits. It does not grow there at all (`mpmath`, to level 80).
# - *P6*, see above.
# - *The literal rule on $w_n$* (keep the argument of $z_n$ nearest the neighbour's): 43,533 wrong steps against 3,991.
# - *The hybrid as a compromise.* It is worse than both of its parents: each reset to the lift is a new seam of full strength.
# - *Two independent marches as the two resolutions of the cut metric.* The seams of a tree sit elsewhere on a finer grid, so the persistence test fails on true seams. In exploration this gave 549 cut edges for a flood that has 1,407. Replaced by `sl.refine_branch`.
# - *28 levels as deep enough for every tree.* For the trees that start outside it is: 60 levels give the same picture. For inside-out it cuts the body of the set off at $\operatorname{Im}\gamma = 2\pi/3$ (Results 4).
# - *The band test as the test for winding on a continued branch.* It called 25,666 bounded orbits winding. Classes are read from $B$ here.
# - *A budget of 64 steps as "resolved".* It leaves about 0.5 % of the edges open, which is 5.7 % to 67.6 % of the pixels once handed down. The headline runs allow 16,384.
# - *An order taken from the lift as the order of fast marching.* The lift's fields are torn along the lift's seams, and the flood inherits them. Kept as variant 3a for comparison.
# - *Seam edges counted over every sheet carried.* A sheet that differs at a level after both pixels have escaped changes nothing. For the column march this halves the count (178,641 to 87,063). Replaced by `sl.seams_in_use`.
# - *Side codes as the seam counter for the lift on this window*: 17,351 edges against 23,448 by continuation along each edge.
# - *Rays in the c-plane as a tree on the pixel grid* (largest $\lvert c\rvert$ first): the paths are staircases along the axes and the slits come out horizontal and vertical. Replaced by the rows of an unrolled grid.
# - *A continuation step with an exact sheet index*, which would lift the limit of 24 to 27 levels on winding orbits. Not built.
#
# **Carried forward.**
#
# - **The tools.** `sl.march_branch(gamma, p, n_levels, order, parent, rule, budget)` with the trees `sl.tree_sweep`, `sl.tree_bfs`, `sl.tree_priority`; `sl.march_flood(gamma, p, n_levels, seeds, key)`; `sl.branch_escape(m["gamma"], p, m["itin"], max_iter)` to render; `sl.branch_seam_levels` with `sl.seams_in_use` for the seams; `sl.refine_branch` for a finer grid of the same branch; `sl.lift_difficulty` for $D$ and a distance estimate. Use a budget of 16,384, and 28 levels for $p = 2.5$ when the tree starts outside. A tree that starts inside needs every level of the picture.
# - **For the final solution (F1).** Neighbour continuation is not a repair and should not be the default. The lift stays the reference: one evaluation per pixel, parallel, independent of the grid, the same at every resolution. If a "continuation mode" is offered, the only candidate is fast marching from the exterior with the branch's own escape count as key: a third of the lift's seams, a quarter of its cut edges, seven to nine times its cost, and a picture with fewer decorations. Rays from infinity, inside-out and the hybrid do not belong in it. The comparison table needs the escaping share beside the cut and seam edges, because the rules do not draw the same set.
# - **For E5.** Perturbation from a reference is continuation along the straight segment from the reference to each pixel. That is a tree of the kind measured here, with the reference in place of infinity: expect one slit behind each centre as seen from the reference, the lift's picture up to the first one, and no slit that ends. A reference inside the set selects the branch of the body, as in Results 4, and that body reaches beyond the band of C5: it is lost wherever the pointwise rule is allowed to take over.
# - **For E6.** A tree carries the sheet of $\gamma$ with it (`m["gamma"]`), so an unrolled grid of several sheets can be marched as it is, and a c-plane grid closes round the origin with a seam of level 1. For non-integer $p$ that seam is unavoidable; a mirror-symmetric order hides it on the negative real axis.
# - **For E9.** A marched branch must be supersampled with `sl.refine_branch`: samples inside a pixel have to be continued from the pixel, or the average mixes branches. `sl.branch_seam_levels` gives the seams of any stored branch as a mask with levels; the colour fields `b`, `rho`, `t` come from `sl.branch_escape` as they do from the lift.
# - **Gallery candidates:** `E4_radial_slits` (scene A continued along rays from infinity), `E4_inside_out` (the test window on the branch of a pixel deep inside), `E4_erased` (the same window under fast marching: the fewest seams and almost no fractal).
