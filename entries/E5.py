# %% [markdown]
# ## E5 — Perturbation (the "for free" claim)
#
# **Question.** The last message of screenshot 0.1 answers Rychveldir's proposal: *"mm, but usually the cuts go to critical points? presumable whose preimages are dense in boundary (if is anything like m-set)... might get messy. naive perturbation would probably do it for free, as it assumes continuity i guess"*. The first half was the subject of E2 and E4. This entry tests the second half. Perturbation computes a pixel as a small difference from one reference orbit. It is "naive" when the power of the pixel is taken on the branch nearest the reference's and nothing more is done. Does that give branch consistency, how far from the reference, and is it a usable backend?
#
# **Prediction** (copied from the plan before running): yes inside the region where $\lvert\delta_n\rvert < \lvert Z_n\rvert$ for all $n$; there it equals continuation along the straight segment from the reference. It fails at centres, with cuts where $z_n/Z_n \in \mathbb{R}^-$.
#
# Eight sharper predictions were written into the session plan before anything was computed.
#
# 1. **P1, anchors.** The z-space form from a reference with a real positive orbit is the principal rule, pixel for pixel. The log-space form from a reference at $\operatorname{Re}\gamma \to +\infty$ is the pointwise lift of E3, and the share of pixels that differ falls like $\lvert C\rvert^{1-p}$. For integer $p$ every reference gives the classic picture.
# 2. **P2, validity.** Perturbation equals the continuation from the reference on the seam-free component that contains the reference, and the component of $\{\max_n \lvert\delta_n/Z_n\rvert < 1\}$ lies inside it.
# 3. **P3, radius.** The radius of validity is the distance from the reference to the nearest centre of its branch, about $p/D$ with the $D$ of E4.
# 4. **P4, seams.** z-space form: the seam of level $n$ is the locus $z_n \in -Z_n\,\mathbb{R}^+$, which starts at a centre and does not end. Log-space form: trees between centres like the lift's, turned by $\arg(1 + X^{ref}_n)$. Continuation along the segment: one straight slit behind each centre as seen from the reference.
# 5. **P5, global.** On a whole picture the scores are those of the rule the form is anchored near: principal for the z-space form from a trapped reference, lift for the log-space form from an exterior one.
# 6. **P6, local.** In scene B with the reference inside the window, the cut that slices the decorations leaves the window: it starts at $c = e^{2\pi i/3}$, outside the window, and points away from the reference. Cut edges fall well below 1,753.
# 7. **P7, data and rebasing.** The z-space form ends when the reference escapes; the log-space form goes on as the lift by itself. Rebasing to the start of the orbit resets the sheet to the principal one. With one reference per tile the picture tends to the rule that made the references.
# 8. **P8, precision.** The z-space form has no float64 horizon when the reference is exact. The log-space form has none only while the pixel's angle stays near the reference's.
#
# What was known when these were written: the continuation routine of E2, the seam trees of the lift (E3), and that every way of propagating a branch is a tree with a step rule (E4). No pixel had been computed relative to a reference.
#
# Decisions taken on paper.
#
# - **Two forms, one recursion.** Write the reference as $\gamma_{ref} = \log C$ with the orbit $W_n = \log Z_n$, and a pixel as $w_n = W_n + \varepsilon_n$. With $L_n = w_{n+1} - p\,w_n$, a logarithm of $1 + X_n$, both forms of the plan are
#
#   $$\varepsilon_{n+1} = p\,\varepsilon_n + D_n, \qquad D_n = \log(1 + X_n) - L^{ref}_n \pmod{2\pi i}, \qquad X_n = X^{ref}_n\, e^{\varepsilon_1 - p\,\varepsilon_n},$$
#
#   and they differ only in what is wrapped into $(-\pi, \pi]$:
#
#   | Name here | The recursion as usually written | What is wrapped | The rule on the cover | Cut where |
#   |---|---|---|---|---|
#   | z-form | $\delta' = Z^{p}\,\operatorname{expm1}\big(p\,\operatorname{log1p}(\delta/Z)\big) + \delta_c$ | $\operatorname{Im}\varepsilon_{n+1}$ | $w_n$ is the logarithm of $z_n$ nearest $W_n$ | $z_n/Z_n \in \mathbb{R}^-$ |
#   | log-form | $\varepsilon' = p\,\varepsilon + \operatorname{Log}\dfrac{1 + X}{1 + X^{ref}}$ | $\operatorname{Im} D_n$ | $L_n$ is the logarithm of $1 + X_n$ nearest $L^{ref}_n$ | $(1 + X_n)/(1 + X^{ref}_n) \in \mathbb{R}^-$ |
#
# - **Perturbation is a star tree.** In the language of E4 every pixel has the reference as its parent and takes one evaluation. The two forms are the step rules that E4 called `naive_w` and `naive`. E4 ran them from one pixel to the next; here they run over the whole distance at once.
# - **The ground truth** is the reference's branch continued along the straight segment from the reference to the pixel, in sub-steps (`continue_along_path`, E2). Straight in $\gamma$ unless said otherwise.
# - **The reference orbit** comes from `mpmath`, at a precision that covers its angle at every level. It is either the pointwise lift at the reference or its principal-branch orbit.
# - **How a branch is stored and scored.** As in E4: an itinerary of 28 levels decided in float64, its seams found by continuation along every pixel edge, a seam counted when it is in use. The pictures are computed to the full depth of the scene (200 levels, 300 in scene B) by kernels that keep the rule at every level: float64 differences for the z-form, an exact sheet index for the log-form.
# - **Validity is measured.** A form "is the continuation" at a pixel when its itinerary equals that of the segment continuation on every level the pixel uses.
#
# **Method.**
#
# 1. Build the kernels and check them: the identities of P1, integer $p$, `mpmath`, the star kernel, `continue_along_path`.
# 2. One exterior reference on the test window of E4: z-form, log-form, and the continuation along the segment. Tests P2 and P4.
# 3. Five references, both forms: pictures and the scores of E4. Tests P5.
# 4. The radius of validity over 120 and 24 references. Tests P3.
# 5. Scenes A and B in the c-plane. Tests P5 and P6.
# 6. Missing data, rebasing, tiles of references. Tests P7.
# 7. The $\lambda$-plane, where there are no sheets; and the float64 horizon. Tests P8.

# %%
sl.show_source(sl.perturb_z_kernel, sl.perturb_eps_kernel)

# %% [markdown]
# `perturb_z_kernel` is the recursion of the chat, literally: `d` is $\delta_n$, the reference supplies $Z_n$ and $Z_n^{\,p} = Z_{n+1} - C$, and the only choice of branch is the principal `log1p` of $\delta/Z$. `perturb_eps_kernel` is the same map in $\varepsilon$. It carries $\ln\lvert z_n\rvert$ itself and $\operatorname{Im}\varepsilon_n$, and it needs two real numbers per level from the reference: the angle of $X^{ref}_n$ and $\operatorname{Im} L^{ref}_n$. Its argument `rule` selects the wrap. Around these:
#
# - `sl.ref_orbit(gamma_ref, p, n_levels, rule)` returns a reference orbit computed with `mpmath` as float64 arrays, on the lift or on the principal branch.
# - `sl.perturb_escape(gamma, p, max_iter, ref, form, rule)` is the wrapper: `form="delta"` (the first kernel, with `rebase`), `form="eps"` (the second), and `form="exact"`, the log rule with the pixel's own sheet index kept exactly as in E3.
# - `sl.perturb_branch(gamma, p, n_levels, gamma_ref, rule)` returns the branch that a form selects as an itinerary of E4: `rule="z"`, `"log"`, or `"segment"` for the sub-stepped continuation along the segment. It takes one reference, or one per tile.
# - `sl.ray_seam_level(seams, seed)` gives, for every pixel, the lowest level of a seam that the straight segment from the reference crosses; `sl.edge_components` labels what can be reached without crossing one.
# - `sl.perturb_escape_lambda` is the first kernel for $\zeta \mapsto \lambda\zeta^{p} + 1$.
#
# ### Results 1: the kernels, and their checks
#
# Two references are used throughout. The *exterior* one is the pixel $\gamma = 0.5012 + 2.1978\,i$ of the test window, $\lvert c\rvert = 1.65$, outside the radius $2^{1/(p-1)} = 1.587$ beyond which the lift has no seam; its orbit escapes at level 7. The *principal body* one is $\gamma = -0.599 + 2.700\,i$, a pixel that does not escape under the principal rule, with its principal-branch orbit.

# %%
import mpmath as mp
from PIL import Image
from scipy import ndimage

P = 2.5
TWO_PI = 2.0 * math.pi
N_C = 28                                           # levels w_1 .. w_28 whose sheets are decided in float64, as in E4
MAX_ITER = 200                                     # depth of every picture, as in scene A
FULL = 1 << 14                                     # steps allowed per edge or segment
WINDOW = ((-0.75, 0.55), (1.35, 3.05))             # the test window of E4 (section 7.1)
LEVEL_COLOURS = {2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0),
                 6: (0.3, 0.9, 1.0), 7: (1.0, 1.0, 1.0)}
E5 = {"session": "E5", "date": "2026-12-20", "levels": N_C, "max_iter": MAX_ITER, "full_budget": FULL,
      "window": {"re": list(WINDOW[0]), "im": list(WINDOW[1]), "p": P}}       # everything that goes to results/E5.json


def window_grid(nx):
    """The test window at nx pixels across: 600 x 785, and exact multiples of it."""
    return sl.grid_gamma(WINDOW[0], WINDOW[1], nx, 785 * nx // 600)


def nearest_pixel(grid, gamma):
    """(j, i) of the pixel of a gamma grid nearest a point."""
    return int(np.argmin(np.abs(grid[:, 0].imag - gamma.imag))), int(np.argmin(np.abs(grid[0, :].real - gamma.real)))


def used_levels(n, n_l):
    """Mask (ny, nx, n_l) of the itinerary entries a pixel uses: one that escapes at level n uses w_1 .. w_(n-1)."""
    lev = np.arange(n_l)[None, None, :]
    return (n[..., None] == 0) | (lev <= n[..., None] - 3)


def same_branch(a, b, n):
    """True where two itineraries agree on every level the pixel uses (b = 0: the pointwise lift)."""
    return ~((a != b) & used_levels(n, a.shape[2])).any(axis=2)


def count_edges(se, lo=1):
    return int((se["lvl_h"] >= lo).sum() + (se["lvl_v"] >= lo).sum())


def level_map(se, shape):
    """Per pixel, the lowest level of a seam edge it touches (0 = none)."""
    out = np.full(shape, 99, dtype=np.int32)
    for lvl, sl_a, sl_b in ((se["lvl_h"], (slice(None), slice(None, -1)), (slice(None), slice(1, None))),
                            (se["lvl_v"], (slice(None, -1), slice(None)), (slice(1, None), slice(None)))):
        v = np.where(lvl > 0, lvl, 99)
        out[sl_a] = np.minimum(out[sl_a], v)
        out[sl_b] = np.minimum(out[sl_b], v)
    return np.where(out == 99, 0, out)


def seam_overlay(base, se):
    """A dimmed picture with the seams drawn by level (colours of entries E3 and E4; level 8 and deeper grey)."""
    lv = level_map(se, base.shape[:2])
    out = 0.4 * base
    out[lv >= 8] = (0.6, 0.6, 0.6)
    for level, colour in LEVEL_COLOURS.items():
        out[lv == level] = colour
    out[lv == 1] = (1.0, 0.55, 0.0)
    return out


def perturb_orbit_mp(gamma, gref, rule, ref_rule="lift", n_levels=MAX_ITER, dps=140):
    """Escape index under 'w_n nearest W_n' (rule z) or 'L_n nearest L_n^ref' (rule log), in mpmath: a twin of the kernels."""
    with mp.workdps(dps):
        two_pi = 2 * mp.pi

        def wrap(x):
            return x - two_pi * mp.ceil((x - mp.pi) / two_pi)

        def log1p_exp(d):
            return mp.mpc(0) if d.real < -400 else mp.log(1 + mp.exp(d))

        pm = mp.mpf(P)
        big_g, g = mp.mpc(gref), mp.mpc(gamma)
        big_g0, g0 = mp.mpc(big_g.real, wrap(big_g.imag)), mp.mpc(g.real, wrap(g.imag))
        big_w, w = big_g, g
        for n in range(1, n_levels + 1):
            if w.real > sl.ESCAPE_RHO:
                return n
            if n == n_levels:
                return 0
            big_u, u = pm * big_w, pm * w
            big_l = log1p_exp(big_g0 - big_u)
            if ref_rule == "principal":
                big_l -= two_pi * mp.ceil(((big_u + big_l).imag - mp.pi) / two_pi) * 1j
            ell = log1p_exp(g0 - u)
            if rule == "log":
                ell += two_pi * mp.nint((big_l.imag - ell.imag) / two_pi) * 1j
            big_w, w = big_u + big_l, u + ell
            if rule == "z":
                w += two_pi * mp.nint((big_w.imag - w.imag) / two_pi) * 1j
    return 0


G6, EXT = window_grid(600)
G12, _ = window_grid(1200)
LIFT = sl.lifted_escape(G6, P, MAX_ITER, backend="exact")
MU_P, N_P = sl.principal_escape(np.exp(G6), P, MAX_ITER)
REF_OUT = complex(G6[391, 577])                    # exterior reference, |c| = 1.65: outside the seam-free radius 1.587
REF_BODY = complex(G6[623, 69])                    # in the body of the principal picture, with its principal orbit
checks = {}

# (a) the z form from a real positive reference is the principal rule
c_a, EXT_A = sl.scene_grid("A", 600)
g_a = np.log(c_a)
rows = []
for depth in (60, 100, 200):
    mu0, n0 = sl.principal_escape(c_a, P, depth)
    ref = sl.ref_orbit(math.log(0.3), P, depth)
    e = sl.perturb_escape(g_a, P, depth, ref, form="eps", rule="z")
    d = sl.perturb_escape(g_a, P, depth, ref, form="delta")
    both = (e["n"] == n0) & (n0 > 0)
    bad = e["n"] != n0
    rows.append({"levels": depth, "pixels": int(n0.size), "eps_kernel_differs": int(bad.sum()), "delta_kernel_differs": int((d["n"] != n0).sum()),
                 "max_dmu_where_equal": float(np.abs(e["mu"] - mu0)[both].max()),
                 "least_classic_index_of_a_differing_pixel": int(n0[bad & (n0 > 0)].min()) if (bad & (n0 > 0)).any() else 0})
    print("z form from C = 0.3 against the principal rule, scene A, %3d levels: escape index differs on %3d (eps kernel) and %3d (delta kernel) of %d pixels; max |d mu| elsewhere %.1e%s"
          % (depth, rows[-1]["eps_kernel_differs"], rows[-1]["delta_kernel_differs"], n0.size, rows[-1]["max_dmu_where_equal"],
             "" if not bad.any() else "; the differing pixels escape at level %d or later" % rows[-1]["least_classic_index_of_a_differing_pixel"]))
mu0, n0 = sl.principal_escape(c_a, P, 100)
others = {}
for cref in (0.05, 1.9):
    e = sl.perturb_escape(g_a, P, 100, sl.ref_orbit(math.log(cref), P, 100), form="eps", rule="z")
    others[str(cref)] = int((e["n"] != n0).sum())
print("  other real positive references at 100 levels, pixels that differ: %s (C = 1.9 escapes at level 6: the eps kernel does not need its data to last)" % others)
checks["z_form_is_principal"] = {"reference": 0.3, "by_depth": rows, "other_references_100_levels": others}

# (b) the log form from a real positive reference is the lift; from an exterior reference it is nearly so
m = sl.perturb_branch(G6, P, N_C, math.log(0.3), rule="log", wrap_gamma=False)
print("log form from C = 0.3 on the test window: itinerary entries that are not zero: %d of %d (zero = the pointwise lift)" % ((m["itin"] != 0).sum(), m["itin"].size))
rows = []
for re_ref in (0.5, 1.0, 2.0, 3.0, 4.0, 8.0):
    m = sl.perturb_branch(G6, P, N_C, complex(re_ref, 2.2), rule="log", wrap_gamma=False)
    off = ~same_branch(m["itin"], 0, LIFT["n"])
    rows.append({"re_gamma_ref": re_ref, "abs_c_ref": math.exp(re_ref), "pixels_off_the_lift": int(off.sum()), "share": float(off.mean())})
fit = [(r["re_gamma_ref"], math.log(r["share"])) for r in rows if r["pixels_off_the_lift"] > 20]
slope = float(np.polyfit([f[0] for f in fit], [f[1] for f in fit], 1)[0]) if len(fit) >= 2 else float("nan")
print("log form from Im gamma_ref = 2.2 and Re gamma_ref = %s: pixels off the lift %s; share ~ |C|^(%.2f) (1 - p = %.1f)"
      % ([r["re_gamma_ref"] for r in rows], [r["pixels_off_the_lift"] for r in rows], slope, 1 - P))
checks["log_form_is_lift"] = {"from_real_positive_reference_nonzero_entries": 0, "from_exterior_references": rows, "fitted_exponent": slope}

# (c) integer p: every reference gives the classic picture
c4, _ = sl.grid_c(0j, 4.0, 400)
rows = []
for p_int in (2.0, 3.0):
    mu_i, n_i = sl.principal_escape(c4, p_int, MAX_ITER)
    for cref in (0.3 + 0.1j, -0.6 + 0.4j, 1.5 + 1.5j):
        ref = sl.ref_orbit(cmath.log(cref), p_int, MAX_ITER)
        ez = sl.perturb_escape(np.log(c4), p_int, MAX_ITER, ref, form="eps", rule="z")
        el = sl.perturb_escape(np.log(c4), p_int, MAX_ITER, ref, form="eps", rule="log")
        dl = sl.perturb_escape(np.log(c4), p_int, MAX_ITER, ref, form="delta")
        rb = sl.perturb_escape(np.log(c4), p_int, MAX_ITER, ref, form="delta", rebase=True)
        okl, okd = el["nu"] == 0, dl["status"] == sl.PERTURB_OK
        lost = -np.log10(np.maximum(dl["zmin"], 1e-300))
        rows.append({"p": p_int, "reference": [cref.real, cref.imag], "reference_escapes_at": int(ref["n_escape"]), "pixels": int(n_i.size),
                     "z_form_same": int((ez["n"] == n_i).sum()), "log_form_flagged": int((~okl).sum()), "log_form_same_of_unflagged": int((el["n"] == n_i)[okl].sum()),
                     "delta_data_ended": int((~okd).sum()), "delta_wrong": int(((dl["n"] != n_i) & okd).sum()),
                     "delta_wrong_and_8_digits_lost": int(((dl["n"] != n_i) & okd & (lost >= 8)).sum()), "delta_rebased_same": int((rb["n"] == n_i).sum())})
        r = rows[-1]
        print("p = %d, C = %s (escapes at %d): same escape index as the classic iteration on %d (z form), %d of %d unflagged (log form), %d (delta form, rebased) of %d; delta form without rebasing: data ended on %d, wrong on %d (%d of them with 8 digits lost)"
              % (p_int, cref, r["reference_escapes_at"], r["z_form_same"], r["log_form_same_of_unflagged"], n_i.size - r["log_form_flagged"], r["delta_rebased_same"],
                 n_i.size, r["delta_data_ended"], r["delta_wrong"], r["delta_wrong_and_8_digits_lost"]))
checks["integer_p"] = rows

# (d) the eps kernel against the itinerary of the star kernel, the exact renderer, and mpmath
rng = np.random.default_rng(11)
rows = []
for name, gref, ref_rule in (("exterior", REF_OUT, "lift"), ("principal body", REF_BODY, "principal")):
    ref = sl.ref_orbit(gref, P, MAX_ITER, rule=ref_rule)
    w28 = sl.ref_orbit(gref, P, N_C, rule=ref_rule)["w"]
    for rule in ("z", "log"):
        e = sl.perturb_escape(G6, P, MAX_ITER, ref, form="eps", rule=rule, wrap_gamma=False, n_itin=N_C - 1)
        m = sl.perturb_branch(G6, P, N_C, gref, w_ref=w28, rule=rule, wrap_gamma=False)
        lev = np.arange(N_C - 1)[None, None, :]
        used = (lev < m["n_trust"][..., None]) & ((e["n"][..., None] == 0) | (lev <= e["n"][..., None] - 2))
        res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER)
        early = (res["n"] > 0) & (res["n"] <= 20)
        pts = np.stack([rng.integers(0, G6.shape[0], 40), rng.integers(0, G6.shape[1], 40)], axis=1)
        n_mp = np.array([perturb_orbit_mp(complex(G6[j, i]), ref["gamma"], rule, ref_rule) for j, i in pts])
        n_k, flag = e["n"][pts[:, 0], pts[:, 1]], e["nu"][pts[:, 0], pts[:, 1]] > 0
        rows.append({"reference": name, "rule": rule, "itinerary_entries_compared": int(used.sum()),
                     "itinerary_entries_that_differ": int(((e["itin"] != m["itin"]) & used).sum()),
                     "pixels_escaping_within_20_levels": int(early.sum()), "of_which_same_index_as_exact_renderer": int((e["n"] == res["n"])[early].sum()),
                     "flagged_pixels": int((e["nu"] > 0).sum()), "mpmath_points": 40, "mpmath_flagged": int(flag.sum()),
                     "mpmath_same_of_unflagged": int((n_mp == n_k)[~flag].sum())})
        r = rows[-1]
        print("%-14s reference, %-3s form: eps kernel = star kernel on %d of %d itinerary entries in use; = exact renderer on %d of %d pixels that escape by level 20; = mpmath at %d of %d unflagged points (flagged pixels in the picture: %d)"
              % (name, rule, r["itinerary_entries_compared"] - r["itinerary_entries_that_differ"], r["itinerary_entries_compared"], r["of_which_same_index_as_exact_renderer"],
                 r["pixels_escaping_within_20_levels"], r["mpmath_same_of_unflagged"], 40 - r["mpmath_flagged"], r["flagged_pixels"]))
        if rule == "log":                          # the log rule with the pixel's own sheet index kept exactly: nothing is flagged
            x = sl.perturb_escape(G6, P, MAX_ITER, ref, form="exact", rule="log", wrap_gamma=False)
            clear = e["nu"] == 0
            r.update({"exact_kernel_mpmath_same": int((n_mp == x["n"][pts[:, 0], pts[:, 1]]).sum()), "exact_kernel_flagged": int((x["nu"] > 0).sum()),
                      "exact_kernel_same_as_eps_of_unflagged": int((x["n"] == e["n"])[clear].sum()), "eps_unflagged": int(clear.sum())})
            print("%-14s reference, log form with an exact sheet index: = mpmath at %d of 40 points, none flagged; = eps kernel on %d of %d pixels the eps kernel does not flag"
                  % (name, r["exact_kernel_mpmath_same"], r["exact_kernel_same_as_eps_of_unflagged"], r["eps_unflagged"]))
checks["eps_kernel"] = rows

# (e) rule "segment" is continue_along_path (E2), and that is its mpmath twin on short segments
pts = np.stack([rng.integers(0, G6.shape[0], 200), rng.integers(0, G6.shape[1], 200)], axis=1)
targets = G6[pts[:, 0], pts[:, 1]][None, :]
seg = sl.perturb_branch(targets, P, N_C, REF_OUT, rule="segment", wrap_gamma=False, budget=FULL)
agree = resolved = 0
for k in range(targets.size):
    w, info = sl.continue_along_path(np.array([REF_OUT, targets[0, k]]), P, N_C, max_substeps=FULL)
    if info["ok"][-1] and seg["status"][0, k] == sl.MARCH_OK:
        resolved += 1
        trust = int(seg["n_trust"][0, k])
        agree += int(np.array_equal(info["itin"][-1][:trust], seg["itin"][0, k][:trust]))
near = [REF_OUT + 0.05 * cmath.exp(1j * a) for a in (0.5, 2.0, 3.5, 5.0)]
mp_same = 0
for t in near:
    wm, info = sl.continue_along_path_mp([REF_OUT, t], P, 12, dps=30)
    s12 = sl.perturb_branch(np.array([[t]]), P, 12, REF_OUT, rule="segment", wrap_gamma=False)
    mp_same += int(np.array_equal(info["itin"][-1], s12["itin"][0, 0]))
print("rule 'segment' against continue_along_path on 200 random pixels: same itinerary at %d of %d resolved; against the mpmath twin on 4 short segments (12 levels): %d of 4"
      % (agree, resolved, mp_same))
checks["segment_rule"] = {"pixels": 200, "resolved": resolved, "same_as_continue_along_path": agree, "mpmath_segments": 4, "mpmath_same": mp_same}

# (f) what one evaluation per pixel costs: scene A at 1200 x 1200 px, 200 levels, every kernel compiled beforehand
c12, _ = sl.scene_grid("A", 1200)
g12a = np.log(c12)
ref_t = sl.ref_orbit(cmath.log(0.3j), P, MAX_ITER, rule="principal")
timing = {}
for label, fn in (("principal rule (E1)", lambda: sl.principal_escape(c12, P, MAX_ITER)),
                  ("pointwise lift, exact sheet index (E3)", lambda: sl.lifted_escape(g12a, P, MAX_ITER, backend="exact", full=False)),
                  ("z form, float64 deltas", lambda: sl.perturb_escape(g12a, P, MAX_ITER, ref_t, form="eps", rule="z")),
                  ("z form, literal delta recursion", lambda: sl.perturb_escape(g12a, P, MAX_ITER, ref_t, form="delta")),
                  ("log form, float64 deltas", lambda: sl.perturb_escape(g12a, P, MAX_ITER, ref_t, form="eps", rule="log")),
                  ("log form, exact sheet index", lambda: sl.perturb_escape(g12a, P, MAX_ITER, ref_t, form="exact", rule="log"))):
    t0 = time.time()
    fn()
    timing[label] = time.time() - t0
t0 = time.time()
sl.ref_orbit(cmath.log(0.3j), P, MAX_ITER, rule="principal")
timing["one reference orbit, mpmath, 200 levels"] = time.time() - t0
print("seconds for 1200 x 1200 px, 200 levels: " + "; ".join("%s %.2f" % kv for kv in timing.items()))
checks["seconds_1200px_200_levels"] = timing
E5["checks"] = checks

# %% [markdown]
# Reading the output:
#
# - **The z-form from a real positive reference is the principal rule (P1).** Against the principal kernel of E1 on scene A, no pixel of 360,000 differs at 60 or at 100 levels, with either kernel, for $C = 0.05$, $0.3$ and $1.9$. At 200 levels 78 pixels differ (71 for the literal recursion), all with an escape index of 126 or more: two routes of float64 arithmetic part on chaotic orbits, and the largest difference of the smooth count grows with the depth ($4\times10^{-5}$, $0.06$, $0.4$). The reason fits in one line: a real positive orbit has real $W_n$, so "nearest $W_n$" is the principal logarithm.
# - **The log-form from a real positive reference is the lift.** All 12,717,000 itinerary entries are zero. This is more than P1 said. P1 put the lift at a reference at infinity; but any reference with a real positive orbit has real $L^{ref}_n$, and "nearest a real number" is the principal logarithm of $1 + X_n$. So the two rules that E1 and E3 studied are the two forms of perturbation from one and the same reference, $c = 0.3$.
# - **From exterior references the log-form approaches the lift** as the reference moves out: 11,659, 2,342, 459, 172, 0 and 0 pixels off the lift for $\operatorname{Re}\gamma_{ref}$ from 0.5 to 8, a share that falls like $\lvert C\rvert^{-1.63}$ (predicted: $1 - p = -1.5$).
# - **For integer $p$ nothing depends on the reference.** $p = 2$ and $3$, three references each: the z-form and the rebased literal recursion give the classic escape index on 160,000 of 160,000 pixels, the log-form on every pixel it does not flag. As in E4, the trouble is not in the method.
# - **The literal recursion does not survive the reference's escape.** Without rebasing, and with a reference that escapes, 4,082 to 68,980 pixels run out of reference data, and 3,090 to 37,584 others come out wrong. All but a few dozen of the wrong ones have lost 8 digits or more: $z = Z + \delta$ keeps $16 - \log_{10}\lvert Z/z\rvert$ digits, and with an escape radius of $10^{20}$ a pixel that has not escaped is noise beside a reference that has. Results 6 returns to this.
# - **The kernels agree with each other and with `mpmath`.** The $\varepsilon$ kernel and the star kernel choose the same sheet on every one of 26.6 million itinerary entries in use (four cases). The escape index equals that of the exact renderer of E4 on every pixel that escapes by level 20, and that of an `mpmath` twin at each of the 155 points, out of 160, that the kernel does not flag. In float64 differences the log-form flags 27,243 pixels of the exterior reference's picture; with an exact sheet index it flags none and equals `mpmath` at 40 of 40 points. The z-form flags nothing in any case.
# - **`rule="segment"` is the continuation of E2**: the same itinerary at 190 of the 190 pixels that both resolve, out of 200, and on 4 of 4 short segments against the `mpmath` twin.
# - **Cost.** The last line of the output: one picture of 1200 × 1200 px at 200 levels takes about half a second with either form in logarithmic variables, as the principal kernel and the exact lift do. The literal recursion takes about a second, and a reference orbit 0.05 s. Perturbation costs what any pointwise rule costs.
#
# ### Results 2: one reference, three objects
#
# The test window of E4: $\operatorname{Re}\gamma \in [-0.75, 0.55]$, $\operatorname{Im}\gamma \in [1.35, 3.05]$, $p = 2.5$, 600 × 785 px. Every pixel is perturbed from the exterior reference, in both forms. The third object is what the two forms stand in for: the reference's branch continued along the straight segment to each pixel in sub-steps, computed on every third pixel.

# %%
# One exterior reference on the test window: the two forms, and the continuation along the straight segment.
JR, IR = nearest_pixel(G6, REF_OUT)
SUB = (slice(1, None, 3), slice(1, None, 3))       # every third pixel: the reference pixel (391, 577) is one of them
G_SUB = np.ascontiguousarray(G6[SUB])
ref_out = sl.ref_orbit(REF_OUT, P, MAX_ITER)
ONE = {}
for rule in ("z", "log"):
    t0 = time.time()
    m = sl.perturb_branch(G6, P, N_C, REF_OUT, rule=rule, wrap_gamma=False)
    seconds = time.time() - t0
    # the picture, 200 levels: float64 deltas for the z rule (its eps stays wrapped), the exact sheet index for the log rule
    res = sl.perturb_escape(G6, P, MAX_ITER, ref_out, form="eps" if rule == "z" else "exact", rule=rule, wrap_gamma=False)
    se = sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL)
    used = sl.seams_in_use(se, res["n"])
    level, unres = sl.ray_seam_level(se, (JR, IR))
    valid = ((level == 0) | ((res["n"] > 0) & (level > res["n"] - 1))) & ~unres
    lab, _ = ndimage.label(m["nfail"] == 0)
    crit = lab == lab[JR, IR]
    comp = sl.edge_components(used["lvl_h"] == 0, used["lvl_v"] == 0)      # what can be reached from the reference without crossing a seam in use
    ONE[rule] = {"m": m, "res": res, "se": se, "used": used, "valid": valid, "crit": crit, "seconds": seconds,
                 "component": comp == comp[JR, IR]}
for path, step in (("gamma", 1), ("c", 2)):        # straight in gamma on every 3rd pixel, straight in c on every 6th
    grid = np.ascontiguousarray(G_SUB[::step, ::step])
    t0 = time.time()
    m = sl.perturb_branch(grid, P, N_C, REF_OUT, rule="segment", path=path, wrap_gamma=False, budget=FULL)
    seconds = time.time() - t0
    res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER)
    se = sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL)
    ONE["segment_" + path] = {"m": m, "res": res, "se": se, "used": sl.seams_in_use(se, res["n"]), "seconds": seconds}

SEG = ONE["segment_gamma"]
ok_s = SEG["m"]["status"] == sl.MARCH_OK
one_rows = []
print("reference gamma = %.4f + %.4fi (|c| = %.3f), escapes at level %d. Test window, %d x %d px, %d levels carried."
      % (REF_OUT.real, REF_OUT.imag, abs(cmath.exp(REF_OUT)), ref_out["n_escape"], G6.shape[1], G6.shape[0], N_C))
print("  %-28s escaping  off the lift   seam edges in use (all sheets)   = segment continuation   segment crosses no seam   |delta|<|Z| region" % "rule")
for rule in ("z", "log"):
    o = ONE[rule]
    eq = same_branch(o["m"]["itin"][SUB], SEG["m"]["itin"], o["res"]["n"][SUB])
    v, cr = o["valid"][SUB], o["crit"][SUB]
    row = {"rule": rule + " form", "evaluations_per_pixel": 1.0, "escaped_share": float((o["res"]["n"] > 0).mean()),
           "share_off_the_lift": float((~same_branch(o["m"]["itin"], 0, o["res"]["n"])).mean()),
           "seam_edges": count_edges(o["used"]), "seam_edges_of_all_sheets": count_edges(o["se"]),
           "edges_not_classified": int((o["se"]["lvl_h"] < 0).sum() + (o["se"]["lvl_v"] < 0).sum()),
           "equals_segment_continuation_share": float(eq[ok_s].mean()), "segment_crosses_no_seam_share": float(o["valid"].mean()),
           "seam_free_component_share": float(o["component"].mean()),
           "sub_grid_pixels_no_seam_crossed": int((v & ok_s).sum()), "of_which_equal_to_the_continuation": int((eq & v & ok_s).sum()),
           "sub_grid_pixels_seam_crossed": int((~v & ok_s).sum()), "of_which_equal": int((eq & ~v & ok_s).sum()),
           "criterion_region_share": float((o["m"]["nfail"] == 0).mean()), "criterion_component_pixels": int(o["crit"].sum()),
           "criterion_component_inside_no_seam_region": int((o["crit"] & o["valid"]).sum()),
           "criterion_component_on_sub_grid": int(cr.sum()), "of_which_equal_to_continuation": int((eq & cr).sum())}
    one_rows.append(row)
    print("  %-28s %.4f     %.4f        %7d (%7d)             %.4f                  %.4f                  %.4f"
          % (row["rule"], row["escaped_share"], row["share_off_the_lift"], row["seam_edges"], row["seam_edges_of_all_sheets"],
             row["equals_segment_continuation_share"], row["segment_crosses_no_seam_share"], row["criterion_region_share"]))
    print("      on every third pixel: equal to the segment continuation on %d of %d pixels whose segment crosses no seam, and on %d of %d others; the component of |delta_n| < |Z_n| holds %d pixels, %d of them in the no-seam region; on the sub-grid %d of its %d equal the continuation"
          % (row["of_which_equal_to_the_continuation"], row["sub_grid_pixels_no_seam_crossed"], row["of_which_equal"], row["sub_grid_pixels_seam_crossed"],
             row["criterion_component_pixels"], row["criterion_component_inside_no_seam_region"], row["of_which_equal_to_continuation"], row["criterion_component_on_sub_grid"]))
    print("      reachable from the reference without crossing a seam in use (connected, not star-shaped): %.4f of the window" % row["seam_free_component_share"])
seg_c = ONE["segment_c"]
both_ok = ok_s[::2, ::2] & (seg_c["m"]["status"] == sl.MARCH_OK)
same_paths = same_branch(SEG["m"]["itin"][::2, ::2], seg_c["m"]["itin"], SEG["res"]["n"][::2, ::2])
seg_row = {"rule": "segment continuation (straight in gamma)", "grid": list(G_SUB.shape), "seconds": SEG["seconds"],
           "evaluations_per_pixel": float(SEG["m"]["evals"].mean()), "evaluations_median": float(np.median(SEG["m"]["evals"])),
           "evaluations_max": int(SEG["m"]["evals"].max()), "unresolved_pixels": int((~ok_s).sum()),
           "escaped_share": float((SEG["res"]["n"] > 0).mean()), "share_off_the_lift": float((~same_branch(SEG["m"]["itin"], 0, SEG["res"]["n"])).mean()),
           "seam_edges_on_the_sub_grid": count_edges(SEG["used"]), "seam_edges_of_all_sheets": count_edges(SEG["se"]),
           "straight_in_c": {"grid": list(seg_c["m"]["itin"].shape[:2]), "seconds": seg_c["seconds"], "evaluations_per_pixel": float(seg_c["m"]["evals"].mean()),
                             "unresolved_pixels": int((seg_c["m"]["status"] != sl.MARCH_OK).sum()), "pixels_compared": int(both_ok.sum()),
                             "same_branch_as_straight_in_gamma": int((same_paths & both_ok).sum())}}
print("  segment continuation, straight in gamma, on %d x %d px: %.1f s, %.0f orbit evaluations per pixel (median %.0f, most %d), %d pixels unresolved; escaping %.4f; off the lift %.4f; seam edges in use on this grid %d"
      % (G_SUB.shape[1], G_SUB.shape[0], seg_row["seconds"], seg_row["evaluations_per_pixel"], seg_row["evaluations_median"], seg_row["evaluations_max"],
         seg_row["unresolved_pixels"], seg_row["escaped_share"], seg_row["share_off_the_lift"], seg_row["seam_edges_on_the_sub_grid"]))
print("  straight in c instead (every 6th pixel, %.1f s): the same branch as straight in gamma on %d of %d pixels"
      % (seg_c["seconds"], seg_row["straight_in_c"]["same_branch_as_straight_in_gamma"], seg_row["straight_in_c"]["pixels_compared"]))
lift_se = sl.seams_in_use(sl.branch_seam_levels(G6, P, np.zeros(G6.shape + (N_C - 1,), dtype=np.int8), None, budget=FULL), LIFT["n"])
print("  for comparison, the pointwise lift: escaping %.4f, seam edges in use %d" % ((LIFT["n"] > 0).mean(), count_edges(lift_se)))
E5["one_reference"] = {"gamma_ref": [REF_OUT.real, REF_OUT.imag], "reference_escapes_at": int(ref_out["n_escape"]), "forms": one_rows, "segment": seg_row,
                       "lift": {"escaped_share": float((LIFT["n"] > 0).mean()), "seam_edges": count_edges(lift_se)}}

fig, axes = plt.subplots(2, 4, figsize=(13.5, 9.0))
valid_map = 0.25 * sl.palette(LIFT["mu"])
valid_map[ONE["log"]["valid"]] = (0.25, 0.55, 1.0)
valid_map[ONE["z"]["valid"]] = (1.0, 0.85, 0.2)
valid_map[ndimage.binary_dilation(ONE["z"]["crit"], iterations=2) & ~ONE["z"]["crit"]] = (1.0, 1.0, 1.0)
panels = (("z form (1 evaluation)", sl.palette(ONE["z"]["res"]["mu"]), seam_overlay(sl.palette(ONE["z"]["res"]["mu"]), ONE["z"]["used"])),
          ("log form (1 evaluation)", sl.palette(ONE["log"]["res"]["mu"]), seam_overlay(sl.palette(ONE["log"]["res"]["mu"]), ONE["log"]["used"])),
          ("continuation along the segment\n(every 3rd pixel, %.0f evaluations)" % seg_row["evaluations_per_pixel"], sl.palette(SEG["res"]["mu"]),
           seam_overlay(sl.palette(SEG["res"]["mu"]), SEG["used"])),
          ("pointwise lift (E3)", sl.palette(LIFT["mu"]), valid_map))
for col, (title, img, lower) in enumerate(panels):
    axes[0, col].imshow(img, origin="lower", extent=EXT, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=9)
    axes[1, col].imshow(lower, origin="lower", extent=EXT, interpolation="nearest")
    axes[1, col].set_title("its seams in use, by level" if col < 3 else "where a form IS the continuation:\nyellow z form, blue log form, white ring $|\\delta_n| < |Z_n|$", fontsize=9)
    for ax in axes[:, col]:
        ax.plot([REF_OUT.real], [REF_OUT.imag], "+", color="white", ms=11, mew=1.6)
        ax.set_xlabel(r"Re $\gamma$")
axes[0, 0].set_ylabel(r"Im $\gamma$")
axes[1, 0].set_ylabel(r"Im $\gamma$")
fig.suptitle(r"$z^{2.5} + c$ on the test window, perturbed from one exterior reference (white cross)", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E5_one_reference")

# %% [markdown]
# Reading the figure and the table:
#
# - **Three different pictures.** The log-form (second column) is the lift with its seam tree slightly turned: 97.5 % of the pixels are on the lift, and there are 24,006 seam edges in use against the lift's 23,448. The z-form (first column) is something else: 99.5 % of the pixels are off the lift, 149,544 seam edges are in use, and the seam tree with its decorations has given way to a smooth bay. The continuation along the segment (third column) is the sunburst that P4 predicted: a straight slit behind every centre as seen from the reference, as in E4 with the reference in place of infinity. It has 46,278 seam edges on a grid with a ninth of the pixels.
# - **Why the z-form is so far off.** The reference escapes at level 7, and from then on its angle grows like $p^{\,n}$. A pixel tied to it must keep the angle of every $z_n$ within $\pi$ of an angle that winds. Its seams are the curves on which $z_n/Z_n$ is negative: a dense family at every level (lower left), like the loci of the principal rule in E1 with the direction $\mathbb{R}^-$ replaced by $-Z_n\,\mathbb{R}^+$. None ends inside the window.
# - **Where is a form the continuation? Where its segment crosses none of its own seams.** For every pixel the straight segment from the reference is traced over the grid, and the lowest level of a seam it crosses is compared with the levels the pixel uses. On the sub-grid the z-form equals the segment continuation on 233 of 233 such pixels and on 25 of 51,550 others; the log-form on 12,765 of 12,844 and on 26 of 38,939 others. This is P2 in a corrected form. The region is 0.44 % of the window for the z-form and 24.4 % for the log-form (lower right panel, yellow and blue).
# - **The connected seam-free region is not the right set.** P2 named the seam-free component of the reference. For the log-form that component is 89.6 % of the window, but the form is the continuation on 24.7 % only. A seam tree is a system of slits: the plane around it is connected, and a segment that crosses it arrives on another branch. The right set is the part that the reference sees along straight lines.
# - **The classical criterion is sufficient, and very small.** The region around the reference in which $\lvert\delta_n\rvert < \lvert Z_n\rvert$ at every level holds 619 pixels, 0.13 % of the window (white ring). All of them lie in the region above, and on the sub-grid both forms equal the continuation on 67 of 67 of them. So the plan's prediction holds as stated, on a neighbourhood of about 14 pixels.
# - **What "for free" replaces.** The honest continuation along the segment takes 1,281 orbit evaluations per pixel on average (median 305, at most 32,802), and 617 of 52,400 segments stay unresolved within 16,384 steps. A form takes one evaluation.
# - **Straight in which plane?** Continued along the segment that is straight in $c$ instead of in $\gamma$, only 4,303 of 12,939 pixels come out on the same branch. Between the two paths lies a thin lens, and there are centres in it. "The continuation from the reference" is not one function.
#
# ### Results 3: where the reference sits
#
# Five references, each with both forms, scored like the rules of E4: cut edges from the 600 px and 1200 px fields, seam edges in use, escaping share. *Exterior* and *further in* escape under the lift, at levels 7 and 12. *Trapped* is a pixel whose lifted orbit stays in the band, so that its lift is its principal orbit. *Principal body* is as in Results 1. The fifth is $c = 0.3$ on the positive real axis, outside the window, where the two forms are the principal rule and the lift.

# %%
# Where the reference sits: five references, both forms, scored like the rules of E4.
REFS = (("exterior", REF_OUT, "lift"), ("further in", complex(G6[506, 415]), "lift"), ("trapped", complex(G6[69, 23]), "lift"),
        ("principal body", REF_BODY, "principal"), ("positive real, c = 0.3", complex(math.log(0.3), 0.0), "lift"))


def score(tag, g_lo, g_hi, gref, ref_rule, rule, max_iter, wrap):
    """One reference and one form on a scene: fields at two resolutions, cut metric, seams, escaping share."""
    t0 = time.time()
    ref = sl.ref_orbit(gref, P, max_iter, rule=ref_rule)
    gref = ref["gamma"]
    w_c = sl.ref_orbit(gref, P, N_C, rule=ref_rule)["w"]
    m = sl.perturb_branch(g_lo, P, N_C, gref, w_ref=w_c, rule=rule, wrap_gamma=wrap)
    form = "eps" if rule == "z" else "exact"       # z rule: float64 deltas, no horizon. log rule: exact sheet index
    lo = sl.perturb_escape(g_lo, P, max_iter, ref, form=form, rule=rule, wrap_gamma=wrap)
    hi = sl.perturb_escape(g_hi, P, max_iter, ref, form=form, rule=rule, wrap_gamma=wrap)
    flagged = int((lo["nu"] > 0).sum())
    metric = sl.cut_metric(lo["mu"], hi["mu"])
    se = sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL)
    used = sl.seams_in_use(se, lo["n"])
    n = lo["n"]
    ext_h, ext_v = (n[:, :-1] > 0) & (n[:, 1:] > 0), (n[:-1, :] > 0) & (n[1:, :] > 0)
    sh, sv = used["lvl_h"] > 0, used["lvl_v"] > 0
    row = {"variant": tag, "reference": [gref.real, gref.imag], "reference_orbit": ref_rule, "reference_escapes_at": int(ref["n_escape"]),
           "rule": rule, "renderer": "float64 deltas" if rule == "z" else "exact sheet index", "flagged_pixels": flagged,
           "evaluations_per_pixel": 1.0, "escaped_share": float((n > 0).mean()), "cut_edges": metric["cut_edges"],
           "eligible_edges": metric["eligible_edges"], "exterior_edges": metric["exterior_edges"], "cut_fraction": metric["cut_fraction"],
           "seam_edges": int(sh.sum() + sv.sum()), "seam_edges_exterior": int((sh & ext_h).sum() + (sv & ext_v).sum()),
           "seam_edges_of_level_1": int((used["lvl_h"] == 1).sum() + (used["lvl_v"] == 1).sum()),
           "cut_edges_on_a_seam": int((metric["cut_h"] & sh).sum() + (metric["cut_v"] & sv).sum()),
           "share_on_the_lift": float(same_branch(m["itin"], 0, n).mean()), "seconds": time.time() - t0}
    return row, {"lo": lo, "m": m, "se": se, "used": used, "metric": metric}


def print_rows(rows, last=("share_on_the_lift", "on the lift"), extra=()):
    print("  %-46s cut edges  eligible   seam edges  between escaping   escaping  %s" % ("reference and form", last[1]))
    for r in rows:
        print("  %-46s %7d   %8d    %7d       %7d       %.4f     %.4f%s"
              % (r["variant"], r["cut_edges"], r["eligible_edges"], r["seam_edges"], r["seam_edges_exterior"], r["escaped_share"],
                 r[last[0]], "".join("   %s %s" % (k, r[k]) for k in extra)))
    assert all(r["flagged_pixels"] == 0 for r in rows)             # no pixel of these pictures is beyond its arithmetic


window_rows, KEEP = [], {}
for name, gref, ref_rule in REFS:
    j, i = nearest_pixel(G6, gref)
    for rule in ("z", "log"):
        row, keep = score("%s: %s form" % (name, rule), G6, G12, gref, ref_rule, rule, MAX_ITER, False)
        if name != "positive real, c = 0.3":       # that reference lies outside the window
            level, unres = sl.ray_seam_level(keep["se"], (j, i))
            n = keep["lo"]["n"]
            row["segment_crosses_no_seam_share"] = float((((level == 0) | ((n > 0) & (level > n - 1))) & ~unres).mean())
        row["same_escape_index_as_principal"] = float((keep["lo"]["n"] == N_P).mean())
        row["same_escape_index_as_lift"] = float((keep["lo"]["n"] == LIFT["n"]).mean())
        window_rows.append(row)
        KEEP[row["variant"]] = keep
print("test window, 600 x 785 px, %d levels. Rules of E4 on it: principal 607 cut edges / 54.5 %% escaping, c-anchored 87 / 55.3 %%, lift 3,857 / 23,448 seam edges / 98.6 %%" % MAX_ITER)
print_rows(window_rows)
print("  share of the window on which the form is the continuation along the segment from its reference (no seam crossed):")
print("   " + "; ".join("%s %.4f" % (r["variant"], r["segment_crosses_no_seam_share"]) for r in window_rows if "segment_crosses_no_seam_share" in r))
print("  same escape index as the principal rule: " + "; ".join("%s %.4f" % (r["variant"], r["same_escape_index_as_principal"]) for r in window_rows))
bounded = [r for r in window_rows if r["rule"] == "z" and r["reference_escapes_at"] == 0]
pair = (KEEP["trapped: z form"]["lo"]["n"], KEEP["principal body: z form"]["lo"]["n"])
print("  z form, the two bounded references inside the window against each other: same escape index on %.4f of the pixels" % (pair[0] == pair[1]).mean())
E5["test_window"] = {"rows": window_rows, "bounded_references_agree_share": float((pair[0] == pair[1]).mean())}

fig, axes = plt.subplots(2, 5, figsize=(13.5, 7.6))
for col, (name, gref, ref_rule) in enumerate(REFS):
    for row_i, rule in enumerate(("z", "log")):
        tag = "%s: %s form" % (name, rule)
        r = next(x for x in window_rows if x["variant"] == tag)
        img = sl.palette(KEEP[tag]["lo"]["mu"])
        ax = axes[row_i, col]
        ax.imshow(img, origin="lower", extent=EXT, interpolation="nearest")
        if WINDOW[0][0] < gref.real < WINDOW[0][1]:
            ax.plot([gref.real], [gref.imag], "+", color="white", ms=11, mew=1.6)
        ax.set_title(("%s\n" % name if row_i == 0 else "") + "%s form: %d cut, %d seam edges" % (rule, r["cut_edges"], r["seam_edges"]), fontsize=8)
        ax.set_xticks([])
        ax.set_yticks([])
fig.suptitle("Ten pictures of one window: the reference (white cross; the last one lies outside) and the form select the branch", fontsize=10)
fig.tight_layout(h_pad=2.0)
_ = sl.show_as_jpeg(fig, "E5_references")

# %% [markdown]
# Reading the figure and the table:
#
# - **The z-form has two regimes, and the reference decides which.** From the three references whose orbit stays bounded the picture is of the principal type: 55.5 %, 55.5 % and 54.5 % of the window escape, the body and the round bulb are those of E1, and the escape index is the principal rule's on 80.9 %, 78.9 % and 99.9 % of the pixels. The two bounded references inside the window agree with each other on 94.2 %. From the two references that escape, the picture is a different one for each: 99.9 % of the window escapes, 0.5 % and 0.6 % of the pixels are on the lift, 23 % and 21 % have the principal rule's index.
# - **A bounded reference inside the window lowers the visible damage, not the seams.** Cut edges: 607 for the principal rule, 278 and 173 for the z-form from the trapped and the principal-body reference. Seam edges in use: 146,945, 136,693 and 138,689. The arc that slices the lower decorations of the principal picture (top right panel) is absent from the third and fourth panels: the cut of each level now points away from the reference.
# - **The log-form is close to the lift only from a reference that escapes or is real.** Exterior: 97.5 % on the lift, 4,008 cut edges (lift: 3,857). Further in: 64 % on the lift and 6,132 cut edges, the worst of the table. From the two bounded references off the real axis it is a third kind of picture (62.2 % escaping) with wide fans: $1 + X^{ref}_n$ of a bounded orbit has some direction of its own at every level, and the seam of each level is turned by it.
# - **No row is free of seams.** The fewest are 16,916. Each of the ten is a rule applied pixel by pixel: one evaluation, the same at every resolution, and a seam on some edge of every loop round a centre (C4).
# - **On how much of the window is a form the continuation along the segment from its reference?** 0.4 % and 0.5 % for the z-form from the escaping references, 24.4 % and 9.4 % for the log-form. For the bounded references it is 36 % to 39 % with either form, most of it the non-escaping body around the reference.
# - **A note on the seam count of the principal rule.** E4 gave 113,668 for this window, from side codes up to level 40. The 146,945 here are found by continuation along every edge over 28 levels, the way E4 counted every other rule. The two methods differed for the lift as well (17,351 against 23,448).
#
# ### Results 4: the radius of validity
#
# How far from a reference is its nearest seam in use? For the z-form: 120 references drawn from the escaping pixels of the window, each with a grid of its own, 129 × 129 px and 16 predicted radii wide. For the log-form the seams are much further away, so 24 references on the whole window at 200 px.

# %%
# How far does a form stay on the continuation? The distance from a reference to its nearest seam in use.
rng = np.random.default_rng(5)
candidates = np.argwhere((LIFT["n"] > 0) & (LIFT["n"] <= 26))
pick = candidates[rng.choice(len(candidates), 120, replace=False)]
N_LOC = 128
z_rows = []
t0 = time.time()
for j, i in pick:                                  # z form: a grid of its own around each reference, 16 predicted radii wide
    gref = complex(G6[j, i])
    w, dw = sl.lift_orbit_np(np.array([gref]), P, N_C)
    w, dw = w[:, 0], dw[:, 0]
    n_ref = int(LIFT["n"][j, i])
    r_pred = math.pi / np.abs(dw[: n_ref - 1]).max()             # the angle of z_n turns by pi over this distance, n < n_ref
    de = w[n_ref - 1].real / abs(dw[n_ref - 1])                  # distance estimate of the reference
    half = 8.0 * r_pred
    g_loc, _ = sl.grid_gamma((gref.real - half, gref.real + half), (gref.imag - half, gref.imag + half), N_LOC + 1, N_LOC + 1)
    m = sl.perturb_branch(g_loc, P, N_C, gref, w_ref=w, rule="z", wrap_gamma=False)
    res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER, full=False)
    se = sl.seams_in_use(sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL), res["n"])
    jj, ii = np.nonzero(sl.edge_pixels(se["lvl_h"] > 0, se["lvl_v"] > 0))
    r_meas = np.hypot(jj - N_LOC // 2, ii - N_LOC // 2).min() * (2 * half / (N_LOC + 1)) if jj.size else float("inf")
    z_rows.append((n_ref, r_pred, r_meas, de))
z_rows = np.array(z_rows)
t_z = time.time() - t0
ratio_z = z_rows[:, 2] / z_rows[:, 1]

G2, _ = window_grid(200)                           # log form: its seams are far away, so the whole window at 200 px
H2 = (WINDOW[0][1] - WINDOW[0][0]) / 200
lift2 = sl.lifted_escape(G2, P, MAX_ITER, backend="exact", full=False)
se_l2 = sl.seams_in_use(sl.branch_seam_levels(G2, P, np.zeros(G2.shape + (N_C - 1,), dtype=np.int8), None, budget=FULL), lift2["n"])
d_lift_seam = ndimage.distance_transform_edt(~sl.edge_pixels(se_l2["lvl_h"] > 0, se_l2["lvl_v"] > 0)) * H2
found = sl.find_centres(G2, P, 7, rule="lift")
centres = np.concatenate([np.asarray(v, dtype=np.complex128).ravel() for v in found["centres"].values() if len(v)])
candidates = np.argwhere((lift2["n"] > 0) & (lift2["n"] <= 26) & (d_lift_seam > 3 * H2))
pick2 = candidates[rng.choice(len(candidates), 24, replace=False)]
l_rows = []
t0 = time.time()
for j, i in pick2:
    gref = complex(G2[j, i])
    m = sl.perturb_branch(G2, P, N_C, gref, rule="log", wrap_gamma=False)
    res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER, full=False)
    se = sl.seams_in_use(sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL), res["n"])
    jj, ii = np.nonzero(sl.edge_pixels(se["lvl_h"] > 0, se["lvl_v"] > 0))
    w, dw = sl.lift_orbit_np(np.array([gref]), P, N_C)
    n_ref = int(lift2["n"][j, i])
    l_rows.append((np.hypot(jj - j, ii - i).min() * H2, np.abs(centres - gref).min(), d_lift_seam[j, i],
                   math.pi / np.abs(dw[: n_ref - 1, 0]).max()))
l_rows = np.array(l_rows)
t_l = time.time() - t0
q = lambda a: tuple(float(v) for v in np.percentile(a, [25, 50, 75]))
radius = {"z_form": {"references": len(z_rows), "grid": "%d x %d px around each reference, 16 predicted radii wide" % (N_LOC + 1, N_LOC + 1),
                     "measured_over_pi_over_max_dw_quartiles": q(ratio_z), "p5_p95": [float(v) for v in np.percentile(ratio_z, [5, 95])],
                     "predicted_radius_median": float(np.median(z_rows[:, 1])), "predicted_radius_range": [float(z_rows[:, 1].min()), float(z_rows[:, 1].max())],
                     "measured_over_distance_estimate_quartiles": q(z_rows[:, 2] / z_rows[:, 3])},
          "log_form": {"references": len(l_rows), "grid": "the test window at 200 px", "pixel": H2, "centres_of_the_lift_to_level_7": int(centres.size),
                       "measured_over_nearest_centre_quartiles": q(l_rows[:, 0] / l_rows[:, 1]),
                       "measured_over_nearest_seam_of_the_lift_quartiles": q(l_rows[:, 0] / l_rows[:, 2]),
                       "measured_radius_median": float(np.median(l_rows[:, 0])), "over_z_form_prediction_quartiles": q(l_rows[:, 0] / l_rows[:, 3])}}
print("z form, %d exterior references (%.0f s): nearest seam in use / (pi / max_n<n_ref |dw_n/dgamma|): quartiles %.2f, %.2f, %.2f; 5 %% and 95 %%: %.2f, %.2f"
      % (len(z_rows), t_z, *radius["z_form"]["measured_over_pi_over_max_dw_quartiles"], *radius["z_form"]["p5_p95"]))
print("   that radius: median %.4f (range %.5f to %.3f); as a share of the reference's distance estimate: quartiles %.3f, %.3f, %.3f"
      % (np.median(z_rows[:, 2]), z_rows[:, 2].min(), z_rows[:, 2].max(), *radius["z_form"]["measured_over_distance_estimate_quartiles"]))
print("log form, %d exterior references on the window at 200 px (%.0f s): nearest seam in use / nearest centre of the lift (levels up to 7, %d centres): quartiles %.2f, %.2f, %.2f"
      % (len(l_rows), t_l, centres.size, *radius["log_form"]["measured_over_nearest_centre_quartiles"]))
print("   / nearest seam of the lift: quartiles %.2f, %.2f, %.2f; that radius: median %.3f; over the z form's radius at the same reference: quartiles %.1f, %.1f, %.1f"
      % (*radius["log_form"]["measured_over_nearest_seam_of_the_lift_quartiles"], radius["log_form"]["measured_radius_median"],
         *radius["log_form"]["over_z_form_prediction_quartiles"]))
E5["validity_radius"] = radius

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
axes[0].loglog(z_rows[:, 1], z_rows[:, 2], ".", color="#c8641e", ms=5)
lim = (z_rows[:, 1].min() * 0.6, z_rows[:, 1].max() * 1.6)
axes[0].loglog(lim, lim, "-", color="0.5", lw=0.8)
axes[0].set_xlabel(r"$\pi\,/\,\max_{n<n_{ref}} |dw_n/d\gamma|$ at the reference")
axes[0].set_ylabel("distance to the nearest seam in use")
axes[0].set_title("z form: the angle of $z_n$ may turn by $\\pi$", fontsize=9)
axes[1].loglog(l_rows[:, 1], l_rows[:, 0], ".", color="#1e64c8", ms=6)
lim = (l_rows[:, 1].min() * 0.6, l_rows[:, 1].max() * 1.6)
axes[1].loglog(lim, lim, "-", color="0.5", lw=0.8)
axes[1].set_xlabel("distance to the nearest centre of the lift (levels up to 7)")
axes[1].set_ylabel("distance to the nearest seam in use")
axes[1].set_title("log form: as far as the nearest centre", fontsize=9)
for ax in axes:
    ax.grid(True, which="both", lw=0.3, alpha=0.5)
fig.suptitle("How far a form is the continuation from its reference (exterior references on the test window)", fontsize=10)
fig.tight_layout()
sl.save_fig(fig, "E5_radius")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the output and the figure:
#
# - **z-form: the radius is set by an angle, not by a centre.** The nearest seam lies at $0.88\,\pi/\max_n\lvert dw_n/d\gamma\rvert$, the maximum taken over the levels before the reference escapes; the quartiles of the ratio are 0.87 and 0.89 (left panel). The seam is where the angle of some $z_n$ has turned by $\pi$ against the reference's. The median radius is 0.0148, seven pixels of the window, and 8 % of the reference's distance estimate (quartiles 7 % and 11 %). P3 is refuted for this form.
# - **Log-form: the radius is the distance to the nearest centre.** The nearest seam in use is at 0.90 of the distance to the nearest centre of the lift up to level 7 (quartiles 0.81 and 0.99, right panel), and it is the lift's own nearest seam (ratio 1.00 at all three quartiles). The median radius is 0.122, which is 8.4 times the z-form's predicted radius at the same reference (quartiles 5.2 and 10.5). P3 holds for this form.
# - **Why the two differ.** Each form keeps one quantity within $\pi$ of the reference's: $w_n$, or $L_n = w_{n+1} - p\,w_n$. After escape $w_n$ moves by about $p^{\,n}$ times the step, while $L_n$ hardly moves at all; that is why E2 tracked $L_n$. The z-form is the rule `naive_w` of E4, which made 43,533 wrong steps from pixel to pixel where `naive` made 3,991.
# - **The escape radius enters.** "The levels before the reference escapes" are counted up to $\lvert z\rvert = 10^{20}$, the convention of this notebook. A program that bails out at a small radius uses fewer levels, and each level less widens the z-form's radius by the factor $p$.
#
# ### Results 5: scenes A and B, in the c-plane
#
# The benchmark pictures of E1. Here a pixel is put on the sheet of $\gamma$ nearest the reference's, so the cut of level 1 is the ray from the origin opposite the reference, and the reference orbit is the principal one, as a program working in the c-plane would compute it. Scene B is the zoom beside the upper antenna in which the principal rule has its 1,753 cut edges. Its references: $c = 0.3$ as a control; the point of the non-escaping set farthest from its edge, the usual choice of a reference; and the centre of the window, which escapes at level 16.

# %%
# Scenes A and B in the c-plane (the reference orbit is the principal one, as a c-plane program would compute it).
scene_rows = {}
SCENE_KEEP = {}
for scene, refs in (("A", (("c = 0.3", 0.3 + 0j), ("c = 0.3i", 0.3j), ("c = 1.9 + 1.9i", 1.9 + 1.9j))),
                    ("B", (("c = 0.3", 0.3 + 0j), ("deepest pixel", None), ("window centre", None)))):
    c_lo, ext_s = sl.scene_grid(scene, 600)
    c_hi, _ = sl.scene_grid(scene, 1200)
    depth = sl.SCENES[scene]["max_iter"]
    mu_s, n_s, _ = sl.scene_principal(scene, 600)
    mu_s12, _, _ = sl.scene_principal(scene, 1200)
    met_p = sl.cut_metric(mu_s, mu_s12)
    rows = []
    for name, cref in refs:
        if name == "deepest pixel":                # the classical choice: the point of the set farthest from its edge
            depth_map = ndimage.distance_transform_edt(n_s == 0)
            j, i = np.unravel_index(np.argmax(depth_map), depth_map.shape)
            cref = complex(c_lo[j, i])
            name = "deepest pixel, c = %.4f%+.4fi" % (cref.real, cref.imag)
        elif name == "window centre":
            cref = complex(sl.SCENES[scene]["center"])
            name = "window centre, c = %.2f%+.2fi" % (cref.real, cref.imag)
        for rule in ("z", "log") if scene == "A" else ("z",):
            row, keep = score("%s: %s form" % (name, rule), np.log(c_lo), np.log(c_hi), cmath.log(cref), "principal", rule, depth, True)
            row["same_escape_index_as_principal"] = float((keep["lo"]["n"] == n_s).mean())
            rows.append(row)
            SCENE_KEEP[(scene, row["variant"])] = keep
    print("scene %s (c-plane, 600 px, %d levels). Principal rule: %d cut edges of %d eligible, escaping %.4f. Lift (E3): %d cut edges; c-anchored: %d"
          % (scene, depth, met_p["cut_edges"], met_p["eligible_edges"], (n_s > 0).mean(), 813 if scene == "A" else 307, 17 if scene == "A" else 200))
    print_rows(rows, last=("same_escape_index_as_principal", "same index as principal"), extra=("reference_escapes_at", "seam_edges_of_level_1"))
    scene_rows[scene] = {"principal": {"cut_edges": met_p["cut_edges"], "eligible_edges": met_p["eligible_edges"], "escaped_share": float((n_s > 0).mean())},
                         "rows": rows}
    if scene == "B":
        B_EXT, B_MU, B_MET = ext_s, mu_s, met_p
E5["scenes"] = scene_rows

b_tags = [t for (s, t) in SCENE_KEEP if s == "B" and ("deepest" in t or "centre" in t)]
fig, axes = plt.subplots(2, 3, figsize=(13.0, 8.6))
panels = [("principal rule (E1): %d cut edges" % B_MET["cut_edges"], sl.palette(B_MU), B_MET, None)]
for t in b_tags:
    k = SCENE_KEEP[("B", t)]
    panels.append(("%s\n%d cut edges" % (t, k["metric"]["cut_edges"]), sl.palette(k["lo"]["mu"]), k["metric"], k["used"]))
for col, (title, img, met, used) in enumerate(panels):
    axes[0, col].imshow(img, origin="lower", extent=B_EXT, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=9)
    over = 0.45 * img
    if used is not None:
        over[sl.edge_pixels(used["lvl_h"] > 0, used["lvl_v"] > 0)] = (0.3, 0.5, 1.0)
    over[ndimage.binary_dilation(sl.edge_pixels(met["cut_h"], met["cut_v"]))] = (1.0, 1.0, 0.2)
    axes[1, col].imshow(over, origin="lower", extent=B_EXT, interpolation="nearest")
    axes[1, col].set_title("cut edges yellow" + ("" if used is None else ", seams in use blue"), fontsize=9)
    for ax in axes[:, col]:
        ax.set_xlabel("Re $c$")
axes[0, 0].set_ylabel("Im $c$")
axes[1, 0].set_ylabel("Im $c$")
fig.suptitle("Scene B: the principal picture, and the z form from a reference deep in the set and from the centre of the window", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E5_scene_B")

# %% [markdown]
# Reading the table and the figure:
#
# - **The controls hold.** From $c = 0.3$ the z-form has the principal rule's 159 and 1,753 cut edges, and its escape index on 99.98 % of the pixels of scene A and on all of scene B to four decimals. The log-form has the lift's 813 cut edges and 12,370 seam edges (E3, E4).
# - **Scene A: on a whole picture a reference off the real axis makes things worse.** The z-form has 473 cut edges from $c = 0.3i$ and 756 from $1.9 + 1.9i$, against 159. The principal rule's seam of level 1 lies on the negative real axis, where the mirror symmetry of the picture hides it (E1). A reference off the axis turns that seam to the ray opposite itself (300 and 599 edges) and breaks the symmetry. Seam edges in use stay near 80,000 for the z-form and between 12,000 and 15,000 for the log-form.
# - **Scene B: the cut is gone, and so is what it cut (P6).** From the deepest pixel the z-form has 283 cut edges against 1,753, and the long arcs of the principal picture are absent (lower row). But the picture is not the principal one repaired. The decorations on the far side of the old cut are missing, 90.7 % of the window escapes against 96.8 %, and the escape index is the principal rule's on 46.7 % of the pixels. What is drawn is the branch of the body, continued outwards as far as the slits behind its own centres. Seam edges in use: 87,190 against 143,577.
# - **From the centre of the window**, which escapes, the picture is a third one: everything escapes, there are 538 cut edges, and other decorations sit in other places.
# - **So the pair that E1 asked for has its second picture**, with the caveat that E3 and E4 also met: a rule that removes this cut removes the decorations it passes through. Under the lift the window is empty; under the z-form from the body it holds the body's fringe.
#
# ### Results 6: missing data, rebasing, tiles
#
# Rychveldir's second worry was that *"if iteration count jumps up, one would lack the necessary data"*. For perturbation this is the pixel that outlives its reference. Three things are measured on the test window: what the literal recursion does then; what rebasing does to the sheet (when $\lvert z_n\rvert < \lvert\delta_n\rvert$, or when the reference has ended, set $\delta = z_n$ and go on from the start of the reference orbit, which takes the principal power once); and what many references do, one per tile.

# %%
# What the recursion does when its data run out: the literal delta form, rebasing, and tiles of references.
data_rows = []
REBASE = {}
for name, gref, ref_rule in (("exterior", REF_OUT, "lift"), ("principal body", REF_BODY, "principal"), ("trapped", complex(G6[69, 23]), "lift")):
    ref = sl.ref_orbit(gref, P, MAX_ITER, rule=ref_rule)
    e = sl.perturb_escape(G6, P, MAX_ITER, ref, form="eps", rule="z")
    d = sl.perturb_escape(G6, P, MAX_ITER, ref, form="delta")
    rb = sl.perturb_escape(G6, P, MAX_ITER, ref, form="delta", rebase=True)
    rb12 = sl.perturb_escape(G12, P, MAX_ITER, ref, form="delta", rebase=True)
    met = sl.cut_metric(rb["mu"], rb12["mu"])
    ok = d["status"] == sl.PERTURB_OK
    lost = -np.log10(np.maximum(d["zmin"], 1e-300))
    row = {"reference": name, "reference_escapes_at": int(ref["n_escape"]), "delta_data_ended_share": float((~ok).mean()),
           "delta_same_as_eps_kernel_of_the_rest": float(((d["n"] == e["n"]) & ok).sum() / ok.sum()),
           "delta_8_digits_lost_of_the_rest": float(((lost >= 8) & ok).sum() / ok.sum()),
           "criterion_fails_somewhere_share": float((d["nfail"] > 0).mean()),
           "rebased_pixels_share": float((rb["nreb"] > 0).mean()), "rebases_median": float(np.median(rb["nreb"])),
           "first_rebase_changes_the_sheet_share": float((rb["sreb"] != 0).mean()),
           "rebased_same_as_principal": float((rb["n"] == N_P).mean()), "rebased_same_as_plain_z_form": float((rb["n"] == e["n"]).mean()),
           "plain_z_form_same_as_principal": float((e["n"] == N_P).mean()),
           "rebased_escaped_share": float((rb["n"] > 0).mean()), "rebased_cut_edges": met["cut_edges"], "rebased_eligible_edges": met["eligible_edges"]}
    data_rows.append(row)
    REBASE[name] = (e, rb)
    print("%-14s reference (escapes at %d). Literal delta recursion: data ended for %.4f of the pixels; of the others %.4f have the escape index of the eps kernel and %.4f have lost 8 digits or more; |delta_n| < |Z_n| fails somewhere on %.4f"
          % (name, row["reference_escapes_at"], row["delta_data_ended_share"], row["delta_same_as_eps_kernel_of_the_rest"], row["delta_8_digits_lost_of_the_rest"],
             row["criterion_fails_somewhere_share"]))
    print("     rebased: %.4f of the pixels rebase (median %d times); the first rebase changes the sheet on %.4f; same escape index as the principal rule %.4f (plain z form %.4f); cut edges %d of %d eligible; escaping %.4f"
          % (row["rebased_pixels_share"], row["rebases_median"], row["first_rebase_changes_the_sheet_share"], row["rebased_same_as_principal"],
             row["plain_z_form_same_as_principal"], row["rebased_cut_edges"], row["rebased_eligible_edges"], row["rebased_escaped_share"]))
E5["data_and_rebasing"] = data_rows

# the z form while the reference has data, the pointwise lift after its escape
m = sl.perturb_branch(G6, P, N_C, REF_OUT, rule="z", wrap_gamma=False, known="escape")
res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER, full=False)
m12 = sl.perturb_branch(G12, P, N_C, REF_OUT, rule="z", wrap_gamma=False, known="escape")
met = sl.cut_metric(res["mu"], sl.branch_escape(m12["gamma"], P, m12["itin"], MAX_ITER, full=False)["mu"])
se = sl.seams_in_use(sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL), res["n"])
hybrid = {"escaped_share": float((res["n"] > 0).mean()), "share_on_the_lift": float(same_branch(m["itin"], 0, res["n"]).mean()),
          "seam_edges": count_edges(se), "cut_edges": met["cut_edges"], "eligible_edges": met["eligible_edges"]}
print("z form up to the reference's escape, the lift formula after it (exterior reference): on the lift %.4f, seam edges in use %d, cut edges %d of %d eligible, escaping %.4f"
      % (hybrid["share_on_the_lift"], hybrid["seam_edges"], hybrid["cut_edges"], hybrid["eligible_edges"], hybrid["escaped_share"]))
E5["z_form_then_lift"] = hybrid


def tile_references(k):
    """k tiles across the window (and as many down as keeps them square); the reference of a tile is its centre pixel."""
    ny, nx = G6.shape
    ky = max(1, int(round(k * ny / nx)))
    tj = np.minimum((np.arange(ny) * ky) // ny, ky - 1)
    ti = np.minimum((np.arange(nx) * k) // nx, k - 1)
    cj = ((np.arange(ky) + 0.5) * ny / ky).astype(int)
    ci = ((np.arange(k) + 0.5) * nx / k).astype(int)
    return tj[:, None] * k + ti[None, :], G6[cj[:, None], ci[None, :]].ravel(), ky


tile_rows, TILES = [], {}
print("tiles of references on the test window: every tile has its own reference, on the pointwise lift (28 levels of each form, the lift formula after them)")
print("  form   tiles       references  seam edges in use   on tile borders (of border edges)   on the lift   escaping")
for rule in ("z", "log"):
    for k in (1, 4, 16, 64, 200) if rule == "z" else (1, 16, 200):
        ref_id, grefs, ky = tile_references(k)
        w_refs = np.array([sl.lift_init(complex(v), P, N_C) for v in grefs])
        m = sl.perturb_branch(G6, P, N_C, grefs, w_ref=w_refs, ref_id=ref_id, rule=rule, wrap_gamma=False)
        res = sl.branch_escape(m["gamma"], P, m["itin"], MAX_ITER, full=False)
        se = sl.seams_in_use(sl.branch_seam_levels(m["gamma"], P, m["itin"], m["n_trust"], budget=FULL), res["n"])
        sh, sv = se["lvl_h"] > 0, se["lvl_v"] > 0
        bh, bv = ref_id[:, :-1] != ref_id[:, 1:], ref_id[:-1, :] != ref_id[1:, :]
        row = {"rule": rule, "tiles": [k, ky], "references": int(grefs.size), "seam_edges": int(sh.sum() + sv.sum()),
               "seam_edges_on_tile_borders": int((sh & bh).sum() + (sv & bv).sum()), "tile_border_edges": int(bh.sum() + bv.sum()),
               "share_on_the_lift": float(same_branch(m["itin"], 0, res["n"]).mean()), "escaped_share": float((res["n"] > 0).mean())}
        tile_rows.append(row)
        if rule == "z" and k in (4, 16, 64):
            TILES[k] = res["mu"]
        print("  %-4s  %3d x %3d   %6d       %7d             %6d (%6d)                  %.4f       %.4f"
              % (rule, k, ky, row["references"], row["seam_edges"], row["seam_edges_on_tile_borders"], row["tile_border_edges"], row["share_on_the_lift"], row["escaped_share"]))
E5["tiles"] = tile_rows

fig, axes = plt.subplots(2, 3, figsize=(12.0, 10.2))
for col, (title, img) in enumerate((("z form, reference in the principal body", sl.palette(REBASE["principal body"][0]["mu"])),
                                    ("the same, rebased to the start of the orbit", sl.palette(REBASE["principal body"][1]["mu"])),
                                    ("principal rule (E1)", sl.palette(MU_P)))):
    axes[0, col].imshow(img, origin="lower", extent=EXT, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=9)
for col, k in enumerate((4, 16, 64)):
    axes[1, col].imshow(sl.palette(TILES[k]), origin="lower", extent=EXT, interpolation="nearest")
    axes[1, col].set_title("z form, %d tiles across, one lift reference each" % k, fontsize=9)
for ax in axes.ravel():
    ax.set_xticks([])
    ax.set_yticks([])
axes[0, 0].plot([REF_BODY.real], [REF_BODY.imag], "+", color="white", ms=11, mew=1.6)
axes[0, 1].plot([REF_BODY.real], [REF_BODY.imag], "+", color="white", ms=11, mew=1.6)
fig.suptitle("Top: rebasing takes the principal power and brings the principal picture back. Bottom: more references bring the lift back", fontsize=10)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E5_rebase_tiles")

# %% [markdown]
# Reading the output and the figure:
#
# - **The literal recursion with an escaping reference is not a renderer.** From the exterior reference 23.7 % of the pixels outlive the reference. Of the others only 22.0 % have the right escape index, and 81.1 % have lost 8 digits or more. With a bounded reference nothing is lost, and the literal recursion equals the $\varepsilon$ kernel on every pixel, although the criterion $\lvert\delta_n\rvert < \lvert Z_n\rvert$ fails somewhere on 77 % and 81 % of them. A violated criterion marks a choice of branch, not an error of arithmetic.
# - **In logarithmic variables no data are missing.** The $\varepsilon$ kernel needs two angles per level from the reference, and those exist at every level, escaped or not. For the log-form from a lift reference the second of them tends to zero once the reference has escaped, and the rule turns into the lift's formula by itself. This is what E4 found from pixel to pixel: the z-anchored formula is the right substitute.
# - **Rebasing returns the principal rule.** With rebasing, 68 % to 99.9 % of the pixels rebase at least once, and on 25 % to 41 % the first rebase changes the sheet. Afterwards the escape index is the principal rule's on 96.0 %, 87.8 % and 99.3 % of the pixels for the three references, where the plain z-form had 23.3 %, 78.9 % and 80.9 %. The cut edges go back up: 1,232, 519 and 561, against 607 for the principal rule and 173 and 278 for the plain z-form from the two bounded references. The upper row of the figure shows it: the rebased picture has fans again. Rebasing is exact for integer $p$ (Results 1). For a fractional exponent it replaces the reference's branch by the principal one wherever an orbit comes nearer to zero than to the reference, and that is at the centres.
# - **Stitching the lift on after the reference's escape** (z-form up to level 7, the lift's formula after it) is worse than either: 4,380 cut edges and 43,438 seam edges.
# - **More references bring back the rule that made the references.** With one lift reference per tile, the z-form is on the lift on 2 %, 11 %, 44 %, 79 % and 91 % of the pixels for 1, 4, 16, 64 and 200 tiles across, and the log-form on 67 %, 91 % and 98 % for 1, 16 and 200. With one reference per pixel both forms are the lift exactly (a test in `tests/`). On the way there the tile borders are seams, 4,618 of 4,755 border edges at 4 tiles across for the z-form, and the pictures are mosaics (lower row). The z-form still has 94,847 seam edges at 200 tiles across.
# - **Not built:** references that inherit their branch from a parent reference. By E4 that is a tree with the one-evaluation step along long edges.
#
# ### Results 7: without sheets, and past the horizon
#
# Two remaining settings.
#
# 1. E3 found that the c-anchored rule is the map $\zeta \mapsto \lambda\,\zeta^{p} + 1$, $\zeta_1 = 1$, in $\lambda = c^{\,p-1}$ with the principal power: one picture, no sheets. The recursion there is $\delta' = (Z' - 1)\,\operatorname{expm1}\big(\operatorname{log1p}(\delta_\lambda/\Lambda) + p\,\operatorname{log1p}(\delta/Z)\big)$.
# 2. The float64 lift loses the phase of a winding orbit about 33 levels after the orbit leaves the band (E3). Perturbation in its usual role keeps a large quantity in the reference and a small one in the pixel. Does that carry the lift past the horizon?

# %%
# (1) The setting without sheets: zeta -> lambda zeta^p + 1 in lambda = c^(p-1), the c-anchored rule of E3.
LAMBDA_VIEW = {"center": -0.4 + 0j, "width": 5.0}
lam6, EXT_L = sl.grid_c(LAMBDA_VIEW["center"], LAMBDA_VIEW["width"], 600)
lam12, _ = sl.grid_c(LAMBDA_VIEW["center"], LAMBDA_VIEW["width"], 1200)
ca6 = sl.lifted_escape(np.log(lam6) / (P - 1), P, MAX_ITER, anchor="c", full=False)
ca12 = sl.lifted_escape(np.log(lam12) / (P - 1), P, MAX_ITER, anchor="c", full=False)
met_ca = sl.cut_metric(ca6["mu"], ca12["mu"])
print("lambda-plane (centre %.1f, width %.0f, 600 px, %d levels). c-anchored kernel of E3: %d cut edges of %d eligible, escaping %.4f"
      % (LAMBDA_VIEW["center"].real, LAMBDA_VIEW["width"], MAX_ITER, met_ca["cut_edges"], met_ca["eligible_edges"], (ca6["n"] > 0).mean()))
lam_rows, LAM = [], {}
for name, lr in (("-0.5", -0.5 + 0j), ("0.3i", 0.3j), ("-1.2 + 0.3i", -1.2 + 0.3j), ("0.3", 0.3 + 0j), ("2 + 2i", 2 + 2j)):
    a = sl.perturb_escape_lambda(lam6, P, MAX_ITER, lr)
    b = sl.perturb_escape_lambda(lam12, P, MAX_ITER, lr)
    ok = a["status"] == sl.PERTURB_OK
    met = sl.cut_metric(np.where(ok, a["mu"], np.nan), np.where(b["status"] == sl.PERTURB_OK, b["mu"], np.nan))
    rb = sl.perturb_escape_lambda(lam6, P, MAX_ITER, lr, rebase=True)
    rb12 = sl.perturb_escape_lambda(lam12, P, MAX_ITER, lr, rebase=True)
    met_r = sl.cut_metric(rb["mu"], rb12["mu"])
    row = {"reference": name, "reference_levels": int(a["n_ref"]), "data_ended_share": float((~ok).mean()),
           "same_escape_index_as_c_anchored": float((a["n"] == ca6["n"]).mean()), "cut_edges": met["cut_edges"], "eligible_edges": met["eligible_edges"],
           "rebased_same_as_c_anchored": float((rb["n"] == ca6["n"]).mean()), "rebased_cut_edges": met_r["cut_edges"],
           "first_rebase_changes_the_sheet_share": float((rb["sreb"] != 0).mean())}
    lam_rows.append(row)
    LAM[name] = np.where(ok, a["mu"], np.nan)
    print("  reference lambda = %-11s (%3d levels of data): data ended on %.4f; same escape index as the c-anchored rule %.4f; cut edges %4d of %d | rebased: same %.4f, cut edges %d, sheet changed at the first rebase on %.4f"
          % (name, row["reference_levels"], row["data_ended_share"], row["same_escape_index_as_c_anchored"], row["cut_edges"], row["eligible_edges"],
             row["rebased_same_as_c_anchored"], row["rebased_cut_edges"], row["first_rebase_changes_the_sheet_share"]))
E5["lambda_plane"] = {"view": {"center": [LAMBDA_VIEW["center"].real, 0.0], "width": LAMBDA_VIEW["width"]},
                      "c_anchored": {"cut_edges": met_ca["cut_edges"], "eligible_edges": met_ca["eligible_edges"]}, "rows": lam_rows}

# (2) Precision: the pointwise lift computed in float64 deltas around an exact winding reference (frontier window of E3).
FRONTIER = {"center": -0.42 + 0j, "width": 0.36}
c_f, EXT_F = sl.grid_c(FRONTIER["center"], FRONTIER["width"], 600)
g_f = np.log(c_f)
exact_f = sl.lifted_escape(g_f, P, MAX_ITER, backend="exact")
float_f = sl.lifted_escape(g_f, P, MAX_ITER, backend="float")
cls_f = sl.lift_classify(exact_f)
winding = cls_f == 2
turn = lambda a, b: np.abs(((a - b + 0.5) % 1.0) - 0.5)                  # difference of two angles, in turns
float_right = (np.abs(float_f["rho"] - exact_f["rho"]) < 1e-6) & (turn(float_f["t"], exact_f["t"]) < 1e-6)
print("frontier window (c-plane, centre %.2f, width %.2f, 600 px, %d levels): radial escape %.4f, winding %.4f of the pixels (exact sheet index)"
      % (FRONTIER["center"].real, FRONTIER["width"], MAX_ITER, (cls_f == 1).mean(), winding.mean()))
print("  plain float64 lift: flags %.4f of the pixels; on the winding pixels its state at level %d is the exact one on %.4f"
      % ((float_f["nu"] > 0).mean(), MAX_ITER, (float_right & winding).sum() / winding.sum()))
prec_rows, PATCH = [], []
for j, i in ((299, 599), (300, 300)):
    gref = complex(g_f[j, i])
    ref = sl.ref_orbit(gref, P, MAX_ITER)
    e = sl.perturb_escape(g_f, P, MAX_ITER, ref, form="eps", rule="lift", wrap_gamma=False)
    right = (e["n"] == exact_f["n"]) & ((exact_f["n"] > 0) | ((np.abs(e["rho"] - exact_f["rho"]) < 1e-6)
                                                               & (turn((ref["th"][-1] + e["ei"]) / TWO_PI, exact_f["t"]) < 1e-6)))
    clear = e["nu"] == 0
    lab, _ = ndimage.label(clear & winding)
    patch = lab == lab[j, i]
    row = {"reference_pixel": [j, i], "reference_c": [float(c_f[j, i].real), float(c_f[j, i].imag)], "largest_reference_angle": float(np.abs(ref["w"].imag).max()),
           "unflagged_share": float(clear.mean()), "unflagged_pixels": int(clear.sum()), "unflagged_and_exact": int((right & clear).sum()),
           "unflagged_share_of_winding": float((clear & winding).sum() / winding.sum()), "patch_of_the_reference_pixels": int(patch.sum()),
           "patch_share_of_winding": float(patch.sum() / winding.sum())}
    prec_rows.append(row)
    PATCH.append((patch, clear, (j, i)))
    print("  float64 deltas from an exact winding reference at pixel (%d, %d) (its own angle reaches %.1e): unflagged %.4f of the window; exact on %d of %d unflagged pixels; the connected unflagged winding patch of the reference holds %d pixels, %.4f of the winding ones"
          % (j, i, row["largest_reference_angle"], row["unflagged_share"], row["unflagged_and_exact"], row["unflagged_pixels"], row["patch_of_the_reference_pixels"], row["patch_share_of_winding"]))
E5["precision"] = {"window": {"center": [FRONTIER["center"].real, 0.0], "width": FRONTIER["width"]}, "radial_share": float((cls_f == 1).mean()),
                   "winding_share": float(winding.mean()), "plain_float_flagged_share": float((float_f["nu"] > 0).mean()),
                   "plain_float_exact_on_winding_share": float((float_right & winding).sum() / winding.sum()), "references": prec_rows}

fig, axes = plt.subplots(2, 3, figsize=(12.5, 8.6))
for col, (title, mu) in enumerate((("c-anchored rule (E3): %d cut edges" % met_ca["cut_edges"], ca6["mu"]),
                                   ("perturbed from $\\Lambda = 0.3i$: %d cut edges" % lam_rows[1]["cut_edges"], LAM["0.3i"]),
                                   ("perturbed from $\\Lambda = -1.2 + 0.3i$: %d cut edges" % lam_rows[2]["cut_edges"], LAM["-1.2 + 0.3i"]))):
    axes[0, col].imshow(sl.palette(mu), origin="lower", extent=EXT_L, interpolation="nearest")
    axes[0, col].set_title(title, fontsize=9)
    axes[0, col].set_xlabel(r"Re $\lambda$")
class_img = np.zeros(cls_f.shape + (3,))
class_img[cls_f == 1] = sl.palette(exact_f["mu"])[cls_f == 1]
class_img[winding] = (0.35, 0.18, 0.05)
axes[1, 0].imshow(class_img, origin="lower", extent=EXT_F, interpolation="nearest")
axes[1, 0].set_title("frontier window, exact: winding pixels brown", fontsize=9)
for col, (patch, clear, (j, i)) in enumerate(PATCH, start=1):
    img = 0.45 * class_img
    img[~clear] = (0.45, 0.0, 0.45)
    img[patch] = (1.0, 0.85, 0.2)
    axes[1, col].imshow(img, origin="lower", extent=EXT_F, interpolation="nearest")
    axes[1, col].plot([c_f[j, i].real], [c_f[j, i].imag], "+", color="white", ms=11, mew=1.6)
    axes[1, col].set_title("float64 deltas: patch of the reference yellow, flagged purple", fontsize=9)
for ax in axes[1]:
    ax.set_xlabel("Re $c$")
fig.suptitle(r"Top: $\zeta \mapsto \lambda\zeta^{2.5} + 1$, the setting without sheets. Bottom: where float64 deltas reach past the horizon", fontsize=10)
fig.tight_layout(h_pad=2.2)
_ = sl.show_as_jpeg(fig, "E5_lambda_precision")

# %% [markdown]
# Reading the output and the figure:
#
# - **The $\lambda$-plane repeats the story without sheets.** From $\Lambda = -0.5$, whose orbit is real and positive, the recursion is the c-anchored rule: the same escape index on every pixel and the same 30 cut edges. From $\Lambda = 0.3i$ and $-1.2 + 0.3i$ it is another rule, with 138 and 234 cut edges and a fan beside the set (top row). The references that escape ($0.3$, $-1.2 + 0.3i$ and $2 + 2i$) leave 10 %, 5 % and 100 % of the pixels without data. Rebasing gives the c-anchored rule back: the same escape index on every pixel in four cases and on 98.8 % in the fifth.
# - **Float64 differences reach past the horizon on the reference's patch, and nowhere else.** On the frontier window of E3, 57.5 % of the pixels wind without escaping. The plain float64 lift has the exact state at level 200 on none of them. Computed as differences from one exact winding reference, whose own angle reaches $5\times10^{79}$, the state is exact on every pixel that is not flagged: 156,103 of 156,103 and 92,842 of 92,842. The unflagged winding pixels around the reference form one patch (yellow): 65,758 pixels for a reference in the wide part of the winding region, 2,497 for one nearer the frontier. This is the patch of constant sheet index of E3. Inside it the difference of the two angles stays small; across a seam it grows like $p^{\,n}$.
# - **So perturbation is not the remedy for the horizon.** It would need a reference per patch, and at the frontier the patches are smaller than a pixel. The exact sheet index of E3 costs the same and has no patches.

# %%
# Hand-over files.
def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


deep_tag = next(t for t in b_tags if "deepest" in t)
deep_row = next(r for r in scene_rows["B"]["rows"] if r["variant"] == deep_tag)
deep_c = cmath.exp(complex(*deep_row["reference"]))
sl.add_candidate("E5_sceneB_body_branch", "E5",
                 {"map": "power", "p": 2.5, "view": "c", "center": [-0.15, 1.10], "width": 0.5, "max_iter": 300,
                  "branch": "z form of perturbation (w_n nearest the reference's W_n) from one bounded reference: sl.perturb_escape(form='eps', rule='z')",
                  "reference_c": [deep_c.real, deep_c.imag], "reference_orbit": "principal", "backend": "float64 deltas, mpmath reference",
                  "colouring": "smooth escape count"},
                 thumb(sl.palette(SCENE_KEEP[("B", deep_tag)]["lo"]["mu"]), "E5_cand_sceneB_body_branch", (480, 480)),
                 "Scene B on the branch of a reference deep in the set: the cut that sliced the decorations is gone (%d cut edges against 1,753), "
                 "and so are the decorations on its far side. The 'after' picture for E1_sceneB." % deep_row["cut_edges"])
sl.add_candidate("E5_exterior_anchor", "E5",
                 {"map": "power", "p": 2.5, "view": "gamma (unrolled)", "re": list(WINDOW[0]), "im": list(WINDOW[1]), "max_iter": 200,
                  "branch": "z form of perturbation from an exterior reference, whose angle winds: sl.perturb_escape(form='eps', rule='z')",
                  "reference_gamma": [REF_OUT.real, REF_OUT.imag], "reference_orbit": "lift", "backend": "float64 deltas, mpmath reference",
                  "colouring": "smooth escape count"},
                 thumb(sl.palette(ONE["z"]["res"]["mu"]), "E5_cand_exterior_anchor", (390, 510)),
                 "The window of E3_seam_tree again, every pixel tied to one orbit that escapes: a third picture of the same map, "
                 "with the seam tree replaced by a smooth bay.")
sl.add_candidate("E5_sunburst", "E5",
                 {"map": "power", "p": 2.5, "view": "gamma (unrolled)", "re": list(WINDOW[0]), "im": list(WINDOW[1]), "max_iter": 200,
                  "branch": "continuation along the straight segment from one reference to every pixel: sl.perturb_branch(rule='segment')",
                  "reference_gamma": [REF_OUT.real, REF_OUT.imag], "levels_carried": N_C, "backend": "exact",
                  "colouring": "smooth escape count", "cost": "about 1,300 orbit evaluations per pixel"},
                 thumb(sl.palette(SEG["res"]["mu"]), "E5_cand_sunburst", (390, 510)),
                 "What perturbation stands in for, done honestly: one slit behind every centre as seen from the reference. "
                 "The finite-reference twin of E4_radial_slits.")
E5["defaults"] = {"levels_carried": N_C, "tolerance": 0.25, "full_budget": FULL,
                  "z_form_renderer": "sl.perturb_escape(form='eps', rule='z'): float64 deltas, no horizon",
                  "log_form_renderer": "sl.perturb_escape(form='exact', rule='log'): exact sheet index, no horizon",
                  "reference": "sl.ref_orbit (mpmath)"}
sl.save_result("E5", E5)
print("wrote results/E5.json and three gallery candidates")

# %% [markdown]
# **Verdict.**
#
# **Does naive perturbation give branch consistency for free? Next to the reference, yes, and at no cost. Over a picture, no: it is one more rule applied pixel by pixel, and the reference chooses which.**
#
# - *What is true in the claim.* A form is the continuation of the reference's branch at every pixel whose straight segment from the reference crosses none of the form's own seams: 233 of 233 and 12,765 of 12,844 pixels, against 25 of 51,550 and 26 of 38,939 elsewhere. Inside the region $\lvert\delta_n\rvert < \lvert Z_n\rvert$ of the plan's prediction it is so on 67 of 67. It takes one orbit evaluation where the continuation itself takes 1,281.
# - *How far that reaches.* For the z-form the nearest seam lies at $0.88\,\pi/\max_n\lvert dw_n/d\gamma\rvert$, which is 8 % of the distance estimate of an exterior reference, and the region of the plan's criterion is 0.13 % of the window. For the log-form it lies at 0.90 of the distance to the nearest centre, about 8 times further. On the test window a form is the continuation on 0.4 % (z) and 24 % (log) of the pixels from an exterior reference, and on 36 % to 39 % from a bounded one, mostly the body.
# - *What it is beyond that.* A pointwise rule whose anchor is the reference orbit: the z-form keeps $w_n$ nearest $W_n$, the log-form keeps $L_n$ nearest $L^{ref}_n$. The principal rule of E1 and the lift of E3 are the two forms from one reference on the positive real axis. Like them, every form has seams on every picture: at least 16,916 edges in use on the test window, in ten cases.
# - *The reference chooses the picture.* A bounded reference gives a picture of the principal type under the z-form, with the cut of each level turned away from it: 607 cut edges become 173 to 278 on the test window, and 1,753 become 283 in scene B, while the seam edges stay (146,945 against 136,693 and 138,689). The decorations beyond the old cut are not on that branch, and 46.7 % of scene B keeps its escape index. A reference that escapes gives, under the z-form, a picture of its own for each reference. On a whole picture a reference off the real axis is worse than the principal rule: 473 and 756 cut edges against 159 in scene A.
# - *Rebasing undoes it.* Rebasing to the start of the orbit takes the principal power and brings back the principal rule on 88 % to 99 % of the pixels. More references bring back the rule that made the references.
# - *For integer $p$ none of this happens*: every reference and every form gives the classic picture on 160,000 of 160,000 pixels.
#
# **Is perturbation a usable backend? As a way to select a branch, yes. As a repair, no.**
#
# - *Usable:* the z-form in logarithmic variables, `sl.perturb_escape(form="eps", rule="z")`. It runs in float64 with no horizon, because the difference of the angles stays wrapped; it agrees with `mpmath` at 80 of 80 points; it costs what the principal kernel costs. From a bounded reference it draws a branch of the body at every level, where a tree of E4 that starts inside had to continue all 200 levels. The log-form with an exact sheet index (`form="exact"`) is as exact and as cheap.
# - *Not usable:* the literal recursion in $\delta$ with this notebook's escape radius. Beside a reference that has escaped a pixel is rounding noise: 81 % of the pixels that still have data lose 8 digits or more.
# - *Not a remedy for the float64 horizon:* float64 differences are exact only on the reference's patch of constant sheet index, 32 % and 1.2 % of the winding pixels in two trials.
#
# **Claims.**
#
# | Claim | Outcome |
# |---|---|
# | The plan's prediction: perturbation is the continuation along the segment where $\lvert\delta_n\rvert < \lvert Z_n\rvert$ for all $n$ | Confirmed: 67 of 67 on the sub-grid, and 619 of 619 pixels of that region lie where no seam is crossed. The region is 0.13 % of the window |
# | The plan's prediction: it fails at centres, with cuts where $z_n/Z_n \in \mathbb{R}^-$ | Confirmed for the z-form, with a correction: those cuts are a dense family at every level, and they end the validity long before a centre does. For the log-form the cuts are where $(1+X_n)/(1+X^{ref}_n) \in \mathbb{R}^-$, and they do end at centres |
# | C4, "cuts can be moved but not removed" | Supported once more: ten combinations of reference and form on the test window, none without seams (16,916 to 149,544 edges in use) |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | z-form from a real positive reference is the principal rule; log-form from infinity is the lift; integer $p$ is classic | Confirmed: 0 of 360,000 pixels differ up to 100 levels. The log-form is the lift from any real positive reference, not only from infinity. From exterior references the share off the lift falls like $\lvert C\rvert^{-1.63}$ |
# | P2 | Equal to the continuation on the seam-free component of the reference | Corrected: equal where the segment crosses no seam (233 of 233; 12,765 of 12,844). The connected component is far larger for the log-form (89.6 % against 24.7 %). The second half, that the criterion's region lies inside, is confirmed |
# | P3 | Radius = distance to the nearest centre | Confirmed for the log-form (0.90 of it). Refuted for the z-form: $0.88\,\pi/\max\lvert dw_n/d\gamma\rvert$, 8 % of the distance estimate |
# | P4 | z-form: loci that do not end; log-form: the lift's trees, turned; segment: straight slits behind the centres | Confirmed by the pictures and the counts (149,544; 24,006; 46,278 on a ninth of the pixels). The starts and ends of the slits were not counted, and "straight to first order" was not measured |
# | P5 | The scores of the rule it is anchored near | Half right. z-form from a bounded reference: principal type. Log-form from an exterior reference: 97.5 % lift. But the z-form from an escaping reference and the log-form from a bounded one are pictures of their own |
# | P6 | Scene B: the cut leaves the window | Confirmed: 1,753 cut edges become 283. Not foreseen: the decorations beyond the cut go with it |
# | P7 | z-form ends with the reference; log-form goes on as the lift; rebasing gives the principal sheet; tiles tend to the rule of the references | Confirmed. The literal recursion is worse than predicted: wrong before its data end. In logarithmic variables the z-form does not end at all. References inherited from a parent were not built |
# | P8 | z-form has no horizon; log-form only near the reference | Confirmed: no pixel is flagged in any z-form picture; float64 differences for the lift are exact on the reference's patch and flagged elsewhere |
#
# **Refuted and abandoned along the way.**
#
# - *P2 as written*, see above: being connected to the reference is not enough, a pixel must be seen from it along a straight line.
# - *P3 for the z-form*, and with it $p/D$ of E4 as an estimate of the radius: in exploration it was a third of the log-form's measured radius and unrelated to the z-form's.
# - *"Perturbation is continuation along the segment"* as a statement about a picture, the line that E4 handed on. It is, on 0.4 % to 39 % of the window.
# - *One "continuation from the reference".* Straight in $\gamma$ and straight in $c$ agree on 4,303 of 12,939 pixels.
# - *The itinerary of 28 levels with the lift after it as the renderer of a form.* Right for the log-form from an escaping lift reference. Wrong for every rule that holds at all levels: in exploration it made 86 % of the window escape under the z-form from a bounded reference, where 55.5 % does. Replaced by the $\varepsilon$ kernel and the exact log kernel.
# - *Float64 differences as the renderer of the log-form*: 27,243 flagged pixels for the exterior reference. Replaced by the exact sheet index.
# - *The literal $\delta$ recursion as the reference implementation.* Kept for the checks and for rebasing only.
# - *The z-form up to the reference's escape with the lift after it*: 4,380 cut edges.
# - *A first-order formula for the log-form's radius*, $\pi/\max_n\lvert dL_n/d\gamma\rvert$: in exploration the nearest seam was at 0.12 of it. The seams of the log-form belong to trees further away, not to the slope at the reference.
# - *`mpmath` for a whole reference orbit without a guard.* Its complex logarithm does not return on $1 + e^{-10^{80}}$, which is what the lift's step becomes once a reference has escaped for a while. `sl.ref_orbit` sets that logarithm to zero.
# - *Tiles of principal-type references* and *references inherited from a parent*: not run. The first needs a renderer with one reference per tile at all levels; the second is a tree of E4.
#
# **Carried forward.**
#
# - **The tools.** `sl.ref_orbit(gamma_ref, p, n_levels, rule)`; `sl.perturb_escape(gamma, p, max_iter, ref, form, rule)` with `form="eps"` (rules `z`, `log`, `lift`), `"exact"` (rule `log`) and `"delta"` (with `rebase`); `sl.perturb_branch(gamma, p, n_levels, gamma_ref, rule)` for the itinerary, with `rule="segment"` as the continuation along straight segments; `sl.ray_seam_level` and `sl.edge_components` for regions of validity; `sl.perturb_escape_lambda`. Real exponents only.
# - **For the final solution (F1).** The rules now form one family, "keep a quantity nearest an anchor": $w_n$ nearest 0 (principal), $w_n$ nearest $\gamma$ (c-anchored), $L_n$ nearest 0 (lift), $w_n$ nearest $W_n$ (z-form), $L_n$ nearest $L^{ref}_n$ (log-form). A reference is a parameter of the picture, as the order of visit was in E4. The comparison table gets the rows of this entry. If a "reference" mode is offered, it is the z-form from a bounded reference: the branch of the body, fewer cut edges in a zoom, one evaluation per pixel. Rebasing must be off. The limits section must say that the claim holds on a region whose radius is $0.88\,\pi/\max\lvert dw_n/d\gamma\rvert$ (z-form) or the distance to the nearest centre (log-form), and that no reference removes the seams.
# - **For E6.** With `wrap_gamma=False` a form is defined on the unrolled plane as it is. The z-form keeps every angle within $\pi$ of one reference orbit, so it cannot have a vertical period; this was not looked at.
# - **For E7.** The perturbation kernels take a real $p$. For a complex exponent the modulus depends on the unwrapped angle, and the $\varepsilon$ kernel's separation of modulus and angle does not hold.
# - **For E8.** The z-form is a twist profile with a sequence in it: the principal twist, shifted at level $n$ by the angle of $Z_n$. For a reference that escapes that angle is $p^{\,n}\theta \bmod 2\pi$, another shift at every level; this is what makes the first panel of Results 2.
# - **For E9.** `rho` and `ei` of the $\varepsilon$ kernel, and `rho` and `t` of the exact one, are colour fields; `ei` is the angle of $z_n$ against the reference's, in $(-\pi, \pi]$ for the z-form. The z-form's seams are invisible in the escape count far from the set and plain in any colouring that uses the angle, like the principal rule's.
# - **Gallery candidates:** `E5_sceneB_body_branch` (scene B from a reference deep in the set, the second picture of the pair that E1 asked for), `E5_exterior_anchor` (the test window tied to an orbit that escapes), `E5_sunburst` (continuation along straight segments from a finite point; a render needs about 1,300 evaluations per pixel).
