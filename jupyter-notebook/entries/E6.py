# %% [markdown]
# ## E6 — Unrolled sheets: periodicity, Roberts link, spiral view
#
# **Question.** What does the whole Riemann surface look like, and is the Roberts sequence really in it? Screenshot 0.1 asks for branch consistency; E1 to E5 looked at one sheet of $\gamma = \log c$ at a time. Here every sheet is drawn. Screenshot 0.2 praises the Roberts sequence, $\operatorname{fract}(n\alpha)$ with $\alpha$ built from the golden ratio or the plastic number. Claim C6 says the same sequence orders the sheets of $z^p + c$ when $p$ is one of those numbers.
#
# **Prediction** (C6, copied from the plan before running): sheet $k$ of $\gamma$ enters through the phase $e^{2\pi i p k}$: $z_2 = e^{2\pi i p k} c^p + c$. For rational $p = a/b$ the depth-$n$ picture has vertical period $2\pi b^{\,n-1}$; for irrational $p$ it never repeats. The angle dynamics is multiplication by $p$ on the line, a β-transformation. For $p = \varphi$ the first-level sheet twists $\operatorname{fract}(k\varphi)$ are Roberts' R1 sequence; for the plastic number the pair $(\operatorname{fract}(kp), \operatorname{fract}(kp^2))$ is R2 up to an integer unimodular change of coordinates. Golden and plastic are Pisot numbers: sheet $F_m$ (Fibonacci) should match sheet 0 down to depth about $m$.
#
# Eight sharper predictions were written into the session plan before anything was computed.
#
# 1. **P1, twist identity.** On sheet $k$ write $w_n = 2\pi i\,p^{\,n-1}k + v_n$. Then $v$ is the lift on the principal sheet of the non-autonomous map $\hat z \mapsto \hat z^{\,p} + c\,e^{-2\pi i \tau_n}$ with $\tau_n = \operatorname{fract}(p^{\,n}k)$, and $\lvert z_n\rvert = \lvert\hat z_n\rvert$. So $z_2 = e^{2\pi i p k}c^p + c$, and the depth-$N$ picture of a sheet is a function of its twist vector $(\tau_1, \dots, \tau_{N-1})$ only.
# 2. **P2, rational $p = a/b$.** $z_n$ of the pointwise lift has the vertical period of exactly $b^{\,n-1}$ sheets at every radius. Sheets $k$ and $k'$ part at level $2 + j$, with $b^{\,j}$ the largest power of $b$ dividing $k - k'$. The full-depth picture is not periodic. Controls: the principal rule has period 1 sheet, the c-anchored rule $2/(p-1)$ sheets.
# 3. **P3, three continued objects.** Continuation along rows from infinity has the period $b^{\,n-1}$ at every $\operatorname{Re}\gamma$, by the identity theorem, but is another function behind the first seam. Only continuation along circles (columns) has the period $b$ near $c = 0$.
# 4. **P4, Roberts.** For an algebraic integer of degree $d$ the twist vector is a function of $(\operatorname{fract}(kp), \dots, \operatorname{fract}(kp^{\,d-1}))$. For $\varphi$ it is a function of $x = \operatorname{fract}(k\varphi)$ alone, $\tau_n = \operatorname{fract}(F_n x)$, and $\operatorname{fract}(k/\varphi) = \operatorname{fract}(k\varphi)$ is R1. For the plastic number $g$: $(\operatorname{fract}(k/g), \operatorname{fract}(k/g^2)) = M\,(\operatorname{fract}(kg), \operatorname{fract}(kg^2)) \bmod 1$ with $M = \begin{pmatrix} 0 & 1 \\ 1 & -1\end{pmatrix}$, which is R2. Discrepancy of order $\log N / N$.
# 5. **P5, similarity.** For $\varphi$ the mismatch between sheets $k$ and $k'$ rises with $\lVert (k - k')\varphi\rVert$, the distance to the nearest integer, with little scatter. For $5/2$ it is a function of $v_2(k - k')$, the number of factors 2.
# 6. **P6, Fibonacci and Pisot.** Sheet $F_m$ first differs from sheet 0 at level $m + \log_\varphi(\sqrt5\,\mathrm{tol}) + 1$, slope 1 in $m$. The same law holds for $\sqrt3$ at the denominators of its convergents, so the match is not a Pisot property. What Pisot adds is that the twists die out on every sheet, $\lvert\tau_n\rvert \le \lvert k\rvert\,\varphi^{-n}$, so every sheet of $\varphi$ and of the plastic number keeps a body whose $z_n$ converges, while for $5/2$, $7/3$, $3/2$ and $\sqrt3$ only sheet 0 does.
# 7. **P7, the z-form of E5 on the unrolled plane.** With `wrap_gamma=False` the sheet enters at level 1 only: period exactly $b$ sheets for rational $p$, and a smooth function of $\operatorname{fract}(k\varphi)$ for $\varphi$.
# 8. **P8, β-transformation.** Far out the principal rule's angle follows $\theta \mapsto \operatorname{wrap}(p\,\theta)$, and the cut directions of level $m$ on a large circle number the solutions of $T^{m-1}\theta = \pi$: 2, 6, 14, 36 for $p = 2.5$.
#
# P2 contains a slip that was written down with the rest: the c-anchored period is $2\pi/(p-1)$ in $\operatorname{Im}\gamma$, which is $1/(p-1)$ sheets, not $2/(p-1)$.
#
# What was known when these were written: E2 had followed $z_n$ around circles (it returns after $b^{\,n-1}$ turns far out and after $b$ turns near zero); E3 had found that for $5/2$ sheet $k$ parts from sheet 0 at level $2 + v_2(k)$ and that the lift's picture of scene C does not repeat; E5 had left the z-form on the unrolled plane unexamined. No picture of more than four sheets existed.
#
# Decisions taken on paper.
#
# - **A sheet is a phase sequence.** The derivation behind P1 takes three lines. Put $\gamma = \gamma_0 + 2\pi i k$ and $w_n = 2\pi i\,p^{\,n-1}k + v_n$. Then $X_n = c\,e^{-p w_n} = c\,e^{-p v_n}\,e^{-2\pi i p^{n} k}$, the principal logarithm $L_n = \operatorname{Log}(1 + X_n)$ depends on $k$ through $\operatorname{fract}(p^{\,n}k)$ only, and $v_{n+1} = p\,v_n + L_n$. In $\hat z_n = e^{v_n}$ this reads $\hat z_{n+1} = \hat z_n^{\,p} + c\,e^{-2\pi i\tau_n}$: the same map with the parameter turned by another angle at every level. So sheets are compared through their twists, and a kernel that takes any twist sequence draws them all.
# - **Exponents.** $5/2$, $3/2$, $7/3$ (rational), $\varphi$ and the plastic number (Pisot, Roberts' constants), and $\sqrt3$ as the control that is irrational but not Pisot. Every picture uses an exact sheet index: `backend="exact"` for the rationals, `"fixed"` for the others.
# - **Windows.** $\operatorname{Re}\gamma$ runs from below $\ln c^*$, inside which every orbit is bounded on every sheet, to above $\ln 2/(p-1)$, outside which the lift has no seam (E3).
# - **Sheet $k$** is the strip $(2k-1)\pi < \operatorname{Im}\gamma \le (2k+1)\pi$, and grids have the same rows on every sheet, so a shift by whole sheets is a shift by whole rows.
# - **Mismatch** of two sheets: the share of pixels whose escape index differs, at 200 levels.
# - **Which object.** Unless said otherwise the pointwise z-anchored lift. Continuation along rows and along columns (E4) is compared with it in Results 3.
#
# **Method.**
#
# 1. Build the kernel with a twist sequence and check P1 against the lift, against `mpmath`, and for integer $p$.
# 2. Draw five exponents on six sheets each, and two of them unrolled over eight sheets.
# 3. Rational $p$: the exact period of $z_n$ in sheets, the vertical autocorrelation of depth-capped and full pictures with two controls, and the three continued objects on sixteen sheets. Tests P2 and P3.
# 4. The twists themselves: the Roberts identities and discrepancies. Tests P4.
# 5. All pairs among 129 to 145 sheets: mismatch against the distance of the twists. The one-parameter family behind the sheets of $\varphi$. Tests P5.
# 6. Best-return sheets against sheet 0, level by level; whether orbits that never escape settle down in $z$. Tests P6.
# 7. The z-form on the unrolled plane, and the principal rule on large circles against the β-map. Tests P7 and P8.
# 8. The spiral view of section 1.7.

# %%
sl.show_source(sl.sheet_twists, sl.spiral_gamma)

# %% [markdown]
# `sheet_twists(k, p, n)` returns $\tau_n = (p^{\,n} - 1)\,k \bmod 1$ for a shift by $k$ sheets, computed exactly; for an integer $k$ this is $\operatorname{fract}(p^{\,n}k)$. `spiral_gamma` is the map of section 1.7. Three more functions were added:
#
# - `sl.twisted_escape(gamma, p, max_iter, twist)` is the exact-index kernel of E3 with one line added: the phase $2\pi\,\tau_n$ is taken off $X_n$. It draws the lift of $\hat z \mapsto \hat z^{\,p} + c\,e^{-2\pi i\tau_n}$ for any sequence $\tau$.
# - `sl.sheet_grid(re_range, (k_lo, k_hi), nx, rows_per_sheet)` is an unrolled grid with the same rows on every sheet.
# - `sl.star_discrepancy_1d` and `sl.l2_star_discrepancy` measure how evenly a point set fills the unit interval or cube.
#
# ### Results 1: a sheet is the principal sheet with a rotating parameter

# %%
import mpmath as mp
from fractions import Fraction
from PIL import Image
from scipy import stats

TWO_PI = 2.0 * math.pi
MAX_ITER = 200                                     # depth of every full picture
BROWN = (0.35, 0.18, 0.05)                         # non-escaping, angle outside the band ("winding"), as in E3 to E5
TEAL = (0.0, 0.42, 0.45)                           # winding, but z_n converges (Results 6)
SQRT3 = math.sqrt(3.0)
# name -> (p, backend, exact_p, window in Re gamma: from below ln c* to above the seam-free radius ln 2 / (p - 1))
EXPS = {
    "5/2": (2.5, "exact", Fraction(5, 2), (-1.4, 0.8)),
    "3/2": (1.5, "exact", Fraction(3, 2), (-2.2, 1.8)),
    "7/3": (7.0 / 3.0, "exact", Fraction(7, 3), (-1.5, 0.9)),
    "phi": (sl.PHI, "fixed", "phi", (-2.5, 1.5)),
    "plastic": (sl.PLASTIC, "fixed", "plastic", (-2.8, 2.6)),
    "sqrt3": (SQRT3, "fixed", (lambda: mp.sqrt(3)), (-2.4, 1.4)),
}
LABEL = {"5/2": "5/2", "3/2": "3/2", "7/3": "7/3", "phi": r"$\varphi$", "plastic": "plastic", "sqrt3": r"$\sqrt{3}$"}
E6 = {"session": "E6", "date": "2026-12-21", "max_iter": MAX_ITER}       # everything that goes to results/E6.json


def lift(g, name, n=MAX_ITER, **kw):
    """The pointwise z-anchored lift with an exact sheet index, for an exponent of the table."""
    p, backend, ex, _ = EXPS[name]
    return sl.lifted_escape(g, p, n, backend=backend, exact_p=ex, **kw)


def twisted(g, name, twist, n=MAX_ITER, **kw):
    p, backend, ex, _ = EXPS[name]
    return sl.twisted_escape(g, p, n, twist, backend=backend, exact_p=ex, **kw)


def twists(k, name, n=MAX_ITER):
    return sl.sheet_twists(k, EXPS[name][0], n, exact_p=EXPS[name][2])


def up(g, k):
    """The grid moved up by k sheets."""
    return g + TWO_PI * 1j * k


def z_of(res):
    """z at the last level reached, from the kernel's ln|z| and angle."""
    return np.exp(np.minimum(res["rho"], 700.0) + TWO_PI * 1j * res["t"])


def differs(za, zb, tol=1e-6):
    """Share of pixels at which two fields of z differ by more than tol, relatively."""
    return float((np.abs(za - zb) > tol * (np.abs(za) + np.abs(zb))).mean())


def circ(x):
    """Distance to the nearest integer."""
    return np.abs(x - np.round(x))


def v_adic(k, b):
    """The largest j with b^j dividing k (99 for k = 0)."""
    if k == 0:
        return 99
    v = 0
    while k % b == 0:
        k //= b
        v += 1
    return v


def class_picture(res, phase=0.0):
    """Escape count in the palette; non-escaping pixels black where the angle stays in the band, brown where it winds."""
    img = sl.palette(res["mu"], phase=phase)
    img[sl.lift_classify(res) == 2] = BROWN
    return img


print("exponent   p          c* (ln)             seam-free radius (ln)     band half width    backend")
E6["exponents"] = {}
for name, (p, backend, ex, win) in EXPS.items():
    cs = (p - 1.0) / p ** (p / (p - 1.0))
    E6["exponents"][name] = {"p": p, "backend": backend, "window_re_gamma": list(win), "c_star": cs,
                             "seam_free_radius": 2.0 ** (1.0 / (p - 1.0)), "band_half_width_sheets": 0.5 / (p - 1.0)}
    print("%-9s  %.6f   %.4f (%+.3f)    %.3f (%+.3f)            %.3f sheets       %s"
          % (name, p, cs, math.log(cs), 2.0 ** (1.0 / (p - 1.0)), math.log(2.0) / (p - 1.0), 0.5 / (p - 1.0), backend))

# P1: a sheet is the principal sheet with a rotating parameter
ident = []
print("\nsheet k against the principal sheet with the twists fract(p^n k): pixels whose escape index differs, median |d mu|")
for name, (p, backend, ex, win) in EXPS.items():
    g, _ = sl.sheet_grid(win, (0, 0), 160, 256)
    plain = lift(up(g, 3), name)
    zero = twisted(up(g, 3), name, np.zeros(MAX_ITER - 1))
    same_fields = all(np.array_equal(plain[key], zero[key], equal_nan=True) for key in ("mu", "n", "nw", "nu", "b", "rho", "t"))
    row = {"p": name, "pixels": int(g.size), "zero_twist_is_the_lift": bool(same_fields), "sheets": []}
    cells = []
    for k in (1, 2, 5, -3, 34, 1000, Fraction(2, 3), 0.37):
        a = lift(up(g, float(k)), name)
        b = twisted(g, name, twists(k, name))
        both = (a["n"] > 0) & (a["n"] == b["n"])
        row["sheets"].append({"k": str(k), "n_differs": int((a["n"] != b["n"]).sum()),
                              "median_dmu": float(np.median(np.abs(a["mu"][both] - b["mu"][both])))})
        cells.append("%s: %d" % (k, row["sheets"][-1]["n_differs"]))
    z2_err = 0.0
    for k in (1, 2, 7):
        z2 = z_of(lift(up(g, k), name, n=2))
        pred = np.exp(TWO_PI * 1j * twists(k, name, 3)[0]) * np.exp(p * g) + np.exp(g)
        z2_err = max(z2_err, float((np.abs(z2 - pred) / np.abs(pred)).max()))
    row["z2_identity_max_relative_error"] = z2_err
    row["median_dmu_max"] = max(s["median_dmu"] for s in row["sheets"])
    ident.append(row)
    print("  p = %-7s %d px; zero twist = lift, field by field: %s; shift k: pixels  %s;  largest median |d mu| %.1e;  z_2 identity to %.0e"
          % (name, g.size, same_fields, "  ".join(cells), row["median_dmu_max"], z2_err))
E6["identity"] = ident

# the same against mpmath, and the integer-p control
rng = np.random.default_rng(1)
mp_rows = []
for name, k, n_lev, dps in (("phi", 13, 80, 80), ("5/2", 5, 60, 80)):
    p, backend, ex, win = EXPS[name]
    pts = rng.uniform(win[0], win[1], 12) + 1j * rng.uniform(-math.pi, math.pi, 12)
    res = twisted(pts[None, :], name, twists(k, name, n_lev), n=n_lev)
    agree = 0
    for q, gq in enumerate(pts):
        ws = sl.lift_orbit_mp(complex(gq.real, gq.imag + TWO_PI * k), "phi" if name == "phi" else mp.mpf(5) / 2, n_lev, dps=dps)
        agree += int((len(ws) if ws[-1].real > sl.ESCAPE_RHO else 0) == res["n"][0, q])
    mp_rows.append({"p": name, "sheet": k, "levels": n_lev, "points": 12, "escape_index_agrees": agree})
    print("mpmath on sheet %d of p = %s, %d levels: the twisted kernel on the principal sheet has the same escape index at %d of 12 points"
          % (k, name, n_lev, agree))
E6["identity_mpmath"] = mp_rows
g2, _ = sl.sheet_grid((-1.5, 1.0), (0, 0), 160, 256)
int_rows = []
for p_int in (2, 3):
    ref_n = sl.lifted_escape(g2, p_int, MAX_ITER, backend="exact")["n"]
    n_diff = sum(int((sl.lifted_escape(up(g2, k), p_int, MAX_ITER, backend="exact")["n"] != ref_n).sum()) for k in (1, 2, 5, 34))
    tw_max = max(float(np.abs(sl.sheet_twists(k, p_int, 40)).max()) for k in (1, 2, 5, 34))
    int_rows.append({"p": p_int, "largest_twist": tw_max, "pixels_that_differ": n_diff, "pixels_compared": 4 * int(g2.size)})
    print("control p = %d: largest twist of sheets 1, 2, 5, 34: %.0e; pixels whose escape index differs from sheet 0: %d of %d"
          % (p_int, tw_max, n_diff, 4 * g2.size))
E6["identity_integer_p"] = int_rows

# %% [markdown]
# Reading the output:
#
# - **P1 holds exactly.** With all twists zero the new kernel returns the lift of E3 field by field, for six exponents. With the twists of sheet $k$ it returns, on the principal sheet, the escape index of sheet $k$ on every one of 40,960 pixels, for $k = 1, 2, 5, -3, 34, 1000$ and all six exponents, with one exception (one pixel, $\varphi$, $k = -3$). The smooth count agrees to $1.3 \times 10^{-13}$ in the median. The identity $z_2 = e^{2\pi i p k}c^p + c$ of C6 holds to $4 \times 10^{-13}$.
# - **It holds for a shift by any real number of sheets.** The columns $2/3$ and $0.37$ move the grid up by that fraction of a sheet, which also turns $c$. The twists are then $\tau_n = \operatorname{fract}((p^{\,n} - 1)s)$, and the two kernels agree on every pixel. This was not in P1; it came out of the autocorrelation of Results 3 and is used there.
# - **`mpmath` agrees** at 12 of 12 points on sheet 13 of $\varphi$ and at 12 of 12 on sheet 5 of $5/2$.
# - **Integer $p$ is the control.** Every twist is zero, and the escape index of sheets 1, 2, 5 and 34 equals that of sheet 0 on 163,839 of 163,840 pixels for $p = 2$ and on all of them for $p = 3$.
#
# So the sheets of $z^p + c$ are one map with a different sequence of rotations of $c$: nothing for integer $p$, a new rotation at every level otherwise. The rest of this entry is about those sequences.
#
# ### Results 2: five exponents, six sheets, and two friezes

# %%
# Five exponents, six sheets each, drawn as six copies of the c-plane (the seam of each copy is the negative real axis).
WIDTH = {"5/2": 4.4, "3/2": 9.0, "7/3": 4.6, "phi": 8.0, "plastic": 14.0}
fig, axes = plt.subplots(5, 6, figsize=(13.2, 11.1))
sheet_stats = {}
for row, name in enumerate(("5/2", "3/2", "7/3", "phi", "plastic")):
    c, ext = sl.grid_c(0, WIDTH[name], 220)
    sheet_stats[name] = []
    for k in range(6):
        r = lift(up(np.log(c), k), name)
        cls = sl.lift_classify(r)
        sheet_stats[name].append([float((cls == v).mean()) for v in (1, 0, 2)])
        ax = axes[row, k]
        ax.imshow(class_picture(r), origin="lower", extent=ext, interpolation="bilinear")
        ax.set_xticks([])
        ax.set_yticks([])
        if row == 0:
            ax.set_title("sheet %d" % k, fontsize=9)
        if k == 0:
            ax.set_ylabel("p = %s   (width %g)" % (LABEL[name], WIDTH[name]), fontsize=9)
fig.tight_layout(pad=0.3)
_ = sl.show_as_jpeg(fig, "E6_sheets")
print("share of each c-plane tile, sheets 0 .. 5: escaping / in the band / winding")
for name, rows in sheet_stats.items():
    print("  p = %-7s " % name + "   ".join("%.3f / %.3f / %.3f" % tuple(v) for v in rows))
E6["sheets_c_plane"] = {"width": WIDTH, "escaping_band_winding": sheet_stats}

# Where does the positive real axis of each sheet start to escape? (Im gamma = 2 pi k: the valleys of the picture below.)
axis_rows = {}
print("\nsmallest |c| that escapes on the positive real axis of sheet k (2001 points from the left edge of the window), against c*")
for name, (p, backend, ex, win) in EXPS.items():
    xr = np.linspace(win[0], win[1], 2001)
    row = []
    for k in range(8):
        n_line = lift((xr + TWO_PI * 1j * k)[None, :], name, full=False)["n"][0]
        row.append(float(np.exp(xr[np.argmax(n_line > 0)])) if (n_line > 0).any() else float("nan"))
    axis_rows[name] = row
    print("  p = %-7s c* = %.4f;  sheets 0 .. 7:  %s" % (name, E6["exponents"][name]["c_star"], "  ".join("%.4f" % v for v in row)))
E6["positive_real_axis_threshold"] = axis_rows

# The same surfaces unrolled: Im gamma runs to the right, one sheet per two units of pi.
FRIEZE = {}
fig, axes = plt.subplots(4, 1, figsize=(13.2, 8.4), gridspec_kw={"height_ratios": [4.0, 4.0, 2.2, 2.2]})
for name, sheets, nx, rows_ax in (("phi", (-1, 6), 260, (0, 1)), ("5/2", (0, 7), 200, (2, 3))):
    p, backend, ex, win = EXPS[name]
    g, ext = sl.sheet_grid(win, sheets, nx)
    res = lift(g, name)
    img = class_picture(res)
    FRIEZE[name] = {"img": img, "ext": ext, "sheets": sheets, "nx": nx}
    half = img.shape[0] // 2
    for part, ax_i in enumerate(rows_ax):
        ax = axes[ax_i]
        piece = img[part * half:(part + 1) * half]
        y0 = ext[2] + part * (ext[3] - ext[2]) / 2.0
        ax.imshow(np.transpose(piece, (1, 0, 2)), origin="lower", aspect="auto", interpolation="bilinear",
                  extent=(y0 / math.pi, (y0 + (ext[3] - ext[2]) / 2.0) / math.pi, ext[0], ext[1]))
        ax.set_ylabel(r"Re $\gamma$", fontsize=8)
        ax.set_title(r"p = %s, sheets %d to %d" % (LABEL[name], sheets[0] + 4 * part, sheets[0] + 4 * part + 3), fontsize=9)
        ax.tick_params(labelsize=7)
axes[3].set_xlabel(r"Im $\gamma$ / $\pi$   (sheet $k$ is centred at $2k$)", fontsize=8)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E6_friezes")

# %% [markdown]
# Reading the output and the two figures. Black is a non-escaping pixel whose angle stays in the band $\lvert\Theta\rvert \le \pi/(p-1)$, brown one whose angle winds (E3).
#
# - **Every sheet is another picture, and all of them are full planes.** In the tiles each sheet is a copy of the c-plane with its seam on the negative real axis, where it is glued to the next. The body sits at the origin on every sheet. The black part exists only where the band reaches: sheet 0 for $5/2$ and $7/3$, sheets 0 and 1 for $3/2$, $\varphi$ and the plastic number, whose bands are 1.0, 0.81 and 1.54 sheets wide on each side.
# - **For $5/2$ and $7/3$ the body is larger on sheet 0** (4.1 % and 3.6 % of the tile against 3.2 % and 2.7 %). For $\varphi$ it has the same size on every sheet (1.3 % to 1.4 %).
# - **The positive real axis tells the two kinds of exponent apart.** On sheet 0 a real $c > 0$ has a real orbit, which escapes exactly when $c > c^* = (p-1)/p^{\,p/(p-1)}$. For $\varphi$ the first point of the positive real axis that escapes within 200 levels is $c = 0.1759$ on all eight sheets ($c^* = 0.1753$). For the plastic number it is 0.1041 on seven of eight ($c^* = 0.1031$; sheet 1 lies inside the band, where the orbit stays bounded up to 0.485). For $5/2$, $3/2$, $7/3$ and $\sqrt3$ only sheet 0 has it; the others begin to escape at 0.36 to 0.41, 0.24 to 0.28, 0.37 to 0.42 and 0.26 to 0.32.
# - **The friezes show it.** Unrolled, $z^{\varphi} + c$ has a valley at every $\operatorname{Im}\gamma = 2\pi k$, down to $\operatorname{Re}\gamma \approx \ln c^* = -1.74$, and between two valleys the same hill with other decorations. The coastline has the period of one sheet; the decorations do not repeat. $z^{5/2} + c$ has its one valley on sheet 0 and a ragged coast with no period elsewhere. Results 6 explains the difference.
# - **The band is a matter of bookkeeping for $\varphi$.** The black region of its frieze ends on the vertical lines $\operatorname{Im}\gamma = \pm 1.618\,\pi$, but the coast does not notice them.
#
# ### Results 3: periods

# %%
# (i) The exact period of z_n in whole sheets, rational p = a / b.
period_rows = []
print("period of z_n in whole sheets (pointwise lift; smallest shift s with the same z_n on every sheet), predicted b^(n-1)")
for name, n_max in (("5/2", 6), ("3/2", 6), ("7/3", 5)):
    p, backend, ex, win = EXPS[name]
    b = ex.denominator
    g, _ = sl.sheet_grid(win, (0, 0), 64, 96)
    for n in range(2, n_max + 1):
        pred = b ** (n - 1)
        big_k = 2 * pred + 2
        zs = [z_of(lift(up(g, k), name, n=n)) for k in range(big_k)]
        d = np.array([np.mean([differs(zs[k], zs[k + s]) for k in range(big_k - s)]) for s in range(1, pred + 1)])
        hit = np.nonzero(d < 1e-3)[0]
        period = int(hit[0]) + 1 if hit.size else 0
        other = float(d[:pred - 1].min()) if pred > 1 else float("nan")
        period_rows.append({"p": name, "level": n, "predicted": pred, "measured": period, "sheets_compared": big_k,
                            "mismatch_at_the_period": float(d[pred - 1]), "smallest_mismatch_at_other_shifts": other})
        print("  p = %s  z_%d: predicted %3d, measured %3d (%3d sheets compared; pixels that differ at the period %.4f, at any smaller shift at least %.3f)"
              % (name, n, pred, period, big_k, d[pred - 1], other))
    gl, _ = sl.sheet_grid((win[0], win[0] + 0.3), (0, 0), 16, 32)
    part = []
    for k in (1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 27, 32, 36, 64, 81):
        first = next((n for n in range(2, 12) if differs(z_of(lift(up(gl, k), name, n=n)), z_of(lift(gl, name, n=n))) > 0.5), 0)
        part.append((k, first, 2 + v_adic(k, b)))
    print("     first level at which sheet k differs from sheet 0, measured / 2 + v_%d(k):  " % b + "  ".join("%d: %d/%d" % r for r in part))
    period_rows.append({"p": name, "first_level_that_differs": [list(r) for r in part],
                        "all_equal_2_plus_valuation": bool(all(r[1] == r[2] for r in part))})
E6["sheet_periods"] = period_rows


# (ii) Vertical autocorrelation of the picture of ln|z_n|: the period of what an escape count can see.
def autocorr(img, max_lag):
    """Vertical autocorrelation of an image (rows run along Im gamma), column means removed, lags 0 .. max_lag rows."""
    a = img - img.mean(axis=0, keepdims=True)
    ny = a.shape[0]
    out = np.empty(max_lag + 1)
    for lag in range(max_lag + 1):
        u, v = a[lag:], a[:ny - lag]
        out[lag] = (u * v).sum() / math.sqrt((u * u).sum() * (v * v).sum())
    return out


def level_image(g, name, n, rule):
    p = EXPS[name][0]
    if rule == "principal":
        img = np.log(np.abs(sl.principal_orbit_np(np.exp(g), p, n)[n - 1]))
    elif rule == "c-anchored":
        img = sl.lifted_escape(g, p, n, anchor="c")["rho"]
    else:
        img = lift(g, name, n=n)["rho"]
    return np.clip(np.nan_to_num(img, nan=0.0, posinf=60.0), -60.0, 60.0)


ROWS = 96                                           # rows per sheet: lags are resolved to 1/96 of a sheet
ROWS_OF = {"5/2": 96, "3/2": 96, "7/3": 96, "phi": 89}   # 89 for phi: 144 rows are then 1.61798 sheets, 1 / (phi - 1) to 5e-5
ac_rows, AC = [], {}
print("\nvertical period of the picture of ln|z_n| (first lag above 0.2 sheets with autocorrelation > 0.9999), in sheets; lags up to 22")
for name in ("5/2", "3/2", "7/3", "phi"):
    p, backend, ex, win = EXPS[name]
    rows = ROWS_OF[name]
    g, _ = sl.sheet_grid(win, (0, 31), 48, rows)
    for n in (2, 3, 4, 5):
        cells = []
        for rule in (("lift", "principal", "c-anchored") if n == 4 else ("lift",)):
            ac = autocorr(level_image(g, name, n, rule), 22 * rows)
            AC[(name, n, rule)] = ac
            hit = np.nonzero(ac[rows // 5:] > 0.9999)[0]
            first = (int(hit[0]) + rows // 5) / rows if hit.size else float("nan")
            if name == "phi":
                pred = {"lift": float("nan") if n > 2 else 1.0 / (p - 1.0), "principal": 1.0, "c-anchored": 1.0 / (p - 1.0)}[rule]
            else:
                a_, b_ = ex.numerator, ex.denominator
                pred = {"lift": b_ ** (n - 1) / (a_ - b_), "principal": 1.0, "c-anchored": 1.0 / (p - 1.0)}[rule]
            best = int(np.argmax(ac[rows // 5:])) + rows // 5
            ac_rows.append({"p": name, "level": n, "rule": rule, "first_lag": first, "predicted": pred,
                            "largest_ac_beyond_0.2_sheets": float(ac[best]), "at_lag": best / rows})
            cells.append("%s %.3f (predicted %.3f; largest %.4f at %.3f)" % (rule, first, pred, ac[best], best / rows))
        print("  p = %-4s z_%d: %s" % (name, n, " | ".join(cells)))
E6["autocorrelation"] = ac_rows

# the same for the full escape picture (200 levels): peaks, but never 1
FULL_AC = {}
for name in ("5/2", "phi"):
    g, _ = sl.sheet_grid(EXPS[name][3], (0, 47), 64, ROWS)
    n_img = lift(g, name, full=False)["n"].astype(np.float64)
    n_img[n_img == 0] = 60.0
    FULL_AC[name] = autocorr(np.minimum(n_img, 60.0), 26 * ROWS)
lag = np.arange(26 * ROWS + 1) / ROWS
peaks = {}
for name, lags in (("5/2", (2 / 3, 4 / 3, 8 / 3, 16 / 3, 32 / 3, 64 / 3, 1, 2, 4, 8, 16)), ("phi", (1.0 / (sl.PHI - 1.0), 1, 2, 3, 5, 8, 13, 21))):
    peaks[name] = [[float(v), float(FULL_AC[name][int(round(v * ROWS))])] for v in lags]
    print("full escape picture, p = %s: autocorrelation at the lags (sheets)  " % name
          + "  ".join("%.3f: %.3f" % tuple(v) for v in peaks[name]))
E6["autocorrelation_full_depth"] = peaks

fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.6))
lag20 = np.arange(22 * ROWS + 1) / ROWS
m_lag = np.arange(1, 33)                             # the candidates: multiples of 2/3 sheet = 64 rows
for n, marker in ((2, "o"), (3, "s"), (4, "^"), (5, "x")):
    axes[0].semilogy(m_lag * 2.0 / 3.0, np.maximum(1.0 - AC[("5/2", n, "lift")][m_lag * 64], 1e-9), marker, ms=4, ls="-", lw=0.5,
                     label=r"$\ln|z_%d|$: period $2^{%d}/3$" % (n, n - 1))
axes[0].set_ylim(3e-10, 3.0)
axes[0].set_title("p = 5/2, lift: 1 - autocorrelation at multiples of 2/3 sheet", fontsize=9)
axes[1].plot(lag20, AC[("5/2", 4, "principal")], lw=0.9, label="principal rule: 1 sheet")
axes[1].plot(lag20, AC[("5/2", 4, "c-anchored")], lw=0.9, label="c-anchored: 2/3 sheet")
axes[1].plot(lag20, AC[("5/2", 4, "lift")], lw=0.9, label="lift: 8/3 sheets")
axes[1].set_xlim(0, 6)
axes[1].set_title(r"p = 5/2, $\ln|z_4|$ under three rules", fontsize=9)
axes[2].plot(lag, FULL_AC["5/2"], lw=0.8, label="p = 5/2")
axes[2].plot(lag, FULL_AC["phi"], lw=0.8, label=r"p = $\varphi$")
for v in (1, 2, 3, 5, 8, 13, 21):
    axes[2].axvline(v, color="tab:orange", lw=0.5, ls=":")
axes[2].set_title("escape index at 200 levels (dotted: Fibonacci lags)", fontsize=9)
for ax in axes:
    ax.set_xlabel("vertical lag in sheets", fontsize=8)
    ax.legend(fontsize=7, loc="center right" if ax is axes[0] else "lower right")
    ax.tick_params(labelsize=7)
axes[1].set_ylabel("autocorrelation", fontsize=8)
fig.tight_layout()
sl.save_fig(fig, "E6_autocorrelation")
display(fig)
plt.close(fig)

# (iii) Three objects on sixteen sheets: the pointwise lift, continuation along rows, continuation along columns.
P = 2.5
NX3, R3, SHEETS3, NL3 = 96, 256, 16, 8
g3, ext3 = sl.sheet_grid((-1.6, 0.8), (0, SHEETS3 - 1), NX3, R3)
OBJ = {"pointwise lift": {"gamma": g3, "itin": np.zeros(g3.shape + (NL3 - 1,), dtype=np.int8)}}
for label, towards in (("rows from infinity", "left"), ("columns from below", "up")):
    order, parent = sl.tree_sweep(g3.shape, towards)
    t0 = time.time()
    OBJ[label] = sl.march_branch(g3, P, NL3, order, parent, budget=1 << 14)
    OBJ[label]["seconds"] = time.time() - t0
x3 = g3[0].real
obj_rows = []
print("\nperiod of z_n in whole sheets, by column (16 sheets of p = 5/2, %d x %d px, %d levels carried; 0 = none up to 8)" % (g3.shape[1], g3.shape[0], NL3))
for label, m in OBJ.items():
    unresolved = int((m["status"] == sl.MARCH_UNRESOLVED).sum()) if "status" in m else 0
    off = float((m["itin"] != 0).any(axis=2).mean())
    print("  %s: off the pointwise lift on %.3f of the pixels, unresolved edges %d" % (label, off, unresolved))
    for n in (2, 3, 4):
        r = sl.branch_escape(m["gamma"], P, m["itin"], n, backend="exact")
        z = z_of(r)
        m["rho%d" % n], m["t%d" % n] = r["rho"], r["t"]
        per = np.zeros(NX3, dtype=int)
        for s in (8, 4, 2, 1):
            za, zb = z[s * R3:], z[:-s * R3]
            per[(np.abs(za - zb) > 1e-6 * (np.abs(za) + np.abs(zb))).mean(axis=0) < 0.002] = s
        runs, start = [], 0
        for i in range(1, NX3 + 1):
            if i == NX3 or per[i] != per[start]:
                runs.append([int(per[start]), float(x3[start]), float(x3[i - 1])])
                start = i
        obj_rows.append({"object": label, "level": n, "runs_period_from_to": runs, "off_the_lift": off, "unresolved": unresolved})
        print("     z_%d: " % n + ";  ".join("%d for Re gamma %.2f .. %.2f" % tuple(v) for v in runs))
E6["three_objects"] = {"grid": [int(g3.shape[1]), int(g3.shape[0])], "re": [-1.6, 0.8], "sheets": SHEETS3, "levels": NL3, "rows": obj_rows}

fig, axes = plt.subplots(3, 1, figsize=(13.2, 6.3))
for ax, (label, m) in zip(axes, OBJ.items()):
    rgb = sl.phase_rgb(m["rho4"][:8 * R3], TWO_PI * m["t4"][:8 * R3])
    ax.imshow(np.transpose(rgb, (1, 0, 2)), origin="lower", extent=(-1, 15, ext3[0], ext3[1]), aspect="auto", interpolation="bilinear")
    ax.set_title(r"%s: phase of $z_4$ on sheets 0 to 7" % label, fontsize=9)
    ax.set_ylabel(r"Re $\gamma$", fontsize=8)
    ax.tick_params(labelsize=7)
axes[2].set_xlabel(r"Im $\gamma$ / $\pi$", fontsize=8)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E6_three_objects")

# %% [markdown]
# Reading the output and the figures:
#
# - **$z_n$ has the period $b^{\,n-1}$ sheets, exactly (P2).** For $5/2$ and $3/2$: 2, 4, 8, 16, 32 sheets at levels 2 to 6. For $7/3$: 3, 9, 27, 81 at levels 2 to 5. At the predicted shift no pixel differs; at every smaller shift every pixel does. Sheet $k$ parts from sheet 0 at level $2 + v_b(k)$ for all fifteen values of $k$ tried, for the three exponents. The sheets of a rational exponent are ordered like $b$-adic numbers: two sheets agree to the depth to which $k - k'$ is divisible by $b$.
# - **What an escape count sees repeats sooner.** The picture of $\ln\lvert z_n\rvert$ has the vertical period $b^{\,n-1}/(a-b)$ sheets: $2/3,\ 4/3,\ 8/3,\ 16/3$ for $5/2$ and $3/4,\ 9/4,\ 27/4,\ 81/4$ for $7/3$, each found to the row. For $3/2$, $a - b = 1$ and it is the sheet period. This was not predicted. It follows from the shift law of Results 1: moving up by $s$ sheets leaves $\lvert z_1\rvert, \dots, \lvert z_n\rvert$ alone exactly when $(p^{\,j} - 1)\,s$ is an integer for every $j < n$, and the smallest such $s$ is $b^{\,n-1}/(a-b)$. A whole number of sheets is the special case in which $c$ itself also returns. For integer $p$ every level allows $s = 1/(p-1)$: the familiar $(p-1)$-fold symmetry of the Multibrot set. A non-integer exponent keeps that symmetry at level 2 and loses a factor $b$ of it at each level after.
# - **The controls.** The principal rule has the period 1 sheet and the c-anchored rule $1/(p-1)$ sheets (0.667, 2, 0.75, 1.618), at every level, as E1 and E3 found. The prediction's "$2/(p-1)$" was a slip in the units.
# - **Irrational $p$: no period from level 3 on.** For $\varphi$, $\ln\lvert z_2\rvert$ has the period $1/(p-1) = 1.618$ sheets. From $z_3$ on nothing within 22 sheets reaches 0.9999; the best is 0.987 to 0.990 at 21.01 sheets, which is $34/\varphi$. The shift law says why: $(p-1)s$ and $(p^2-1)s$ are both integers only if $p + 1$ is rational.
# - **The full picture is not periodic, in two different ways.** For $5/2$ the autocorrelation of the escape index is small everywhere and climbs along the periods of the levels: 0.060, 0.118, 0.134, 0.202, 0.241, 0.312 at $2/3, 4/3, \dots, 64/3$ sheets. The picture is a limit of periodic ones. For $\varphi$ it is 0.77 at a lag of one sheet and rises along the Fibonacci lags: 0.80, 0.85, 0.87, 0.90, 0.93, 0.95 at 2, 3, 5, 8, 13, 21 sheets. At 1.618 sheets, the period of level 2, it is $-0.34$.
# - **Three objects, two periods (P3).** On sixteen sheets of $5/2$ the pointwise lift and the continuation along rows from infinity have the same periods at every $\operatorname{Re}\gamma$: 2, 4, 8 sheets for $z_2, z_3, z_4$. They are different functions on 51 % of the pixels (the rows carry the slits of E4, vertical lines in the middle panel). The continuation along columns, which is E2's walk around a circle, has the period 2 at every level for $\operatorname{Re}\gamma < -0.59$, 4 from there to 0 for $z_4$, and $2^{\,n-1}$ only beyond $\lvert c\rvert = 1$. One column, at $\operatorname{Re}\gamma = -0.39$, shows no period up to 8 sheets; it was not looked into. So the line that E4 handed on, that a row march shows "the continued function whose period E2 measured on circles", is wrong: the period of E2 near zero belongs to the columns only.
#
# ### Results 4: the twists, and Roberts' sequences

# %%
# The twists themselves, and Roberts' sequences.
NK, NLEV = 96, 25
TW = {name: np.array([twists(k, name, NLEV) for k in range(NK)]) for name in EXPS}
fib = [0, 1]
while len(fib) < 201:
    fib.append(fib[-1] + fib[-2])

# phi: the whole twist vector is a function of x = fract(k phi), tau_n = fract(F_n x); and it dies out
with mp.workdps(60):
    worst = 0.0
    for k in range(1, 300):
        x = k * mp.phi
        x = x - mp.nint(x)
        tw = twists(k, "phi", 41)
        for n in range(1, 41):
            v = fib[n] * x
            worst = max(worst, float(circ(float(v - mp.nint(v)) - tw[n - 1])))
decay_phi = max(abs(TW["phi"][k, n - 1]) * sl.PHI ** n / k for k in range(1, NK) for n in range(12, NLEV))
print("phi: largest |tau_n(k) - fract(F_n fract(k phi))| over k < 300, n <= 40: %.1e;  largest |tau_n(k)| phi^n / k for n >= 12: %.3f" % (worst, decay_phi))
# plastic: g^n = A_n g^2 + B_n g + C_n with integers, so tau_n = fract(A_n x_2 + B_n x_1)
coef, abc = {1: (0, 1, 0)}, (0, 1, 0)
for n in range(2, 60):
    abc = (abc[1], abc[0] + abc[2], abc[0])
    coef[n] = abc
with mp.workdps(60):
    r69 = mp.sqrt(69)
    g_mp = (mp.cbrt(9 + r69) + mp.cbrt(9 - r69)) / mp.cbrt(18)
    worst_pl = 0.0
    for k in range(1, 300):
        x1, x2 = k * g_mp, k * g_mp * g_mp
        x1, x2 = x1 - mp.nint(x1), x2 - mp.nint(x2)
        tw = twists(k, "plastic", 41)
        for n in range(1, 41):
            v = coef[n][0] * x2 + coef[n][1] * x1
            worst_pl = max(worst_pl, float(circ(float(v - mp.nint(v)) - tw[n - 1])))
decay_pl = max(abs(TW["plastic"][k, n - 1]) * sl.PLASTIC ** (n / 2.0) / k for k in range(1, NK) for n in range(16, NLEV))
print("plastic: largest |tau_n(k) - fract(A_n x_2 + B_n x_1)| over k < 300, n <= 40: %.1e;  largest |tau_n(k)| g^(n/2) / k for n >= 16: %.3f" % (worst_pl, decay_pl))

# Roberts: R1 is fract(1/2 + k / phi), R2 is fract(1/2 + k (1/g, 1/g^2))
N_SEQ = 3000
ks = np.arange(1, N_SEQ + 1)
tw_phi = np.array([twists(int(q), "phi", 3)[0] for q in ks])
tw_pl = np.array([twists(int(q), "plastic", 4)[:2] for q in ks])
tw_s3 = np.array([twists(int(q), "sqrt3", 4)[:2] for q in ks])
r1_err = float(circ((0.5 + tw_phi) % 1.0 - sl.roberts(N_SEQ, 1)[:, 0]).max())
M = np.array([[0, 1], [1, -1]])
mapped = (0.5 + tw_pl @ M.T) % 1.0
r2_err = float(circ(mapped - sl.roberts(N_SEQ, 2)).max())
print("R1: largest |fract(1/2 + tau_1(k)) - roberts(k)| over %d sheets: %.1e" % (N_SEQ, r1_err))
print("R2: largest |fract(1/2 + M (tau_1, tau_2)(k)) - roberts(k)|: %.1e with M = %s, det M = %d" % (r2_err, M.tolist(), round(np.linalg.det(M))))

rng = np.random.default_rng(7)
seq1 = {"phi": tw_phi % 1.0, "sqrt3": tw_s3[:, 0] % 1.0, "plastic": tw_pl[:, 0] % 1.0, "5/2": (2.5 * ks) % 1.0, "7/3": ((7 * ks) % 3) / 3.0}
NS = (10, 30, 100, 300, 1000, 3000)
disc1 = {nm: [sl.star_discrepancy_1d(v[:n]) for n in NS] for nm, v in seq1.items()}
disc1["random"] = [float(np.median([sl.star_discrepancy_1d(rng.random(n)) for _ in range(200)])) for n in NS]
print("\nstar discrepancy of the first-level twists of sheets 1 .. N")
for nm, v in disc1.items():
    print("  %-8s " % nm + "  ".join("N = %d: %.4f" % (n, d) for n, d in zip(NS, v)))
seq2 = {"plastic (tau_1, tau_2)": tw_pl % 1.0, "the same through M": mapped, "sl.r2": sl.roberts(N_SEQ, 2),
        "phi": np.array([twists(int(q), "phi", 4)[:2] for q in ks[:1000]]) % 1.0,
        "sqrt3": tw_s3[:1000] % 1.0, "5/2": np.array([twists(int(q), "5/2", 4)[:2] for q in ks[:1000]]) % 1.0}
NS2 = (10, 100, 1000)
disc2 = {nm: [sl.l2_star_discrepancy(v[:n]) for n in NS2] for nm, v in seq2.items()}
disc2["random"] = [float(np.median([sl.l2_star_discrepancy(rng.random((n, 2))) for _ in range(100)])) for n in NS2]
print("L2 star discrepancy of the pairs (tau_1, tau_2) of sheets 1 .. N")
for nm, v in disc2.items():
    print("  %-22s " % nm + "  ".join("N = %d: %.4f" % (n, d) for n, d in zip(NS2, v)))
along = {}
print("along the levels on sheet 1: star discrepancy of tau_1 .. tau_200, and the largest |tau_n| for n > 100")
for name in EXPS:
    tw = twists(1, name, 201)
    along[name] = {"star_discrepancy": sl.star_discrepancy_1d(tw % 1.0), "odd_levels_only": sl.star_discrepancy_1d(tw[0::2] % 1.0),
                   "largest_after_level_100": float(np.abs(tw[100:]).max())}
    print("  p = %-7s D* = %.3f (odd levels only %.3f)   largest |tau_n| beyond level 100: %.1e" % (name, along[name]["star_discrepancy"],
          along[name]["odd_levels_only"], along[name]["largest_after_level_100"]))
along["random_200_points_median"] = float(np.median([sl.star_discrepancy_1d(rng.random(200)) for _ in range(200)]))
print("  200 random points: D* = %.3f (median of 200 trials)" % along["random_200_points_median"])
E6["twists"] = {"phi_function_of_x_max_error": worst, "phi_decay_constant": decay_phi, "plastic_function_of_x1_x2_max_error": worst_pl,
                "plastic_decay_constant": decay_pl, "r1_max_error": r1_err, "r2_max_error": r2_err, "r2_matrix": M.tolist(),
                "N": list(NS), "star_discrepancy_level_1": disc1, "N_2d": list(NS2), "l2_star_discrepancy_levels_1_2": disc2,
                "along_levels_sheet_1": along}

fig = plt.figure(figsize=(13.2, 7.6))
gs = fig.add_gridspec(2, 6, height_ratios=[1.25, 1.0])
for col, name in enumerate(EXPS):
    ax = fig.add_subplot(gs[0, col])
    ax.imshow(TW[name], origin="lower", cmap="twilight", vmin=-0.5, vmax=0.5, aspect="auto", interpolation="nearest",
              extent=(0.5, NLEV - 0.5, -0.5, NK - 0.5))
    ax.set_title(r"p = %s: $\tau_n(k)$" % LABEL[name], fontsize=9)
    ax.set_xlabel("level n", fontsize=8)
    ax.tick_params(labelsize=7)
    if col == 0:
        ax.set_ylabel("sheet k", fontsize=8)
ax = fig.add_subplot(gs[1, 0:2])
ax.scatter(tw_pl[:400, 0] % 1.0, tw_pl[:400, 1] % 1.0, s=7, label=r"$(\tau_1, \tau_2)$ of sheets 1 to 400, plastic")
ax.scatter(mapped[:400, 0], mapped[:400, 1], s=14, facecolors="none", edgecolors="tab:red", lw=0.5, label=r"mapped by $M$ and shifted by 1/2")
ax.scatter(*sl.roberts(400, 2).T, s=2, color="k", label="Roberts R2")
ax.set_aspect("equal")
ax.legend(fontsize=6, loc="upper right")
ax.tick_params(labelsize=7)
ax = fig.add_subplot(gs[1, 2:4])
for nm, style in (("phi", "o-"), ("sqrt3", "s-"), ("plastic", "^-"), ("5/2", "x--"), ("7/3", "+--"), ("random", "k:")):
    ax.loglog(NS, disc1[nm], style, ms=3, lw=0.9, label=LABEL.get(nm, nm))
ax.set_xlabel("sheets 1 .. N", fontsize=8)
ax.set_title("star discrepancy of the first-level twists", fontsize=9)
ax.legend(fontsize=7)
ax.tick_params(labelsize=7)
ax = fig.add_subplot(gs[1, 4:6])
for name in EXPS:
    lev = np.arange(1, 81, 2) if name == "sqrt3" else np.arange(1, 81)          # sqrt 3: even powers are integers, twist 0
    ax.semilogy(lev, np.maximum(np.abs(twists(1, name, 81))[lev - 1], 1e-18), lw=0.9,
                label=LABEL[name] + (" (odd levels)" if name == "sqrt3" else ""))
ax.set_ylim(1e-17, 1.0)
ax.set_xlabel("level n", fontsize=8)
ax.set_title(r"$|\tau_n|$ on sheet 1", fontsize=9)
ax.legend(fontsize=7, loc="lower left")
ax.tick_params(labelsize=7)
fig.tight_layout()
sl.save_fig(fig, "E6_twists")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the output and the figure. The top row shows $\tau_n(k)$ for the first 96 sheets and 24 levels.
#
# - **Three kinds of exponent, three kinds of table.** Rational: every level is a new pattern in $k$, with the period $b^{\,n}$, and nothing fades. $\varphi$: the pattern is gone after a dozen levels. Plastic: it fades slowly. $\sqrt3$: every second level is zero, because $\sqrt3^{\,2} = 3$, and the others never fade.
# - **For $\varphi$ a sheet is one number.** $\tau_n(k) = \operatorname{fract}(F_n\,x)$ with $x = \operatorname{fract}(k\varphi)$, exactly (largest error 0 over 299 sheets and 40 levels), because $\varphi^n = F_n\varphi + F_{n-1}$. For the plastic number a sheet is two numbers: $\tau_n = \operatorname{fract}(A_n x_2 + B_n x_1)$ with integers from $g^n = A_n g^2 + B_n g + C_n$, also exactly.
# - **Those numbers are Roberts' sequences (P4).** $\operatorname{fract}(\tfrac12 + \tau_1(k))$ equals the R1 point number $k$ to $2.8 \times 10^{-13}$ for 3,000 sheets. For the plastic number $\operatorname{fract}(\tfrac12 + M(\tau_1, \tau_2))$ equals the R2 point to $3.3 \times 10^{-13}$ with $M = \begin{pmatrix}0 & 1\\ 1 & -1\end{pmatrix}$, $\det M = -1$. The reason is $1/g = g^2 - 1$ and $1/g^2 = g - g^2 + 1$.
# - **Discrepancy.** Among 3,000 sheets the first-level twists of $\varphi$ have the star discrepancy 0.0007, against 0.0154 for random points; $\sqrt3$ has 0.0009 and the plastic number 0.0013. $5/2$ stays at 0.5 and $7/3$ at 1/3: two and three values. In two dimensions the pair $(\tau_1, \tau_2)$ of the plastic number has the $L_2$ star discrepancy 0.0015 at $N = 1000$, R2 has 0.0017, random points 0.0104. For $\varphi$ and $\sqrt3$ the pair lies on a line (0.105 and 0.262).
# - **Low discrepancy at level 1 is not what sets the Pisot numbers apart.** $\sqrt3$ has it too. The difference is along the levels on one sheet (last panel). For $\varphi$, $\lvert\tau_n(k)\rvert \le k\,\varphi^{-n}$, with the constant 1.000 measured; beyond level 100 the largest twist of sheet 1 is $8 \times 10^{-22}$. For the plastic number the decay is $k\,g^{-n/2}$ with the constant 1.99, and $10^{-6}$ is left at level 100. For the others the twists of sheet 1 are as evenly spread along the levels as 200 random numbers: star discrepancy 0.067 ($5/2$), 0.034 ($3/2$), 0.111 ($7/3$), 0.059 ($\sqrt3$, odd levels), against 0.059 for random. $\operatorname{fract}(k\,(3/2)^n)$ is the sequence of Mahler's problem.
#
# So the sheets of a golden or plastic exponent are a one- or two-parameter family of pictures, sampled at the points of R1 or R2, and each sheet is a finite disturbance of the principal one. The sheets of a rational exponent are indexed by $b$-adic digits, and each one is disturbed at every level.
#
# ### Results 5: how alike are two sheets?

# %%
# How alike are two sheets? The share of pixels whose escape index differs, for every pair.
SIM = {}
sim_rows = {}
for name, big_k in (("phi", 145), ("5/2", 129), ("sqrt3", 145), ("plastic", 145)):
    p, backend, ex, win = EXPS[name]
    g, _ = sl.sheet_grid(win, (0, 0), 120, 192)
    flat = np.array([lift(up(g, k), name, full=False)["n"].ravel() for k in range(big_k)], dtype=np.int16)
    D = np.array([(flat != flat[k]).mean(axis=1) for k in range(big_k)])
    SIM[name] = {"D": D, "n0": flat[0].reshape(g.shape), "grid": g}
    iu = np.triu_indices(big_k, 1)
    dk = iu[1] - iu[0]
    esc = (flat > 0).mean(axis=1)
    row = {"sheets": big_k, "pixels": int(g.size), "escaping_share_min_max": [float(esc.min()), float(esc.max())],
           "mismatch_min_median_max": [float(D[iu].min()), float(np.median(D[iu])), float(D[iu].max())]}
    print("p = %-7s %d sheets, %d px each: escaping share %.3f to %.3f; mismatch between two sheets %.4f to %.3f (median %.3f)"
          % (name, big_k, g.size, esc.min(), esc.max(), D[iu].min(), D[iu].max(), np.median(D[iu])))
    if name == "5/2":
        vv = np.array([v_adic(int(q), 2) for q in dk])
        row["by_valuation"] = []
        for v in range(8):
            sel = vv == v
            if sel.any():
                row["by_valuation"].append([v, int(sel.sum()), float(D[iu][sel].min()), float(D[iu][sel].max()), float(np.median(D[iu][sel]))])
                print("     v_2(k - k') = %d: %4d pairs, mismatch %.3f to %.3f (median %.3f)" % tuple(row["by_valuation"][-1]))
    else:
        d1 = circ(dk * p)
        row["rank_correlation_with_circular_distance"] = float(stats.spearmanr(d1, D[iu])[0])
        print("     rank correlation of the mismatch with ||(k - k') p||: %.3f" % row["rank_correlation_with_circular_distance"])
        if name == "plastic":
            row["rank_correlation_with_torus_distance"] = float(stats.spearmanr(np.hypot(circ(dk * p), circ(dk * p * p)), D[iu])[0])
            print("     with the distance of (k p, k p^2) on the 2-torus: %.3f" % row["rank_correlation_with_torus_distance"])
        edges = np.array([0.0, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.5001])
        row["by_distance"] = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (d1 >= lo) & (d1 < hi)
            if sel.any():
                row["by_distance"].append([float(lo), float(hi), int(sel.sum()), float(D[iu][sel].min()), float(D[iu][sel].max()), float(np.median(D[iu][sel]))])
                print("     ||.|| in [%.3f, %.3f): %4d pairs, mismatch %.3f to %.3f (median %.3f)" % tuple(row["by_distance"][-1]))
    sim_rows[name] = row

# The one-parameter family behind the sheets of phi: twists tau_n = fract(F_n x) for ANY x, not only x = fract(k phi).
g_phi = SIM["phi"]["grid"]
n0_phi = SIM["phi"]["n0"]


def family_twists(x):
    xf = Fraction(float(x))
    half = Fraction(1, 2)
    return np.array([float(fib[n] * xf - math.ceil(fib[n] * xf - half)) for n in range(1, MAX_ITER)])


xs = np.linspace(-0.5, 0.5, 201)
fx = np.array([(twisted(g_phi, "phi", family_twists(x), full=False)["n"] != n0_phi).mean() for x in xs])
k_sheets = np.arange(1, 145)
x_sheets = k_sheets * sl.PHI - np.round(k_sheets * sl.PHI)
d_sheets = SIM["phi"]["D"][0, 1:]
dev = np.abs(d_sheets - np.interp(x_sheets, xs, fx))
far = np.abs(x_sheets) > 0.01                                    # away from the cusp, where 201 samples resolve the curve
print("\nfamily of phi: 201 members; mismatch with sheet 0 at x = 0.005, 0.05, 0.25, 0.5: %.3f %.3f %.3f %.3f"
      % (fx[101], fx[110], fx[150], fx[200]))
print("sheets 1 .. 144 against the curve at x = fract(k phi): largest deviation %.4f (%d sheets with |x| > 0.01), median %.4f"
      % (dev[far].max(), far.sum(), np.median(dev[far])))
sim_rows["phi"]["family"] = {"members": 201, "curve_at_x_0.005_0.05_0.25_0.5": [float(fx[101]), float(fx[110]), float(fx[150]), float(fx[200])],
                             "sheets_on_the_curve_max_deviation": float(dev[far].max()), "median_deviation": float(np.median(dev[far])),
                             "sheets_compared": int(far.sum())}
E6["similarity"] = sim_rows

fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9))
axes[0].plot(xs, fx, lw=0.8, color="0.45", label=r"the family: twists $\mathrm{fract}(F_n x)$")
sc = axes[0].scatter(x_sheets, d_sheets, s=9, c=np.log10(k_sheets), cmap="viridis", zorder=3, label="sheets 1 to 144")
fig.colorbar(sc, ax=axes[0], fraction=0.046, pad=0.02).set_label(r"$\log_{10} k$", fontsize=7)
axes[0].set_xlabel(r"$x = k\varphi - \mathrm{round}(k\varphi)$", fontsize=8)
axes[0].set_ylabel("share of pixels whose escape index differs from sheet 0", fontsize=8)
axes[0].legend(fontsize=7, loc="lower right")
iu = np.triu_indices(145, 1)
axes[1].scatter(circ((iu[1] - iu[0]) * sl.PHI), SIM["phi"]["D"][iu], s=1, alpha=0.25, label=r"$\varphi$")
axes[1].scatter(circ((iu[1] - iu[0]) * SQRT3), SIM["sqrt3"]["D"][iu], s=1, alpha=0.25, label=r"$\sqrt{3}$")
axes[1].set_xscale("log")
axes[1].set_xlabel(r"$\Vert (k - k')\,p \Vert$", fontsize=8)
axes[1].set_ylabel("mismatch between sheets k and k'", fontsize=8)
axes[1].legend(fontsize=7, markerscale=8)
iu2 = np.triu_indices(129, 1)
vv = np.array([v_adic(int(q), 2) for q in iu2[1] - iu2[0]])
axes[2].scatter(vv + rng.uniform(-0.25, 0.25, vv.size), SIM["5/2"]["D"][iu2], s=1, alpha=0.3)
axes[2].set_xlabel(r"$v_2(k - k')$, p = 5/2", fontsize=8)
axes[2].set_ylabel("mismatch between sheets k and k'", fontsize=8)
for ax in axes:
    ax.tick_params(labelsize=7)
fig.tight_layout()
sl.save_fig(fig, "E6_similarity")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the output and the figure:
#
# - **The sheets of $\varphi$ lie on a curve (left panel).** The grey line is the mismatch with sheet 0 of 201 members of the family with twists $\operatorname{fract}(F_n x)$, $x$ on a regular grid. The dots are the true sheets 1 to 144, placed at $x = k\varphi - \operatorname{round}(k\varphi)$. They fall on the line: largest deviation 0.0009 over the 141 sheets with $\lvert x\rvert > 0.01$, median 0.0002. Sheets are samples of one continuous family, taken at the points of R1.
# - **The curve has a cusp at $x = 0$**: 0.049 at $x = 0.005$, 0.184 at 0.05, 0.361 at 0.25, 0.380 at 0.5. The mismatch grows like the share of pixels that escape late, which is a slow function of $x$.
# - **Between two sheets the distance of their first twists orders the mismatch (P5)**, with a rank correlation of 0.80 for $\varphi$ and 0.90 for $\sqrt3$. The median runs from 0.072 at $\lVert(k-k')\varphi\rVert$ between 0.005 and 0.01 to 0.442 above 0.32, and within one octave of the distance the values spread by a factor of up to 1.9. The mismatch is a function of the pair of points on the curve, not of their distance alone.
# - **$\sqrt3$ sits above $\varphi$ at every distance** (middle panel): 0.175 against 0.072 in the first bin. Its closest pair differs on 13.9 % of the pixels, $\varphi$'s on 3.9 %.
# - **The plastic number has no close sheets among the first 145.** The rank correlation with $\lVert(k-k')p\rVert$ is 0.56, and with the distance of the Roberts points on the torus only 0.40; the smallest mismatch is 0.104. The slow decay of Results 4 is the reason: two sheets that are close at levels 1 and 2 are far apart at levels 3 to 20.
# - **For $5/2$ the mismatch is ordered by $v_2(k - k')$** (right panel): medians 0.574, 0.419, 0.353, 0.277, 0.235, 0.204, 0.183 for 0 to 6 factors of 2, with some overlap between neighbours. It does not fall below 0.159.
# - **The share of escaping pixels** is the same on every sheet of $\varphi$ (0.554 to 0.561) and not for the others (0.686 to 0.734 for $5/2$, 0.581 to 0.640 for $\sqrt3$).
#
# ### Results 6: Fibonacci sheets, and what a Pisot number does

# %%
# Best-return sheets: Fibonacci numbers for phi, convergent denominators for sqrt 3, Perrin numbers for the plastic number, powers of 2 for 5/2.
q3 = [1, 1]
for i in range(2, 22):
    q3.append((2 if i % 2 == 0 else 1) * q3[-1] + q3[-2])
perrin = [3, 0, 2]
while len(perrin) < 60:
    perrin.append(perrin[-2] + perrin[-3])
RETURNS = {"phi": [fib[m] for m in (6, 9, 12, 15, 18, 21)], "sqrt3": [q3[m] for m in (5, 7, 9, 11, 13, 15)],
           "plastic": [perrin[m] for m in (15, 20, 25, 30, 35, 40)], "5/2": [2 ** m for m in (3, 5, 7, 9, 11)]}
LEVELS = np.arange(3, 60)
ret_rows, RET = {}, {}
print("best-return sheets against sheet 0: the share of pixels of each escape level N (on sheet 0) whose escape index changes")
for name, sheets in RETURNS.items():
    p, backend, ex, win = EXPS[name]
    g, _ = sl.sheet_grid(win, (0, 0), 200, 320)
    n0 = lift(g, name, full=False)["n"]
    ret_rows[name], RET[name] = [], {}
    for k in sheets:
        diff = lift(up(g, k), name, full=False)["n"] != n0
        share = np.array([diff[n0 == N].mean() if (n0 == N).sum() >= 30 else np.nan for N in LEVELS])
        RET[name][k] = share
        above = LEVELS[np.isfinite(share) & (share > 0.25)]
        depth = int(above[0]) if above.size else 0
        ret_rows[name].append({"k": int(k), "log_p_k": math.log(k) / math.log(p), "circular_distance": float(circ(k * p)),
                               "mismatch": float(diff.mean()), "first_level_with_a_quarter_changed": depth,
                               "non_escaping_pixels_that_change": float(diff[n0 == 0].mean())})
        print("  p = %-7s k = %6d (log_p k = %5.2f): changed overall %.4f; first level with more than a quarter changed: %2d; non-escaping pixels that change: %.4f"
              % (name, k, math.log(k) / math.log(p), diff.mean(), depth, diff[n0 == 0].mean()))
    ok = [r for r in ret_rows[name] if r["first_level_with_a_quarter_changed"] > 0]
    slope, icpt = np.polyfit([r["log_p_k"] for r in ok], [r["first_level_with_a_quarter_changed"] for r in ok], 1)
    ret_rows[name].append({"fit_depth_against_log_p_k": [float(slope), float(icpt)], "sheets_in_fit": len(ok)})
    print("     depth of the match = %.2f log_p k %+.1f   (%d sheets)" % (slope, icpt, len(ok)))


# Do the orbits that never escape settle down in z? Compare the state at level 400 with levels 401 .. 406.
def z_period(gk, name, n_base=400, q_max=6, tol=1e-8):
    """Per pixel: 0 if it escapes, the smallest q <= q_max with z_(N+q) = z_N to tol, or -1 if there is none. Also the level-N data."""
    base = lift(gk, name, n=n_base)
    per = np.where(base["n"] > 0, 0, -1)
    for q in range(1, q_max + 1):
        r = lift(gk, name, n=n_base + q)
        dt = base["t"] - r["t"]
        d = np.hypot(base["rho"] - r["rho"], TWO_PI * (dt - np.round(dt)))
        per[(per == -1) & (r["n"] == 0) & (d < tol)] = q
    return per, base


conv_rows = []
print("\nnon-escaping pixels at 400 levels: share whose z_n is periodic (period up to 6, to 1e-8), in the band / winding")
for name in EXPS:
    g, _ = sl.sheet_grid(EXPS[name][3], (0, 0), 120, 192)
    cells = []
    for k in (0, 1, 2, 3, 7, 20):
        per, base = z_period(up(g, k), name)
        band, wind = (base["n"] == 0) & (base["nw"] == 0), (base["n"] == 0) & (base["nw"] > 0)
        sb = float((per[band] > 0).mean()) if band.any() else float("nan")
        sw = float((per[wind] > 0).mean()) if wind.any() else float("nan")
        conv_rows.append({"p": name, "sheet": k, "non_escaping": float((base["n"] == 0).mean()), "in_band": float(band.mean()),
                          "winding": float(wind.mean()), "periodic_in_band": sb, "periodic_winding": sw,
                          "periods_among_winding": np.bincount(per[wind & (per > 0)], minlength=7)[1:].tolist()})
        cells.append("%d: %.3f / %.3f" % (k, sb, sw))
    print("  p = %-7s sheet  " % name + "   ".join(cells))
E6["best_returns"] = ret_rows
E6["z_convergence"] = conv_rows

# The growing twists of a Fibonacci sheet are those of a vertical displacement by x / sqrt 5 sheets, up to a bounded remainder.
disp_rows = []
print("\nphi, sheet F_m: twists against those of a displacement by x / sqrt 5 sheets; mismatch with sheet 0 as it is and displaced")
g, _ = sl.sheet_grid(EXPS["phi"][3], (0, 0), 200, 320)
n0 = lift(g, "phi", full=False)["n"]
with mp.workdps(50):
    for m in (6, 9, 12, 15, 18):
        k = fib[m]
        x = k * mp.phi - mp.nint(k * mp.phi)
        s1 = x / mp.sqrt(5)
        rem = circ(twists(k, "phi", 120) - sl.sheet_twists(Fraction(int(mp.floor(s1 * 2 ** 200)), 2 ** 200), sl.PHI, 120, exact_p="phi"))
        nk = lift(up(g, k), "phi", full=False)["n"]
        nd = lift(up(g, float(s1)), "phi", full=False)["n"]
        disp_rows.append({"m": m, "k": k, "x": float(x), "displacement_sheets": float(s1), "largest_twist": float(np.abs(twists(k, "phi", 120)).max()),
                          "largest_remainder": float(rem.max()), "bound_1.62_x_over_sqrt5": 1.6181 * abs(float(s1)),
                          "mismatch_with_sheet_0": float((nk != n0).mean()), "mismatch_with_displaced_sheet_0": float((nk != nd).mean())})
        print("  F_%-2d = %5d: x = %+.2e; largest twist %.3f, largest remainder %.2e (bound %.2e); mismatch %.4f, against the displaced sheet %.4f"
              % (m, k, float(x), disp_rows[-1]["largest_twist"], rem.max(), 1.6181 * abs(float(s1)), (nk != n0).mean(), (nk != nd).mean()))
E6["fibonacci_displacement"] = disp_rows

fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
for ax, name in zip(axes[:2], ("phi", "sqrt3")):
    for k, share in RET[name].items():
        ok = np.isfinite(share)
        ax.plot(LEVELS[ok], share[ok], lw=0.9, label="k = %d" % k)
    ax.set_title(r"p = %s: pixels of escape level N that change" % LABEL[name], fontsize=9)
    ax.set_xlabel("escape level N on sheet 0", fontsize=8)
    ax.legend(fontsize=6)
    ax.tick_params(labelsize=7)
for name, marker in (("phi", "o"), ("sqrt3", "s"), ("plastic", "^"), ("5/2", "x")):
    rows = [r for r in ret_rows[name] if "k" in r and r["first_level_with_a_quarter_changed"] > 0]
    slope, icpt = ret_rows[name][-1]["fit_depth_against_log_p_k"]
    axes[2].plot([r["log_p_k"] for r in rows], [r["first_level_with_a_quarter_changed"] for r in rows], marker, ms=4, ls="-", lw=0.7,
                 label="%s: slope %.2f" % (LABEL[name], slope))
axes[2].set_xlabel(r"$\log_p k$", fontsize=8)
axes[2].set_ylabel("first level with more than a quarter changed", fontsize=8)
axes[2].set_title("depth to which a best-return sheet matches sheet 0", fontsize=9)
axes[2].legend(fontsize=7)
axes[2].tick_params(labelsize=7)
fig.tight_layout()
sl.save_fig(fig, "E6_returns")
display(fig)
plt.close(fig)

# pictures: the body on sheets 0, 1 and a best-return sheet, coloured by what z_n does
fig, axes = plt.subplots(2, 3, figsize=(11.4, 7.7))
for row, (name, width, sheets) in enumerate((("phi", 2.6, (0, 1, 55)), ("sqrt3", 2.6, (0, 1, 56)))):
    c, ext = sl.grid_c(0, width, 300)
    for col, k in enumerate(sheets):
        per, base = z_period(up(np.log(c), k), name)
        img = sl.palette(base["mu"])
        non = base["n"] == 0
        img[non & (base["nw"] == 0)] = (0.0, 0.0, 0.0)
        img[non & (base["nw"] > 0) & (per > 0)] = TEAL
        img[non & (base["nw"] > 0) & (per < 0)] = BROWN
        axes[row, col].imshow(img, origin="lower", extent=ext, interpolation="bilinear")
        axes[row, col].set_title(r"p = %s, sheet %d" % (LABEL[name], k), fontsize=9)
        axes[row, col].tick_params(labelsize=7)
fig.suptitle(r"non-escaping pixels at 400 levels — black: angle in the band; teal: winding, $z_n$ periodic; brown: winding, $z_n$ not periodic",
             fontsize=9)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E6_bodies")

# %% [markdown]
# Reading the output and the two figures:
#
# - **How deep does a best-return sheet match sheet 0?** For each such sheet the first escape level at which more than a quarter of the pixels change: 11, 15, 21, 28, 35 for the Fibonacci sheets 8, 34, 144, 610, 2584 of $\varphi$; sheet 10946 never reaches a quarter. Against $\log_p k$ the slope is 2.03. For $\sqrt3$ at the denominators 15 to 10864 it is 13, 15, 18, 20, 22, 25: slope 0.99. For $5/2$ at $2^3$ to $2^{11}$ it is 10, 12, 14, 16, 18: one level per factor 2. For the plastic number at the Perrin numbers 68 to 76725 it is 11, 16, 20, 22, 22, 24: slope 0.49.
# - **So the claim of C6 is too modest for $\varphi$, and P6 is wrong.** P6 expected slope 1 for $\varphi$ and for $\sqrt3$ alike. $\sqrt3$ has it. $\varphi$ matches twice as deep. With $\log_\varphi F_m = m - 1.67$ the fit reads $2.0\,m - 2.4$: sheet $F_m$ matches sheet 0 to depth about $2m$, not $m$.
# - **Why.** The twists of sheet $F_m$ grow, $\tau_n = F_n x$ with $x = \pm\varphi^{-m}$, up to 0.447 near level $m$. But a twist sequence $(\varphi^n - 1)\,s$ is no change of the picture at all: by the shift law it is a vertical displacement by $s$ sheets. With $s = x/\sqrt5$ the difference is $\tau_n - (\varphi^n - 1)s = s\,(1 - \psi^n)$, $\psi = -1/\varphi$: bounded by $1.62\,\lvert s\rvert$ at every level. The table confirms it to three digits (largest remainder 0.0403, 0.00952, …, equal to the bound). A Fibonacci sheet is sheet 0 moved by $\varphi^{-m}/\sqrt5$ of a sheet and disturbed by twists of that same size at every level, and nothing in it grows. For $\sqrt3$ no displacement absorbs the growth, because its other root is not inside the unit circle. Compensating for the displacement changes the mismatch little (0.163 against 0.195 for $F_6$, 0.024 against 0.020 for $F_{15}$): the displacement and the remainder are of one size.
# - **The body is the same on every best-return sheet of a Pisot number.** The non-escaping pixels that change are 0.2 % to 1.1 % for $\varphi$ and 0.5 % to 1.0 % for the plastic number, against 13.5 % to 13.8 % for $\sqrt3$ and 16.0 % to 16.5 % for $5/2$.
# - **Orbits that wind settle down in $z$, for a Pisot number and for no other.** The second table takes the pixels that have not escaped at 400 levels and asks whether $z_n$ is periodic. In the band it is, for every exponent (92 % to 100 %). Outside the band, on any sheet: 0.000 for $5/2$, $3/2$, $7/3$ and $\sqrt3$. For $\varphi$ 88 % to 92 % on sheets 1 to 20, for the plastic number 79 % to 90 %, almost all with period 1. (On sheet 0, where the winding set is small, 15 % and 52 %.)
# - **Why.** On a winding orbit the sheet index $K_n$ of $z_n$ grows like $p^{\,n}$, and the next power takes the phase $e^{2\pi i p K_n}$. $z_n$ can converge only if those phases do, which needs $K_{n+1} - p\,K_n$ to converge for a sequence of integers. For $\varphi$ any sequence with $K_{n+2} = K_{n+1} + K_n$ does it, because $\varphi F_j$ is within $\varphi^{-j}$ of an integer; on paper, at small $\lvert c\rvert$, the indices on sheet 1 run 1, 1, 2, 3, 5. For $5/2$ the phase is $\pm1$ according to the parity of $K_n$, for ever. For an algebraic $p$ such a sequence can exist only if $p$ is a Pisot number: this is the theorem of Pisot and Vijayaraghavan, applied to $K_{n+1} - K_n$.
# - **The pictures.** For $\varphi$ sheets 1 and 55 carry a teal body of the shape of sheet 0's black one: the same attractor, reached while the angle runs away. For $\sqrt3$ sheets 1 and 56 carry a brown disc, smaller and of another shape, in which $z_n$ never repeats. This is also why the positive real axis of every sheet of $\varphi$ begins to escape at $c^*$ (Results 2): after a few levels the orbit there follows the real one.
# - **What failed in P6, in detail.** Its second half holds as written: a body whose $z_n$ converges exists on every sheet of the two Pisot numbers and on sheet 0 only of the others. The mechanism I expected does not: the *reduced* angle $\Theta_n - 2\pi p^{\,n-1}k$ does not stay in the band on any sheet but 0, for any exponent (in exploration: less than 0.005 % of the pixels on each of 40 sheets). It carries the integers $K_n$. The test of the first half was wrong as well: on a patch of bounded orbits $\ln\lvert z_n\rvert$ of sheet 987 and beyond never differed from sheet 0 by $10^{-3}$ at any of 60 levels, because a stable orbit forgets the twists. The share of changed pixels per escape level replaced it.
#
# ### Results 7: the z-form on the unrolled plane, and the β-map

# %%
# (a) The z-form of E5 on the unrolled plane (wrap_gamma=False): how the sheet enters.
zform_rows = []
print("z-form of perturbation on sheets 1 .. 8 against sheet 0: share of pixels whose escape index differs")
for name, gref in (("5/2", math.log(0.3)), ("7/3", math.log(0.3)), ("3/2", math.log(0.12)), ("5/2", complex(-0.699, 1.501)), ("phi", math.log(0.15))):
    p, backend, ex, win = EXPS[name]
    g, _ = sl.sheet_grid(win, (0, 0), 160, 256)
    ref = sl.ref_orbit(gref, p, MAX_ITER, rule="principal", exact_p=ex)
    base = sl.perturb_escape(g, p, MAX_ITER, ref, form="eps", rule="z", wrap_gamma=False)
    row = [float((sl.perturb_escape(up(g, k), p, MAX_ITER, ref, form="eps", rule="z", wrap_gamma=False)["n"] != base["n"]).mean()) for k in range(1, 9)]
    same_as_principal = float((base["n"] == sl.principal_escape(np.exp(g), p, MAX_ITER)[1]).mean())
    zform_rows.append({"p": name, "reference_gamma": [complex(gref).real, complex(gref).imag], "sheets_1_to_8": row,
                       "sheet_0_equals_principal_rule": same_as_principal, "flagged": int((base["nu"] > 0).sum())})
    print("  p = %-4s reference gamma = %s: %s   (sheet 0 is the principal rule on %.4f of the pixels)"
          % (name, np.round(gref, 3), " ".join("%.4f" % v for v in row), same_as_principal))
g, _ = sl.sheet_grid(EXPS["phi"][3], (0, 0), 160, 256)
ref = sl.ref_orbit(math.log(0.15), sl.PHI, MAX_ITER, rule="principal", exact_p="phi")
base = sl.perturb_escape(g, sl.PHI, MAX_ITER, ref, form="eps", rule="z", wrap_gamma=False)["n"]
n0 = lift(g, "phi", full=False)["n"]
fib_rows = []
for k in (1, 3, 8, 21, 55, 144, 377):
    zf = float((sl.perturb_escape(up(g, k), sl.PHI, MAX_ITER, ref, form="eps", rule="z", wrap_gamma=False)["n"] != base).mean())
    lf = float((lift(up(g, k), "phi", full=False)["n"] != n0).mean())
    fib_rows.append([k, float(circ(k * sl.PHI)), zf, lf])
print("  phi, Fibonacci sheets: k, ||k phi||, mismatch with sheet 0 under the z-form and under the lift:  "
      + "  ".join("%d: %.1e %.3f %.3f" % tuple(r) for r in fib_rows))
E6["z_form_unrolled"] = {"rows": zform_rows, "phi_fibonacci_k_distance_zform_lift": fib_rows}


# (b) Far out, the principal rule's angle is the map T(theta) = wrap(p theta): a beta-transformation.
def cut_crossings(z):
    """Places on a closed circle where z crosses the negative real axis continuously (z given as unit phasors)."""
    a, b = z, np.roll(z, -1)
    return int(((a.imag * b.imag < 0) & (a.real < 0) & (b.real < 0) & (np.abs(b - a) < 0.5)).sum())


def principal_angles(c, p, n_levels):
    """arg z_n of the principal rule along an array of c, carried as logarithms so that nothing overflows."""
    w = np.log(c)
    out = [w.imag.copy()]
    lc = np.log(c)
    for _ in range(n_levels - 1):
        u = p * w
        s = np.maximum(u.real, lc.real)
        w = np.log(np.exp(u - s) + np.exp(lc - s)) + s
        out.append(w.imag.copy())
    return out


M_S = 400000
theta = -np.pi + (np.arange(M_S) + 0.5) * TWO_PI / M_S
beta_rows = []
print("\ncuts met on a circle |c| = R, per level (principal rule), against the map theta -> wrap(p theta)")
for name in ("5/2", "7/3", "phi"):
    p = EXPS[name][0]
    orbit = [theta]
    for _ in range(7):
        t = p * orbit[-1]
        orbit.append(t - TWO_PI * np.ceil((t - np.pi) / TWO_PI))
    beta_counts = [cut_crossings(np.exp(1j * o)) for o in orbit]
    row = {"p": name, "beta_map_levels_1_to_8": beta_counts, "circles": []}
    print("  p = %-4s beta map: %s" % (name, beta_counts))
    for big_r in (2.0, 3.0, 10.0, 100.0, 1e4, 1e8):
        ang = principal_angles(big_r * np.exp(1j * theta), p, 8)
        counts = [cut_crossings(np.exp(1j * a)) for a in ang]
        dev = [float(np.percentile(np.abs(np.angle(np.exp(1j * (a - o)))), 99)) for a, o in zip(ang, orbit)]
        row["circles"].append({"R": big_r, "cuts_levels_1_to_8": counts, "angle_deviation_99th_percentile": dev})
        print("     R = %-6g %s   99th percentile of |arg z_m - T^(m-1) theta| at levels 2, 4, 8: %.1e %.1e %.1e"
              % (big_r, counts, dev[1], dev[3], dev[7]))
    beta_rows.append(row)
E6["beta_map"] = beta_rows

# %% [markdown]
# Reading the output:
#
# - **The z-form has the period $b$ sheets (P7).** E5 handed on the guess that the z-form of perturbation, which keeps every $w_n$ within $\pi$ of one reference orbit, has no vertical period. It has: 2 sheets for $5/2$ and $3/2$, 3 for $7/3$. On those sheets 0.00 % to 0.05 % of the pixels differ from sheet 0, on the others 42 % to 55 %. The sheet enters through $z_2 = e^{2\pi i p k}c^p + c$ and nowhere else. A trapped reference off the real axis gives the same period. From a real positive reference sheet 0 is the principal rule (99.97 % to 100 % of the pixels), so this is the principal rule with a twisted first step.
# - **For $\varphi$ it has no period**, and it depends on $x = \operatorname{fract}(k\varphi)$ only. It is no gentler than the lift near $x = 0$: on the Fibonacci sheets 1 to 377 the mismatch with sheet 0 falls from 0.462 to 0.027, the lift's from 0.386 to 0.023.
# - **Far out the principal rule is the β-map (P8).** Along a circle $\lvert c\rvert = R$ the number of places where $z_m$ crosses the negative real axis is, for $5/2$: 1, 2, 6, 14, 36, 88, 222, 552 at levels 1 to 8. The map $T(\theta) = \operatorname{wrap}(p\,\theta)$ gives the same eight numbers, and the principal rule equals them for $R \ge 100$. For $7/3$ (1, 2, 4, 10, 24, 55, 128, 300) and $\varphi$ (1, 2, 4, 7, 12, 20, 33, 54, which is $F_{m+2} - 1$) they are equal for $R \ge 10^4$. At $R = 10^8$ the angle of $z_m$ follows the β-orbit to $10^{-12}$ at level 2 and $2 \times 10^{-10}$ at level 8 for $5/2$.
# - **Near the set it is not.** At $R = 2$ and 3 the counts of $5/2$ are 38 at level 5 instead of 36, and more at every level after. E2 counted 60 seams of the principal rule on those circles and 22 on $\lvert c\rvert = 10$: these are $2 + 6 + 14 + 38$ and $2 + 6 + 14$.
# - **Where the β-transformation is, and where it is not.** The sentence of C6 has two halves. On the cover the angle is multiplied by $p$ and nothing is wrapped: this is the lift, and it gives $\operatorname{Im}B$ of E3. Wrapped to one turn it is the β-map, and that is the principal rule. The twists of a sheet are neither: they are $k\,p^{\,n} \bmod 1$, the multiplication on the line read at integer points.
#
# ### Results 8: the spiral view

# %%
# The spiral view: the strip x0 <= Re gamma < x0 + dx with all its sheets, wrapped into one picture.
SPIRALS = {}
fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.7))
for ax, (name, x0, dx) in zip(axes, (("5/2", -1.25, 2.0), ("phi", -0.9, 1.6))):
    zeta, zext = sl.grid_c(0, 2.0, 800)
    gamma, turn = sl.spiral_gamma(zeta, x0 + dx, x0, dx)          # the right edge of turn 0 passes through zeta = 1
    res = lift(gamma, name)
    phase = 0.3 if name == "5/2" else 0.0                        # 5/2: shift the palette so that the far exterior is not brown
    img = class_picture(res, phase=phase)
    SPIRALS[name] = {"img": img, "x0": x0, "dx": dx, "palette_phase": phase, "turns": [int(turn.min()), int(turn.max())],
                     "sheets": [float(np.nanmin(gamma.imag) / TWO_PI), float(np.nanmax(gamma.imag) / TWO_PI)]}
    ax.imshow(img, origin="lower", extent=zext, interpolation="bilinear")
    ax.set_title(r"p = %s: strip %.2f $\leq$ Re $\gamma$ < %.2f; a turn outwards is %.2f sheets down and a factor %.1f in size"
                 % (LABEL[name], x0, x0 + dx, 1.0 + (dx / TWO_PI) ** 2, math.exp(dx)), fontsize=9)
    ax.tick_params(labelsize=7)
    # checks: continuity across the cut of Log zeta, and the jump on the spiral edge
    r_test = np.exp(np.linspace(-5.0, 0.6, 4001))
    g_up, t_up = sl.spiral_gamma(-r_test + 1e-12j, x0 + dx, x0, dx)
    g_dn, t_dn = sl.spiral_gamma(-r_test - 1e-12j, x0 + dx, x0, dx)
    inner = np.minimum(g_up.real - x0, x0 + dx - g_up.real) > 1e-6
    SPIRALS[name]["jump_across_the_cut_of_log"] = float(np.abs(g_up - g_dn)[inner].max())
    r_edge = np.exp(-dx * np.arange(0, 4))                       # the spiral edge crosses the positive real axis at e^(-m dx)
    jumps = sl.spiral_gamma(r_edge * (1.0 - 1e-9), x0 + dx, x0, dx)[0] - sl.spiral_gamma(r_edge * (1.0 + 1e-9), x0 + dx, x0, dx)[0]
    SPIRALS[name]["jump_on_the_spiral_edge"] = [float(jumps.real.mean()), float(jumps.imag.mean())]
    print("p = %-4s turns %d .. %d in view, Im gamma from %.1f to %.1f sheets; largest jump of gamma across the cut of Log zeta: %.1e; "
          "on the spiral edge gamma jumps by %.3f + %.3f i (dx = %.2f, 2 pi = %.3f)"
          % (name, turn.min(), turn.max(), SPIRALS[name]["sheets"][0], SPIRALS[name]["sheets"][1], SPIRALS[name]["jump_across_the_cut_of_log"],
             SPIRALS[name]["jump_on_the_spiral_edge"][0], SPIRALS[name]["jump_on_the_spiral_edge"][1], dx, TWO_PI))
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E6_spirals")
E6["spiral"] = {name: {key: v for key, v in sp.items() if key != "img"} for name, sp in SPIRALS.items()}

# %% [markdown]
# In the figure the strip $x_0 \le \operatorname{Re}\gamma < x_0 + \Delta x$ is wrapped with all its sheets into one plane. $\gamma$ is continuous across the cut of $\operatorname{Log}\zeta$ (to $3 \times 10^{-10}$ at the points tested). Its one jump is on the spiral edge, where the right edge of the strip meets the left edge one sheet lower: $\Delta x + 2\pi i$, measured as $2.000 + 6.283\,i$ and $1.600 + 6.283\,i$. Two things in section 1.7 need a correction. A turn does not climb exactly one sheet: along a ray successive turns are $2\pi + \Delta x^2/2\pi$ apart, 1.10 and 1.06 sheets here, and the edge supplies the rest. And the view is a logarithmic spiral, so a turn is $e^{\Delta x}$ times smaller than the one outside it: 7.4 and 5.0 here, which leaves three to four turns in a picture. The map is $\zeta = (c/c_a)^{1/\kappa}$ with $\kappa = 1 - i\Delta x/2\pi$, a complex power, the map of a Droste picture with the sheet in place of the picture inside the picture. For many sheets at once the frieze of Results 2 is the better view.

# %%
# Hand-over files.
def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


fr = FRIEZE["phi"]
strip = np.transpose(fr["img"], (1, 0, 2))
sl.add_candidate("E6_frieze_phi", "E6",
                 {"map": "power", "p": "phi", "view": "gamma (unrolled, shown on its side)", "re": list(EXPS["phi"][3]),
                  "sheets": list(fr["sheets"]), "max_iter": MAX_ITER, "branch": "z-anchored lift, pointwise", "backend": "fixed",
                  "colouring": "smooth escape count; non-escaping black (angle in the band) and brown (winding)",
                  "grid": "sl.sheet_grid(re, sheets, nx)"},
                 thumb(strip, "E6_cand_frieze_phi", (1280, int(round(1280 * strip.shape[0] / strip.shape[1])))),
                 "Eight sheets of z^phi + c side by side: a frieze that never repeats. The arches come back every 1.618 sheets, "
                 "the decorations follow fract(k phi), and the black body lives where the angle stays in the band.")
for name, cid, note in (("5/2", "E6_spiral_5_2", "The spiral view of z^2.5 + c: every turn inwards climbs 1.1 sheets. The black body belongs to the principal "
                         "sheet; the other turns carry the brown winding body. A Droste map with the sheet in place of the picture in the picture."),
                        ("phi", "E6_spiral_phi", "The spiral view of z^phi + c, strip 0.41 < |c| < 2.0: a nautilus whose chambers are the sheets.")):
    sp = SPIRALS[name]
    sl.add_candidate(cid, "E6",
                     {"map": "power", "p": name, "view": "spiral (sl.spiral_gamma)", "x0": sp["x0"], "dx": sp["dx"], "gamma_a": sp["x0"] + sp["dx"],
                      "zeta_center": [0.0, 0.0], "zeta_width": 2.0, "max_iter": MAX_ITER, "branch": "z-anchored lift, pointwise",
                      "backend": EXPS[name][1], "colouring": "smooth escape count, sl.palette(mu, phase=%g); non-escaping black and brown" % sp["palette_phase"]},
                     thumb(sp["img"], "E6_cand_spiral_%s" % name.replace("/", "_"), (480, 480)), note)
E6["defaults"] = {"unrolled_grid": "sl.sheet_grid(re_range, (k_lo, k_hi), nx, rows_per_sheet)", "sheet_as_twists": "sl.sheet_twists(k, p, n, exact_p)",
                  "family_renderer": "sl.twisted_escape(gamma, p, n, twist, backend, exact_p)", "spiral": "sl.spiral_gamma(zeta, gamma_a, x0, dx)",
                  "backend_rational_p": "exact", "backend_other_real_p": "fixed"}
sl.save_result("E6", E6)
print("wrote results/E6.json and three gallery candidates")

# %% [markdown]
# **Verdict.**
#
# **What does the whole Riemann surface look like? One map, drawn with a different sequence of rotations of $c$ on every sheet.**
#
# - *The rule.* Moving up by $s$ sheets is the same as turning $c$ by $\tau_n = \operatorname{fract}((p^{\,n} - 1)s)$ of a turn at level $n$; for a whole sheet $k$ this is $\operatorname{fract}(p^{\,n}k)$. In 48 comparisons of 40,960 pixels each, one pixel differs; against `mpmath` it holds at 24 of 24 points. For integer $p$ all twists vanish.
# - *Rational $p = a/b$: limit-periodic.* $z_n$ repeats every $b^{\,n-1}$ sheets exactly (14 cases), and what the escape count sees repeats every $b^{\,n-1}/(a-b)$ sheets. Two sheets agree to the depth to which their difference is divisible by $b$. The full picture has no period: its autocorrelation climbs from 0.06 to 0.31 along the periods of the levels. Only sheet 0 has the principal body.
# - *$\varphi$ and the plastic number: quasi-periodic, and every sheet is nearly the principal one.* Nothing repeats from level 3 on. For $\varphi$ the coast has the period of one sheet (autocorrelation 0.77, against 0.06 for $5/2$). The positive real axis begins to escape at $c^*$ on all eight sheets of $\varphi$ and on seven of eight of the plastic number. The body is that of sheet 0, reached by orbits whose angle runs away while $z_n$ converges (88 % to 92 % and 79 % to 90 % of the winding pixels; none for the four other exponents).
# - *$\sqrt3$: irrational, not Pisot.* No period, no shared body, and the nearest sheets differ on 14 % of the pixels where $\varphi$'s differ on 4 %.
#
# **Is the Roberts sequence really in it? Yes, exactly, and it indexes a family of pictures.**
#
# - $\operatorname{fract}(\tfrac12 + \tau_1(k))$ is R1 for $\varphi$, and $\operatorname{fract}(\tfrac12 + M(\tau_1, \tau_2)(k))$ is R2 for the plastic number, to $3 \times 10^{-13}$ for 3,000 sheets, with $M = \begin{pmatrix}0 & 1\\ 1 & -1\end{pmatrix}$.
# - The whole twist vector is a function of that point: $\tau_n = \operatorname{fract}(F_n x)$ for $\varphi$. So the sheets are samples of a one-parameter (two-parameter) family of pictures at the points of R1 (R2). For $\varphi$ the true sheets 1 to 144 lie on the mismatch curve of that family to 0.0009.
# - The low discrepancy is real (0.0007 against 0.0154 for random points among 3,000 sheets), but $\sqrt3$ has it as well. What the two Roberts constants have and $\sqrt3$ has not is the Pisot property, and it is the Pisot property that shows in the pictures.
#
# **Claims.**
#
# | Clause of C6 | Outcome |
# |---|---|
# | Sheet $k$ enters through $e^{2\pi i p k}$: $z_2 = e^{2\pi i p k}c^p + c$ | Confirmed to $4 \times 10^{-13}$, and extended: it enters at every level, through $\operatorname{fract}(p^{\,n}k)$, as a rotation of $c$ |
# | For rational $p = a/b$ the depth-$n$ picture has vertical period $2\pi b^{\,n-1}$ | Confirmed for $z_n$ (14 of 14 cases, exact). Corrected for the picture of $\lvert z_n\rvert$: $2\pi b^{\,n-1}/(a-b)$. It is the period of the lift and of the rows from infinity; continuation along circles has $2\pi b$ near $c = 0$ |
# | For irrational $p$ it never repeats | Confirmed for $\varphi$ from level 3 on (best autocorrelation 0.990 within 22 sheets), with the reason: $(p-1)s$ and $(p^2-1)s$ are both integers only for rational $p$. Level 2 alone has the period $2\pi/(p-1)$ |
# | The angle dynamics is multiplication by $p$ on the line, a β-transformation | Confirmed in two halves: multiplication without a wrap on the cover (the lift), the β-map for the principal rule far out (cut counts equal for $R \ge 100$ to $10^4$). Near the set the counts differ |
# | For $\varphi$ the first-level twists are R1 | Confirmed to $2.8 \times 10^{-13}$ |
# | For the plastic number the pair is R2 up to a unimodular map | Confirmed to $3.3 \times 10^{-13}$, $M = \begin{pmatrix}0 & 1\\ 1 & -1\end{pmatrix}$, $\det M = -1$ |
# | Sheet $F_m$ matches sheet 0 down to depth about $m$ | Corrected: to about $2m$ for $\varphi$ (slope 2.03 against $\log_p k$). The depth-$m$ law is that of $\sqrt3$ (0.99) and of $5/2$. For the plastic number at Perrin numbers it is half of $\log_p k$ (0.49) |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | A sheet is the principal sheet of the map with twists $\operatorname{fract}(p^{\,n}k)$ | Confirmed on every pixel but one. Extended to real shifts: $\operatorname{fract}((p^{\,n}-1)s)$ |
# | P2 | $z_n$ has the period $b^{\,n-1}$ sheets; sheets part at level $2 + v_b(k - k')$; controls 1 and $2/(p-1)$ sheets | Confirmed, with a correction and a slip. Not predicted: $\lvert z_n\rvert$ has the period $b^{\,n-1}/(a-b)$. The c-anchored control is $1/(p-1)$ sheets |
# | P3 | Rows have the lift's period everywhere; only columns have the period $b$ near zero | Confirmed: 2, 4, 8 for lift and rows at every column; columns 2 up to $\operatorname{Re}\gamma = -0.59$ |
# | P4 | Twist vector a function of the Roberts point; R1 and R2; $\log N/N$ | Confirmed |
# | P5 | Mismatch rises with $\lVert(k-k')\varphi\rVert$; for $5/2$ a function of $v_2$ | Confirmed for $\varphi$ (rank correlation 0.80; sheets on the family's curve) and for $5/2$ (ordered medians, bands overlap). Not foreseen: the plastic number has no close sheets (0.56; 0.40 with the torus distance) |
# | P6 | Depth of match $m$ for $\varphi$ and for $\sqrt3$ alike; Pisot gives a converging body on every sheet | First half refuted: $2m$ for $\varphi$, and the Pisot property is the reason. Second half confirmed (88 % to 92 %, 79 % to 90 %, against 0), by another mechanism than the one expected |
# | P7 | z-form: period $b$; a smooth function of $\operatorname{fract}(k\varphi)$ | Confirmed: 2, 2, 3 sheets. A function of $x$, but as steep at $x = 0$ as the lift |
# | P8 | Principal rule far out is $\theta \mapsto \operatorname{wrap}(p\theta)$; counts 2, 6, 14, 36 | Confirmed for $R \ge 100$; 38 instead of 36 at $R = 2, 3$ |
#
# **Refuted and abandoned along the way.**
#
# - *P6, first half*, and with it the sentence "the match is not a Pisot property". The growing twists of a Fibonacci sheet are a displacement; what is left is bounded.
# - *The first level at which $z_n$ differs on a patch of bounded orbits* as the measure of "matches down to depth". A stable orbit forgets a twist. Replaced by the share of changed pixels per escape level.
# - *"The reduced angle stays in the band" as the sign of a body on a high sheet.* It never does. Replaced by the periodicity of $z_n$.
# - *Compensating the displacement* as a better comparison for Fibonacci sheets: no gain beyond $F_9$.
# - *The line handed on by E4*, that a row march shows the function whose period E2 measured on circles near zero. The rows have the lift's period.
# - *The guess handed on by E5*, that the z-form has no vertical period. It has the period $b$.
# - *"$2/(p-1)$ sheets"* for the c-anchored control: a slip for $2\pi/(p-1)$.
# - *Counting cut directions by jumps of the angle larger than $\pi$.* It counts the discontinuities inherited from lower levels as well (1, 2, 7, 16, 42 for $5/2$ in exploration). Replaced by continuous crossings of the negative real axis.
# - *Grids with a row on a seam.* An odd number of rows per sheet puts one on the real axis (24 of 6,984 pixels differed at an exact period in exploration), and 628 rows put one on the level-2 seam of $7/3$ (80 pixels). The entry uses 96, 192, 256 and 320 rows.
# - *96 rows per sheet for the autocorrelation of $\varphi$*: 1.618 sheets is then not a whole number of rows. 89 rows are used, of which 144 are 1.61798 sheets.
# - *An equal-width spiral*, to show more sheets in one picture: not built. It cannot be conformal, and the frieze does the job.
# - *Not run:* a distance on whole twist vectors for the plastic number; a random twist sequence beside a high sheet of $5/2$ (left to E8); complex exponents, whose twists are complex (E7).
#
# **Carried forward.**
#
# - **The tools.** `sl.sheet_grid(re_range, (k_lo, k_hi), nx, rows_per_sheet)` for unrolled pictures; `sl.sheet_twists(k, p, n, exact_p)` and `sl.twisted_escape(gamma, p, max_iter, twist, backend, exact_p)` for a sheet as a phase sequence, or any phase sequence; `sl.spiral_gamma(zeta, gamma_a, x0, dx)`; `sl.star_discrepancy_1d`, `sl.l2_star_discrepancy`. Real exponents only.
# - **For the final solution (F1).** "Sheet offset" and "twist profile" are one parameter: a sequence of rotations of $c$, one per level. A sheet $k$, a shift by a real $s$, and a member $x$ of the golden family are three ways to choose it. The limits section must say: for rational $p$ the escape picture of depth $n$ has the period $b^{\,n-1}/(a-b)$ sheets and the full picture none; for irrational $p$ nothing repeats from level 3; only a Pisot exponent has the principal body on every sheet. C5 needs one more word: outside the band the angle runs away, but for a Pisot exponent $z_n$ converges all the same.
# - **For E7.** `sl.sheet_grid` gives the strips $k = -2 \dots 2$ with aligned rows. For a complex exponent the shift $2\pi i\,p^{\,n-1}k$ has a real part, so a sheet changes the modulus as well as the phase; the twist kernel does not cover that.
# - **For E8.** The hash along $n$ exists and has a name: on sheet 1 of $5/2$ the twists $\operatorname{fract}(k\,p^{\,n})$ are as evenly spread as random numbers (star discrepancy 0.067 against 0.059 for 200 terms), on sheet 1 of $\varphi$ they are gone after a dozen levels. `sl.twisted_escape` takes any sequence, so a random, a Roberts and a hashed twist sequence can be drawn side by side. E3's finding that the winding region is coherent but never settles is a statement about $5/2$; for $\varphi$ the winding region converges.
# - **For E9.** A third interior class: winding with $z_n$ periodic (teal in this entry), from two runs of the kernel a few levels apart (`z_period` above). The spiral view is a pointwise map of the image plane, so it is supersampled by plain sampling. The two discrepancy functions are there for the sampling comparison.
# - **Gallery candidates:** `E6_frieze_phi` (eight sheets of $z^{\varphi} + c$ on their side), `E6_spiral_5_2` and `E6_spiral_phi` (the spiral view). The body pictures of Results 6 (sheets 0, 1 and 55 of $\varphi$ with the teal class) would make a fourth.
