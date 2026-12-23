# %% [markdown]
# # Part 4. Gallery
#
# Five pictures close the notebook. Each is one call of `sl.render(params)`, the pipeline of E9 run with the choices of Part 3, and each is followed by the parameters that made it.
#
# **What was asked for.** The plan wants one picture of each of five kinds: a fractional exponent in the c-plane, an unrolled or spiral view, tetration or the exponential, a complex exponent or a twist profile, and one from the noise family. Part 3 (section 3.8) added what the gallery should show: the lift under a colouring whose parity is chosen on purpose, the principal rule under an even colouring, many sheets at once, tetration, and the circle map. Section 4.1 shows what was looked at and why these five were taken.
#
# **How they are drawn.** 3840 × 2400 pixels. 13 samples per pixel on a rank-1 lattice for the power map, 8 for tetration and the circle map. The mean of the samples is taken in linear light, the result is dithered with the R2 mask and written as PNG. The files are in `renders/`. On this page each picture is shown at 1920 × 1200: the mean of 2 × 2 blocks of the render, again in linear light, dithered again. Every cell renders its picture anew, so this part takes about eleven minutes to run.
#
# **How to read a caption.** A caption names the map, the rule that chooses the branch, and the parity of the colouring: the three decide which seams a picture shows (section 3.3). It then says which edges in the picture are seams and which are not. The pixels that do not escape have these colours. Black: the angle stays in the band (trapped). Brown: the angle runs away while $\lvert z\rvert$ stays bounded (winding). Teal: winding, with $z_n$ periodic. For tetration and the circle map: the colour of the period of the cycle, and dark grey where no cycle was found. Magenta would mark a pixel whose arithmetic is unresolved; no picture has one.
#
# | Section | Content |
# |---|---|
# | 4.1 | What was looked at, and the choice |
# | 4.2 to 4.6 | The five pictures: Silk, Nautilus, Tower, Scales, Necklace |
# | 4.7 | The files |
#
# **The first cell** holds the five parameter sets and the tools. One tool is new, a smooth count for the principal rule under a complex exponent (picture 4). The kernel's count $n - \ln(\rho_n/46)/\ln\lvert p\rvert$ takes $\rho = \ln\lvert z\rvert$ to grow by the factor $\lvert p\rvert$ per level. Under the principal rule the angle is wrapped at every level, so $\rho_n = \operatorname{Re}p\,\rho_{n-1} - \operatorname{Im}p\,\theta_{n-1}$: the factor is near $\operatorname{Re}p$, and the count has a step wherever an escape band ends. `principal_count` divides by the growth that took place, $\ln(\rho_n/\rho_{n-1})$, with $\rho_{n-1}$ rebuilt from the fields of the kernel. The cell ends with a check of that statement on circles far from the set: the median step falls from 0.133 to 0.00005 for $2+i$ and from 0.025 to 0.00009 for $2+0.3i$, and for the real exponent $5/2$ the two counts are the same number on every pixel of scene A.

# %%
# Part 4, tools: the five parameter sets, the render at full size, the 2 x 2 box for the page, the parameter table.
import hashlib
from fractions import Fraction

FULL = (3840, 2400)                         # pixels of a render; the page shows the mean of 2 x 2 blocks
RENDERS = sl.ROOT / "renders"
TWO_PI = 2.0 * math.pi
E3, E6, E7, E8, E9 = (sl.load_result(k) for k in ("E3", "E6", "E7", "E8", "E9"))
F2 = {"session": "F2", "date": "2026-12-23", "full_size": list(FULL), "gallery": [], "facts": {}}


def n0(x):
    """An integer with thousands separators."""
    return "{:,}".format(int(round(x)))


def pc(x, d=1):
    """A share as a percentage."""
    return "%.*f %%" % (d, 100.0 * x)


def table(header, rows):
    """Show a markdown table; returns its text."""
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    text = "\n".join(lines)
    display(Markdown(text))
    return text


def principal_count(res, p):
    """Smooth count of the principal rule that has no step at the edge of an escape band, for any exponent.

    The kernel's count n - ln(rho_n / 46) / ln|p| takes rho to grow by |p| per level. Under the principal
    rule the angle is wrapped at every level, so rho_n = Re p rho_(n-1) - Im p theta_(n-1): for a complex p
    the factor is near Re p, not |p|. This count divides by the growth that took place, ln(rho_n / rho_(n-1)),
    with rho_(n-1) rebuilt from the fields. For a real p it is the kernel's count.
    """
    p = complex(p)
    n = np.asarray(res["n"])
    rho = np.asarray(res["rho"], dtype=np.float64)
    prev = (rho + TWO_PI * p.imag * np.asarray(res["tp"], dtype=np.float64)) / p.real
    out = np.full(rho.shape, np.nan)
    ok = (n > 1) & np.isfinite(rho) & (prev > 0.0) & (rho > prev)
    out[ok] = n[ok] - np.log(rho[ok] / sl.ESCAPE_RHO) / np.log(rho[ok] / prev[ok])
    return out


def principal_fields(prm, offset, i):
    """The hook `fields=` of sl.render for picture 4: the fields of the principal rule with principal_count as the count."""
    pv, backend, ex = sl.exponent(prm["p"])
    grid = sl.view_grid(prm["view"], prm["size"], offset, p=pv)
    res = sl.lift_fields(grid["gamma"], pv, int(prm["max_iter"]), rule="principal", backend=backend, exact_p=ex)
    pf = sl.picture_fields(res, pv, "principal", grid["dgamma"], grid["pixel"], gamma=grid["gamma"], max_iter=int(prm["max_iter"]))
    pf["mu"] = principal_count(res, pv)
    return pf


GALLERY = [
    {"name": "silk", "title": "Silk", "kind": "a fractional exponent in the c-plane",
     "params": {"p": "5/2", "rule": "lift", "view": {"kind": "c", "center": [-0.30, 0.0], "width": 4.4}, "samples": 13,
                "colour": {"base": "sheet", "even": True, "shade": "relief", "height": 12.0, "bands": 0.25}}},
    {"name": "nautilus", "title": "Nautilus", "kind": "an unrolled or spiral view",
     "params": {"p": "phi", "rule": "lift", "view": {"kind": "spiral", "center": [-0.35, 0.05], "width": 3.2, "x0": -0.9, "dx": 1.6, "gamma_a": 0.7}, "samples": 13,
                "colour": {"base": "stripes", "depth": 0.5, "shade": "relief", "height": 12.0}}},
    {"name": "tower", "title": "Tower", "kind": "tetration or the exponential",
     "params": {"map": "tetration", "view": {"kind": "spiral", "center": [0.0, 0.0], "width": 3.2, "x0": -2.8, "dx": 5.0, "gamma_a": 2.2}, "samples": 8,
                "max_iter": 1500, "tol": 1e-6, "max_period": 256}},
    {"name": "scales", "title": "Scales", "kind": "a complex exponent", "fields": principal_fields,
     "params": {"p": "2+i", "rule": "principal", "view": {"kind": "c", "center": [-0.15, -0.42], "width": 1.9}, "samples": 13,
                "colour": {"base": "count", "shade": "relief", "height": 12.0, "phase": 0.3}}},
    {"name": "necklace", "title": "Necklace", "kind": "the noise family",
     "params": {"map": "circle", "K": 1.0, "view": {"kind": "omega", "center": [0.5, 0.0], "width": 1.6}, "samples": 8, "max_iter": 1500, "tol": 1e-8}},
]


def box2(lin):
    """Mean of 2 x 2 blocks of a picture in linear light."""
    ny, nx = lin.shape[0] // 2, lin.shape[1] // 2
    return lin[:2 * ny, :2 * nx].reshape(ny, 2, nx, 2, 3).mean(axis=(1, 3))


def at_width(prm, nx, samples=5):
    """The same picture at a smaller size. Relief is in pixels, so its height shrinks with the picture."""
    out = dict(prm, size=[int(nx), int(nx) * FULL[1] // FULL[0]], samples=samples)
    col = dict(out.get("colour") or {})
    if col.get("shade") == "relief":
        col["height"] = col.get("height", 1.0) * nx / float(FULL[0])
        out["colour"] = col
    return out


def fields_once(g, nx=960):
    """The fields of a gallery picture at one sample per pixel, nx pixels wide (pixel centres): for counting classes."""
    q = sl.render_params(dict(at_width(g["params"], nx, samples=1), name="F2_fields"))
    return g["fields"](q, (0.0, 0.0), 0) if g.get("fields") else sl.render_fields(q)[0]


def sheet_shares(view, nx=960):
    """Share of the pixels of a spiral picture on each sheet round(Im gamma / 2 pi) of the cover, and the range of sheets."""
    grid = sl.view_grid(view, [nx, nx * FULL[1] // FULL[0]])
    sheets = grid["gamma"].imag[np.isfinite(grid["gamma"].imag)] / TWO_PI
    vals, cnt = np.unique(np.round(sheets).astype(np.int64), return_counts=True)
    return {str(int(v)): float(c) / sheets.size for v, c in zip(vals, cnt)}, [float(sheets.min()), float(sheets.max())]


def param_rows(g, prm):
    """The rows of the parameter table: everything that sl.render is given, with its defaults filled in."""
    full = sl.render_params(prm)
    code = lambda v: "`%s`" % json.dumps(v)
    rows = [["`name`, file", "`%s`, `renders/%s`" % (g["name"], g["file"])]]
    if full["map"] == "power":
        pv, backend, _ = sl.exponent(full["p"])
        rows += [["`map`", "`power`: $z \\mapsto z^p + c$"],
                 ["`p`", "`%s` (%s; arithmetic backend `%s`)" % (full["p"], ("%.15g" % pv) if not isinstance(pv, complex) else str(pv).strip("()").replace("j", "i"), backend)],
                 ["`rule`", "`%s`" % full["rule"]]]
    elif full["map"] == "tetration":
        rows += [["`map`", "`tetration`: $z \\mapsto c^z$, on the cover $w \\mapsto \\gamma e^{w}$"]]
    else:
        rows += [["`map`", "`circle`: $z \\mapsto z + \\Omega - \\frac{K}{2\\pi}\\sin 2\\pi z$"], ["`K`, `crit`", "`%s`, `%s`" % (full["K"], full["crit"])]]
    rows += [["`view`", code(full["view"])], ["`max_iter`", "`%d`" % full["max_iter"]]]
    if full["map"] != "power":
        rows += [["`tol`, `max_period`", "`%s`, `%s`" % (full["tol"], full["max_period"])]]
        rows += [["`colour`", "none given: " + ("period colouring `sl.atlas_rgb`" if full["map"] == "tetration" else "`sl.circle_rgb`, a palette for each end of the cylinder and the period colours")]]
    else:
        rows += [["`colour`", code(full["colour"])], ["`interior`", "`%s`" % full["interior"]]]
    if g.get("fields"):
        rows += [["`fields=`", "`%s` (this entry): the count $n - \\ln(\\rho_n/46)/\\ln(\\rho_n/\\rho_{n-1})$ in place of the kernel's" % g["fields"].__name__]]
    rows += [["`size`", "`%s`" % json.dumps(full["size"])],
             ["`samples`, `sampler`, `shift`", "`%d`, `%s`, `%s`" % (full["samples"], full["sampler"], full["shift"])],
             ["mean, `dither`, format", "linear light, `%s`, PNG" % full["dither"]]]
    return rows


def gallery_render(k):
    """Render picture k at full size, write renders/0k_name.png, show the 2 x 2 box of it, then its parameters."""
    g = GALLERY[k]
    prm = dict(g["params"], name=g["name"], size=list(FULL))
    t0 = time.time()
    r = sl.render(prm, cache=False, fields=g.get("fields"))
    seconds = time.time() - t0
    data = sl.png_bytes(r["image"])
    g["file"] = "%02d_%s.png" % (k + 1, g["name"])
    RENDERS.mkdir(exist_ok=True)
    with open(str(RENDERS / g["file"]), "wb") as fh:
        fh.write(data)
    half = box2(r["linear"])
    shown = sl.quantise(sl.linear_to_srgb(half), "r2")
    with open(str(sl.FIG / ("F2_%s.png" % g["name"])), "wb") as fh:        # a thumbnail of a quarter of the width for results/fig
        fh.write(sl.png_bytes(sl.quantise(sl.linear_to_srgb(box2(half)), "r2")))
    sl.show_image(shown)
    img = r["image"]
    magenta = int(np.sum((img[..., 0] == 255) & (img[..., 1] == 0) & (img[..., 2] == 255)))
    sha = hashlib.sha256(data).hexdigest()
    print("renders/%s: %d x %d px, %d samples per pixel, %.1f MB, SHA-256 %s; shown above: %d x %d px, the mean of 2 x 2 blocks in linear light"
          % (g["file"], img.shape[1], img.shape[0], r["info"]["samples"], len(data) / 1e6, sha[:16], shown.shape[1], shown.shape[0]))
    print("rendered in %.0f s (fields %.0f s, colour %.0f s); pixels in the colour of the unresolved class: %d" % (seconds, r["info"]["seconds_fields"], r["info"]["seconds_colour"], magenta))
    _ = table(["Parameter", "Value"], param_rows(g, prm))
    print("sl.render(%r, cache=False%s)" % (prm, ", fields=%s" % g["fields"].__name__ if g.get("fields") else ""))
    rec = {"name": g["name"], "title": g["title"], "kind": g["kind"], "file": "renders/" + g["file"], "params": prm, "hook": g["fields"].__name__ if g.get("fields") else None,
           "pixels": [int(img.shape[1]), int(img.shape[0])], "bytes": len(data), "sha256": sha, "seconds": seconds, "unresolved_colour_pixels": magenta,
           "thumb": "results/fig/F2_%s.png" % g["name"]}
    F2["gallery"] = [x for x in F2["gallery"] if x["name"] != g["name"]] + [rec]
    return rec


# A check of the statement in principal_count, not evidence: the step of the count where an escape band ends, on circles far from the set.
M = 400000
th = (np.arange(M) + 0.5) / M * TWO_PI - math.pi
F2["count_check"] = []
print("exponent   |c|   band edges on the circle   median step of the count there: kernel   principal_count   kernel, predicted to first order")
for ptxt, radius in (("2+i", 10.0), ("2+0.3i", 4.0)):
    pv, backend, ex = sl.exponent(ptxt)
    res = sl.lift_fields((math.log(radius) + 1j * th).reshape(1, -1), pv, 200, rule="principal", backend=backend, exact_p=ex)
    edge = np.diff(res["n"][0]) != 0
    step_k = float(np.median(np.abs(np.diff(res["mu"][0]))[edge]))
    step_c = float(np.median(np.abs(np.diff(principal_count(res, pv)[0]))[edge]))
    pred = abs(1.0 - math.log(complex(pv).real) / math.log(abs(complex(pv))))
    F2["count_check"].append({"p": ptxt, "radius": radius, "band_edges": int(edge.sum()), "kernel": step_k, "principal_count": step_c, "predicted_kernel": pred})
    print("%-8s %5.1f   %12d   %45.5f   %15.5f   %18.3f" % (ptxt, radius, int(edge.sum()), step_k, step_c, pred))
grid = sl.view_grid({"kind": "c", "center": [0.0, 0.0], "width": 4.0}, [600, 600])                 # scene A: for a real exponent the two counts are one
res = sl.lift_fields(grid["gamma"], 2.5, 200, rule="principal", backend="exact", exact_p=Fraction(5, 2))
both = np.isfinite(res["mu"]) & np.isfinite(principal_count(res, 2.5))
F2["count_check_real"] = {"p": "5/2", "pixels": int(both.sum()), "escaped": int((res["n"] > 0).sum()), "max_difference": float(np.abs(res["mu"] - principal_count(res, 2.5))[both].max())}
print("5/2 on scene A at 600 px: both counts on %s of %s escaping pixels, largest difference %.1e"
      % (n0(F2["count_check_real"]["pixels"]), n0(F2["count_check_real"]["escaped"]), F2["count_check_real"]["max_difference"]))

# %% [markdown]
# ## 4.1 What was looked at, and the choice
#
# The sheet below has twenty pictures, four of each kind, at 480 × 300 pixels. The first column is the choice. The others are candidates of Part 2 (their names in brackets) and variants of the choice. Before this sheet about fifty parameter sets were rendered at 960 × 600 in exploration, and the five choices at full size, where each was looked at whole and in crops at single pixels. The table under the sheet gives the reasons.

# %%
# What was looked at before the five were chosen: twenty pictures, four of each kind, at 480 x 300 px with 5 samples. First column: the choice.
PCOUNT = {"base": "count", "shade": "relief", "height": 12.0, "phase": 0.3}
SPIRAL_PHI = {"kind": "spiral", "center": [-0.35, 0.05], "width": 3.2, "x0": -0.9, "dx": 1.6, "gamma_a": 0.7}
C_SILK = {"kind": "c", "center": [-0.30, 0.0], "width": 4.4}
SHORT = [
    [("chosen: even sheet colouring", GALLERY[0]["params"], None),
     ("sheet colouring on the cover (E9_silk)", {"p": "5/2", "rule": "lift", "view": C_SILK, "colour": {"base": "sheet", "shade": "relief", "height": 12.0, "bands": 0.25}}, None),
     ("even stripes (preset lift_even)", {"p": "5/2", "rule": "lift", "view": C_SILK, "colour": {"base": "stripes", "depth": 0.7, "shade": "relief", "height": 16.0}}, None),
     ("orbit trap |z| = 1 (E9_trap_rings)", {"p": "5/2", "rule": "lift", "trap": ["circle", 1.0], "view": C_SILK, "colour": {"base": "trap", "trap_scale": 0.4, "trap_span": 1.2, "palette": "ember"}}, None)],
    [("chosen: phi, even stripes", GALLERY[1]["params"], None),
     ("phi, sheet colouring (E9_phi_spiral)", {"p": "phi", "rule": "lift", "view": SPIRAL_PHI, "colour": {"base": "sheet", "shade": "relief", "height": 12.0}}, None),
     ("phi, count", {"p": "phi", "rule": "lift", "view": SPIRAL_PHI, "colour": {"base": "count", "shade": "relief", "height": 12.0}}, None),
     ("5/2 (E6_spiral_5_2)", {"p": "5/2", "rule": "lift", "view": {"kind": "spiral", "center": [0.0, 0.0], "width": 3.2, "x0": -1.25, "dx": 2.0, "gamma_a": 0.75}, "colour": {"base": "count", "phase": 0.3}}, None)],
    [("chosen: every branch, spiral", GALLERY[2]["params"], None),
     ("chart kappa (E7_kappa_chart)", {"map": "tetration", "view": {"kind": "kappa", "re": [-4.5, -4.5 + 3.2 * math.pi], "im": [-math.pi, math.pi]}, "max_iter": 600, "tol": 1e-6}, None),
     ("c-plane, branch 0 (scene D)", {"map": "tetration", "view": {"kind": "c", "center": [0.0, 0.0], "width": 12.8}, "max_iter": 600, "tol": 1e-6}, None),
     ("spiral with dx = 4", {"map": "tetration", "view": {"kind": "spiral", "center": [0.0, 0.0], "width": 3.2, "x0": -2.4, "dx": 4.0, "gamma_a": 1.6}, "max_iter": 600, "tol": 1e-6}, None)],
    [("chosen: 2 + i, principal, a zoom", GALLERY[3]["params"], principal_fields),
     ("2 + i, principal, the whole set", {"p": "2+i", "rule": "principal", "view": {"kind": "c", "center": [0.2, -0.6], "width": 4.8}, "colour": PCOUNT}, principal_fields),
     ("2 + 0.3i, principal", {"p": "2+0.3i", "rule": "principal", "view": {"kind": "c", "center": [-0.2, 0.0], "width": 4.8}, "colour": PCOUNT}, principal_fields),
     ("the choice with the kernel's count", GALLERY[3]["params"], None)],
    [("chosen: K = 1, two periods", GALLERY[4]["params"], None),
     ("K = 1, one period (E8_circle_necklace)", {"map": "circle", "K": 1.0, "view": {"kind": "omega", "center": [0.0, 0.0], "width": 1.6}, "max_iter": 1500, "tol": 1e-8}, None),
     ("tongue 1/3, K = 0.5 (E8_tongue)", {"map": "circle", "K": 0.5, "view": {"kind": "omega", "center": [0.338523, -0.004], "width": 0.176}, "max_iter": 4000, "tol": 1e-8}, None),
     ("copy at K = 2 (E8_circle_copy)", {"map": "circle", "K": 2.0, "view": {"kind": "omega", "center": [0.4628, 0.0], "width": 0.0192}, "max_iter": 4000, "tol": 1e-8}, None)],
]
t0 = time.time()
fig, axes = plt.subplots(5, 4, figsize=(17.6, 14.2))
for row, items in zip(axes, SHORT):
    for ax, (label, prm, hook) in zip(row, items):
        r = sl.render(dict(at_width(prm, 480), name="F2_short"), cache=False, fields=hook)
        ax.imshow(r["image"], interpolation="lanczos")
        ax.set_title(label, fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
for row, g in zip(axes, GALLERY):
    row[0].set_ylabel("%d. %s" % (GALLERY.index(g) + 1, g["title"]), fontsize=11)
fig.tight_layout()
sl.save_fig(fig, "F2_shortlist")
display(fig)
plt.close(fig)
print("twenty pictures in %.0f s" % (time.time() - t0))
WHY = [
    ["1", "a fractional exponent in the c-plane", "`silk`: $z^{5/2}+c$, lift, the sheet colouring made even",
     "the same on the cover: the seam of level 1 is a line across the left half; even stripes: correct and dark, the body small in a wide field; the orbit trap: one yellow over the whole exterior"],
    ["2", "an unrolled or spiral view", "`nautilus`: $z^{\\varphi}+c$, lift, spiral, even stripes",
     "sheet colouring: the texture of picture 1 once more, and the spiral is hard to read under it; the count alone: half of the picture is a flat gradient; $5/2$: larger flat areas, no teal class"],
    ["3", "tetration or the exponential", "`tower`: every branch of $c^z$ in one spiral",
     "the chart $\\kappa$: half of a 16:10 window is the flat region of period 1, and the fans alias at the right edge; the c-plane: one branch only; $dx = 4$: the edge of the spiral cuts the region of period 1"],
    ["4", "a complex exponent", "`scales`: $z^{2+i}+c$, principal rule, a zoom below the origin",
     "the whole set of $2+i$: the upper left quarter is one black slab; $2+0.3i$: readable as a sliced Mandelbrot set, but its cuts are almost straight; the kernel's count: a second family of arcs that are band edges, not cuts"],
    ["5", "the noise family", "`necklace`: the circle map at $K = 1$, two periods of $\\Omega$",
     "one period: the same picture without its repeat; the tongue 1/3 and the copy at $K = 2$: most of the window is detail below the pixel, grey static at any number of samples"],
]
F2["selection"] = [{"picture": int(w[0]), "kind": w[1], "chosen": w[2], "not_chosen": w[3]} for w in WHY]
F2["selection_not_rendered"] = ["E4_radial_slits", "E4_inside_out", "E4_erased", "E5_sunburst"]
_ = table(["#", "Kind the plan asks for", "Chosen", "Also rendered (columns 2 to 4), and why not"], WHY)

# %% [markdown]
# Two things the choosing taught that Part 2 had not met.
#
# - **Relief is measured in pixels.** The shading uses the distance estimate in pixels of the picture, so a picture four times as wide needs four times the `height` to look the same: 3 at 960 pixels is 12 at 3840. The thumbnails above were rendered with the height scaled down.
# - **The count of a complex exponent** needs the correction of the first cell. The last panel of row 4 is the choice with the kernel's count: a second family of arcs crosses the cuts. Those arcs are edges of escape bands, not cuts, and they are gone in the first panel.
#
# Four candidates were not rendered at all: `E4_radial_slits`, `E4_inside_out`, `E4_erased` and `E5_sunburst`. They are branches carried from pixel to pixel, and section 4.7 says what a render of them would take.

# %% [markdown]
# ## 4.2 Silk
#
# $z \mapsto z^{5/2} + c$ in the c-plane, under the **lift**, with a colouring that is **even** in the angle.
#
# - **What is drawn.** The colour of an escaping pixel comes from the sheet index of $z_n$ at escape. An integer hash of the sheet index gives a value at each edge between two sheets, Perlin's fade blends the two edge values across the sheet, and a palette turns the result into a colour: the value noise of E8, read on the unrolled angle. The surface is lit from the distance estimate.
# - **Why even.** For a real exponent the orbit at $\bar c$ is the mirror image of the orbit at $c$, and its sheet index has the opposite sign. A colouring that lives on the cover therefore jumps on the whole negative real axis, the edge between two sheets of $\gamma = \log c$. The second panel of the first row above shows that line; in E9, 43 of its 66 cut edges on scene A lie on the axis. With `even: True` the colouring takes the absolute value of the angle and is the same on both sides: 12 cut edges, none on the axis.
# - **What the edges are.** Beyond $\lvert c\rvert = 2^{2/3} = 1.587$ the lift has no seam. The bands of colour out there are the sheets of $z$ at escape, and they are continuous in $c$. Inside that circle the seams of the lift show as hard edges in the texture: side codes find 10,839 seam edges in use in this window at 960 pixels, the outermost at $\lvert c\rvert = 1.475$. The two straight edges above and below the body, at $\operatorname{Re}c \approx -0.5$, are seams of level 3. They are the price of the default rule (section 3.1): no branch-consistent picture exists, and this is where the lift puts its seams.
# - **The body.** Black: trapped, 4.8 % of the window. Brown: winding, 1.7 %. Near the origin the two are divided by the rays $\arg c = \pm 120°$, the edge of the band $\lvert\Theta\rvert \le \pi/(p-1)$ of E3. The body of the lifted set ends at seams, not at a coast (E9).

# %%
# Picture 1: silk.
rec = gallery_render(0)
g = GALLERY[0]
pf = fields_once(g)
cls = np.asarray(pf["cls"])
grid = sl.view_grid(g["params"]["view"], [960, 600])
codes = sl.lift_side_codes(grid["gamma"], 2.5, 40, backend="exact", exact_p=Fraction(5, 2))
lh, lv = sl.first_crossing_level(codes)
n = np.asarray(pf["n"])
use_h = (lh > 0) & (lh < np.maximum(n[:, :-1], n[:, 1:])) & (n[:, :-1] > 0) & (n[:, 1:] > 0)      # a seam is in use below the escape level of a pixel beside it
use_v = (lv > 0) & (lv < np.maximum(n[:-1, :], n[1:, :])) & (n[:-1, :] > 0) & (n[1:, :] > 0)
cz = np.exp(grid["gamma"])
radius = np.concatenate([np.abs(cz[:, :-1])[use_h], np.abs(cz[:-1, :])[use_v]])
level = np.concatenate([lh[use_h], lv[use_v]])
j = int(np.argmin(np.abs(cz[:, 0].imag - 1.1)))
x3 = [float(cz[j, i].real) for i in np.flatnonzero(use_h[j] & (lh[j] == 3))]
facts = {"escaping": float((cls == sl.CLS_ESCAPED).mean()), "trapped": float((cls == sl.CLS_TRAPPED).mean()), "winding": float((cls == sl.CLS_WINDING).mean()),
         "winding_z_periodic": float((cls == sl.CLS_PERIODIC).mean()), "unresolved": int((cls == sl.CLS_UNRESOLVED).sum()),
         "seam_edges_in_use": int(level.size), "seam_edges_by_level": {str(m): int((level == m).sum()) for m in range(2, 7)},
         "largest_abs_c_of_a_seam": float(radius.max()), "largest_abs_c_level_3": float(radius[level == 3].max()), "bound": 2.0 ** (1.0 / 1.5),
         "level_3_seam_at_im_1_1": x3}
F2["facts"]["silk"] = facts
print("\nmeasured on this window at 960 x 600 px, one sample per pixel:")
print("  classes: escaping %s, trapped (black) %s, winding (brown) %s, winding with z periodic (teal) %s; unresolved pixels: %d"
      % (pc(facts["escaping"]), pc(facts["trapped"]), pc(facts["winding"]), pc(facts["winding_z_periodic"], 2), facts["unresolved"]))
print("  seam edges of the lift in use between escaping pixels (side codes, levels 2 to 40): %s; levels 2 to 6: %s"
      % (n0(facts["seam_edges_in_use"]), ", ".join(n0(facts["seam_edges_by_level"][str(m)]) for m in range(2, 7))))
print("  largest |c| of a seam: %.3f (level 3: %.3f); the bound 2^(1/(p-1)) is %.3f; the seam of level 3 crosses Im c = 1.1 at Re c = %s"
      % (facts["largest_abs_c_of_a_seam"], facts["largest_abs_c_level_3"], facts["bound"], ", ".join("%.3f" % x for x in x3)))
ce = E9["scene_A"]["cut_edges"]
print("from Part 2 (E9, scene A, cut edges of the picture under the lift): sheet colouring on the cover %d, of which %d on the negative real axis; made even %d, of which %d on the axis"
      % (ce["sheet | lift"]["cut_edges"], ce["sheet | lift"]["on_axis"], ce["sheet, even | lift"]["cut_edges"], ce["sheet, even | lift"]["on_axis"]))

# %% [markdown]
# ## 4.3 Nautilus
#
# $z \mapsto z^{\varphi} + c$ with the golden ratio as exponent, under the **lift**, in the **spiral view**, with stripes that are **even** in the angle.
#
# - **The view.** The spiral view of E6 wraps the strip $0.407 \le \lvert c\rvert < 2.014$ of the unrolled plane into a spiral. One turn inwards is 4.95 times smaller and 1.065 sheets higher, so the sheets of $\gamma = \log c$ lie one inside the other and the picture has no cut of $\log c$ anywhere. Sheets $-1$ and 0 fill 47 % and 50 % of the picture, sheets 1 to 3 the eye. The one edge that does not belong to the map is the edge of the spiral itself, the long smooth arc: there the right border of the strip meets its left border one sheet lower.
# - **Rule and colouring.** The lift. The stripes are the cosine of the angle of $z$ at escape, laid over the count, and the surface is lit from the distance estimate. Under even stripes the lift has no cut edge on scene A (E9). The seams of the lift show here where the ribs break, most plainly in the fans to the left of the body.
# - **The body.** Black is the trapped set, 1.7 % of the window. Brown and teal are winding. Teal marks the winding orbits whose $z_n$ has become periodic although the angle keeps growing: the Pisot class of E6, which an exponent such as $5/2$ does not have. It is 22 % of the winding pixels at the 200 levels of this picture and grows with the depth, to 39 % at 400 levels and 51 % at 800. On whole sheets in the c-plane E6 found 88 to 92 % at 400 levels.
# - **No two turns are alike.** $\varphi$ is irrational, and from level 3 on no shift of the sheets brings the picture back (E6). The coast returns on every turn; the decorations do not.

# %%
# Picture 2: nautilus.
rec = gallery_render(1)
g = GALLERY[1]
pf = fields_once(g)
cls = np.asarray(pf["cls"])
v = g["params"]["view"]
wind, teal = float((cls == sl.CLS_WINDING).mean()), float((cls == sl.CLS_PERIODIC).mean())
facts = {"escaping": float((cls == sl.CLS_ESCAPED).mean()), "trapped": float((cls == sl.CLS_TRAPPED).mean()), "winding": wind, "winding_z_periodic": teal,
         "teal_share_of_winding": teal / (wind + teal), "unresolved": int((cls == sl.CLS_UNRESOLVED).sum()),
         "strip_abs_c": [math.exp(v["x0"]), math.exp(v["x0"] + v["dx"])], "factor_per_turn": math.exp(v["dx"]), "sheets_per_turn": 1.0 + (v["dx"] / TWO_PI) ** 2}
facts["pixels_by_sheet"], facts["sheet_range"] = sheet_shares(v)
F2["facts"]["nautilus"] = facts
print("\nmeasured on this window at 960 x 600 px, one sample per pixel:")
print("  classes: escaping %s, trapped (black) %s, winding (brown) %s, winding with z periodic (teal) %s, which is %s of the winding pixels; unresolved pixels: %d"
      % (pc(facts["escaping"]), pc(facts["trapped"]), pc(wind), pc(teal), pc(facts["teal_share_of_winding"]), facts["unresolved"]))
print("  the strip is %.3f <= |c| < %.3f; a turn inwards is %.2f times smaller and %.3f sheets higher" % (facts["strip_abs_c"][0], facts["strip_abs_c"][1], facts["factor_per_turn"], facts["sheets_per_turn"]))
print("  sheets %.2f to %.2f; share of the pixels on sheet %s: %s"
      % (facts["sheet_range"][0], facts["sheet_range"][1], ", ".join(sorted(facts["pixels_by_sheet"], key=int)), ", ".join(pc(facts["pixels_by_sheet"][k], 2) for k in sorted(facts["pixels_by_sheet"], key=int))))
facts["teal_share_of_winding_by_depth"] = {}
for depth in (400, 800):                                                # the teal class grows with the depth: z converges slowly on a high sheet
    c2 = np.asarray(fields_once(dict(g, params=dict(g["params"], max_iter=depth)))["cls"])
    facts["teal_share_of_winding_by_depth"][str(depth)] = float((c2 == sl.CLS_PERIODIC).sum()) / float(((c2 == sl.CLS_PERIODIC) | (c2 == sl.CLS_WINDING)).sum())
print("  teal as a share of the winding pixels at 200 levels (this picture), 400 and 800: %s, %s, %s"
      % (pc(facts["teal_share_of_winding"]), pc(facts["teal_share_of_winding_by_depth"]["400"]), pc(facts["teal_share_of_winding_by_depth"]["800"])))
zc = [r for r in E6["z_convergence"] if r["p"] == "phi" and r["sheet"] > 0]
print("from Part 2 (E6, whole sheets %s of phi in the c-plane, 400 levels): winding pixels whose z is periodic %s to %s; under even stripes the lift has %d cut edges on scene A (E9)"
      % (", ".join(str(r["sheet"]) for r in zc), pc(min(r["periodic_winding"] for r in zc), 0), pc(max(r["periodic_winding"] for r in zc), 0), ce["stripes, even | lift"]["cut_edges"]))

# %% [markdown]
# ## 4.4 Tower
#
# Tetration, $z \mapsto c^z$ from $z_0 = 1$: the power tower $c^{c^{c^{\cdots}}}$. Three branches of it in one spiral. There is **no rule** to choose and no parity.
#
# - **Why nothing is chosen.** Written for $w = \log z$ the map is $w \mapsto \gamma\,e^{w}$ with $\gamma = \log c$: entire, with no logarithm in it. The sheet index of $z_n$ is an output and is never fed back (E7). The one choice is the strip of $\gamma$, which is the branch of $c^z$.
# - **The view.** The spiral view wraps the strip $-2.8 \le \operatorname{Re}\gamma < 2.2$. One turn inwards is 148 times smaller and 1.63 strips higher. The branch $-1$ fills 51 % of the picture and the principal branch 48 %. The eye of the spiral, 0.4 % of the pixels, is the branch $+1$; every further branch is there and too small to see. A c-plane picture of one branch has a cut on the negative real axis (third panel of row 3 above). Here the branches join without one, because that cut was an edge of the chart $c = e^{\gamma}$ and not of the map. The arcs that do cross the picture are the edge of the spiral, where the right border of the strip meets its left border.
# - **Colours.** Escaping pixels, 25.7 % of the window, by the smooth count: the fans in yellow, orange and brown. The others by the period of the cycle that the tower settles on, darker where the cycle attracts more strongly. Cream is period 1, the convergent tower. It exists on the principal branch only: the curve $\gamma = t\,e^{-t}$, $\lvert t\rvert = 1$, stays inside $\lvert\operatorname{Im}\gamma\rvert \le 2.107 < \pi$ (E7). Plum is period 2, blue 3, teal 4, green 5.
# - **Grey.** No cycle is found on 1.8 % of the picture in 1,500 levels with periods up to 256. With 600 levels and periods up to 64 it was 5.2 %. What is left lies along the borders of the components, where convergence is slow, and in the dust between them; it reads as an outline.
# - **Precision.** float64 throughout. No pixel needed a phase that float64 cannot give (0 flagged on 41 strips in E7).

# %%
# Picture 3: tower.
rec = gallery_render(2)
g = GALLERY[2]
pf = fields_once(g)
n, per = np.asarray(pf["n"]), np.asarray(pf["per"])
ne = n == 0
v = g["params"]["view"]
facts = {"escaping": float((n > 0).mean()), "no_cycle": float((ne & (per == 0)).mean()), "by_period": {str(q): float((ne & (per == q)).mean()) for q in range(1, 7)},
         "period_above_6": float((ne & (per > 6)).mean()), "period_above_64": float((ne & (per > 64)).mean()), "factor_per_turn": math.exp(v["dx"]),
         "sheets_per_turn": 1.0 + (v["dx"] / TWO_PI) ** 2, "strip_re_gamma": [v["x0"], v["x0"] + v["dx"]]}
facts["pixels_by_strip"], facts["strip_range"] = sheet_shares(v)
facts["no_cycle_by_search"] = []
for levels, periods in ((600, 64), (1500, 64)):                         # how the grey class shrinks with the search
    q = fields_once(dict(g, params=dict(g["params"], max_iter=levels, max_period=periods)))
    facts["no_cycle_by_search"].append({"max_iter": levels, "max_period": periods, "no_cycle": float(((np.asarray(q["n"]) == 0) & (np.asarray(q["per"]) == 0)).mean())})
facts["no_cycle_by_search"].append({"max_iter": g["params"]["max_iter"], "max_period": g["params"]["max_period"], "no_cycle": facts["no_cycle"]})
F2["facts"]["tower"] = facts
print("\nmeasured on this window at 960 x 600 px, one sample per pixel:")
print("  escaping %s; a cycle of period 1 to 6: %s; of a higher period %s (above 64: %s); no cycle found (grey) %s"
      % (pc(facts["escaping"]), ", ".join(pc(facts["by_period"][str(q)]) for q in range(1, 7)), pc(facts["period_above_6"]), pc(facts["period_above_64"], 2), pc(facts["no_cycle"], 2)))
print("  no cycle found with %s: %s" % (", ".join("%d levels and periods up to %d" % (x["max_iter"], x["max_period"]) for x in facts["no_cycle_by_search"]),
                                         ", ".join(pc(x["no_cycle"], 2) for x in facts["no_cycle_by_search"])))
print("  the strip is %.1f <= Re gamma < %.1f; a turn inwards is %.0f times smaller and %.2f strips higher" % (v["x0"], v["x0"] + v["dx"], facts["factor_per_turn"], facts["sheets_per_turn"]))
print("  strips %.2f to %.2f; share of the pixels on strip (branch) %s: %s"
      % (facts["strip_range"][0], facts["strip_range"][1], ", ".join(sorted(facts["pixels_by_strip"], key=int)), ", ".join(pc(facts["pixels_by_strip"][k], 2) for k in sorted(facts["pixels_by_strip"], key=int))))
st = E7["shell_thron"]
print("from Part 2 (E7): pixels of period 1 on the strips -2 to 2: %s; the curve gamma = t exp(-t), |t| = 1, reaches |Im gamma| = %.4f, below pi; pixels flagged for precision on 41 strips: %d"
      % (", ".join(n0(x) for x in st["period_1_pixels_by_strip"]), st["max_im_gamma_of_the_curve"], E7["precision"]["flagged"]))

# %% [markdown]
# ## 4.5 Scales
#
# $z \mapsto z^{2+i} + c$, a complex exponent, under the **principal rule**, coloured by the count, which is **even** in the angle. A zoom below the origin.
#
# - **Why this pair, and why it does not hide anything here.** For a real exponent the principal rule with an even colouring is the way to draw the classic set. Its cuts are mirrors, $z^- = \overline{z^+} + 2i\operatorname{Im}c$, and an even colouring does not see a mirror: 168 cut edges under the count on scene A for $5/2$ (E9). A complex exponent has no such symmetry, because the mirror image of the orbit belongs to $\bar p$ and not to $p$. Nothing hides its cuts: 6,678 cut edges of the count on the whole set (E7). This picture shows them.
# - **What the edges are.** Every arc is a cut, a curve on which some $z_m$ is a negative real number. Where the power is the larger term, $z_m$ is close to $c^{\,q}$ with $q = p^{m-1}$, and its cut follows $\operatorname{Im}(q\operatorname{Log}c) = \pi \bmod 2\pi$: a logarithmic spiral about the origin with the slope $d\arg c/d\ln\lvert c\rvert = -\operatorname{Im}q/\operatorname{Re}q$. That is $-\tfrac43$ at level 3 and $-\tfrac{11}{2}$ at level 4; a fit to the cut edges of this window gives $-1.46$ and $-5.58$, so the law holds here roughly and not exactly. For a real exponent the same curves are straight rays.
# - **The slab.** The straight edge at the top is the negative real axis, the cut of $\operatorname{Log}c$. Since $\lvert c^{p}\rvert = \lvert c\rvert^{\operatorname{Re}p}\,e^{-\operatorname{Im}p\,\arg c}$, the two sides of that axis differ by the factor $e^{2\pi\operatorname{Im}p} = 535$ in the size of $c^p$. Above it the power is small, and 24 % of the pixels escape. Below it the power is large, and 93 % do.
# - **The count.** The kernel's count would add a step at the edge of every escape band (last panel of row 4 above). The picture is rendered with `principal_count` through the hook `fields=` of `sl.render`. The surface is lit from the distance estimate.

# %%
# Picture 4: scales.
rec = gallery_render(3)
g = GALLERY[3]
pf = fields_once(g)
n = np.asarray(pf["n"])
grid = sl.view_grid(g["params"]["view"], [960, 600])
cz = grid["zeta"]
up = cz.imag > 0
pv = complex(sl.exponent(g["params"]["p"])[0])
facts = {"escaping": float((n > 0).mean()), "escaping_above_the_axis": float((n[up] > 0).mean()), "escaping_below_the_axis": float((n[~up] > 0).mean()),
         "factor_across_the_axis": math.exp(TWO_PI * pv.imag), "slope_predicted": -pv.imag / pv.real, "unresolved": int((np.asarray(pf["cls"]) == sl.CLS_UNRESOLVED).sum())}
codes = sl.principal_side_codes(cz, pv, 12)                             # on which side of the negative real axis z_1 .. z_12 lie
lh, lv = sl.first_crossing_level(codes)
facts["cut_edges_by_level"], facts["cut_slope"] = {}, {}
for m in (1, 2, 3, 4):
    q = pv ** (m - 1)                                                   # far from the set z_m is close to c^q: its cut is Im(q Log c) = pi mod 2 pi
    mid = []
    for lvl, a, b, na, nb in ((lh, cz[:, :-1], cz[:, 1:], n[:, :-1], n[:, 1:]), (lv, cz[:-1, :], cz[1:, :], n[:-1, :], n[1:, :])):
        use = (lvl == m) & (na > 0) & (nb > 0) & (np.maximum(na, nb) > m)
        mid.append(0.5 * (a[use] + b[use]))
    mid = np.concatenate(mid)
    facts["cut_edges_by_level"][str(m)] = int(mid.size)
    far = np.abs(np.exp(q * np.log(mid))) > 5.0 * np.abs(mid)           # where the power is the larger term of z_m
    if m > 2 and far.sum() > 50:
        u, v = np.log(np.abs(mid[far])), np.angle(mid[far])
        turn = np.round(((q.imag * u + q.real * v) / math.pi - 1.0) / 2.0)
        facts["cut_slope"][str(m)] = {"edges": int(far.sum()), "fitted": float(np.polyfit(u, v - math.pi * (1.0 + 2.0 * turn) / q.real, 1)[0]), "predicted": -q.imag / q.real}
F2["facts"]["scales"] = facts
print("\nmeasured on this window at 960 x 600 px, one sample per pixel:")
print("  escaping %s of the window: %s of the pixels above the real axis and %s of those below it; unresolved pixels: %d"
      % (pc(facts["escaping"]), pc(facts["escaping_above_the_axis"]), pc(facts["escaping_below_the_axis"]), facts["unresolved"]))
print("  |c^p| = |c|^(Re p) exp(-Im p arg c): the two sides of the negative real axis differ by the factor exp(2 pi Im p) = %.0f" % facts["factor_across_the_axis"])
print("  cut edges in use between escaping pixels, by the level m of the z_m that crosses the negative real axis, m = 1 to 4: %s"
      % ", ".join(n0(facts["cut_edges_by_level"][str(m)]) for m in (1, 2, 3, 4)))
print("  slope d arg c / d ln|c| of the cuts where the power is the larger term, fitted (predicted -Im p^(m-1) / Re p^(m-1)): %s"
      % "; ".join("level %s: %.2f (%.2f) on %s edges" % (m, x["fitted"], x["predicted"], n0(x["edges"])) for m, x in sorted(facts["cut_slope"].items())))
cx = E7["complex"]["2+i"]
print("from Part 2: cut edges of the count on the c-plane of width 4 under the principal rule: %s for 2 + i (E7), %d for 5/2 (E9, scene A)"
      % (n0(cx["cut_edges"]["principal"]), ce["count | principal"]["cut_edges"]))

# %% [markdown]
# ## 4.6 Necklace
#
# The circle map $z \mapsto z + \Omega - \frac{K}{2\pi}\sin 2\pi z$ at $K = 1$ over complex $\Omega$, two periods wide. **No rule**: the map is entire.
#
# - **Why it is here.** It holds the noise thread of the chat (screenshots 0.2 and 0.3) in one family. At $K = 0$ the map is the rotation $z \mapsto z + \Omega$, whose orbit is Roberts' sequence $\operatorname{fract}(n\Omega)$. One step at $K = 2\pi\cdot 43758.5453$, about 274,943, is the shader hash $\operatorname{fract}(43758.5453\,\sin x)$ (E8). $K = 1$ is the largest $K$ at which the map of the real line is still one-to-one.
# - **What is drawn.** For each $\Omega$, the orbit of a critical point. Like the exponential, the map commutes with a shift, here $z \mapsto z + 1$. The integer part of $\operatorname{Re}z$ is counted and never used, so there is no branch and no horizon (0 pixels flagged in E8). The picture has the period 1 in $\operatorname{Re}\Omega$ exactly, and two periods are shown to let it be seen.
# - **Reading it.** Cream: a fixed point of the map on the cylinder, the tongue 0/1. On the real axis it is $\lvert\Omega - m\rvert < K/2\pi = 0.159$ for every integer $m$, and it holds 23.4 % of the picture. Plum, in the centre: period 2, the tongue 1/2. Between them, strung on the real axis, lie the tongues of the other rotation numbers in the colours of their periods. The real axis of this picture is one line of the classical diagram of Arnold tongues; off the axis each tongue turns out to be a pair of discs joined on it.
# - **The fans.** An orbit that leaves goes to the upper or to the lower end of the cylinder, 34.8 % of the picture each. Orange and brown: the upper end. Blue and white: the lower end. The two interleave petal by petal in both halves of the picture.
# - **Grey.** No cycle found on 0.66 % of the picture: the dust between the fans.

# %%
# Picture 5: necklace.
rec = gallery_render(4)
g = GALLERY[4]
pf = fields_once(g)
n, per, end = np.asarray(pf["n"]), np.asarray(pf["per"]), np.asarray(pf["end"])
ne = n == 0
K = g["params"]["K"]
facts = {"escaping_up": float(((n > 0) & (end > 0)).mean()), "escaping_down": float(((n > 0) & (end <= 0)).mean()), "no_cycle": float((ne & (per == 0)).mean()),
         "by_period": {str(q): float((ne & (per == q)).mean()) for q in range(1, 7)}, "period_above_6": float((ne & (per > 6)).mean()),
         "half_width_tongue_0_1": K / TWO_PI, "width_tongue_1_2_first_order": K * K / (4.0 * math.pi)}
F2["facts"]["necklace"] = facts
print("\nmeasured on this window at 960 x 600 px, one sample per pixel:")
print("  escaping to the upper end %s, to the lower end %s; a cycle of period 1 to 6: %s; of a higher period %s; no cycle found (grey) %s"
      % (pc(facts["escaping_up"]), pc(facts["escaping_down"]), ", ".join(pc(facts["by_period"][str(q)], 2) for q in range(1, 7)), pc(facts["period_above_6"], 2), pc(facts["no_cycle"], 2)))
print("  on the real axis the region of period 1 is |Omega - m| < K / 2 pi = %.4f for every integer m" % facts["half_width_tongue_0_1"])
ny = n.shape[0]
facts["upper_end_share_in_the_upper_half"] = float(((n > 0) & (end > 0))[ny // 2:].mean())
facts["upper_end_share_in_the_lower_half"] = float(((n > 0) & (end > 0))[:ny // 2].mean())
print("  orbits that escape to the upper end (palette ember: orange and brown) are %s of the upper half of the picture and %s of the lower half"
      % (pc(facts["upper_end_share_in_the_upper_half"]), pc(facts["upper_end_share_in_the_lower_half"])))
row = [r for r in E8["circle_complex"]["rows"] if r["K"] == 1.0][0]
print("from Part 2 (E8, K = 1, one period at 700 px): pixels flagged for precision %d; the period is the same at Omega + 1 on %s of the pixels; no cycle found on %s"
      % (row["flagged"], pc(row["omega_plus_1_period_equal"], 4), pc(row["no_cycle"], 2)))

# %% [markdown]
# ## 4.7 The files
#
# The last cell lists the five files and writes `results/F2.json`: for each picture its complete parameters, the size and the SHA-256 of the file, and the numbers printed under it.

# %%
# The five files, and the results file of this part.
order = [g["name"] for g in GALLERY]
F2["gallery"].sort(key=lambda x: order.index(x["name"]))
assert [x["name"] for x in F2["gallery"]] == order, "run the five picture cells first"
_ = table(["#", "Picture", "File", "Map and rule", "View", "Colouring", "Samples", "Seconds", "MB", "SHA-256 (first 16)"],
          [[k + 1, x["title"], "`%s`" % x["file"],
            {"silk": "$z^{5/2}+c$, lift", "nautilus": "$z^{\\varphi}+c$, lift", "tower": "$c^z$, no rule", "scales": "$z^{2+i}+c$, principal", "necklace": "circle map, $K = 1$, no rule"}[x["name"]],
            {"silk": "c-plane", "nautilus": "spiral", "tower": "spiral", "scales": "c-plane, a zoom", "necklace": "$\\Omega$-plane, two periods"}[x["name"]],
            {"silk": "sheet index, even", "nautilus": "stripes, even", "tower": "period of the cycle", "scales": "count (even)", "necklace": "period of the cycle"}[x["name"]],
            x["params"]["samples"], "%.0f" % x["seconds"], "%.1f" % (x["bytes"] / 1e6), "`%s`" % x["sha256"][:16]] for k, x in enumerate(F2["gallery"])])
F2["seconds_total"] = float(sum(x["seconds"] for x in F2["gallery"]))
F2["bytes_total"] = int(sum(x["bytes"] for x in F2["gallery"]))
files = sorted(p.name for p in RENDERS.glob("*.png"))
assert files == [x["file"].split("/")[1] for x in F2["gallery"]], files
sl.save_result("F2", F2)
print("five renders of %d x %d px in %.0f s, %.1f MB together; renders/ holds %d PNG files; wrote results/F2.json and %d thumbnails in results/fig"
      % (FULL[0], FULL[1], F2["seconds_total"], F2["bytes_total"] / 1e6, len(files), len(F2["gallery"])))

# %% [markdown]
# **What the gallery leaves out.**
#
# - **Propagated branches.** `E4_radial_slits`, `E4_inside_out`, `E4_erased` and `E5_sunburst` are branches carried from pixel to pixel. `sl.render` takes such a branch through the hook `fields=`: marched at about a quarter of the width, then continued to the fine grid with `sl.refine_branch`. That was not done at gallery size. Entries E4 and E5 show them at 600 pixels.
# - **The other pointwise rules.** The z form from a reference inside a zoom and the c-anchored rule in its own parameter $\lambda$ are in the montage of section 3.5.
# - **The rest of the pool.** All 28 candidates stay in `results/gallery_candidates.json`.
#
# **To make the pictures again.** `tools/nb.py run F2` renders the five files anew. A render is a function of its parameters, with no random number in it: on this machine a second run writes the same bytes, and the SHA-256 of each file is in the table above. For another size change `size` and scale `height` with the width.
#
# **The notebook ends here.** Part 0 was the chat, Part 1 the theory it suggested, Part 2 nine experiments, Part 3 the answer. The five pictures are that answer once more. *Silk* is the default: the sheet index kept exact, and the seams where the lift puts them. *Nautilus* is many sheets at once, none like another. *Tower* is the map the chat began with, which needs no fix. *Scales* is a case that nothing fixes. *Necklace* is the same integer in the family of the hash and the rotation, counted and never used.
