#!/usr/bin/env python3
"""The raster figures of the paper, computed through ../jupyter-notebook/sheetlib.py (imported, never modified).

Run by `./build.sh --figures` with paper/.venv; writes paper/figures/*.jpg and manifest.json.
Nothing outside paper/ is written: sl.render is called with cache=False, no sheetlib function
that saves is used, and build.sh points NUMBA_CACHE_DIR, PYTHONPYCACHEPREFIX and MPLCONFIGDIR
into paper/.cache.

    python scripts/make_figures.py            all figures
    python scripts/make_figures.py sheets     the figures whose name contains "sheets"
"""
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent          # paper/
ROOT = HERE.parent                                     # the repository
NOTEBOOK = ROOT / "jupyter-notebook"                   # the notebook project: sheetlib.py, results/, renders/
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)
for var, sub in (("NUMBA_CACHE_DIR", "numba"), ("MPLCONFIGDIR", "mpl"), ("PYTHONPYCACHEPREFIX", "pyc")):
    os.environ.setdefault(var, str(HERE / ".cache" / sub))
os.environ.setdefault("MPLBACKEND", "Agg")
sys.pycache_prefix = os.environ["PYTHONPYCACHEPREFIX"]
sys.path.insert(0, str(NOTEBOOK))

import matplotlib                                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
import numpy as np                                     # noqa: E402
from PIL import Image                                  # noqa: E402
from scipy import ndimage                              # noqa: E402

import sheetlib as sl                                  # noqa: E402

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "image.origin": "lower"})

P52 = 2.5
PHI = sl.PHI
LEVEL_COLOURS = {2: (1.0, 0.15, 0.15), 3: (1.0, 0.85, 0.1), 4: (0.2, 1.0, 0.3), 5: (1.0, 0.3, 1.0),
                 6: (0.3, 0.9, 1.0), 7: (1.0, 1.0, 1.0)}
BROWN = (0.35, 0.18, 0.05)
MANIFEST = {}


def sets():
    data = json.loads((NOTEBOOK / "results" / "E2_centres.json").read_text())
    return {s["id"]: {int(k): np.array([complex(a, b) for a, b in v]) for k, v in s["centres"].items()} for s in data["sets"]}


def save(fig, name, note, dpi=230):
    path = FIG / (name + ".jpg")
    fig.savefig(path, dpi=dpi, pil_kwargs={"quality": 92, "optimize": True}, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    record(path, note)


def record(path, note):
    MANIFEST[path.name] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size, "what": note}
    print("  wrote %-28s %7.0f kB" % (path.name, path.stat().st_size / 1024))


def letter(ax, text, colour="white"):
    ax.text(0.03, 0.96, text, transform=ax.transAxes, ha="left", va="top", fontsize=8, color=colour,
            bbox={"boxstyle": "round,pad=0.15", "fc": (0, 0, 0, 0.45) if colour == "white" else (1, 1, 1, 0.6), "ec": "none"})


def render(params, **more):
    prm = dict(params)
    prm.update(more)
    return sl.render(prm, cache=False)["image"]


# ---------------------------------------------------------------- principal rule: loci and centres
def fig_principal_loci():
    cen = sets()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.45))
    for ax, p, centres, tag in ((axes[0], P52, cen["A_principal"], r"$p=5/2$"), (axes[1], PHI, cen["phi_principal"], r"$p=\varphi$")):
        c, extent = sl.grid_c(0j, 4.0, 900)
        mu, n = sl.principal_escape(c, p, 200)
        rgb = sl.palette(mu, period=12)
        lvl_h, lvl_v = sl.first_crossing_level(sl.principal_side_codes(c, p, 5))
        alive = np.where(n == 0, 10 ** 6, n)
        lvl_h = np.where(lvl_h < np.minimum(alive[:, :-1], alive[:, 1:]), lvl_h, 0)
        lvl_v = np.where(lvl_v < np.minimum(alive[:-1, :], alive[1:, :]), lvl_v, 0)
        for level in (5, 4, 3, 2):
            mask = ndimage.binary_dilation(sl.edge_pixels(lvl_h == level, lvl_v == level))
            rgb[mask] = LEVEL_COLOURS[level]
        ax.imshow(rgb, extent=extent, interpolation="lanczos")
        for level in (5, 4, 3, 2):
            cs = centres.get(level, np.zeros(0, dtype=complex))
            if cs.size:
                ax.plot(cs.real, cs.imag, "o", ms=7.5 - level, mfc=LEVEL_COLOURS[level], mec="k", mew=0.5, ls="none")
        ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
        ax.set_xlabel(r"$\mathrm{Re}\,c$")
        letter(ax, tag)
    axes[0].set_ylabel(r"$\mathrm{Im}\,c$")
    fig.tight_layout(w_pad=0.6)
    save(fig, "fig-principal-loci", "principal rule, p = 5/2 and phi: loci z_n in R^- of levels 2..5, centres up to level 5")


# ---------------------------------------------------------------- one seam tree of the lift
def fig_seam_tree():
    cen = sets()["A_lift"]
    g, extent = sl.grid_gamma((-0.75, 0.55), (1.35, 3.05), 700)
    r = sl.lifted_escape(g, P52, 200, backend="exact", n_codes=30)
    lvl_h, lvl_v = sl.first_crossing_level(r["codes"])
    seam = np.zeros(g.shape, dtype=np.int32)
    for level in range(29, 1, -1):
        seam[sl.edge_pixels(lvl_h == level, lvl_v == level)] = level
    base = sl.palette(r["mu"])
    base[sl.lift_classify(r) == 2] = BROWN
    over = 0.4 * base
    for level in range(2, 7):
        over[seam == level] = LEVEL_COLOURS[level]
    over[seam >= 7] = (1.0, 1.0, 1.0)
    w4, _ = sl.lift_orbit_np(g, P52, 4)
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.3))
    axes[0].imshow(base, extent=extent, interpolation="nearest")
    axes[1].imshow(over, extent=extent, interpolation="nearest")
    for level in range(7, 1, -1):
        cs = cen[level]
        axes[1].plot(cs.real, cs.imag, "o", ms=7.0 - 0.7 * level, mfc=LEVEL_COLOURS[level], mec="k", mew=0.4, ls="none")
    axes[2].imshow(sl.phase_rgb(w4[3].real, w4[3].imag), extent=extent, interpolation="nearest")
    for ax in axes:
        ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
        ax.set_xticks([-0.5, 0.0, 0.5])
        ax.set_xlabel(r"$\mathrm{Re}\,\gamma$")
    axes[0].set_ylabel(r"$\mathrm{Im}\,\gamma$")
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.tight_layout(w_pad=0.4)
    save(fig, "fig-seam-tree", "scene W under the lift: count; seams by level with the centres of the lift; phase of z_4")


# ---------------------------------------------------------------- three pointwise rules on scene A
def fig_three_rules():
    c, extent = sl.scene_grid("A", 600)
    g = np.log(c)
    mu_p, _ = sl.principal_escape(c, P52, 200)
    lift = sl.lifted_escape(g, P52, 200, backend="exact", n_codes=30)
    canc = sl.lifted_escape(g, P52, 200, anchor="c", full=True)
    cls = sl.lift_classify(lift)
    pic_lift = sl.palette(lift["mu"])
    pic_lift[cls == 2] = BROWN
    classes = np.zeros(c.shape + (3,))
    classes[cls == 1] = (0.16, 0.30, 0.52)
    classes[cls == 2] = BROWN
    lvl_h, lvl_v = sl.first_crossing_level(lift["codes"])
    for level in (5, 4, 3, 2):
        classes[ndimage.binary_dilation(sl.edge_pixels(lvl_h == level, lvl_v == level))] = LEVEL_COLOURS[level]
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.05))
    for ax, img, tag in ((axes[0], sl.palette(mu_p), "principal"), (axes[1], pic_lift, "lift"),
                         (axes[2], sl.palette(canc["mu"]), r"$c$-anchored"), (axes[3], classes, "classes, seams")):
        ax.imshow(img, extent=extent, interpolation="lanczos" if tag != "classes, seams" else "nearest")
        ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_yticks([-2, -1, 0, 1, 2])
        ax.set_xlabel(r"$\mathrm{Re}\,c$", labelpad=1)
        letter(ax, tag)
    th = np.linspace(0.0, 2.0 * np.pi, 400)
    R = 2.0 ** (1.0 / 1.5)
    for ax in (axes[1], axes[3]):
        ax.plot(R * np.cos(th), R * np.sin(th), "--", color="white", lw=0.6)
    axes[0].set_ylabel(r"$\mathrm{Im}\,c$", labelpad=1)
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.tight_layout(w_pad=0.3)
    save(fig, "fig-three-rules", "scene A: principal, lift (exact index), c-anchored; classes and seams 2..5 of the lift; circle |c| = 2^(2/3)")


# ---------------------------------------------------------------- four branches on scene W
def fig_propagated():
    nx = 600
    ny = 785 * nx // 600
    G, extent = sl.grid_gamma((-0.75, 0.55), (1.35, 3.05), nx, ny)
    levels, full = 28, 1 << 14
    lift = sl.lifted_escape(G, P52, 200, backend="exact")
    cls = sl.lift_classify(lift)
    right = np.arange(ny) * nx + nx - 1
    seed_in = int(np.argmax(ndimage.distance_transform_edt(cls == 0)))

    def picture(res):
        img = sl.palette(res["mu"])
        b = res["b"]
        img[(res["n"] == 0) & (np.abs(b) > 1e-6)] = BROWN          # winding, read from B (a continued branch)
        return img

    t0 = time.time()
    tree = sl.tree_sweep(G.shape, "left")
    rows = sl.march_branch(G, P52, levels, tree[0], tree[1], budget=full)
    tree = sl.tree_bfs(G.shape, [seed_in])
    inside = sl.march_branch(G, P52, levels, tree[0], tree[1], budget=full)
    flood = sl.march_flood(G, P52, levels, right, key="-de", budget=full)
    print("  three propagations of %d x %d px in %.0f s" % (nx, ny, time.time() - t0))
    pics = [("lift", picture(lift))]
    for tag, m in (("rays from infinity", rows), ("from inside", inside), ("fast marching", flood)):
        pics.append((tag, picture(sl.branch_escape(m["gamma"], P52, m["itin"], 200))))
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.6))
    for ax, (tag, img) in zip(axes, pics):
        ax.imshow(img, extent=extent, interpolation="lanczos")
        ax.set_xlabel(r"$\mathrm{Re}\,\gamma$", labelpad=1)
        ax.set_xticks([-0.5, 0.0, 0.5])
        letter(ax, tag)
    g_in = G.flat[seed_in]
    axes[2].plot([g_in.real], [g_in.imag], marker="*", ms=7, mfc="yellow", mec="k", mew=0.4)
    axes[0].set_ylabel(r"$\mathrm{Im}\,\gamma$", labelpad=1)
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.tight_layout(w_pad=0.3)
    save(fig, "fig-propagated", "scene W: lift; rows from infinity; inside-out breadth first; fast marching (key -de); 28 levels continued")


# ---------------------------------------------------------------- reference forms on scene W
def fig_reference():
    view = {"kind": "gamma", "re": [-0.75, 0.55], "im": [1.35, 3.05]}
    ext, trap = [0.50125, 2.1978343949044588], [-0.699, 1.501]
    common = {"p": "5/2", "view": view, "size": [600, 785], "samples": 1, "max_iter": 200, "colour": {"base": "count"}}
    panels = (("principal", dict(common, rule="principal"), None),
              (r"$z$-form, bounded ref.", dict(common, rule="zform", ref={"gamma": trap, "orbit": "lift"}), trap),
              (r"$z$-form, escaping ref.", dict(common, rule="zform", ref={"gamma": ext, "orbit": "lift"}), ext),
              ("log-form, escaping ref.", dict(common, rule="logform", ref={"gamma": ext, "orbit": "lift"}), ext))
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.6))
    for ax, (tag, prm, ref) in zip(axes, panels):
        ax.imshow(render(prm), extent=(-0.75, 0.55, 1.35, 3.05), interpolation="lanczos")
        if ref:
            ax.plot([ref[0]], [ref[1]], marker="*", ms=8, mfc="yellow", mec="k", mew=0.5)
        ax.set_xlabel(r"$\mathrm{Re}\,\gamma$", labelpad=1)
        ax.set_xticks([-0.5, 0.0, 0.5])
        letter(ax, tag)
    axes[0].set_ylabel(r"$\mathrm{Im}\,\gamma$", labelpad=1)
    for ax in axes[1:]:
        ax.set_yticklabels([])
    fig.tight_layout(w_pad=0.3)
    save(fig, "fig-reference", "scene W: principal rule; z-form from a trapped reference; z-form and log-form from an exterior reference")


# ---------------------------------------------------------------- the first sheets of 5/2 and of phi
def fig_sheets():
    fig = plt.figure(figsize=(7.0, 5.05))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.62], hspace=0.12, wspace=0.05)
    for row, p, name in ((0, "5/2", r"$5/2$"), (1, "phi", r"$\varphi$")):
        for k in range(4):
            ax = fig.add_subplot(gs[row, k])
            img = render({"p": p, "rule": "lift", "view": {"kind": "c", "center": [0.0, 0.0], "width": 2.6, "sheet": k},
                          "size": [420, 420], "samples": 5, "max_iter": 400, "colour": {"base": "count", "phase": 0.3}})
            ax.imshow(img, extent=(-1.3, 1.3, -1.3, 1.3), interpolation="lanczos")
            ax.set_xticks([]); ax.set_yticks([])
            letter(ax, "%s, sheet %d" % (name, k))
    ax = fig.add_subplot(gs[2, :])
    strip = render({"p": "phi", "rule": "lift", "view": {"kind": "sheets", "re": [-2.5, 1.5], "sheets": [0, 3]},
                    "size": [264, 416], "samples": 5, "max_iter": 200, "colour": {"base": "count", "phase": 0.3}})
    ax.imshow(np.transpose(strip, (1, 0, 2)), extent=(-math.pi, 7.0 * math.pi, -2.5, 1.5), interpolation="lanczos", aspect="equal")
    ax.set_xticks([2.0 * math.pi * k for k in range(4)])
    ax.set_xticklabels(["0", r"$2\pi$", r"$4\pi$", r"$6\pi$"])
    ax.set_xlabel(r"$\mathrm{Im}\,\gamma$", labelpad=1); ax.set_ylabel(r"$\mathrm{Re}\,\gamma$", labelpad=1)
    letter(ax, r"$\varphi$, sheets 0 to 3 unrolled")
    save(fig, "fig-sheets", "lift: sheets 0..3 of 5/2 and of phi as c-plane pictures (width 2.6, 400 levels); phi unrolled over sheets 0..3")


# ---------------------------------------------------------------- tetration in three charts
def fig_tetration():
    fig = plt.figure(figsize=(7.0, 5.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.63, 1.0], hspace=0.16, wspace=0.24)
    common = {"map": "tetration", "max_iter": 600, "tol": 1e-6, "samples": 5}
    ax = fig.add_subplot(gs[0, :])
    strips = render(dict(common, view={"kind": "sheets", "re": [-5.5, 4.5], "sheets": [-2, 2]}, size=[330, 207]))
    ax.imshow(np.transpose(strips, (1, 0, 2)), extent=(-5.0 * math.pi, 5.0 * math.pi, -5.5, 4.5), interpolation="lanczos", aspect="equal")
    ax.set_xticks([2.0 * math.pi * k for k in range(-2, 3)])
    ax.set_xticklabels([r"$-4\pi$", r"$-2\pi$", "0", r"$2\pi$", r"$4\pi$"])
    for k in (-2, -1, 0, 1):
        ax.axvline((2 * k + 1) * math.pi, color="white", lw=0.4, ls=":")
    ax.set_xlabel(r"$\mathrm{Im}\,\gamma$", labelpad=1); ax.set_ylabel(r"$\mathrm{Re}\,\gamma$", labelpad=1)
    letter(ax, r"$\gamma=\log c$, strips $k=-2,\dots,2$")
    ax = fig.add_subplot(gs[1, 0])
    re, im = (-3.0, -3.0 + 2.0 * math.pi), (-math.pi, math.pi)
    kap = render(dict(common, view={"kind": "kappa", "re": list(re), "im": list(im)}, size=[640, 640]))
    ax.imshow(kap, extent=re + im, interpolation="lanczos")
    x = np.linspace(re[0], re[1], 500); y = np.linspace(im[0], im[1], 500)
    X, Y = np.meshgrid(x, y)
    ax.contour(X, Y, np.exp(X) * np.sin(Y), levels=[(2 * k + 1) * math.pi for k in range(-4, 4)], colors="white", linewidths=0.5, linestyles="solid")
    ax.set_xlabel(r"$\mathrm{Re}\,\kappa$", labelpad=1); ax.set_ylabel(r"$\mathrm{Im}\,\kappa$", labelpad=1)
    letter(ax, r"$\kappa=\log\gamma$")
    ax = fig.add_subplot(gs[1, 1])
    cpl = render(dict(common, view={"kind": "c", "center": [0.0, 0.0], "width": 8.0}, size=[640, 640]))
    ax.imshow(cpl, extent=(-4, 4, -4, 4), interpolation="lanczos")
    ax.set_xlabel(r"$\mathrm{Re}\,c$", labelpad=1); ax.set_ylabel(r"$\mathrm{Im}\,c$", labelpad=1)
    letter(ax, r"$c=\mathrm{e}^{\gamma}$, principal branch")
    save(fig, "fig-tetration", "tetration: strips -2..2 of gamma; the chart kappa with Im e^kappa = (2k+1) pi; the c-plane of scene D; 600 levels")


# ---------------------------------------------------------------- the five renders, reduced
def fig_gallery():
    names = ("01_silk", "02_nautilus", "03_tower", "04_scales", "05_necklace")
    for i, name in enumerate(names, 1):
        src = NOTEBOOK / "renders" / (name + ".png")
        im = Image.open(src).convert("RGB")
        im = im.resize((1600, round(im.height * 1600 / im.width)), Image.LANCZOS)
        out = FIG / ("gallery-%d-%s.jpg" % (i, name.split("_", 1)[1]))
        im.save(out, "JPEG", quality=90, optimize=True)
        record(out, "jupyter-notebook/renders/%s.png reduced to 1600 px, sha256 of the source %s" % (name, hashlib.sha256(src.read_bytes()).hexdigest()))


FIGURES = {"principal-loci": fig_principal_loci, "seam-tree": fig_seam_tree, "three-rules": fig_three_rules,
           "propagated": fig_propagated, "reference": fig_reference, "sheets": fig_sheets, "tetration": fig_tetration, "gallery": fig_gallery}

if __name__ == "__main__":
    want = sys.argv[1:]
    todo = [k for k in FIGURES if not want or any(w in k for w in want)]
    t0 = time.time()
    for k in todo:
        t1 = time.time()
        print("make_figures.py: %s" % k)
        FIGURES[k]()
        print("  %.0f s" % (time.time() - t1))
    man = FIG / "manifest.json"
    old = json.loads(man.read_text()) if man.exists() else {}
    old.update(MANIFEST)
    man.write_text(json.dumps(dict(sorted(old.items())), indent=1) + "\n")
    print("make_figures.py: %d figure(s) in %.0f s; manifest: figures/manifest.json" % (len(todo), time.time() - t0))
