"""sheetlib - shared kernels and helpers for the sheet-dynamics notebook.

Conventions (every session relies on these)
-------------------------------------------
* Image arrays are (ny, nx). Row 0 is the BOTTOM of the picture: display with
  origin='lower' (``show`` does this).
* Samples sit at pixel centres. ``extent`` is (xmin, xmax, ymin, ymax) of the
  outer pixel edges, ready for matplotlib.
* The iteration index n is that of z_n, with z_1 = c (lifted: w_1 = gamma).
* Escape when rho_n = ln|z_n| > ESCAPE_RHO (|z| > 1e20).
  Smooth count mu = n - ln(rho_n / ESCAPE_RHO) / ln|p|.
* A pixel that does not escape within max_iter has mu = NaN and n = 0.
* The pixel c = 0 is interior by definition.

Rules
-----
* Python 3.9 syntax only.
* Append-only for anything a finished notebook entry uses: changed behaviour
  goes into a new function.
* Every public function has a test in tests/.
"""
import cmath
import inspect
import json
import math
import os
import textwrap
from pathlib import Path

import numpy as np
from numba import njit, prange

# --------------------------------------------------------------------------
# constants and paths
# --------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIG = RESULTS / "fig"

PHI = (1.0 + math.sqrt(5.0)) / 2.0        # golden ratio, root of x^2 = x + 1
PLASTIC = 1.3247179572447460              # plastic number, root of x^3 = x + 1
ESCAPE_RHO = 46.0                         # escape when ln|z| exceeds this
TWO_PI = 2.0 * math.pi

# Benchmark scenes. Empty until session E1 freezes them (plan section 7.1).
SCENES = {}


# --------------------------------------------------------------------------
# grids
# --------------------------------------------------------------------------

def grid_c(center=0j, width=4.0, nx=600, ny=None):
    """Grid of pixel centres in the c-plane with square pixels.

    Returns (c, extent): c is complex128 of shape (ny, nx) with row 0 at the
    bottom, extent is (xmin, xmax, ymin, ymax). ny defaults to nx.
    """
    if ny is None:
        ny = nx
    center = complex(center)
    dx = float(width) / nx
    height = dx * ny
    xmin = center.real - 0.5 * width
    ymin = center.imag - 0.5 * height
    x = xmin + (np.arange(nx) + 0.5) * dx
    y = ymin + (np.arange(ny) + 0.5) * dx
    c = x[None, :] + 1j * y[:, None]
    return c, (xmin, xmin + width, ymin, ymin + height)


def grid_gamma(re_range, im_range, nx=600, ny=None):
    """Grid of pixel centres in the unrolled gamma-plane (gamma = log c).

    re_range = (x0, x1), im_range = (y0, y1). ny defaults to the value that
    makes the pixels as square as possible. Returns (gamma, extent).
    """
    x0, x1 = float(re_range[0]), float(re_range[1])
    y0, y1 = float(im_range[0]), float(im_range[1])
    dx = (x1 - x0) / nx
    if ny is None:
        ny = max(1, int(round((y1 - y0) / dx)))
    dy = (y1 - y0) / ny
    x = x0 + (np.arange(nx) + 0.5) * dx
    y = y0 + (np.arange(ny) + 0.5) * dy
    gamma = x[None, :] + 1j * y[:, None]
    return gamma, (x0, x1, y0, y1)


# --------------------------------------------------------------------------
# principal-branch iteration (the baseline that shows the cuts)
# --------------------------------------------------------------------------

@njit(parallel=True, cache=True)
def principal_escape_kernel(c, p, max_iter, mu, n_out):
    """z_1 = c, z <- exp(p * Log z) + c with the principal Log. Fills mu, n_out."""
    ny, nx = c.shape
    lnp = np.log(np.abs(p))
    for j in prange(ny):
        for i in range(nx):
            cc = c[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            if cc == 0:
                continue                      # interior by definition
            z = cc
            for n in range(1, max_iter + 1):
                a = np.abs(z)                 # z is z_n here
                if a > 0.0:
                    rho = np.log(a)
                    if rho > ESCAPE_RHO:
                        mu[j, i] = n - np.log(rho / ESCAPE_RHO) / lnp
                        n_out[j, i] = n
                        break
                    u = p * np.log(z)
                    if u.real > 700.0:
                        # exp would overflow: ln|z_{n+1}| = Re u to rounding
                        if n < max_iter:
                            mu[j, i] = (n + 1) - np.log(u.real / ESCAPE_RHO) / lnp
                            n_out[j, i] = n + 1
                        break
                    z = np.exp(u) + cc
                else:
                    z = cc                    # 0^p = 0


def principal_escape(c, p, max_iter):
    """Escape data of z <- z^p + c on the PRINCIPAL branch, z_1 = c.

    c: complex array of any shape; p: real or complex exponent.
    Returns (mu, n): smooth count (NaN if not escaped) and escape index
    (int32, 0 if not escaped), both shaped like c.
    """
    c = np.asarray(c, dtype=np.complex128)
    shape = c.shape
    c2 = np.ascontiguousarray(c.reshape(-1, shape[-1]) if c.ndim >= 2 else c.reshape(1, -1))
    mu = np.empty(c2.shape, dtype=np.float64)
    n_out = np.empty(c2.shape, dtype=np.int32)
    principal_escape_kernel(c2, complex(p), int(max_iter), mu, n_out)
    return mu.reshape(shape), n_out.reshape(shape)


# --------------------------------------------------------------------------
# pure-Python references (slow, readable, used as ground truth in tests)
# --------------------------------------------------------------------------

def wrap_pi(x):
    """Wrap a real angle into (-pi, pi]."""
    return x - TWO_PI * math.ceil((x - math.pi) / TWO_PI)


def lift_step_py(w, c, p):
    """One step of the z-anchored lift of z -> z^p + c (plan section 5.3).

    w = log z on any sheet (complex, Im w is the unwrapped angle), c != 0,
    p real or complex. Returns w' with exp(w') = exp(p*w) + c, on the branch
    that is continuous along z^p + t*c for t in [0, 1].
    """
    u = p * w                         # the power is exact on the cover
    d = cmath.log(c) - u              # d = Log of X, X = c * exp(-u)
    if d.real > 36.0:                 # |X| huge: Log(1 + X) = Log X to rounding
        return u + complex(d.real, wrap_pi(d.imag))
    if d.real < -36.0:                # |X| tiny: Log(1 + X) = X to rounding
        return u + cmath.exp(d)
    return u + cmath.log(1.0 + cmath.exp(d))


def lift_orbit_py(gamma, p, max_iter):
    """Lifted orbit w_1 = gamma, w_{n+1} = lift_step_py(w_n, exp(gamma), p).

    gamma may lie on any sheet (gamma = Log c + 2*pi*i*k).
    Returns (ws, n, mu): ws = [w_1, ..., w_m] ending at the escaping term
    (or at w_max_iter), n the escape index (0 if none), mu the smooth count
    (NaN if none).
    """
    gamma = complex(gamma)
    c = cmath.exp(gamma)
    lnp = math.log(abs(p))
    w = gamma
    ws = [w]
    for n in range(1, max_iter + 1):
        if w.real > ESCAPE_RHO:
            return ws, n, n - math.log(w.real / ESCAPE_RHO) / lnp
        if n == max_iter:
            break
        w = lift_step_py(w, c, p)
        ws.append(w)
    return ws, 0, float("nan")


def classic_orbit_py(c, p, max_iter):
    """Classic orbit z_1 = c, z <- z**p + c for INTEGER p (no branches involved).

    Returns (zs, n, mu) with the same meaning as lift_orbit_py.
    """
    if int(p) != p:
        raise ValueError("classic_orbit_py needs an integer exponent")
    p = int(p)
    c = complex(c)
    lnp = math.log(abs(p))
    z = c
    zs = [z]
    for n in range(1, max_iter + 1):
        a = abs(z)
        if a > 0.0:
            rho = math.log(a)
            if rho > ESCAPE_RHO:
                return zs, n, n - math.log(rho / ESCAPE_RHO) / lnp
        if n == max_iter:
            break
        z = z ** p + c
        zs.append(z)
    return zs, 0, float("nan")


# --------------------------------------------------------------------------
# Roberts low-discrepancy sequences
# --------------------------------------------------------------------------

def roberts_alpha(d=2):
    """Roberts' additive constants (g^-1, ..., g^-d), g the root of x^(d+1) = x + 1.

    d = 1 gives the golden ratio, d = 2 the plastic number.
    """
    g = 2.0
    for _ in range(80):
        g = (1.0 + g) ** (1.0 / (d + 1))
    return np.array([g ** -(j + 1) for j in range(d)])


def roberts(n, d=2, start=1):
    """First n points of the d-dimensional Roberts sequence, shape (n, d).

    Point i is (0.5 + i * alpha) mod 1 for i = start, start + 1, ...
    """
    i = np.arange(start, start + n, dtype=np.float64)[:, None]
    return (0.5 + i * roberts_alpha(d)[None, :]) % 1.0


def r2(n):
    """First n points of Roberts' R2 sequence, shape (n, 2)."""
    return roberts(n, 2)


# --------------------------------------------------------------------------
# colour and display
# --------------------------------------------------------------------------

PALETTES = {
    # a + b * cos(2*pi*(c*x + d)) per channel
    "dusk": ((0.5, 0.5, 0.5), (0.5, 0.5, 0.5), (1.0, 1.0, 1.0), (0.00, 0.10, 0.20)),
    "ember": ((0.5, 0.5, 0.5), (0.5, 0.5, 0.5), (1.0, 1.0, 0.5), (0.80, 0.90, 0.30)),
    "ice": ((0.5, 0.5, 0.5), (0.5, 0.5, 0.5), (1.0, 0.7, 0.4), (0.00, 0.15, 0.20)),
}


def palette(t, period=16.0, phase=0.0, name="dusk", interior=(0.0, 0.0, 0.0)):
    """Smooth cyclic cosine palette.

    t: float array (for example the smooth count); one colour cycle per
    `period` units of t. NaN maps to the `interior` colour.
    Returns float RGB in [0, 1] with shape t.shape + (3,).
    """
    a, b, c, d = (np.array(v, dtype=np.float64) for v in PALETTES[name])
    t = np.asarray(t, dtype=np.float64)
    bad = ~np.isfinite(t)
    x = np.where(bad, 0.0, t) / float(period) + float(phase)
    rgb = a + b * np.cos(TWO_PI * (c * x[..., None] + d))
    rgb = np.clip(rgb, 0.0, 1.0)
    rgb[bad] = np.array(interior, dtype=np.float64)
    return rgb


def _display(obj):
    """Display obj in a notebook. Returns False when not running under IPython."""
    try:
        from IPython import get_ipython
        from IPython.display import display
    except ImportError:
        return False
    if get_ipython() is None:
        return False
    display(obj)
    return True


def save_fig(fig, name, dpi=110):
    """Save a matplotlib figure to results/fig/<name>.png. Returns the path."""
    FIG.mkdir(parents=True, exist_ok=True)
    path = FIG / (name + ".png")
    fig.savefig(str(path), dpi=dpi, bbox_inches="tight")
    return path


def show(img, extent=None, title=None, save=None, width=9.0, cmap=None,
         xlabel=None, ylabel=None, colorbar=False, interpolation=None, **palette_kw):
    """Display a 2-D field or an RGB image with origin='lower', then close the figure.

    A 2-D float field goes through `palette` (extra keywords are passed on)
    unless `cmap` is given, in which case matplotlib colours it.
    save: optional name, the figure is also written to results/fig/<name>.png.
    """
    import matplotlib.pyplot as plt

    img = np.asarray(img)
    mappable_field = img.ndim == 2 and cmap is not None
    if img.ndim == 2 and cmap is None:
        img = palette(img, **palette_kw)
    ny, nx = img.shape[0], img.shape[1]
    if extent is None:
        extent = (0, nx, 0, ny)
    data_aspect = (extent[3] - extent[2]) / float(extent[1] - extent[0])
    fig_h = max(1.5, width * data_aspect * 0.92 + 0.9)
    fig, ax = plt.subplots(figsize=(width, fig_h))
    im = ax.imshow(img, origin="lower", extent=extent, cmap=cmap if mappable_field else None,
                   interpolation=interpolation, aspect="equal")
    if colorbar and mappable_field:
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    if title:
        ax.set_title(title)
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    fig.tight_layout()
    if save:
        save_fig(fig, save)
    _display(fig)
    plt.close(fig)


def show_source(*objs):
    """Show the source of functions as highlighted code (numba functions included)."""
    for obj in objs:
        fn = getattr(obj, "py_func", obj)
        src = textwrap.dedent(inspect.getsource(fn)).rstrip()
        shown = False
        try:
            from IPython.display import Markdown
            shown = _display(Markdown("```python\n" + src + "\n```"))
        except ImportError:
            pass
        if not shown:
            print(src)


# --------------------------------------------------------------------------
# results on disk
# --------------------------------------------------------------------------

def _jsonable(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, complex):
        return {"re": o.real, "im": o.imag}
    if isinstance(o, Path):
        return str(o)
    raise TypeError("not JSON serialisable: %r" % type(o))


def _write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(str(tmp), "w") as f:
        json.dump(data, f, indent=1, default=_jsonable)
        f.write("\n")
    os.replace(str(tmp), str(path))


def save_result(id, data):
    """Write results/<id>.json (numpy values and complex numbers are converted). Returns the path."""
    path = RESULTS / ("%s.json" % id)
    _write_json(path, data)
    return path


def load_result(id):
    """Read results/<id>.json."""
    with open(str(RESULTS / ("%s.json" % id))) as f:
        return json.load(f)


def load_candidates():
    """Gallery candidates recorded so far (list of dicts)."""
    path = RESULTS / "gallery_candidates.json"
    if not path.exists():
        return []
    with open(str(path)) as f:
        return json.load(f)


def add_candidate(id, session, params, thumb, note):
    """Record a gallery candidate in results/gallery_candidates.json.

    An existing candidate with the same id is replaced, so re-running an
    entry does not duplicate it. Returns the stored entry.
    """
    entry = {"id": id, "session": session, "params": params, "thumb": str(thumb), "note": note}
    items = load_candidates()
    for k, old in enumerate(items):
        if old.get("id") == id:
            items[k] = entry
            break
    else:
        items.append(entry)
    _write_json(RESULTS / "gallery_candidates.json", items)
    return entry
