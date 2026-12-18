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

# Benchmark scenes (plan section 7.1), frozen in session E1. Use scene_grid and
# scene_principal to turn a scene into a grid and its principal-branch baseline.
SCENES = {
    "A": {"map": "power", "p": 2.5, "view": "c", "center": 0j, "width": 4.0, "aspect": 1.0, "max_iter": 200},
    "C": {"map": "power", "p": PHI, "view": "gamma", "re": (-2.5, 1.5),
          "im": (-math.pi, 7.0 * math.pi), "max_iter": 200},
    "B": {"map": "power", "p": 2.5, "view": "c", "center": -0.15 + 1.10j, "width": 0.5, "aspect": 1.0,
          "max_iter": 300},
    "D": {"map": "tetration", "p": None, "view": "c", "center": 0j, "width": 8.0, "aspect": 1.0, "max_iter": 200},
}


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
# principal-branch tetration (session E1)
# --------------------------------------------------------------------------

@njit(parallel=True, cache=True)
def tetration_escape_kernel(c, max_iter, mu, n_out):
    """z_1 = c, z <- exp(z * Log c) with the principal Log. Fills mu, n_out."""
    ny, nx = c.shape
    for j in prange(ny):
        for i in range(nx):
            cc = c[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            if cc == 0:
                continue                      # interior by definition
            g = np.log(cc)                    # gamma = Log c, the only branch choice
            z = cc
            rho_prev = np.log(np.abs(cc))     # rho_1
            for n in range(1, max_iter):
                u = g * z                     # z is z_n; rho_{n+1} = Re u exactly
                rho = u.real
                if rho > ESCAPE_RHO:
                    f = 0.0
                    if rho_prev > 0.0:
                        f = np.log(rho / ESCAPE_RHO) / np.log(rho / rho_prev)
                    mu[j, i] = (n + 1) - f
                    n_out[j, i] = n + 1
                    break
                z = np.exp(u)
                rho_prev = rho


def tetration_escape(c, max_iter):
    """Escape data of tetration z <- c^z on the PRINCIPAL branch, z_0 = 1 (so z_1 = c).

    Escape when rho_n = ln|z_n| > ESCAPE_RHO. The smooth count is
    mu = n - ln(rho_n / ESCAPE_RHO) / ln(rho_n / rho_{n-1}): the general form
    of the power-map count (there rho_n = p * rho_{n-1}), continuous across
    escape bands wherever the orbit is continuous. rho_{n+1} = Re(z_n * Log c)
    is read before the exponential, so nothing overflows.
    Returns (mu, n) with the conventions of principal_escape. |c| > 1e20 is
    not treated as escaped at n = 1.
    """
    c = np.asarray(c, dtype=np.complex128)
    shape = c.shape
    c2 = np.ascontiguousarray(c.reshape(-1, shape[-1]) if c.ndim >= 2 else c.reshape(1, -1))
    mu = np.empty(c2.shape, dtype=np.float64)
    n_out = np.empty(c2.shape, dtype=np.int32)
    tetration_escape_kernel(c2, int(max_iter), mu, n_out)
    return mu.reshape(shape), n_out.reshape(shape)


# --------------------------------------------------------------------------
# predicted cut loci of the principal branch (session E1)
# --------------------------------------------------------------------------

def principal_orbit_np(c, p, n_levels):
    """z_1 .. z_L of the principal-branch iteration, as a numpy array (L,) + c.shape.

    Meant for small inputs (1-D samples). From the level at which |z_n| exceeds
    exp(ESCAPE_RHO) on, the entries after that level are NaN; the escaping
    z_n itself is kept.
    """
    c = np.asarray(c, dtype=np.complex128)
    out = np.full((int(n_levels),) + c.shape, complex(np.nan, np.nan), dtype=np.complex128)
    z = c.copy()
    alive = np.ones(c.shape, dtype=bool)
    r_esc = math.exp(ESCAPE_RHO)
    for n in range(int(n_levels)):
        out[n] = np.where(alive, z, complex(np.nan, np.nan))
        with np.errstate(all="ignore"):
            alive = alive & (np.abs(z) <= r_esc)
            zn = np.exp(p * np.log(z)) + c
        zn = np.where(z == 0, c, zn)          # 0^p = 0
        z = np.where(alive, zn, z)
    return out


def principal_side_codes(c, p, n_levels):
    """Which side of the negative real axis z_n lies on, for n = 1 .. L.

    Returns int8 of shape (L,) + c.shape: +1 where Re z_n < 0 and Im z_n >= 0
    (arg z_n near +pi), -1 where Re z_n < 0 and Im z_n < 0 (arg z_n near -pi),
    0 where Re z_n >= 0. From the level at
    which the orbit escapes on (|z_n| > exp(ESCAPE_RHO)) the code is 0, because
    that z_n is never raised to the power p.
    """
    c = np.asarray(c, dtype=np.complex128)
    codes = np.zeros((int(n_levels),) + c.shape, dtype=np.int8)
    z = c.copy()
    alive = np.ones(c.shape, dtype=bool)
    r_esc = math.exp(ESCAPE_RHO)
    for n in range(int(n_levels)):
        with np.errstate(all="ignore"):
            alive = alive & (np.abs(z) <= r_esc)
            side = np.where(np.signbit(z.imag), -1, 1)     # as np.log: Im = -0.0 is below the cut
            codes[n] = np.where(alive & (z.real < 0), side, 0)
            zn = np.exp(p * np.log(z)) + c
        zn = np.where(z == 0, c, zn)
        z = np.where(alive, zn, z)
    return codes


def first_crossing_level(codes):
    """Predicted cut locus of the principal branch, per 4-neighbour pixel edge.

    codes: output of principal_side_codes, shape (L, ny, nx).
    Returns (lvl_h, lvl_v): lvl_h[j, i] is the first n at which pixels (j, i)
    and (j, i+1) have z_n on opposite sides of the negative real axis (codes
    +1 and -1), 0 if there is no such level; lvl_v[j, i] likewise for (j, i)
    and (j+1, i). Up to its first crossing level the orbit is continuous along
    the edge, so the first level is the one that creates the cut.
    """
    codes = np.asarray(codes)
    out = []
    for a, b in ((codes[:, :, :-1], codes[:, :, 1:]), (codes[:, :-1, :], codes[:, 1:, :])):
        cross = (a.astype(np.int16) * b) == -1
        out.append(np.where(cross.any(axis=0), cross.argmax(axis=0) + 1, 0).astype(np.int32))
    return out[0], out[1]


# --------------------------------------------------------------------------
# cut metric (plan section 7.2, session E1)
# --------------------------------------------------------------------------

def edge_jumps(mu):
    """Absolute jumps of a field across 4-neighbour edges.

    Returns (jh, jv): jh[j, i] = |mu[j, i+1] - mu[j, i]| with shape (ny, nx-1),
    jv[j, i] = |mu[j+1, i] - mu[j, i]| with shape (ny-1, nx). NaN where either
    pixel is NaN (not escaped).
    """
    mu = np.asarray(mu, dtype=np.float64)
    return np.abs(np.diff(mu, axis=1)), np.abs(np.diff(mu, axis=0))


def _fine_block_max(mu_hi, nx):
    """Largest fine jump in the 2 x 4 block of fine pixels under each horizontal coarse edge."""
    fh = np.abs(np.diff(mu_hi, axis=1))          # (2ny, 2nx-1)
    fv = np.abs(np.diff(mu_hi, axis=0))          # (2ny-1, 2nx)
    m = nx - 1
    parts = [fh[r::2, k:k + 2 * m:2][:, :m] for r in (0, 1) for k in (0, 1, 2)]
    parts += [fv[0::2, k:k + 2 * m:2][:, :m] for k in (0, 1, 2, 3)]
    with np.errstate(invalid="ignore"):
        return np.fmax.reduce(parts)             # NaN only where all ten are NaN


def roughness(mu_hi, tau=0.125, win=12):
    """Local roughness of the fine field, one value per coarse pixel, in [0, 1].

    A fine pixel is ROUGH when its jump to the right or to the upper neighbour
    exceeds tau, or when that neighbour did not escape. The result is the share
    of rough pixels among the escaped fine pixels in a win x win fine window,
    averaged over the four fine pixels of each coarse pixel (1 where the window
    holds no escaped pixel).

    A single cut crossing the window marks at most about 1.4 / win of it. Where
    the picture is not resolved (boundary detail finer than a pixel, or a
    gradient steeper than tau per fine pixel) nearly every pixel is rough.
    """
    from scipy.ndimage import uniform_filter

    mu_hi = np.asarray(mu_hi, dtype=np.float64)
    esc = np.isfinite(mu_hi)
    jr = np.zeros(mu_hi.shape)
    ju = np.zeros(mu_hi.shape)
    with np.errstate(invalid="ignore"):
        d = np.abs(np.diff(mu_hi, axis=1))
        jr[:, :-1] = np.where(np.isnan(d), np.inf, d)
        jr[:, -1] = jr[:, -2]                    # the last column has no right neighbour
        d = np.abs(np.diff(mu_hi, axis=0))
        ju[:-1, :] = np.where(np.isnan(d), np.inf, d)
        ju[-1, :] = ju[-2, :]                    # the top row has no upper neighbour
    rough = esc & ((jr > tau) | (ju > tau))
    num = uniform_filter(rough.astype(np.float64), size=int(win), mode="nearest")
    den = uniform_filter(esc.astype(np.float64), size=int(win), mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(den > 1e-12, num / den, 1.0)
    return 0.25 * (f[0::2, 0::2] + f[1::2, 0::2] + f[0::2, 1::2] + f[1::2, 1::2])


def cut_metric(mu_lo, mu_hi, j_min=0.25, persist=0.7, rough_max=0.25, rough_win=12, pct=None, cap=None):
    """Cut metric (plan section 7.2 as amended in session E1).

    mu_lo: smooth count on the benchmark grid, shape (ny, nx); mu_hi: the same
    window at exactly twice the resolution, shape (2ny, 2nx). NaN = not escaped.

    A 4-neighbour edge of the coarse grid is a CUT EDGE when
      * both pixels escaped,
      * both pixels are ELIGIBLE: roughness(mu_hi, j_min / 2, rough_win) is
        below rough_max at each, so the picture around them is resolved,
      * its jump J = |mu_a - mu_b| exceeds j_min, and
      * the largest jump between adjacent fine pixels inside the 2 x 4 block of
        fine pixels covering the two coarse pixels exceeds persist * J.
    A true discontinuity keeps its size under refinement; a resolved gradient
    halves.

    The original rule of section 7.2 used a global cap instead of the local
    roughness: pass rough_max=None and pct=90 (or an explicit cap) to get it.
    It is kept for comparison only: in zoomed windows it lets unresolved
    boundary detail through as false cuts (notebook entry E1).

    Returns a dict: cut_edges, exterior_edges (both pixels escaped),
    eligible_edges, candidate_edges (eligible and J > j_min),
    cut_fraction = cut_edges / exterior_edges, the parameters, the boolean edge
    masks cut_h, elig_h (ny, nx-1) and cut_v, elig_v (ny-1, nx), and `rough`
    (ny, nx), or None when the roughness rule is off.
    """
    mu_lo = np.asarray(mu_lo, dtype=np.float64)
    mu_hi = np.asarray(mu_hi, dtype=np.float64)
    ny, nx = mu_lo.shape
    if mu_hi.shape != (2 * ny, 2 * nx):
        raise ValueError("mu_hi must have exactly twice the resolution of mu_lo")
    if cap is None and pct is not None:
        cap = float(np.nanpercentile(mu_lo, pct)) if np.isfinite(mu_lo).any() else float("inf")
    rough = None if rough_max is None else roughness(mu_hi, 0.5 * j_min, rough_win)
    ok = np.ones((ny, nx), dtype=bool)
    if rough is not None:
        ok &= rough < rough_max
    if cap is not None:
        with np.errstate(invalid="ignore"):
            ok &= mu_lo <= cap
    cuts, eligs = [], []
    counts = np.zeros(4, dtype=np.int64)
    for lo, hi, good in ((mu_lo, mu_hi, ok), (mu_lo.T, mu_hi.T, ok.T)):
        with np.errstate(invalid="ignore"):
            jump = np.abs(lo[:, :-1] - lo[:, 1:])
            ext = np.isfinite(jump)
            elig = ext & good[:, :-1] & good[:, 1:]
            cand = elig & (jump > j_min)
            cut = cand & (_fine_block_max(hi, lo.shape[1]) > persist * jump)
        counts += (cut.sum(), ext.sum(), elig.sum(), cand.sum())
        cuts.append(cut)
        eligs.append(elig)
    return {
        "cut_edges": int(counts[0]), "exterior_edges": int(counts[1]),
        "eligible_edges": int(counts[2]), "candidate_edges": int(counts[3]),
        "cut_fraction": float(counts[0]) / max(1, int(counts[1])),
        "j_min": float(j_min), "persist": float(persist),
        "rough_max": None if rough_max is None else float(rough_max), "rough_win": int(rough_win),
        "cap": None if cap is None else float(cap),
        "cut_h": cuts[0], "cut_v": cuts[1].T, "elig_h": eligs[0], "elig_v": eligs[1].T,
        "rough": rough,
    }


def edge_pixels(mask_h, mask_v):
    """Pixels touching a flagged edge: boolean (ny, nx) from edge masks (ny, nx-1) and (ny-1, nx)."""
    mask_h = np.asarray(mask_h, dtype=bool)
    mask_v = np.asarray(mask_v, dtype=bool)
    out = np.zeros((mask_h.shape[0], mask_v.shape[1]), dtype=bool)
    out[:, :-1] |= mask_h
    out[:, 1:] |= mask_h
    out[:-1, :] |= mask_v
    out[1:, :] |= mask_v
    return out


# --------------------------------------------------------------------------
# benchmark scenes (plan section 7.1, frozen in session E1)
# --------------------------------------------------------------------------

def scene_grid(name, nx=600):
    """Grid of a benchmark scene at nx pixels across. Returns (grid, extent).

    For a c-plane scene the grid holds c; for an unrolled scene it holds gamma
    (c = exp(gamma)). The pixel count along the other axis scales exactly with
    nx / 600, so the 1200 px grid is the 2 x refinement that cut_metric needs.
    """
    sc = SCENES[name]
    if sc["view"] == "c":
        ny = int(round(sc["aspect"] * 600)) * nx // 600
        return grid_c(sc["center"], sc["width"], nx, ny)
    if sc["view"] == "gamma":
        (x0, x1), (y0, y1) = sc["re"], sc["im"]
        ny = int(round((y1 - y0) / ((x1 - x0) / 600.0))) * nx // 600
        return grid_gamma(sc["re"], sc["im"], nx, ny)
    raise ValueError("unknown view %r" % sc["view"])


def scene_principal(name, nx=600):
    """Principal-branch baseline of a benchmark scene. Returns (mu, n, extent)."""
    sc = SCENES[name]
    grid, extent = scene_grid(name, nx)
    c = np.exp(grid) if sc["view"] == "gamma" else grid
    if sc["map"] == "power":
        mu, n = principal_escape(c, sc["p"], sc["max_iter"])
    elif sc["map"] == "tetration":
        mu, n = tetration_escape(c, sc["max_iter"])
    else:
        raise ValueError("unknown map %r" % sc["map"])
    return mu, n, extent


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
