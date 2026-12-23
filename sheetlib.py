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
import heapq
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


# --------------------------------------------------------------------------
# orbits with derivatives (session E2)
# --------------------------------------------------------------------------

def _wrap_pi_np(x):
    """wrap_pi for arrays: into (-pi, pi]."""
    return x - TWO_PI * np.ceil((x - math.pi) / TWO_PI)


def lift_orbit_np(gamma, p, n_levels):
    """z-anchored lift w_1 .. w_L and its derivative W'_n = dw_n / dgamma, numpy.

    gamma: complex array of any shape, on any sheet. Returns (w, dw), each of
    shape (L,) + gamma.shape. This is the POINTWISE rule of plan section 5.3
    (lift_step_py applied L - 1 times), with no escape stop. Derivative:
    W'_1 = 1, W'_{n+1} = p W'_n + X_n (1 - p W'_n) / (1 + X_n), X_n = c exp(-p w_n).
    At a zero of z_{n+1} (X_n = -1) the entries are -inf / inf / NaN.
    """
    gamma = np.asarray(gamma, dtype=np.complex128)
    levels = int(n_levels)
    w = np.empty((levels,) + gamma.shape, dtype=np.complex128)
    dw = np.empty_like(w)
    w[0] = gamma
    dw[0] = 1.0
    with np.errstate(all="ignore"):
        for n in range(levels - 1):
            u = p * w[n]
            d = gamma - u                              # log of X_n on some sheet
            big = d.real > 36.0                        # |X| huge: Log(1 + X) = Log X to rounding
            x = np.exp(np.where(big, 0.0, d))
            ell = np.where(big, d.real + 1j * _wrap_pi_np(d.imag), np.log1p(x))
            q = np.where(big, 1.0, x / (1.0 + x))      # X / (1 + X)
            w[n + 1] = u + ell
            dw[n + 1] = p * dw[n] + q * (1.0 - p * dw[n])
    return w, dw


def principal_orbit_d_np(c, p, n_levels):
    """Principal-branch orbit z_1 .. z_L and its derivative dz_n / dc, numpy.

    Returns (z, dz), each of shape (L,) + c.shape: z' <- p exp((p - 1) Log z) z' + 1.
    No escape stop: entries turn inf or NaN once the orbit overflows.
    """
    c = np.asarray(c, dtype=np.complex128)
    levels = int(n_levels)
    z = np.empty((levels,) + c.shape, dtype=np.complex128)
    dz = np.empty_like(z)
    z[0] = c
    dz[0] = 1.0
    with np.errstate(all="ignore"):
        for n in range(levels - 1):
            lz = np.log(z[n])
            zero = z[n] == 0                           # 0^p = 0
            z[n + 1] = np.where(zero, c, np.exp(p * lz) + c)
            dz[n + 1] = np.where(zero, 1.0, p * np.exp((p - 1.0) * lz) * dz[n] + 1.0)
    return z, dz


def principal_loci(c, p, n, levels):
    """Cut loci of the principal branch that precede the escape of both pixels.

    c: grid, n: escape index from principal_escape (0 = not escaped).
    Returns (lvl_h, lvl_v) as first_crossing_level does, with 0 where the first
    crossing level is not below the escape index of both pixels (an escaped z_n
    is never raised to the power p, so its side no longer matters).
    """
    lvl_h, lvl_v = first_crossing_level(principal_side_codes(c, p, levels))
    alive = np.where(np.asarray(n) == 0, 10 ** 6, n)
    lvl_h = np.where(lvl_h < np.minimum(alive[:, :-1], alive[:, 1:]), lvl_h, 0)
    lvl_v = np.where(lvl_v < np.minimum(alive[:-1, :], alive[1:, :]), lvl_v, 0)
    return lvl_h, lvl_v


# --------------------------------------------------------------------------
# centres: zeros of z_n under a branch rule (session E2)
# --------------------------------------------------------------------------
# rule "principal": coordinates are c, z_{n+1} = exp(p Log z_n) + c.
# rule "lift":      coordinates are gamma, the z-anchored lift of section 5.3.

@njit(parallel=True, cache=True)
def centre_seed_kernel(grid, p, n_max, lift, reach, out):
    """out[n-1, j, i] = 1 where the Newton step for z_n at pixel (j, i) is shorter than `reach`.

    Only levels at which the orbit has not escaped (|z_n| <= exp(ESCAPE_RHO)) are marked.
    """
    ny, nx = grid.shape
    r_esc = np.exp(ESCAPE_RHO)
    for j in prange(ny):
        for i in range(nx):
            x = grid[j, i]
            for n in range(n_max):
                out[n, j, i] = 0
            if lift:
                w = x
                dw = 1.0 + 0.0j
                for n in range(1, n_max + 1):          # w = w_n, dw = W'_n
                    if not (np.isfinite(w.real) and np.isfinite(w.imag)
                            and np.isfinite(dw.real) and np.isfinite(dw.imag)):
                        break
                    if w.real > ESCAPE_RHO:
                        break
                    a = np.abs(dw)
                    if n >= 2 and a * reach > 1.0:     # Newton step of z_n = exp(w_n) is -1 / W'_n
                        out[n - 1, j, i] = 1
                    if n == n_max:
                        break
                    u = p * w
                    d = x - u
                    if d.real > 36.0:
                        ell = complex(d.real, d.imag - TWO_PI * np.ceil((d.imag - np.pi) / TWO_PI))
                        q = 1.0 + 0.0j
                    else:
                        xx = np.exp(d)
                        if d.real < -36.0:
                            ell = xx
                        else:
                            ell = np.log(1.0 + xx)
                        q = xx / (1.0 + xx)
                    w = u + ell
                    dw = p * dw + q * (1.0 - p * dw)
            else:
                z = x
                dz = 1.0 + 0.0j
                for n in range(1, n_max + 1):          # z = z_n, dz = dz_n / dc
                    az = np.abs(z)
                    if not (np.isfinite(az) and np.isfinite(dz.real) and np.isfinite(dz.imag)):
                        break
                    if az > r_esc:
                        break
                    if az < reach * np.abs(dz):
                        out[n - 1, j, i] = 1
                    if n == n_max:
                        break
                    if az == 0.0:
                        z = x
                        dz = 1.0 + 0.0j
                    else:
                        lz = np.log(z)
                        z = np.exp(p * lz) + x
                        dz = p * np.exp((p - 1.0) * lz) * dz + 1.0


def _newton_step(x, p, n, rule):
    """Newton step for a zero of z_n at the points x (complex array)."""
    with np.errstate(all="ignore"):
        if rule == "principal":
            z, dz = principal_orbit_d_np(x, p, n)
            return -z[n - 1] / dz[n - 1]
        if rule == "lift":
            _, dw = lift_orbit_np(x, p, n)
            return -1.0 / dw[n - 1]
    raise ValueError("unknown rule %r" % (rule,))


def polish_centres(x, p, n, rule="principal", iters=80, tol=1e-12, max_step=None, max_drift=None):
    """Newton iteration for zeros of z_n, started from the points x.

    Each step is shortened to max_step if given; a point that moves further
    than max_drift from its start, or whose step is not finite, is abandoned.
    A point is done when its step is shorter than tol. After 12 iterations
    points whose step has not at least halved are abandoned too (they are not
    in the basin of a nearby zero).
    Returns (x, step): final positions and the length of the last Newton step
    (inf for abandoned points). A zero is a point with a tiny last step.
    """
    x = np.array(x, dtype=np.complex128).ravel()
    start = x.copy()
    last = np.full(x.shape, np.inf)
    first = np.full(x.shape, np.nan)
    active = np.ones(x.shape, dtype=bool)
    for it in range(int(iters)):
        idx = np.nonzero(active)[0]
        if idx.size == 0:
            break
        step = _newton_step(x[idx], p, n, rule)
        size = np.abs(step)
        ok = np.isfinite(size)
        if it == 0:
            first[idx] = size
        last[idx] = np.where(ok, size, np.inf)
        done = ok & (size < tol)
        if max_step is not None:
            with np.errstate(all="ignore"):
                step = np.where(size > max_step, step * (max_step / size), step)
        moved = np.where(ok, x[idx] + step, x[idx])
        x[idx] = moved
        dead = ~ok
        if max_drift is not None:
            dead |= np.abs(moved - start[idx]) > max_drift
        if it == 12:
            dead |= ~(size < 0.5 * first[idx])
        last[idx[dead & ~done]] = np.inf
        active[idx[done | dead]] = False
    return x, last


def merge_points(x, tol):
    """Cluster complex points closer than tol (single linkage); returns one mean per cluster."""
    x = np.asarray(x, dtype=np.complex128).ravel()
    if x.size < 2:
        return x.copy()
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    key = np.round(x / (0.01 * tol))
    x = x[np.unique(key, return_index=True)[1]]
    pairs = cKDTree(np.column_stack([x.real, x.imag])).query_pairs(tol, output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(x.size, x.size))
    k, label = connected_components(graph, directed=False)
    count = np.bincount(label, minlength=k)
    return (np.bincount(label, weights=x.real, minlength=k)
            + 1j * np.bincount(label, weights=x.imag, minlength=k)) / count


def find_centres(grid, p, n_max, rule="principal", reach=1.5, tol=1e-10, merge=1e-7, extra_seeds=None):
    """Centres (zeros of z_n, n <= n_max) of a branch rule inside the window of `grid`.

    rule "principal": grid holds c (grid_c), the orbit is the principal branch.
    rule "lift": grid holds gamma (grid_gamma), the orbit is the z-anchored lift.

    Seeds: every pixel that has not escaped by level n and whose Newton step
    for z_n is shorter than `reach` pixels (plus extra_seeds[n], if given).
    Each seed is polished by Newton (polish_centres), kept if its last step is
    below tol and it lies inside the window, and merged with its duplicates.

    Returns a dict:
      centres   {n: complex array}  zeros of z_n that are not zeros of a lower
                                    level, sorted; c = 0 is left out
      zeros     {n: complex array}  all distinct zeros of z_n found (for integer
                                    p there must be p^(n-1) of them)
      n_seeds, n_converged {n: int} diagnostics
      rule, p, n_max, pixel
    """
    grid = np.ascontiguousarray(grid, dtype=np.complex128)
    ny, nx = grid.shape
    hx = abs(grid[0, 1] - grid[0, 0])
    hy = abs(grid[1, 0] - grid[0, 0])
    h = max(hx, hy)
    x0, x1 = grid.real.min() - 0.5 * hx, grid.real.max() + 0.5 * hx
    y0, y1 = grid.imag.min() - 0.5 * hy, grid.imag.max() + 0.5 * hy
    if rule not in ("principal", "lift"):
        raise ValueError("unknown rule %r" % (rule,))
    mask = np.zeros((int(n_max), ny, nx), dtype=np.uint8)
    centre_seed_kernel(grid, complex(p), int(n_max), rule == "lift", float(reach) * h, mask)
    centres, zeros, n_seeds, n_conv = {}, {}, {}, {}
    lower = np.zeros(1, dtype=np.complex128) if rule == "principal" else np.empty(0, dtype=np.complex128)
    for n in range(1, int(n_max) + 1):
        seeds = grid[mask[n - 1] > 0]
        if extra_seeds is not None and n in extra_seeds:
            seeds = np.concatenate([seeds, np.asarray(extra_seeds[n], dtype=np.complex128).ravel()])
        n_seeds[n] = int(seeds.size)
        x, last = polish_centres(seeds, p, n, rule, max_step=3.0 * h, max_drift=12.0 * h)
        good = (last < tol) & (x.real >= x0) & (x.real <= x1) & (x.imag >= y0) & (x.imag <= y1)
        n_conv[n] = int(good.sum())
        roots = merge_points(x[good], merge)
        roots = roots[np.lexsort((roots.imag, roots.real))]
        zeros[n] = roots
        if roots.size and lower.size:
            dist = np.abs(roots[:, None] - lower[None, :]).min(axis=1)
            new = roots[dist > 10.0 * merge]
        else:
            new = roots
        centres[n] = new
        lower = np.concatenate([lower, new])
    return {"rule": rule, "p": p, "n_max": int(n_max), "pixel": h, "centres": centres, "zeros": zeros,
            "n_seeds": n_seeds, "n_converged": n_conv}


# --------------------------------------------------------------------------
# analytic continuation along a path (session E2; ground truth for E3 - E5)
# --------------------------------------------------------------------------
# A branch of the orbit at gamma is a sequence w_1 = gamma, w_2, ... with
# exp(w_{n+1}) = exp(p w_n) + exp(gamma). Write w_{n+1} = p w_n + L_n: then
# L_n is a logarithm of 1 + X_n, X_n = exp(gamma - p w_n). Continuing the
# branch along a path means keeping every L_n continuous. L_n is tracked
# instead of w_n because it is the only part that can jump: after escape
# |X_n| is tiny and L_n barely moves, while w_n itself changes by about
# p^n times the step.

def lift_init(gamma, p, n_levels, rule="lift"):
    """Start state w_1 .. w_N at one point, as a complex array of length N.

    rule "lift": the z-anchored lift (lift_step_py). rule "principal": the
    principal-branch orbit, w_n = Log z_n; gamma must be on the principal sheet.
    """
    gamma = complex(gamma)
    if rule not in ("lift", "principal"):
        raise ValueError("unknown rule %r" % (rule,))
    if rule == "principal" and not (-math.pi < gamma.imag <= math.pi):
        raise ValueError("the principal rule needs gamma on the principal sheet")
    c = cmath.exp(gamma)
    w = [gamma]
    for _ in range(int(n_levels) - 1):
        v = lift_step_py(w[-1], c, p)
        if rule == "principal":
            v = complex(v.real, wrap_pi(v.imag))
        w.append(v)
    return np.array(w, dtype=np.complex128)


def circle_path(centre, radius, n=721, turns=1.0, start=0.0):
    """n samples on a circle: centre + radius * exp(i (start + 2 pi turns k / (n - 1))).

    For a whole number of turns the last sample equals the first exactly.
    """
    ang = float(start) + TWO_PI * float(turns) * np.arange(int(n)) / (int(n) - 1.0)
    path = complex(centre) + float(radius) * np.exp(1j * ang)
    if float(turns) == round(float(turns)):
        path[-1] = path[0]
    return path


@njit(cache=True)
def _lift_state(g, p, l_prev, w, dw, ell, s, itin):
    """Branch state at gamma = g with every L_n on the sheet nearest l_prev[n].

    Fills w, dw (length N), ell = L_n, s = |dL_n / dgamma| and itin (length N - 1).
    itin[n] is the sheet of L_n relative to the pointwise z-anchored rule.
    Returns False when a value is not finite (the point is a centre).
    """
    n_lev = w.shape[0]
    w[0] = g
    dw[0] = 1.0
    fine = True
    for n in range(n_lev - 1):
        u = p * w[n]
        d = g - u
        if d.real > 36.0:
            e = np.exp(-d)
            v = complex(d.real, d.imag - TWO_PI * np.ceil((d.imag - np.pi) / TWO_PI)) + e
            q = 1.0 / (1.0 + e)
        else:
            x = np.exp(d)
            if d.real < -36.0:
                v = x
            else:
                v = np.log(1.0 + x)
            q = x / (1.0 + x)
        k = np.floor((l_prev[n].imag - v.imag) / TWO_PI + 0.5)
        v = complex(v.real, v.imag + TWO_PI * k)
        dl = q * (1.0 - p * dw[n])
        ell[n] = v
        s[n] = np.abs(dl)
        itin[n] = k
        w[n + 1] = u + v
        dw[n + 1] = p * dw[n] + dl
        if not (np.isfinite(v.real) and np.isfinite(v.imag) and np.isfinite(s[n])):
            fine = False
    return fine


@njit(cache=True)
def continue_kernel(gammas, p, w0, tol, max_halvings, max_substeps, w_out, dw_out, itin_out, substeps, ok):
    """Adaptive continuation of the branch w0 (given at gammas[0]) along the polyline gammas."""
    m = gammas.shape[0]
    n_lev = w0.shape[0]
    w = np.empty(n_lev, dtype=np.complex128)
    dw = np.empty(n_lev, dtype=np.complex128)
    ell = np.empty(n_lev - 1, dtype=np.complex128)
    s = np.empty(n_lev - 1, dtype=np.float64)
    itin = np.empty(n_lev - 1, dtype=np.float64)
    wt = np.empty(n_lev, dtype=np.complex128)
    dwt = np.empty(n_lev, dtype=np.complex128)
    ellt = np.empty(n_lev - 1, dtype=np.complex128)
    st = np.empty(n_lev - 1, dtype=np.float64)
    itint = np.empty(n_lev - 1, dtype=np.float64)
    for n in range(n_lev - 1):
        ellt[n] = w0[n + 1] - p * w0[n]
    good = _lift_state(gammas[0], p, ellt, w, dw, ell, s, itin)
    w_out[0, :] = w
    dw_out[0, :] = dw
    itin_out[0, :] = itin
    substeps[0] = 0
    ok[0] = good
    h_min = 2.0 ** (-max_halvings)
    for k in range(1, m):
        ga = gammas[k - 1]
        gb = gammas[k]
        seg = gb - ga
        length = np.abs(seg)
        t = 0.0
        h = 1.0
        count = 0
        while t < 1.0:
            if (not good) or t + h > 1.0:
                h = 1.0 - t                     # after a failure: one unchecked step to the sample
            tt = t + h
            gt = gb if tt >= 1.0 else ga + tt * seg
            fine = _lift_state(gt, p, ell, wt, dwt, ellt, st, itint)
            accept = fine
            if accept:
                dg = length * h
                for n in range(n_lev - 1):
                    if s[n] * dg > tol or st[n] * dg > tol or np.abs(ellt[n] - ell[n]) > 2.0 * tol:
                        accept = False
                        break
            if good and (not accept) and h > h_min and count < max_substeps:
                h = 0.5 * h
                continue
            if not accept:
                good = False
            w[:] = wt
            dw[:] = dwt
            ell[:] = ellt
            s[:] = st
            itin[:] = itint
            t = tt
            count += 1
            h = 2.0 * h
        w_out[k, :] = w
        dw_out[k, :] = dw
        itin_out[k, :] = itin
        substeps[k] = count
        ok[k] = good


def continue_along_path(gammas, p, n_levels, w0=None, tol=0.25, max_halvings=40, max_substeps=1000000):
    """Analytic continuation of a branch of the orbit along a path in the gamma-plane.

    gammas: the path, a 1-D complex array of points on the cover (gamma = log c
    on any sheet); consecutive samples are joined by straight segments.
    p: exponent. n_levels = N: the branch carries w_1 .. w_N.
    w0: the branch at gammas[0] (length N, w0[0] = gammas[0]); default is the
    z-anchored lift there (lift_init).

    Between samples the step is halved until, for every level n,
    |dL_n / dgamma| * |step| <= tol at both ends and L_n moved by at most
    2 tol; each L_n is then put on the sheet nearest its previous value and
    w_{n+1} = p w_n + L_n. A path that runs into a centre cannot be resolved:
    from there on `ok` is False and the values are not to be trusted.

    Returns (w, info). w: complex array (len(gammas), N), the branch at every
    sample. info: 'ok' (bool per sample), 'substeps' (accepted steps on the
    segment ending at each sample), 'dw' (W'_n = dw_n / dgamma along the
    branch) and 'itin' (int, (len, N - 1)): the sheet of L_n relative to the
    pointwise z-anchored rule, all zeros where the branch IS the z-anchored lift.
    """
    gammas = np.ascontiguousarray(np.asarray(gammas, dtype=np.complex128).ravel())
    n_lev = int(n_levels)
    if gammas.size < 1 or n_lev < 2:
        raise ValueError("need at least one sample and two levels")
    if w0 is None:
        w0 = lift_init(gammas[0], p, n_lev)
    w0 = np.ascontiguousarray(np.asarray(w0, dtype=np.complex128).ravel())
    if w0.size != n_lev:
        raise ValueError("w0 must hold n_levels values")
    if abs(w0[0] - gammas[0]) > 1e-9 * (1.0 + abs(gammas[0])):
        raise ValueError("w0[0] must equal gammas[0] (w_1 = gamma on the cover)")
    m = gammas.size
    w = np.empty((m, n_lev), dtype=np.complex128)
    dw = np.empty((m, n_lev), dtype=np.complex128)
    itin = np.empty((m, n_lev - 1), dtype=np.float64)
    substeps = np.empty(m, dtype=np.int64)
    ok = np.empty(m, dtype=np.bool_)
    continue_kernel(gammas, complex(p), w0, float(tol), int(max_halvings), int(max_substeps),
                    w, dw, itin, substeps, ok)
    return w, {"ok": ok, "substeps": substeps, "dw": dw, "itin": np.rint(itin).astype(np.int64)}


def continue_along_path_mp(gammas, p, n_levels, w0=None, tol=0.25, dps=40, max_halvings=60, max_substeps=200000):
    """mpmath twin of continue_along_path: the same algorithm in `dps` decimal digits.

    gammas, p and w0 may hold mpmath numbers or Python / numpy ones. Returns
    (w, info): w is a list (one entry per sample) of lists of N mpmath complex
    numbers; info has 'ok', 'substeps' (lists), 'itin' (int array) and 'dw'.
    """
    import mpmath as mp

    def conv(v):
        return v if isinstance(v, (mp.mpf, mp.mpc)) else mp.mpmathify(complex(v))

    n_lev = int(n_levels)
    with mp.workdps(int(dps)):
        two_pi = 2 * mp.pi
        pm = conv(p)
        path = [mp.mpc(conv(g)) for g in gammas]

        def state(g, l_prev):
            w, dw, ell, s, itin = [mp.mpc(g)], [mp.mpc(1)], [], [], []
            fine = True
            for n in range(n_lev - 1):
                u = pm * w[n]
                x = mp.exp(g - u)
                try:
                    v = mp.log1p(x)
                    q = x / (1 + x)
                    if not (mp.isfinite(v.real) and mp.isfinite(v.imag)):
                        raise ZeroDivisionError
                except ZeroDivisionError:
                    v, q, fine = mp.mpc(0), mp.mpc(0), False
                k = 0 if l_prev is None else int(mp.nint((l_prev[n].imag - v.imag) / two_pi))
                v = v + two_pi * k * 1j
                dl = q * (1 - pm * dw[n])
                ell.append(v)
                s.append(abs(dl))
                itin.append(k)
                w.append(u + v)
                dw.append(pm * dw[n] + dl)
            return fine, w, dw, ell, s, itin

        if w0 is None:
            good, w, dw, ell, s, itin = state(path[0], None)
        else:
            w0 = [mp.mpc(conv(v)) for v in w0]
            if len(w0) != n_lev:
                raise ValueError("w0 must hold n_levels values")
            good, w, dw, ell, s, itin = state(path[0], [w0[n + 1] - pm * w0[n] for n in range(n_lev - 1)])
        w_out, dw_out, itin_out, substeps, ok = [w], [dw], [itin], [0], [good]
        h_min = 2.0 ** (-int(max_halvings))
        for k in range(1, len(path)):
            ga, gb = path[k - 1], path[k]
            seg = gb - ga
            length = abs(seg)
            t, h, count = 0.0, 1.0, 0
            while t < 1.0:
                if (not good) or t + h > 1.0:
                    h = 1.0 - t
                tt = t + h
                gt = gb if tt >= 1.0 else ga + mp.mpf(tt) * seg
                fine, wt, dwt, ellt, st, itint = state(gt, ell)
                accept = fine
                if accept:
                    dg = length * h
                    for n in range(n_lev - 1):
                        if s[n] * dg > tol or st[n] * dg > tol or abs(ellt[n] - ell[n]) > 2.0 * tol:
                            accept = False
                            break
                if good and (not accept) and h > h_min and count < max_substeps:
                    h = 0.5 * h
                    continue
                if not accept:
                    good = False
                w, dw, ell, s, itin = wt, dwt, ellt, st, itint
                t = tt
                count += 1
                h = 2.0 * h
            w_out.append(w)
            dw_out.append(dw)
            itin_out.append(itin)
            substeps.append(count)
            ok.append(good)
    return w_out, {"ok": ok, "substeps": substeps, "itin": np.array(itin_out, dtype=np.int64), "dw": dw_out}


# --------------------------------------------------------------------------
# lifted iteration, compiled (session E3)
# --------------------------------------------------------------------------
# State on the cover: w_n = rho_n + i Theta_n, Theta_n the unwrapped angle.
# Two rules (plan section 5.3):
#   z-anchored  w' = p w + Log(1 + X),      X = c exp(-p w)    cut where X in (-inf, -1]
#   c-anchored  w' = gamma + Log(1 + Y),    Y = exp(p w) / c   cut where Y in (-inf, -1]
# Three backends for the z-anchored rule:
#   "float"  w in complex128. Theta_n grows like p^n, so the phase of X is lost
#            once |p Theta_n| passes THETA_SAFE; such pixels are flagged in `nu`.
#   "exact"  Re p = a / b rational. Theta / 2 pi = k + t with k an exact
#            multi-limb integer and t a float in (-1/2, 1/2]. a k = Q b + R, so
#            the phase needs only R / b and Q carries forward.
#   "fixed"  any real Re p, given to as many bits as the depth needs: p k is a
#            multi-limb product, split into integer and fractional part.

THETA_SAFE = math.exp(28.0)    # |p Theta| above which the float64 phase is not trusted (set in E3)
LIMB_BITS = 30
LIMB_BASE = 1 << LIMB_BITS
LIMB_MASK = LIMB_BASE - 1


@njit(cache=True)
def _limbs_mul_small(mag, n, a):
    """mag[0:n] *= a, limbs of 30 bits, 0 <= a < 2^31. Returns the new length, -1 if mag is too short."""
    carry = 0
    for i in range(n):
        v = mag[i] * a + carry
        mag[i] = v & LIMB_MASK
        carry = v >> LIMB_BITS
    while carry > 0:
        if n == mag.shape[0]:
            return -1
        mag[n] = carry & LIMB_MASK
        carry = carry >> LIMB_BITS
        n += 1
    while n > 0 and mag[n - 1] == 0:
        n -= 1
    return n


@njit(cache=True)
def _limbs_divmod_small(mag, n, b):
    """mag[0:n] //= b in place, 1 <= b < 2^31. Returns (new length, remainder)."""
    rem = 0
    for i in range(n - 1, -1, -1):
        v = (rem << LIMB_BITS) | mag[i]
        q = v // b
        mag[i] = q
        rem = v - q * b
    while n > 0 and mag[n - 1] == 0:
        n -= 1
    return n, rem


@njit(cache=True)
def _limbs_add_small(mag, n, sign, m):
    """(sign * mag[0:n]) += m for a signed integer m with |m| < 2^30.

    sign is +1 or -1; zero is n = 0. Returns (new length, new sign); the
    length is -1 if mag is too short.
    """
    if m == 0:
        return n, sign
    am = abs(m)
    if n == 0:
        mag[0] = am
        return 1, (1 if m > 0 else -1)
    if (m > 0) == (sign > 0):
        carry = am
        i = 0
        while carry > 0:
            if i == n:
                if n == mag.shape[0]:
                    return -1, sign
                mag[n] = 0
                n += 1
            v = mag[i] + carry
            mag[i] = v & LIMB_MASK
            carry = v >> LIMB_BITS
            i += 1
        return n, sign
    if n == 1 and mag[0] < am:
        mag[0] = am - mag[0]
        return 1, -sign
    borrow = am
    i = 0
    while borrow > 0:
        v = mag[i] - borrow
        if v < 0:
            mag[i] = v + LIMB_BASE
            borrow = 1
        else:
            mag[i] = v
            borrow = 0
        i += 1
    while n > 0 and mag[n - 1] == 0:
        n -= 1
    return n, sign


@njit(cache=True)
def _limbs_to_float(mag, n):
    """mag[0:n] as a float (inf beyond about 1e308)."""
    v = 0.0
    for i in range(n - 1, -1, -1):
        v = v * LIMB_BASE + mag[i]
    return v


@njit(cache=True)
def _limbs_mul_fixed(mag, n, pc, n_frac, work):
    """mag[0:n] <- floor(mag * P / 2^(30 n_frac)), P the limbs pc. Returns (new length, fractional part).

    The fractional part of mag * P / 2^(30 n_frac) is returned as a float in
    [0, 1], from its leading 90 bits. work needs n + len(pc) + 1 limbs. The
    length is -1 if mag is too short for the result.
    """
    if n == 0:
        return 0, 0.0
    n_pc = pc.shape[0]
    total = n + n_pc
    for q in range(total):
        work[q] = 0
    for i in range(n):
        mi = mag[i]
        carry = 0
        for j in range(n_pc):
            v = work[i + j] + mi * pc[j] + carry
            work[i + j] = v & LIMB_MASK
            carry = v >> LIMB_BITS
        work[i + n_pc] = carry
    frac = 0.0
    for q in range(max(0, n_frac - 3), n_frac):
        frac = (work[q] + frac) / LIMB_BASE
    new_n = total - n_frac
    while new_n > 0 and work[n_frac + new_n - 1] == 0:
        new_n -= 1
    if new_n > mag.shape[0]:
        return -1, frac
    for q in range(new_n):
        mag[q] = work[n_frac + q]
    return new_n, frac


@njit(parallel=True, cache=True)
def lifted_escape_kernel(gamma, p, anchor, max_iter, band, theta_safe, full,
                         mu, n_out, nw_out, nu_out, b_out, rho_out, t_out, codes):
    """Float64 lift. anchor 0: z-anchored, 1: c-anchored. Fills the output arrays (see lifted_escape)."""
    ny, nx = gamma.shape
    lnp = np.log(np.abs(p))
    n_codes = codes.shape[0]
    half_pi = 0.5 * np.pi
    for j in prange(ny):
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                b_out[j, i] = complex(np.nan, np.nan)
                rho_out[j, i] = np.nan
                t_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            g0 = complex(g.real, g.imag - TWO_PI * np.ceil((g.imag - np.pi) / TWO_PI))
            w = g
            nw = 0
            nu = 0
            scale = 1.0 + 0.0j                # p^(n-1)
            for n in range(1, max_iter + 1):
                if not (np.isfinite(w.real) and np.isfinite(w.imag)):
                    break
                if w.real > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(w.real, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if nw == 0 and anchor == 0 and np.abs(w.imag) > band:
                    nw = n
                if n == max_iter:
                    break
                u = p * w
                if anchor == 0:
                    d = g0 - u                # log of X on some sheet
                    if d.real < -36.0:
                        ell = np.exp(d)       # |X| < 3e-16: its phase does not matter
                    else:
                        if nu == 0 and np.abs(u.imag) > theta_safe:
                            nu = n            # the phase of X is needed and is not trusted
                        if d.real > 36.0:
                            ell = complex(d.real, d.imag - TWO_PI * np.ceil((d.imag - np.pi) / TWO_PI))
                        else:
                            ell = np.log(1.0 + np.exp(d))
                    w = u + ell
                else:
                    d = u - g                 # log of Y on some sheet
                    if d.real < -36.0:
                        ell = np.exp(d)
                    else:
                        if nu == 0 and np.abs(d.imag) > theta_safe:
                            nu = n
                        if d.real > 36.0:
                            ell = complex(d.real, d.imag - TWO_PI * np.ceil((d.imag - np.pi) / TWO_PI))
                        else:
                            ell = np.log(1.0 + np.exp(d))
                    w = g + ell
                if n < n_codes and np.abs(ell.imag) > half_pi:
                    codes[n, j, i] = 1 if ell.imag >= 0.0 else -1
                scale = scale * p
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if full:
                b_out[j, i] = w / scale
                rho_out[j, i] = w.real
                x = w.imag / TWO_PI
                t_out[j, i] = x - np.ceil(x - 0.5)


@njit(parallel=True, cache=True)
def lifted_escape_exact_kernel(gamma, mode, a, b, pc, n_frac, p_re, p_im, max_iter, n_limbs, band, full,
                               mu, n_out, nw_out, nu_out, b_out, rho_out, t_out, codes):
    """z-anchored lift with an exact sheet index. mode 0: Re p = a / b; mode 1: fixed-point limbs pc.

    Theta_n / 2 pi = k + t, k = sign * mag (limbs), t in (-1/2, 1/2]. Fills the
    output arrays (see lifted_escape).
    """
    ny, nx = gamma.shape
    lnp = np.log(np.hypot(p_re, p_im))
    p_c = complex(p_re, p_im)
    n_codes = codes.shape[0]
    half_pi = 0.5 * np.pi
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                b_out[j, i] = complex(np.nan, np.nan)
                rho_out[j, i] = np.nan
                t_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            x = g.imag / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            n_k = 0
            sign = 1
            if k0 != 0.0:
                mag[0] = np.int64(np.abs(k0))
                n_k = 1
                if k0 < 0.0:
                    sign = -1
            nw = 0
            nu = 0
            scale = 1.0 + 0.0j                # p^(n-1)
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if nw == 0:
                    if n_k > 1:
                        nw = n
                    elif n_k == 1:
                        if TWO_PI * np.abs(sign * mag[0] + t) > band:
                            nw = n
                    elif TWO_PI * np.abs(t) > band:
                        nw = n
                if n == max_iter:
                    break
                # u = p w: rho_u + 2 pi i (sign Q + f)
                rho_u = p_re * rho
                if p_im != 0.0:
                    rho_u -= p_im * TWO_PI * (sign * _limbs_to_float(mag, n_k) + t)
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t + p_im * rho / TWO_PI
                # d = Log c - u; its imaginary part is needed mod 2 pi only
                d_re = g.real - rho_u
                fr = t0 - f
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    rho = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    rho = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    ell = np.log(1.0 + np.exp(complex(d_re, d_im)))
                    rho = rho_u + ell.real
                    l_im = ell.imag
                if n < n_codes and np.abs(l_im) > half_pi:
                    codes[n, j, i] = 1 if l_im >= 0.0 else -1
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                t = s - m
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m))
                if n_k < 0:
                    nu = n
                    break
                scale = scale * p_c
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if full:
                kf = 0.0
                if n_k > 0:
                    kf = sign * _limbs_to_float(mag, n_k)
                b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                rho_out[j, i] = rho
                t_out[j, i] = t


EXACT_EXPONENTS = ("phi", "plastic")


def _exact_real(p, frac_bits):
    """floor(p * 2^frac_bits) as a Python integer, p given exactly.

    p: an int, a Fraction, a float (taken as the binary number it is), one of
    the names in EXACT_EXPONENTS, or a function of no arguments that returns an
    mpmath real at the working precision.
    """
    from fractions import Fraction

    if isinstance(p, str) or callable(p):
        import mpmath as mp

        with mp.workprec(int(frac_bits) + 96):
            if callable(p):
                v = p()
            elif p == "phi":
                v = +mp.phi
            elif p == "plastic":
                r = mp.sqrt(69)
                v = (mp.cbrt(9 + r) + mp.cbrt(9 - r)) / mp.cbrt(18)
            else:
                raise ValueError("unknown exponent name %r" % (p,))
            return int(mp.floor(mp.ldexp(v, int(frac_bits))))
    fr = Fraction(p)
    return (fr.numerator << int(frac_bits)) // fr.denominator


def band_half_width(p):
    """pi / (Re p - 1): outside |Theta| <= this the unwrapped angle can only grow (inf for Re p <= 1)."""
    pr = complex(p).real
    return math.pi / (pr - 1.0) if pr > 1.0 else float("inf")


def lift_safe_depth(p, theta1=math.pi, theta_safe=THETA_SAFE):
    """Levels the float64 lift can be run for ANY start angle |Im gamma| <= theta1.

    |Theta_n| <= |p|^(n-1) (theta1 + pi / (|p| - 1)); the phase is trusted while
    |p Theta_n| <= theta_safe. A pixel whose orbit stays in the band, or
    escapes early, is good far beyond this depth: see `nu` of lifted_escape.
    """
    a = abs(complex(p))
    if a <= 1.0:
        return 10 ** 9
    return max(1, int(math.log(theta_safe / (a * (theta1 + math.pi / (a - 1.0)))) / math.log(a)) + 1)


def lifted_escape(gamma, p, max_iter, anchor="z", backend="float", exact_p=None, theta_safe=None,
                  full=True, n_codes=0):
    """Escape data of the lifted iteration w_1 = gamma (plan section 5.3), compiled.

    gamma: complex array of log c on any sheet (for a c-plane grid pass
    np.log(c)); a non-finite gamma (c = 0) is interior. p: exponent.
    anchor: "z" (cut where c / z^p in (-inf, -1]) or "c" (cut where
    z^p / c in (-inf, -1]; float backend only, its angle stays within pi of
    Im gamma).
    backend:
      "float"  complex128 state. Pixels at which a phase was needed after
               |p Theta| passed theta_safe (default THETA_SAFE) are flagged.
      "exact"  Re p rational, exact sheet index. exact_p gives the real part
               as a Fraction; default is the float Re p itself, which must
               then have a small denominator (2.5 does, 7 / 3 does not).
      "fixed"  any Re p. exact_p: a Fraction, a float, "phi", "plastic", or a
               function returning an mpmath real; default the float Re p,
               taken as the binary number it is.
    full=False skips b, rho and t (saves memory on large grids).
    n_codes: if > 0 also return `codes` as lift_side_codes does, for levels
    2 .. n_codes.

    Returns a dict of arrays shaped like gamma:
      mu, n   smooth count and escape index of the RADIAL escape (rho_n > 46),
              with the conventions of principal_escape
      nw      first level n with |Theta_n| > pi / (Re p - 1), 0 if none: from
              there on the angle only grows ("winding escape"); z rule only
      nu      0 if the pixel is resolved, else the level at which it stopped
              being (float: phase lost; exact / fixed: out of limbs)
      b       w_n / p^(n-1) at the last level reached (the escape level, or
              max_iter): the approximation of B = lim w_n / p^(n-1)
      rho, t  ln|z_n| and Theta_n / 2 pi mod 1 in (-1/2, 1/2] at that level
    """
    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    p = complex(p)
    if anchor not in ("z", "c"):
        raise ValueError("unknown anchor %r" % (anchor,))
    if backend not in ("float", "exact", "fixed"):
        raise ValueError("unknown backend %r" % (backend,))
    if anchor == "c" and backend != "float":
        raise ValueError("the c-anchored lift keeps its angle bounded: use backend='float'")
    big = g2.shape if full else (1, 1)
    out = {
        "mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
        "nw": np.empty(g2.shape, dtype=np.int32), "nu": np.empty(g2.shape, dtype=np.int32),
        "b": np.empty(big, dtype=np.complex128), "rho": np.empty(big, dtype=np.float64),
        "t": np.empty(big, dtype=np.float64),
    }
    codes = np.zeros((max(1, int(n_codes)),) + g2.shape, dtype=np.int8)
    band = band_half_width(p)
    if backend == "float":
        ts = float(THETA_SAFE if theta_safe is None else theta_safe)
        lifted_escape_kernel(g2, p, 0 if anchor == "z" else 1, int(max_iter), band, ts, bool(full),
                             out["mu"], out["n"], out["nw"], out["nu"], out["b"], out["rho"], out["t"], codes)
    else:
        from fractions import Fraction

        if p.real <= 0.0:
            raise ValueError("the exact backends need Re p > 0")
        finite = g2.imag[np.isfinite(g2.imag)]
        if finite.size and np.abs(finite).max() > 1e8:
            raise ValueError("Im gamma is too large for the sheet index of the start value")
        n_limbs = int((int(max_iter) * max(0.0, math.log2(p.real)) + 64.0) / LIMB_BITS) + 4
        if backend == "exact":
            fr = Fraction(p.real if exact_p is None else exact_p)
            if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
                raise ValueError("Re p is not a small fraction: pass exact_p=Fraction(a, b)")
            if abs(float(fr) - p.real) > 1e-12 * abs(p.real):
                raise ValueError("exact_p does not match p")
            a, b, p_re = int(fr.numerator), int(fr.denominator), float(fr)
            pc, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
        else:
            n_frac = n_limbs + 3
            big_p = _exact_real(p.real if exact_p is None else exact_p, LIMB_BITS * n_frac)
            if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - p.real) > 1e-12 * abs(p.real):
                raise ValueError("exact_p does not match p")
            limbs = []
            while big_p:
                limbs.append(big_p & LIMB_MASK)
                big_p >>= LIMB_BITS
            pc = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
            a, b, p_re, mode = 1, 1, p.real, 1
        lifted_escape_exact_kernel(g2, mode, a, b, pc, int(n_frac), p_re, p.imag, int(max_iter), n_limbs, band,
                                   bool(full), out["mu"], out["n"], out["nw"], out["nu"], out["b"], out["rho"],
                                   out["t"], codes)
    for key in ("mu", "n", "nw", "nu"):
        out[key] = out[key].reshape(shape)
    for key in ("b", "rho", "t"):
        out[key] = out[key].reshape(shape) if full else None
    if int(n_codes) > 0:
        out["codes"] = codes.reshape((codes.shape[0],) + shape)
    return out


def lift_side_codes(gamma, p, n_levels, backend="float", exact_p=None):
    """On which side of its cut the lift's logarithm lies, for w_2 .. w_L.

    The z-anchored rule takes w_{n+1} = p w_n + Log(1 + X_n) with the principal
    Log, so w_{n+1} is cut where 1 + X_n = z_{n+1} / z_n^p is negative real.
    Returns int8 of shape (L,) + gamma.shape; entry m - 1 belongs to w_m:
    +1 where Re(1 + X_{m-1}) < 0 and Im >= 0, -1 where Re < 0 and Im < 0, 0
    elsewhere (always 0 for w_1 and from the escape level on). Feed it to
    first_crossing_level: the result is the level of the first w that jumps
    between two neighbouring pixels (0 if none). With the float backend the
    codes are only meaningful inside the float64 horizon.
    """
    res = lifted_escape(gamma, p, int(n_levels), backend=backend, exact_p=exact_p, full=False,
                        n_codes=int(n_levels))
    return res["codes"]


def lift_classify(res):
    """Class map from the output of lifted_escape (z-anchored).

    0 trapped: no radial escape and the angle never left the band
    1 radial escape
    2 winding escape: no radial escape, but the angle left the band
    3 unresolved (nu > 0): nothing is known about the pixel
    """
    cls = np.where(res["n"] > 0, 1, np.where(res["nw"] > 0, 2, 0)).astype(np.uint8)
    cls[res["nu"] > 0] = 3
    return cls


def lift_orbit_mp(gamma, p, n_levels, dps=60, stop_at_escape=True):
    """mpmath reference of the pointwise z-anchored lift: [w_1, ..., w_m] as mpmath numbers.

    gamma: complex (taken as the binary number it is) or an mpmath number.
    p: a number, or anything _exact_real accepts by name ("phi", "plastic").
    Stops after the first w with Re w > ESCAPE_RHO unless stop_at_escape is
    False. dps must cover the size of Theta_n: about log10(|p|^n) + 20.
    """
    import mpmath as mp

    with mp.workdps(int(dps)):
        if isinstance(p, str):
            pm = mp.mpf(_exact_real(p, 4 * int(dps) + 64)) / mp.mpf(2) ** (4 * int(dps) + 64)
        elif isinstance(p, (mp.mpf, mp.mpc)):
            pm = p
        else:
            pm = mp.mpmathify(p)
        g = gamma if isinstance(gamma, (mp.mpf, mp.mpc)) else mp.mpmathify(complex(gamma))
        g = mp.mpc(g)
        ws = [g]
        for _ in range(int(n_levels) - 1):
            if stop_at_escape and ws[-1].real > ESCAPE_RHO:
                break
            u = pm * ws[-1]
            ws.append(u + mp.log(1 + mp.exp(g - u)))
        return ws


# --------------------------------------------------------------------------
# phase portraits (moved here from entry E2 in session E3)
# --------------------------------------------------------------------------

def phase_rgb(logabs, arg):
    """Phase portrait colours: hue is the argument, brightness steps at every doubling of the modulus.

    logabs = ln|z| and arg = any argument of z (unwrapped is fine), arrays of
    one shape. Non-finite input is grey. Returns float RGB, shape + (3,).
    """
    from matplotlib.colors import hsv_to_rgb

    hue = (np.asarray(arg, dtype=np.float64) / TWO_PI) % 1.0
    la = np.asarray(logabs, dtype=np.float64) / math.log(2.0)
    val = 0.62 + 0.38 * (la - np.floor(la))
    bad = ~np.isfinite(hue) | ~np.isfinite(val)
    rgb = hsv_to_rgb(np.stack([np.where(bad, 0.0, hue), np.full(hue.shape, 0.9), np.where(bad, 0.0, val)], axis=-1))
    rgb[bad] = 0.5
    return rgb


def show_as_jpeg(fig, name, quality=90):
    """Save a figure as PNG under results/fig and show it in the notebook as JPEG, then close it.

    Figures full of fine colour stripes take about four times the space as PNG.
    """
    import io

    import matplotlib.pyplot as plt

    path = save_fig(fig, name)
    buf = io.BytesIO()
    fig.savefig(buf, format="jpeg", dpi=100, bbox_inches="tight", pil_kwargs={"quality": quality})
    try:
        from IPython.display import Image as _Image
        _display(_Image(data=buf.getvalue(), format="jpeg"))
    except ImportError:
        pass
    plt.close(fig)
    return path


# --------------------------------------------------------------------------
# neighbour continuation on a grid (session E4)
# --------------------------------------------------------------------------
# A branch of the orbit on a grid is stored as an ITINERARY, one row of small
# integers per pixel: itin[j, i, n] is the sheet of L = w_(n+2) - p w_(n+1)
# relative to the pointwise z-anchored rule,
#     w_(n+2) = p w_(n+1) + Log(1 + X) + 2 pi i itin[j, i, n].
# All zeros is the lift of session E3. A change of itin[..., n] between two
# neighbouring pixels of one branch is a seam of level n + 2 (w_(n+2) jumps).
#
# Every way of propagating a branch from pixel to pixel is a spanning tree
# over the pixels (an order of visit and a parent for each pixel) plus a rule
# for the step from parent to child:
#   "substep"  adaptive continuation along the straight segment (the step of
#              continue_along_path), at most `budget` accepted steps per edge
#   "hybrid"   as "substep"; an edge that cannot be resolved within the budget
#              resets the child to the pointwise lift (itin = 0)
#   "naive"    one evaluation: every L on the sheet nearest the parent's L, up
#              to the parent's escape index; the z-anchored rule after it
#   "naive_w"  the same with w itself kept nearest the parent's w (the literal
#              proposal; it fails where the angle grows)
# The decisions are taken in float64. A level whose phase is needed after
# |p Theta| has passed `theta_safe` is not trusted: the itinerary is cut there
# (n_trust) and the pointwise rule is used from that level on.

MARCH_THETA_SAFE = math.exp(24.0)     # phase error below 3e-6 rad at the last trusted level
MARCH_OK, MARCH_UNRESOLVED, MARCH_CENTRE, MARCH_RESET, MARCH_SEED, MARCH_OVERFLOW = 0, 1, 2, 3, 4, 5
MARCH_RULES = {"substep": 0, "naive": 1, "hybrid": 2, "naive_w": 3}


@njit(cache=True)
def _branch_state(g, p, mode, n_known, l_prev, w_prev, itin_in, theta_safe, w, dw, ell, s, itin):
    """Branch state at gamma = g. The twin of _lift_state with three ways of choosing the sheets.

    mode 0: L_n on the sheet nearest l_prev[n] for n < n_known, the z-anchored rule after that.
    mode 1: the sheets itin_in[n] (rebuilds a stored branch; the arithmetic is that of mode 0).
    mode 2: w_(n+1) on the sheet nearest w_prev[n + 1] for n < n_known, the z-anchored rule after.
    Fills w, dw (length N), ell, s = |dL / dgamma| and itin (length N - 1).
    Returns (fine, n_ok): fine is False when a value is not finite; n_ok is the number of
    leading entries of ell whose phase is trusted in float64 (N - 1 if all are).
    """
    n_lev = w.shape[0]
    w[0] = g
    dw[0] = 1.0
    fine = True
    n_ok = n_lev - 1
    for n in range(n_lev - 1):
        u = p * w[n]
        d = g - u
        if d.real > 36.0:
            e = np.exp(-d)
            v = complex(d.real, d.imag - TWO_PI * np.ceil((d.imag - np.pi) / TWO_PI)) + e
            q = 1.0 / (1.0 + e)
        else:
            x = np.exp(d)
            if d.real < -36.0:
                v = x
            else:
                v = np.log(1.0 + x)
            q = x / (1.0 + x)
        if n_ok == n_lev - 1 and d.real >= -36.0 and np.abs(u.imag) > theta_safe:
            n_ok = n
        if mode == 1:
            k = float(itin_in[n])
        elif n >= n_known:
            k = 0.0
        elif mode == 0:
            k = np.floor((l_prev[n].imag - v.imag) / TWO_PI + 0.5)
        else:
            k = np.floor((w_prev[n + 1].imag - (u.imag + v.imag)) / TWO_PI + 0.5)
        v = complex(v.real, v.imag + TWO_PI * k)
        dl = q * (1.0 - p * dw[n])
        ell[n] = v
        s[n] = np.abs(dl)
        itin[n] = k
        w[n + 1] = u + v
        dw[n + 1] = p * dw[n] + dl
        if not (np.isfinite(v.real) and np.isfinite(v.imag) and np.isfinite(s[n])):
            fine = False
    return fine, n_ok


@njit(cache=True)
def _edge_step(ga, gb, p, tol, h_min, budget, theta_safe, n_ok, w, dw, ell, s, itin, wt, dwt, ellt, st, itint,
               dummy_w, dummy_i):
    """Continue the state (w, dw, ell, s, itin) from ga to gb along the straight segment.

    The step of continue_kernel for one segment: halve until every trusted level n has
    |dL_n / dgamma| |step| <= tol at both ends and |Delta L_n| <= 2 tol. When that cannot be
    had (more than `budget` accepted steps, or a step below h_min of the segment), the rest of
    the segment is taken in one unchecked step. Returns (failed, fine, n_ok, accepted, evaluations).
    """
    n_l = ell.shape[0]
    seg = gb - ga
    length = np.abs(seg)
    t = 0.0
    h = 1.0
    count = 0
    n_eval = 0
    failed = False
    fine = True
    while t < 1.0:
        if failed or t + h > 1.0:
            h = 1.0 - t
        tt = t + h
        gt = gb if tt >= 1.0 else ga + tt * seg
        fine, n_ok_t = _branch_state(gt, p, 0, n_l, ell, dummy_w, dummy_i, theta_safe, wt, dwt, ellt, st, itint)
        n_eval += 1
        accept = fine
        if accept:
            dg = length * h
            for n in range(min(n_ok, n_ok_t)):
                if s[n] * dg > tol or st[n] * dg > tol or np.abs(ellt[n] - ell[n]) > 2.0 * tol:
                    accept = False
                    break
        if (not failed) and (not accept) and h > h_min and count < budget:
            h = 0.5 * h
            continue
        if not accept:
            failed = True
        w[:] = wt
        dw[:] = dwt
        ell[:] = ellt
        s[:] = st
        itin[:] = itint
        n_ok = min(n_ok, n_ok_t)
        t = tt
        count += 1
        h = 2.0 * h
    return failed, fine, n_ok, count, n_eval


@njit(cache=True)
def march_kernel(gamma, p, order, parent, rule, tol, max_halvings, budget, theta_safe, known_rho,
                 itin, substeps, evals, status, n_trust, geff):
    """Propagate a branch over a grid along a spanning tree. Fills the output arrays (see march_branch)."""
    ny, nx = gamma.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    w = np.empty(n_lev, dtype=np.complex128)
    dw = np.empty(n_lev, dtype=np.complex128)
    ell = np.empty(n_l, dtype=np.complex128)
    s = np.empty(n_l, dtype=np.float64)
    kk = np.empty(n_l, dtype=np.float64)
    wt = np.empty(n_lev, dtype=np.complex128)
    dwt = np.empty(n_lev, dtype=np.complex128)
    ellt = np.empty(n_l, dtype=np.complex128)
    st = np.empty(n_l, dtype=np.float64)
    kt = np.empty(n_l, dtype=np.float64)
    dummy_w = np.zeros(n_lev, dtype=np.complex128)
    dummy_l = np.zeros(n_l, dtype=np.complex128)
    dummy_i = np.zeros(n_l, dtype=np.int8)
    h_min = 2.0 ** (-max_halvings)
    for q in range(order.shape[0]):
        idx = order[q]
        j = idx // nx
        i = idx - j * nx
        g = gamma[j, i]
        geff[j, i] = g
        par = parent[idx]
        fine = False
        n_ok = 0
        if par >= 0:
            pj = par // nx
            pi_ = par - pj * nx
            ga = geff[pj, pi_]
            fine, n_ok = _branch_state(ga, p, 1, n_l, dummy_l, dummy_w, itin[pj, pi_], theta_safe, w, dw, ell, s, kk)
            n_ok = min(n_ok, n_trust[pj, pi_])
            if fine and np.isfinite(g.imag):           # the child on the sheet of gamma nearest the parent's
                g = complex(g.real, g.imag + TWO_PI * np.floor((ga.imag - g.imag) / TWO_PI + 0.5))
                geff[j, i] = g
        if not fine:                                   # a seed, or a parent that sits on a centre
            fine, n_ok = _branch_state(g, p, 1, n_l, dummy_l, dummy_w, dummy_i, theta_safe, w, dw, ell, s, kk)
            for n in range(n_l):
                itin[j, i, n] = 0
            substeps[j, i] = 0
            evals[j, i] = 1 if par < 0 else 2
            status[j, i] = MARCH_SEED if par < 0 else MARCH_CENTRE
            n_trust[j, i] = n_ok
            continue
        n_eval = 1
        count = 1
        failed = False
        if rule == 1 or rule == 3:                     # naive: one evaluation, the parent's data up to its escape
            n_known = n_l
            for n in range(n_lev):
                if w[n].real > known_rho:
                    n_known = n
                    break
            fine, n_ok_t = _branch_state(g, p, 0 if rule == 1 else 2, n_known, ell, w, dummy_i, theta_safe,
                                         wt, dwt, ellt, st, kt)
            n_eval += 1
            n_ok = min(n_ok, n_ok_t)
            kk[:] = kt
        else:
            failed, fine, n_ok, count, more = _edge_step(geff[pj, pi_], g, p, tol, h_min, budget, theta_safe, n_ok,
                                                         w, dw, ell, s, kk, wt, dwt, ellt, st, kt, dummy_w, dummy_i)
            n_eval += more
        code = MARCH_OK
        if not fine:
            code = MARCH_CENTRE
        elif failed:
            code = MARCH_RESET if rule == 2 else MARCH_UNRESOLVED
        if code == MARCH_OK or code == MARCH_UNRESOLVED:
            for n in range(n_ok):
                if np.abs(kk[n]) > 127.0:
                    code = MARCH_OVERFLOW
        if code == MARCH_OK or code == MARCH_UNRESOLVED:
            for n in range(n_l):
                itin[j, i, n] = np.int8(kk[n]) if n < n_ok else 0
        else:                                          # fall back to the pointwise lift at this pixel
            fine, n_ok = _branch_state(g, p, 1, n_l, dummy_l, dummy_w, dummy_i, theta_safe, wt, dwt, ellt, st, kt)
            n_eval += 1
            for n in range(n_l):
                itin[j, i, n] = 0
        substeps[j, i] = count
        evals[j, i] = n_eval
        status[j, i] = code
        n_trust[j, i] = n_ok


def march_branch(gamma, p, n_levels, order, parent, rule="substep", tol=0.25, budget=64, max_halvings=40,
                 theta_safe=None, known_rho=ESCAPE_RHO):
    """Propagate a branch of the orbit over a grid, pixel to pixel, along a spanning tree.

    gamma: (ny, nx) complex grid of log c. A seed stays on the sheet it is given on; every
    other pixel is moved to the sheet of gamma nearest its parent's, so a grid of the c-plane
    (pass np.log(c)) is carried around the origin correctly. p: exponent. n_levels = N: the
    branch carries w_1 .. w_N.
    order, parent: the tree, from tree_sweep, tree_bfs or tree_priority. order lists the flat
    pixel indices in the order of visit; parent[idx] is the flat index of the pixel a pixel is
    continued from (it must come earlier in order), or -1 for a seed. A seed takes the
    pointwise z-anchored lift.
    rule: "substep", "hybrid", "naive" or "naive_w" (see the comment above). tol is the
    step tolerance of continue_along_path. budget: the most accepted steps per edge;
    budget = 0 is one unchecked evaluation with all of the parent's levels.
    known_rho (naive rules only): the parent's orbit counts as known up to its first level
    with ln|z| above this (default: the escape radius; ln 2 mimics a classic bailout).

    Returns a dict:
      itin      int8 (ny, nx, N - 1), the branch (zeros beyond n_trust)
      substeps  accepted steps on the edge from the parent (0 for a seed)
      evals     orbit evaluations spent on the pixel (the pointwise lift costs 1)
      status    MARCH_OK, MARCH_UNRESOLVED (the edge could not be resolved, the value is the
                unchecked nearest sheet), MARCH_CENTRE (not finite: the lift is used),
                MARCH_RESET (hybrid: unresolved, reset to the lift), MARCH_SEED,
                MARCH_OVERFLOW (a sheet beyond +-127: the lift is used)
      n_trust   number of leading itinerary entries that are trusted (N - 1 if all)
      gamma     the grid on the cover: the input, each pixel on the sheet it was reached on.
                Pass this, not the input, to branch_escape and branch_seam_levels.
    """
    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    if gamma.ndim != 2:
        raise ValueError("gamma must be a 2-D grid")
    if rule not in MARCH_RULES:
        raise ValueError("unknown rule %r" % (rule,))
    n_lev = int(n_levels)
    if n_lev < 2:
        raise ValueError("need at least two levels")
    ny, nx = gamma.shape
    order = np.ascontiguousarray(np.asarray(order, dtype=np.int64).ravel())
    parent = np.ascontiguousarray(np.asarray(parent, dtype=np.int64).ravel())
    if parent.size != ny * nx or order.size > ny * nx:
        raise ValueError("order and parent do not fit the grid")
    out = {"itin": np.zeros((ny, nx, n_lev - 1), dtype=np.int8), "substeps": np.zeros((ny, nx), dtype=np.int32),
           "evals": np.zeros((ny, nx), dtype=np.int32), "status": np.full((ny, nx), MARCH_SEED, dtype=np.uint8),
           "n_trust": np.zeros((ny, nx), dtype=np.int16), "gamma": gamma.copy()}
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    march_kernel(gamma, complex(p), order, parent, MARCH_RULES[rule], float(tol), int(max_halvings), int(budget), ts,
                 float(known_rho), out["itin"], out["substeps"], out["evals"], out["status"], out["n_trust"], out["gamma"])
    return out


FLOOD_KEYS = {"count": (0, 1.0), "-count": (0, -1.0), "de": (1, 1.0), "-de": (1, -1.0)}


@njit(cache=True)
def _orbit_key(w, dw, lnp, kind):
    """Escape count (kind 0) or gamma-plane distance estimate (kind 1) of a float64 state.

    An orbit that does not escape within the levels of the state counts as 1e9 and has the
    distance 0.
    """
    for n in range(w.shape[0]):
        if w[n].real > ESCAPE_RHO:
            if kind == 0:
                return (n + 1) - np.log(min(w[n].real, 1e300) / ESCAPE_RHO) / lnp
            a = np.abs(dw[n])
            if a > 0.0 and np.isfinite(a):
                return w[n].real / a
            return 0.0
    return 1e9 if kind == 0 else 0.0


@njit(cache=True)
def flood_kernel(gamma, p, seeds, kind, sign, tol, max_halvings, budget, theta_safe,
                 itin, substeps, evals, status, n_trust, geff, order, parent, key_out):
    """Fast marching: flood from the seeds, always taking the reached pixel with the smallest key."""
    ny, nx = gamma.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    lnp = np.log(np.abs(p))
    w = np.empty(n_lev, dtype=np.complex128)
    dw = np.empty(n_lev, dtype=np.complex128)
    ell = np.empty(n_l, dtype=np.complex128)
    s = np.empty(n_l, dtype=np.float64)
    kk = np.empty(n_l, dtype=np.float64)
    w2 = np.empty(n_lev, dtype=np.complex128)
    dw2 = np.empty(n_lev, dtype=np.complex128)
    ell2 = np.empty(n_l, dtype=np.complex128)
    s2 = np.empty(n_l, dtype=np.float64)
    k2 = np.empty(n_l, dtype=np.float64)
    wt = np.empty(n_lev, dtype=np.complex128)
    dwt = np.empty(n_lev, dtype=np.complex128)
    ellt = np.empty(n_l, dtype=np.complex128)
    st = np.empty(n_l, dtype=np.float64)
    kt = np.empty(n_l, dtype=np.float64)
    dummy_w = np.zeros(n_lev, dtype=np.complex128)
    dummy_l = np.zeros(n_l, dtype=np.complex128)
    dummy_i = np.zeros(n_l, dtype=np.int8)
    h_min = 2.0 ** (-max_halvings)
    state = np.zeros(ny * nx, dtype=np.uint8)          # 0 not reached, 1 offered, 2 done, 3 seed
    heap = [(0.0, np.int64(0))]
    heap.pop()
    for q in range(seeds.shape[0]):
        sd = seeds[q]
        j = sd // nx
        i = sd - j * nx
        g = gamma[j, i]
        if state[sd] != 0 or not (np.isfinite(g.real) and np.isfinite(g.imag)):
            continue
        fine, n_ok = _branch_state(g, p, 1, n_l, dummy_l, dummy_w, dummy_i, theta_safe, w, dw, ell, s, kk)
        state[sd] = 3
        parent[sd] = -1
        key_out[j, i] = sign * _orbit_key(w, dw, lnp, kind)
        status[j, i] = MARCH_SEED if fine else MARCH_CENTRE
        n_trust[j, i] = n_ok
        evals[j, i] = 1
        heapq.heappush(heap, (-np.inf, sd))            # seeds first
    count = 0
    while len(heap) > 0:
        kv, idx = heapq.heappop(heap)
        if state[idx] == 2:
            continue
        state[idx] = 2
        order[count] = idx
        count += 1
        j = idx // nx
        i = idx - j * nx
        g0 = geff[j, i]
        fine0, n_ok0 = _branch_state(g0, p, 1, n_l, dummy_l, dummy_w, itin[j, i], theta_safe, w, dw, ell, s, kk)
        n_ok0 = min(n_ok0, n_trust[j, i])
        evals[j, i] += 1
        for d in range(4):
            jj = j + (1 if d == 1 else (-1 if d == 3 else 0))
            ii = i + (1 if d == 0 else (-1 if d == 2 else 0))
            if jj < 0 or jj >= ny or ii < 0 or ii >= nx:
                continue
            nb = jj * nx + ii
            if state[nb] >= 2:
                continue
            gb = gamma[jj, ii]
            if not (np.isfinite(gb.real) and np.isfinite(gb.imag)):
                continue
            code = MARCH_CENTRE
            cnt = 0
            n_ok = 0
            gc = gb
            if fine0:
                gc = complex(gb.real, gb.imag + TWO_PI * np.floor((g0.imag - gb.imag) / TWO_PI + 0.5))
                w2[:] = w
                dw2[:] = dw
                ell2[:] = ell
                s2[:] = s
                k2[:] = kk
                failed, fine, n_ok, cnt, more = _edge_step(g0, gc, p, tol, h_min, budget, theta_safe, n_ok0,
                                                           w2, dw2, ell2, s2, k2, wt, dwt, ellt, st, kt, dummy_w, dummy_i)
                evals[jj, ii] += more
                if fine:
                    code = MARCH_UNRESOLVED if failed else MARCH_OK
                    for n in range(n_ok):
                        if np.abs(k2[n]) > 127.0:
                            code = MARCH_OVERFLOW
            if code != MARCH_OK and code != MARCH_UNRESOLVED:      # offer the pointwise lift instead
                fine, n_ok = _branch_state(gc, p, 1, n_l, dummy_l, dummy_w, dummy_i, theta_safe, w2, dw2, ell2, s2, k2)
                evals[jj, ii] += 1
            key = sign * _orbit_key(w2, dw2, lnp, kind)
            better = state[nb] == 0
            if not better:
                old_good = status[jj, ii] == MARCH_OK
                new_good = code == MARCH_OK
                better = (new_good and not old_good) or (new_good == old_good and key < key_out[jj, ii])
            if better:
                state[nb] = 1
                for n in range(n_l):
                    itin[jj, ii, n] = np.int8(k2[n]) if (n < n_ok and code <= MARCH_UNRESOLVED) else 0
                geff[jj, ii] = gc
                status[jj, ii] = code
                n_trust[jj, ii] = n_ok
                substeps[jj, ii] = cnt
                parent[nb] = idx
                key_out[jj, ii] = key
                heapq.heappush(heap, (key, np.int64(nb)))
    return count


def march_flood(gamma, p, n_levels, seeds, key="count", tol=0.25, budget=64, max_halvings=40, theta_safe=None):
    """Fast marching: propagate a branch from the seed pixels, in the order of a key of the branch itself.

    Each flooded pixel offers its branch, continued along the edge (rule "substep" of
    march_branch), to its 4-neighbours; a pixel keeps the offer with the smallest key (a
    resolved offer beats an unresolved one) and the reached pixel with the smallest key is
    flooded next. The key is computed from the offered branch, in float64, within n_levels:
      "count"   escape count, lowest first: from the exterior inwards
      "-count"  highest first: from the inside outwards
      "-de"     distance estimate rho / |W'|, largest first: from the exterior inwards
      "de"      smallest first: from the inside outwards
    seeds: flat pixel indices; they take the pointwise lift and are flooded first.
    Returns the dict of march_branch plus `order`, `parent` (the tree that was grown) and
    `key` (ny, nx). A pixel with a non-finite gamma is never reached (status MARCH_CENTRE).
    """
    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    if gamma.ndim != 2:
        raise ValueError("gamma must be a 2-D grid")
    if key not in FLOOD_KEYS:
        raise ValueError("unknown key %r" % (key,))
    n_lev = int(n_levels)
    if n_lev < 2:
        raise ValueError("need at least two levels")
    ny, nx = gamma.shape
    seeds = np.ascontiguousarray(np.asarray(seeds, dtype=np.int64).ravel())
    if seeds.size == 0 or seeds.min() < 0 or seeds.max() >= ny * nx:
        raise ValueError("seeds must be flat pixel indices of the grid")
    out = {"itin": np.zeros((ny, nx, n_lev - 1), dtype=np.int8), "substeps": np.zeros((ny, nx), dtype=np.int32),
           "evals": np.zeros((ny, nx), dtype=np.int32), "status": np.full((ny, nx), MARCH_CENTRE, dtype=np.uint8),
           "n_trust": np.zeros((ny, nx), dtype=np.int16), "gamma": gamma.copy(),
           "key": np.full((ny, nx), np.nan, dtype=np.float64)}
    order = np.empty(ny * nx, dtype=np.int64)
    parent = np.full(ny * nx, -1, dtype=np.int64)
    kind, sign = FLOOD_KEYS[key]
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    count = flood_kernel(gamma, complex(p), seeds, kind, sign, float(tol), int(max_halvings), int(budget), ts,
                         out["itin"], out["substeps"], out["evals"], out["status"], out["n_trust"], out["gamma"],
                         order, parent, out["key"])
    out["order"] = order[:count].copy()
    out["parent"] = parent
    return out


@njit(parallel=True, cache=True)
def refine_kernel(gamma_lo, itin_lo, n_trust_lo, gamma_hi, p, factor, tol, max_halvings, budget, theta_safe,
                  itin, status, n_trust, geff):
    ny, nx = gamma_hi.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    h_min = 2.0 ** (-max_halvings)
    for j in prange(ny):
        w = np.empty(n_lev, dtype=np.complex128)
        dw = np.empty(n_lev, dtype=np.complex128)
        ell = np.empty(n_l, dtype=np.complex128)
        s = np.empty(n_l, dtype=np.float64)
        kk = np.empty(n_l, dtype=np.float64)
        wt = np.empty(n_lev, dtype=np.complex128)
        dwt = np.empty(n_lev, dtype=np.complex128)
        ellt = np.empty(n_l, dtype=np.complex128)
        st = np.empty(n_l, dtype=np.float64)
        kt = np.empty(n_l, dtype=np.float64)
        dummy_w = np.zeros(n_lev, dtype=np.complex128)
        dummy_l = np.zeros(n_l, dtype=np.complex128)
        dummy_i = np.zeros(n_l, dtype=np.int8)
        pj = j // factor
        for i in range(nx):
            pi_ = i // factor
            g = gamma_hi[j, i]
            ga = gamma_lo[pj, pi_]
            fine, n_ok = _branch_state(ga, p, 1, n_l, dummy_l, dummy_w, itin_lo[pj, pi_], theta_safe, w, dw, ell, s, kk)
            n_ok = min(n_ok, n_trust_lo[pj, pi_])
            failed = False
            if fine and np.isfinite(g.imag):
                g = complex(g.real, g.imag + TWO_PI * np.floor((ga.imag - g.imag) / TWO_PI + 0.5))
                failed, fine, n_ok, count, more = _edge_step(ga, g, p, tol, h_min, budget, theta_safe, n_ok,
                                                             w, dw, ell, s, kk, wt, dwt, ellt, st, kt, dummy_w, dummy_i)
            code = MARCH_OK
            if not fine:
                code = MARCH_CENTRE
            elif failed:
                code = MARCH_UNRESOLVED
            else:
                for n in range(n_ok):
                    if np.abs(kk[n]) > 127.0:
                        code = MARCH_OVERFLOW
            if code == MARCH_OK or code == MARCH_UNRESOLVED:
                for n in range(n_l):
                    itin[j, i, n] = np.int8(kk[n]) if n < n_ok else 0
            else:
                fine, n_ok = _branch_state(g, p, 1, n_l, dummy_l, dummy_w, dummy_i, theta_safe, wt, dwt, ellt, st, kt)
                for n in range(n_l):
                    itin[j, i, n] = 0
            geff[j, i] = g
            status[j, i] = code
            n_trust[j, i] = n_ok


def refine_branch(gamma_lo, itin_lo, gamma_hi, p, n_trust_lo=None, tol=0.25, budget=64, max_halvings=40,
                  theta_safe=None):
    """The same branch on a finer grid: every fine pixel is continued from the coarse pixel it lies in.

    gamma_lo: the coarse grid on the cover (the `gamma` of march_branch), itin_lo its branch;
    gamma_hi: a grid of exactly `factor` times the resolution (factor = 2, 3, ...). The seams
    of the coarse branch stay where they are, between the coarse pixels, so
    cut_metric(mu_lo, mu_hi) scores one and the same function at both resolutions.
    Returns a dict with itin, status, n_trust and gamma, as march_branch does.
    """
    gamma_lo = np.ascontiguousarray(np.asarray(gamma_lo, dtype=np.complex128))
    gamma_hi = np.ascontiguousarray(np.asarray(gamma_hi, dtype=np.complex128))
    itin_lo = np.ascontiguousarray(np.asarray(itin_lo, dtype=np.int8))
    ny, nx = gamma_lo.shape
    factor = gamma_hi.shape[0] // max(1, ny)
    if factor < 1 or gamma_hi.shape != (factor * ny, factor * nx) or itin_lo.shape[:2] != (ny, nx):
        raise ValueError("gamma_hi must be a whole multiple of the coarse grid")
    if n_trust_lo is None:
        n_trust_lo = np.full((ny, nx), itin_lo.shape[2], dtype=np.int16)
    n_trust_lo = np.ascontiguousarray(np.asarray(n_trust_lo, dtype=np.int16))
    out = {"itin": np.zeros(gamma_hi.shape + (itin_lo.shape[2],), dtype=np.int8),
           "status": np.zeros(gamma_hi.shape, dtype=np.uint8), "n_trust": np.zeros(gamma_hi.shape, dtype=np.int16),
           "gamma": gamma_hi.copy()}
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    refine_kernel(gamma_lo, itin_lo, n_trust_lo, gamma_hi, complex(p), int(factor), float(tol), int(max_halvings),
                  int(budget), ts, out["itin"], out["status"], out["n_trust"], out["gamma"])
    return out


def tree_sweep(shape, towards="left"):
    """Tree of a sweep: every pixel is continued from its neighbour on the side the sweep comes from.

    towards "left": seeds are the right column and each row is marched from right to left
    (in the gamma-plane: along rays from infinity). Also "right", "down", "up".
    Returns (order, parent) for march_branch.
    """
    ny, nx = int(shape[0]), int(shape[1])
    idx = np.arange(ny * nx, dtype=np.int64).reshape(ny, nx)
    parent = np.full((ny, nx), -1, dtype=np.int64)
    if towards == "left":
        parent[:, :-1] = idx[:, 1:]
        order = idx[:, ::-1].ravel()
    elif towards == "right":
        parent[:, 1:] = idx[:, :-1]
        order = idx.ravel()
    elif towards == "down":
        parent[:-1, :] = idx[1:, :]
        order = idx[::-1, :].ravel()
    elif towards == "up":
        parent[1:, :] = idx[:-1, :]
        order = idx.ravel()
    else:
        raise ValueError("unknown direction %r" % (towards,))
    return np.ascontiguousarray(order), parent.ravel()


@njit(cache=True)
def _tree_bfs_kernel(ny, nx, seeds, order, parent):
    seen = np.zeros(ny * nx, dtype=np.uint8)
    head = 0
    tail = 0
    for k in range(seeds.shape[0]):
        if seen[seeds[k]] == 0:
            seen[seeds[k]] = 1
            parent[seeds[k]] = -1
            order[tail] = seeds[k]
            tail += 1
    while head < tail:
        idx = order[head]
        head += 1
        j = idx // nx
        i = idx - j * nx
        for d in range(4):
            jj = j + (1 if d == 1 else (-1 if d == 3 else 0))
            ii = i + (1 if d == 0 else (-1 if d == 2 else 0))
            if jj < 0 or jj >= ny or ii < 0 or ii >= nx:
                continue
            nb = jj * nx + ii
            if seen[nb] == 0:
                seen[nb] = 1
                parent[nb] = idx
                order[tail] = nb
                tail += 1
    return tail


def tree_bfs(shape, seeds):
    """Breadth-first tree from the seed pixels (flat indices): each pixel is continued from the
    4-neighbour that reached it first. Returns (order, parent) for march_branch."""
    ny, nx = int(shape[0]), int(shape[1])
    seeds = np.ascontiguousarray(np.asarray(seeds, dtype=np.int64).ravel())
    if seeds.size == 0 or seeds.min() < 0 or seeds.max() >= ny * nx:
        raise ValueError("seeds must be flat pixel indices of the grid")
    order = np.empty(ny * nx, dtype=np.int64)
    parent = np.full(ny * nx, -1, dtype=np.int64)
    _tree_bfs_kernel(ny, nx, seeds, order, parent)
    return order, parent


@njit(cache=True)
def _tree_priority_kernel(key, seeds, order, parent):
    ny, nx = key.shape
    state = np.zeros(ny * nx, dtype=np.uint8)          # 0 unseen, 1 queued, 2 done
    heap = [(0.0, np.int64(0))]
    heap.pop()
    for k in range(seeds.shape[0]):
        sd = seeds[k]
        if state[sd] == 0:
            state[sd] = 3                              # a seed in the queue
            heapq.heappush(heap, (key[sd // nx, sd - (sd // nx) * nx], sd))
    count = 0
    while len(heap) > 0:
        kv, idx = heapq.heappop(heap)
        j = idx // nx
        i = idx - j * nx
        best = -1
        best_key = np.inf
        for d in range(4):
            jj = j + (1 if d == 1 else (-1 if d == 3 else 0))
            ii = i + (1 if d == 0 else (-1 if d == 2 else 0))
            if jj < 0 or jj >= ny or ii < 0 or ii >= nx:
                continue
            nb = jj * nx + ii
            if state[nb] == 2:
                if best < 0 or key[jj, ii] < best_key:
                    best = nb
                    best_key = key[jj, ii]
            elif state[nb] == 0:
                state[nb] = 1
                heapq.heappush(heap, (key[jj, ii], np.int64(nb)))
        parent[idx] = -1 if state[idx] == 3 else best
        state[idx] = 2
        order[count] = idx
        count += 1
    return count


def tree_priority(key, seeds):
    """Flood from the seed pixels in the order of a key ("fast marching").

    key: (ny, nx) real array; among the pixels that touch the flooded region the one with the
    smallest key is taken next (NaN counts as the largest). Its parent is the flooded
    4-neighbour with the smallest key. With key = escape count the flood runs from the
    exterior inwards; with key = -count from the deepest pixel outwards.
    Returns (order, parent) for march_branch.
    """
    key = np.asarray(key, dtype=np.float64)
    if key.ndim != 2:
        raise ValueError("key must be a 2-D array")
    key = np.ascontiguousarray(np.where(np.isnan(key), np.inf, key))
    ny, nx = key.shape
    seeds = np.ascontiguousarray(np.asarray(seeds, dtype=np.int64).ravel())
    if seeds.size == 0 or seeds.min() < 0 or seeds.max() >= ny * nx:
        raise ValueError("seeds must be flat pixel indices of the grid")
    order = np.empty(ny * nx, dtype=np.int64)
    parent = np.full(ny * nx, -1, dtype=np.int64)
    _tree_priority_kernel(key, seeds, order, parent)
    return order, parent


@njit(cache=True)
def _tree_inherit_kernel(order, parent, flag, out):
    for q in range(order.shape[0]):
        idx = order[q]
        par = parent[idx]
        out[idx] = flag[idx] or (par >= 0 and out[par])


def tree_inherit(order, parent, flag):
    """Which pixels have a flagged pixel on their path from the seed (themselves included).

    flag: boolean array, one entry per pixel (any shape with ny * nx entries). Returns a boolean
    array of the same shape. With flag = (status == MARCH_UNRESOLVED) the result marks the
    pixels whose branch was handed down through an unresolved step.
    """
    flag = np.asarray(flag, dtype=np.bool_)
    out = np.zeros(flag.size, dtype=np.bool_)
    _tree_inherit_kernel(np.ascontiguousarray(np.asarray(order, dtype=np.int64).ravel()),
                         np.ascontiguousarray(np.asarray(parent, dtype=np.int64).ravel()),
                         np.ascontiguousarray(flag.ravel()), out)
    return out.reshape(flag.shape)


def tree_edges(shape, parent):
    """Edge masks of a tree: (tree_h, tree_v), True where the two pixels of a 4-neighbour edge are
    parent and child. Shapes (ny, nx - 1) and (ny - 1, nx), as the masks of cut_metric."""
    ny, nx = int(shape[0]), int(shape[1])
    par = np.asarray(parent, dtype=np.int64).reshape(ny, nx)
    idx = np.arange(ny * nx, dtype=np.int64).reshape(ny, nx)
    tree_h = (par[:, :-1] == idx[:, 1:]) | (par[:, 1:] == idx[:, :-1])
    tree_v = (par[:-1, :] == idx[1:, :]) | (par[1:, :] == idx[:-1, :])
    return tree_h, tree_v


def branch_state(gamma, p, itin, theta_safe=None):
    """The branch with a given itinerary at one point: (w, dw, ell, n_ok).

    itin: N - 1 integers (a pixel's row of march_branch's `itin`). w, dw have length N,
    ell = L (length N - 1); n_ok is the number of leading L that float64 can be trusted for.
    """
    itin = np.ascontiguousarray(np.asarray(itin, dtype=np.int8).ravel())
    n_l = itin.size
    w = np.empty(n_l + 1, dtype=np.complex128)
    dw = np.empty(n_l + 1, dtype=np.complex128)
    ell = np.empty(n_l, dtype=np.complex128)
    s = np.empty(n_l, dtype=np.float64)
    kk = np.empty(n_l, dtype=np.float64)
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    _, n_ok = _branch_state(complex(gamma), complex(p), 1, n_l, ell, w, itin, ts, w, dw, ell, s, kk)
    return w, dw, ell, int(n_ok)


@njit(parallel=True, cache=True)
def branch_seam_kernel(gamma, p, itin, n_trust, tol, max_halvings, budget, theta_safe, lvl_h, lvl_v, zl_h, zl_v):
    """Seams of a stored branch on the horizontal and vertical pixel edges (see branch_seam_levels)."""
    ny, nx = gamma.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    h_min = 2.0 ** (-max_halvings)
    for j in prange(ny):
        w = np.empty(n_lev, dtype=np.complex128)
        dw = np.empty(n_lev, dtype=np.complex128)
        ell = np.empty(n_l, dtype=np.complex128)
        s = np.empty(n_l, dtype=np.float64)
        kk = np.empty(n_l, dtype=np.float64)
        w2 = np.empty(n_lev, dtype=np.complex128)
        dw2 = np.empty(n_lev, dtype=np.complex128)
        ell2 = np.empty(n_l, dtype=np.complex128)
        s2 = np.empty(n_l, dtype=np.float64)
        k2 = np.empty(n_l, dtype=np.float64)
        wt = np.empty(n_lev, dtype=np.complex128)
        dwt = np.empty(n_lev, dtype=np.complex128)
        ellt = np.empty(n_l, dtype=np.complex128)
        st = np.empty(n_l, dtype=np.float64)
        kt = np.empty(n_l, dtype=np.float64)
        dummy_w = np.zeros(n_lev, dtype=np.complex128)
        dummy_l = np.zeros(n_l, dtype=np.complex128)
        dummy_i = np.zeros(n_l, dtype=np.int8)
        for i in range(nx):
            fine_a, n_ok_a = _branch_state(gamma[j, i], p, 1, n_l, dummy_l, dummy_w, itin[j, i], theta_safe,
                                           w, dw, ell, s, kk)
            n_ok_a = min(n_ok_a, n_trust[j, i])
            for e in range(2):
                jb = j + e
                ib = i + 1 - e
                if jb >= ny or ib >= nx:
                    continue
                lvl = 0
                zl = 0
                gb = gamma[jb, ib]
                if not (fine_a and np.isfinite(gb.imag)):
                    lvl = -1
                else:
                    w2[:] = w
                    dw2[:] = dw
                    ell2[:] = ell
                    s2[:] = s
                    k2[:] = kk
                    turn = np.floor((gamma[j, i].imag - gb.imag) / TWO_PI + 0.5)
                    gc = complex(gb.real, gb.imag + TWO_PI * turn)      # b on the sheet reached from a
                    failed, fine, n_ok, count, more = _edge_step(gamma[j, i], gc, p, tol, h_min, budget,
                                                                 theta_safe, n_ok_a, w2, dw2, ell2, s2, k2,
                                                                 wt, dwt, ellt, st, kt, dummy_w, dummy_i)
                    if failed or not fine:
                        lvl = -1
                    else:
                        n_cmp = min(n_ok, n_trust[jb, ib])
                        delta = turn + 0.0j            # (w_a continued to b - w_b) / 2 pi i at the current level
                        if turn != 0.0:                # w_1 = gamma itself is on another sheet: rebuild b
                            lvl = 1
                            fine_b, n_ok_b = _branch_state(gb, p, 1, n_l, dummy_l, dummy_w, itin[jb, ib], theta_safe,
                                                           wt, dwt, ellt, st, kt)
                            n_cmp = min(n_cmp, n_ok_b)
                        for n in range(n_cmp):
                            if turn != 0.0:
                                diff = np.floor((ell2[n].imag - ellt[n].imag) / TWO_PI + 0.5)
                            else:
                                diff = k2[n] - itin[jb, ib, n]
                            delta = p * delta + diff
                            if lvl == 0 and diff != 0.0:
                                lvl = n + 2
                            if zl == 0 and np.abs(delta - np.floor(delta.real + 0.5)) > 1e-6:
                                zl = n + 2
                            if zl > 0:
                                break
                if e == 0:
                    lvl_h[j, i] = lvl
                    zl_h[j, i] = zl
                else:
                    lvl_v[j, i] = lvl
                    zl_v[j, i] = zl


def branch_seam_levels(gamma, p, itin, n_trust=None, tol=0.25, budget=0, max_halvings=40, theta_safe=None):
    """Seams of a branch stored as an itinerary, per 4-neighbour pixel edge.

    For the edge from pixel a to its right (or upper) neighbour b the branch at a is continued
    to b (as march_branch does, with the same tol and budget) and compared with the branch
    stored at b. Returns a dict of int32 arrays, (ny, nx - 1) for the horizontal edges and
    (ny - 1, nx) for the vertical ones:
      lvl_h, lvl_v   level m of the first w_m that differs (by a multiple of 2 pi i): the level
                     of the seam in the sense of first_crossing_level. 1 means that the two
                     pixels lie on different sheets of gamma itself. 0: the two pixels carry
                     the same branch. -1: the edge is not resolved within the budget
                     (budget = 0: in one step), so nothing can be said.
      zl_h, zl_v     first level at which z itself differs, 0 if none. For a rational exponent
                     a seam of w can leave every z_n unchanged.
    gamma: the grid on the cover (the `gamma` of march_branch). n_trust: from march_branch
    (default: all levels).
    """
    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    itin = np.ascontiguousarray(np.asarray(itin, dtype=np.int8))
    if gamma.ndim != 2 or itin.ndim != 3 or itin.shape[:2] != gamma.shape:
        raise ValueError("itin must have the shape (ny, nx, N - 1) of the grid")
    ny, nx = gamma.shape
    if n_trust is None:
        n_trust = np.full((ny, nx), itin.shape[2], dtype=np.int16)
    n_trust = np.ascontiguousarray(np.asarray(n_trust, dtype=np.int16))
    lvl_h = np.zeros((ny, nx), dtype=np.int32)
    lvl_v = np.zeros((ny, nx), dtype=np.int32)
    zl_h = np.zeros((ny, nx), dtype=np.int32)
    zl_v = np.zeros((ny, nx), dtype=np.int32)
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    branch_seam_kernel(gamma, complex(p), itin, n_trust, float(tol), int(max_halvings), int(budget), ts,
                       lvl_h, lvl_v, zl_h, zl_v)
    return {"lvl_h": lvl_h[:, :-1].copy(), "lvl_v": lvl_v[:-1, :].copy(),
            "zl_h": zl_h[:, :-1].copy(), "zl_v": zl_v[:-1, :].copy()}


def seams_in_use(seams, n):
    """Drop the seams that change nothing either pixel computes.

    seams: the dict of branch_seam_levels; n: escape index per pixel (ny, nx), 0 = does not
    escape (the `n` of branch_escape for the same branch). A pixel that escapes at level n
    uses the sheets of w_1 .. w_(n-1) only. A seam of level m is kept if m is below the escape
    index of at least one of its two pixels; otherwise its level is set to 0 (and so is the
    level at which z differs). Unresolved edges (-1) stay. Returns a new dict with the same keys.
    """
    n = np.asarray(n)
    live = np.where(n == 0, np.iinfo(np.int32).max, n).astype(np.int64)
    use_h = np.maximum(live[:, :-1], live[:, 1:])
    use_v = np.maximum(live[:-1, :], live[1:, :])
    out = {}
    for key, use in (("h", use_h), ("v", use_v)):
        lvl = np.asarray(seams["lvl_" + key])
        if lvl.shape != use.shape:
            raise ValueError("the seams and the escape index do not belong to the same grid")
        drop = (lvl > 0) & (lvl >= use)
        out["lvl_" + key] = np.where(drop, 0, lvl).astype(np.int32)
        out["zl_" + key] = np.where(drop, 0, np.asarray(seams["zl_" + key])).astype(np.int32)
    return out


@njit(parallel=True, cache=True)
def lift_difficulty_kernel(gamma, p, itin, theta_safe, d_out, lvl_out, de_out):
    ny, nx = gamma.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    for j in prange(ny):
        w = np.empty(n_lev, dtype=np.complex128)
        dw = np.empty(n_lev, dtype=np.complex128)
        ell = np.empty(n_l, dtype=np.complex128)
        s = np.empty(n_l, dtype=np.float64)
        kk = np.empty(n_l, dtype=np.float64)
        dummy_w = np.zeros(n_lev, dtype=np.complex128)
        dummy_l = np.zeros(n_l, dtype=np.complex128)
        for i in range(nx):
            d_out[j, i] = np.nan
            lvl_out[j, i] = 0
            de_out[j, i] = np.nan
            g = gamma[j, i]
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue
            fine, n_ok = _branch_state(g, p, 1, n_l, dummy_l, dummy_w, itin[j, i], theta_safe, w, dw, ell, s, kk)
            best = 0.0
            where = 0
            for n in range(n_ok):
                if not np.isfinite(s[n]):
                    best = np.inf
                    where = n + 2
                    break
                if s[n] > best:
                    best = s[n]
                    where = n + 2
            d_out[j, i] = best
            lvl_out[j, i] = where
            for n in range(n_lev):
                if w[n].real > ESCAPE_RHO:
                    a = np.abs(dw[n])
                    if a > 0.0 and np.isfinite(a):
                        de_out[j, i] = w[n].real / a
                    break


def lift_difficulty(gamma, p, n_levels, itin=None, theta_safe=None):
    """How hard a pixel is to continue to: D = max over the levels of |dL / dgamma|.

    An edge of length h is resolved in about h D / tol steps of continue_along_path (tol = 0.25),
    so h D is the predicted cost of neighbour continuation at that pixel. itin: a branch from
    march_branch (default: the pointwise lift). Returns a dict of (ny, nx) arrays:
      d      D over the trusted levels (NaN where gamma is not finite, inf on a centre)
      level  the level m of the w_m whose logarithm moves fastest (0 if D = 0)
      de     distance estimate in the gamma-plane, rho_n / |W'_n| at the escape level (NaN if the
             orbit does not escape within n_levels)
    """
    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    if gamma.ndim != 2:
        raise ValueError("gamma must be a 2-D grid")
    n_lev = int(n_levels)
    if itin is None:
        itin = np.zeros(gamma.shape + (n_lev - 1,), dtype=np.int8)
    itin = np.ascontiguousarray(np.asarray(itin, dtype=np.int8))
    if itin.shape != gamma.shape + (n_lev - 1,):
        raise ValueError("itin must have the shape (ny, nx, N - 1)")
    out = {"d": np.empty(gamma.shape, dtype=np.float64), "level": np.empty(gamma.shape, dtype=np.int32),
           "de": np.empty(gamma.shape, dtype=np.float64)}
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    lift_difficulty_kernel(gamma, complex(p), itin, ts, out["d"], out["level"], out["de"])
    return out


@njit(parallel=True, cache=True)
def branch_escape_kernel(gamma, itin, mode, a, b, pc, n_frac, p_re, p_im, max_iter, n_limbs, band, full,
                         mu, n_out, nw_out, nu_out, b_out, rho_out, t_out):
    """lifted_escape_exact_kernel with an itinerary: itin[j, i, n - 1] is added to the sheet of w_(n+1)."""
    ny, nx = gamma.shape
    n_itin = itin.shape[2]
    lnp = np.log(np.hypot(p_re, p_im))
    p_c = complex(p_re, p_im)
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                b_out[j, i] = complex(np.nan, np.nan)
                rho_out[j, i] = np.nan
                t_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            x = g.imag / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            n_k = 0
            sign = 1
            if k0 != 0.0:
                mag[0] = np.int64(np.abs(k0))
                n_k = 1
                if k0 < 0.0:
                    sign = -1
            nw = 0
            nu = 0
            scale = 1.0 + 0.0j                # p^(n-1)
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if nw == 0:
                    if n_k > 1:
                        nw = n
                    elif n_k == 1:
                        if TWO_PI * np.abs(sign * mag[0] + t) > band:
                            nw = n
                    elif TWO_PI * np.abs(t) > band:
                        nw = n
                if n == max_iter:
                    break
                rho_u = p_re * rho
                if p_im != 0.0:
                    rho_u -= p_im * TWO_PI * (sign * _limbs_to_float(mag, n_k) + t)
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t + p_im * rho / TWO_PI
                d_re = g.real - rho_u
                fr = t0 - f
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    rho = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    rho = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    ell = np.log(1.0 + np.exp(complex(d_re, d_im)))
                    rho = rho_u + ell.real
                    l_im = ell.imag
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                t = s - m
                if n - 1 < n_itin:
                    m += itin[j, i, n - 1]    # the branch: this many sheets above the pointwise rule
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m))
                if n_k < 0:
                    nu = n
                    break
                scale = scale * p_c
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if full:
                kf = 0.0
                if n_k > 0:
                    kf = sign * _limbs_to_float(mag, n_k)
                b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                rho_out[j, i] = rho
                t_out[j, i] = t


def branch_escape(gamma, p, itin, max_iter, backend="exact", exact_p=None, full=True):
    """Escape data of a branch stored as an itinerary, with an exact sheet index.

    The renderer for march_branch: levels covered by the itinerary follow it, later levels
    follow the pointwise z-anchored rule. With itin all zeros this is
    lifted_escape(gamma, p, max_iter, backend=backend, exact_p=exact_p), field by field.
    gamma: (ny, nx); itin: int8 (ny, nx, N - 1). backend "exact" (Re p rational) or "fixed";
    exact_p as in lifted_escape. Returns the dict of lifted_escape (mu, n, nw, nu, b, rho, t).
    """
    from fractions import Fraction

    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    itin = np.ascontiguousarray(np.asarray(itin, dtype=np.int8))
    if gamma.ndim != 2 or itin.ndim != 3 or itin.shape[:2] != gamma.shape:
        raise ValueError("itin must have the shape (ny, nx, N - 1) of the grid")
    if backend not in ("exact", "fixed"):
        raise ValueError("unknown backend %r" % (backend,))
    p = complex(p)
    if p.real <= 0.0:
        raise ValueError("the exact backends need Re p > 0")
    finite = gamma.imag[np.isfinite(gamma.imag)]
    if finite.size and np.abs(finite).max() > 1e8:
        raise ValueError("Im gamma is too large for the sheet index of the start value")
    shape = gamma.shape
    big = shape if full else (1, 1)
    out = {"mu": np.empty(shape, dtype=np.float64), "n": np.empty(shape, dtype=np.int32),
           "nw": np.empty(shape, dtype=np.int32), "nu": np.empty(shape, dtype=np.int32),
           "b": np.empty(big, dtype=np.complex128), "rho": np.empty(big, dtype=np.float64),
           "t": np.empty(big, dtype=np.float64)}
    n_limbs = int((int(max_iter) * max(0.0, math.log2(p.real)) + 64.0) / LIMB_BITS) + 4   # as lifted_escape
    if backend == "exact":
        fr = Fraction(p.real if exact_p is None else exact_p)
        if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
            raise ValueError("Re p is not a small fraction: pass exact_p=Fraction(a, b)")
        if abs(float(fr) - p.real) > 1e-12 * abs(p.real):
            raise ValueError("exact_p does not match p")
        a, b, p_re = int(fr.numerator), int(fr.denominator), float(fr)
        pc, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
    else:
        n_frac = n_limbs + 3
        big_p = _exact_real(p.real if exact_p is None else exact_p, LIMB_BITS * n_frac)
        if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - p.real) > 1e-12 * abs(p.real):
            raise ValueError("exact_p does not match p")
        limbs = []
        while big_p:
            limbs.append(big_p & LIMB_MASK)
            big_p >>= LIMB_BITS
        pc = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
        a, b, p_re, mode = 1, 1, p.real, 1
    branch_escape_kernel(gamma, itin, mode, a, b, pc, int(n_frac), p_re, p.imag, int(max_iter), n_limbs,
                         band_half_width(p), bool(full), out["mu"], out["n"], out["nw"], out["nu"], out["b"],
                         out["rho"], out["t"])
    if not full:
        out["b"] = out["rho"] = out["t"] = None
    return out


# --------------------------------------------------------------------------
# perturbation from a reference orbit (session E5)
# --------------------------------------------------------------------------
# A reference is a point gamma_ref = log C with its orbit W_n = log Z_n on some
# branch. A pixel is computed relative to it. With eps_n = w_n - W_n both
# classical forms are one recursion,
#     eps_(n+1) = p eps_n + D_n,    D_n = log(1 + X_n) - L_n^ref   (mod 2 pi i),
# and they differ in what is wrapped into (-pi, pi]:
#   rule "z"     Im eps_(n+1): w_(n+1) is the logarithm of z_(n+1) nearest W_(n+1).
#                This is the z-space recursion
#                    delta' = Z^p expm1(p log1p(delta / Z)) + delta_c,
#                cut where z_n / Z_n is negative real.
#   rule "log"   Im D_n: L_n is the logarithm of 1 + X_n nearest L_n^ref. This is
#                    eps' = p eps + Log((1 + X) / (1 + X_ref)),
#                cut where (1 + X_n) / (1 + X_n^ref) is negative real.
#   rule "lift"  neither: L_n = Log(1 + X_n), the pointwise lift in delta arithmetic.
# On a grid this is a STAR tree: every pixel has the reference as its parent and
# takes one evaluation (march_branch calls these steps "naive_w" and "naive").
# rule "segment" of perturb_branch is the sub-stepped continuation along the
# straight segment from the reference, which the two forms stand in for.
#
# Three kernels compute a whole picture (perturb_escape):
#   form "delta"  the z-space recursion as written above, float64. It needs Z_n
#                 itself, so it ends where the reference escapes, and it loses
#                 log10|Z / z| digits. With rebase it restarts from Z_0 = 0.
#   form "eps"    the recursion in eps, float64, the modulus kept on its own.
#                 Rule "z" has no horizon (Im eps stays wrapped); rules "log"
#                 and "lift" flag a pixel whose Im eps outgrows the mantissa.
#   form "exact"  rule "log" with the pixel's own sheet index in limbs.
# perturb_branch gives the same branches as itineraries (float64 decisions over
# N levels), for branch_seam_levels and the other tools of session E4.

STAR_RULES = {"segment": 0, "log": 1, "z": 2}
EPS_RULES = {"z": 0, "log": 1, "lift": 2}
PERTURB_OK, PERTURB_REF_ENDED = 0, 1


def _mp_exponent(p, exact_p, dps):
    """The exponent as an mpmath real: exact_p as in lifted_escape, else the float p as the binary number it is."""
    import mpmath as mp

    if exact_p is None:
        return mp.mpf(float(p))
    bits = 4 * int(dps) + 64
    return mp.mpf(_exact_real(exact_p, bits)) / mp.mpf(2) ** bits


def ref_orbit(gamma_ref, p, n_levels, rule="lift", itin=None, exact_p=None, dps=None):
    """A reference orbit for perturbation: computed with mpmath, returned as float64 arrays.

    gamma_ref = log C on any sheet; p real. rule "lift": the pointwise z-anchored lift, or with
    `itin` (N - 1 integers, see march_branch) the branch with that itinerary. rule "principal":
    the principal-branch orbit, w_n = Log z_n (gamma_ref is moved to the principal sheet).
    exact_p as in lifted_escape. dps: default covers the size of the unwrapped angle.

    Returns a dict (N = n_levels; index n - 1 belongs to z_n):
      gamma, p, rule
      w     complex (N,)   w_n rounded to float64 (a large angle loses its phase: use th)
      rho   float (N,)     ln|Z_n|
      th    float (N,)     the angle of Z_n in (-pi, pi], exact
      z     complex (N,)   Z_n (inf once it overflows)
      zp    complex (N,)   Z_n^p on the reference's branch, = Z_(n+1) - C
      ell   complex (N-1,) L_n = w_(n+1) - p w_n
      thx   float (N-1,)   the angle of X_n = C / Z_n^p in (-pi, pi], exact
      n_escape             first n with rho_n > ESCAPE_RHO, 0 if none
    """
    import mpmath as mp

    n_lev = int(n_levels)
    pc = complex(p)
    if pc.imag != 0.0:
        raise ValueError("ref_orbit takes a real exponent")
    if rule not in ("lift", "principal"):
        raise ValueError("unknown rule %r" % (rule,))
    if n_lev < 2:
        raise ValueError("need at least two levels")
    if dps is None:
        dps = int(n_lev * max(0.0, math.log10(abs(pc.real)))) + 40
    out = {"gamma": complex(gamma_ref), "p": pc.real, "rule": rule,
           "w": np.empty(n_lev, dtype=np.complex128), "rho": np.empty(n_lev, dtype=np.float64),
           "th": np.empty(n_lev, dtype=np.float64), "z": np.empty(n_lev, dtype=np.complex128),
           "zp": np.empty(n_lev, dtype=np.complex128), "ell": np.empty(n_lev - 1, dtype=np.complex128),
           "thx": np.empty(n_lev - 1, dtype=np.float64), "n_escape": 0}
    with mp.workdps(int(dps)):
        two_pi = 2 * mp.pi

        def wrap(x):
            return x - two_pi * mp.ceil((x - mp.pi) / two_pi)

        def polar(rho, ang):
            if rho > 700:
                return complex(np.inf, 0.0)
            return complex(mp.exp(rho) * mp.cos(ang), mp.exp(rho) * mp.sin(ang))

        pm = _mp_exponent(pc.real, exact_p, dps)
        big = 2.4 * int(dps) + 40.0           # exp(-big) is below one unit of the working precision
        g = mp.mpc(mp.mpmathify(complex(gamma_ref)))
        g0 = mp.mpc(g.real, wrap(g.imag))
        if rule == "principal":
            g = g0
            out["gamma"] = complex(g)
        w = g
        for n in range(n_lev):
            out["w"][n] = complex(w)
            out["rho"][n] = float(w.real)
            out["th"][n] = float(wrap(w.imag))
            out["z"][n] = polar(w.real, wrap(w.imag))
            u = pm * w
            out["zp"][n] = polar(u.real, wrap(u.imag))
            if out["n_escape"] == 0 and w.real > ESCAPE_RHO:
                out["n_escape"] = n + 1
            if n == n_lev - 1:
                break
            d = g0 - u
            if d.real < -big:                 # |X| below the working precision: Log(1 + X) = 0 to rounding
                ell = mp.mpc(0)               # (mpmath's complex log stalls on 1 + something of size exp(-1e80))
            elif d.real > big:                # |X| huge: Log(1 + X) = Log X to rounding
                ell = mp.mpc(d.real, wrap(d.imag))
            else:
                ell = mp.log(1 + mp.exp(d))
            if itin is not None and n < len(itin):
                ell += two_pi * int(itin[n]) * 1j
            if rule == "principal":
                ell -= two_pi * mp.ceil(((u + ell).imag - mp.pi) / two_pi) * 1j
            out["ell"][n] = complex(ell)
            out["thx"][n] = float(wrap(d.imag))
            w = u + ell
    return out


@njit(parallel=True, cache=True)
def star_kernel(gamma, p, g_refs, w_refs, trust_refs, known_refs, ref_id, rule, n_path, wrap_gamma, tol,
                max_halvings, budget, theta_safe, itin, substeps, evals, status, n_trust, geff, nfail, ratio):
    """Every pixel from its reference, independently (see perturb_branch). Fills the output arrays."""
    ny, nx = gamma.shape
    n_l = itin.shape[2]
    n_lev = n_l + 1
    h_min = 2.0 ** (-max_halvings)
    for j in prange(ny):
        w = np.empty(n_lev, dtype=np.complex128)
        dw = np.empty(n_lev, dtype=np.complex128)
        ell = np.empty(n_l, dtype=np.complex128)
        s = np.empty(n_l, dtype=np.float64)
        kk = np.empty(n_l, dtype=np.float64)
        wt = np.empty(n_lev, dtype=np.complex128)
        dwt = np.empty(n_lev, dtype=np.complex128)
        ellt = np.empty(n_l, dtype=np.complex128)
        st = np.empty(n_l, dtype=np.float64)
        kt = np.empty(n_l, dtype=np.float64)
        ell_ref = np.empty(n_l, dtype=np.complex128)
        w_ref = np.empty(n_lev, dtype=np.complex128)
        dummy_w = np.zeros(n_lev, dtype=np.complex128)
        dummy_l = np.zeros(n_l, dtype=np.complex128)
        dummy_i = np.zeros(n_l, dtype=np.int8)
        for i in range(nx):
            r = ref_id[j, i]
            g_ref = g_refs[r]
            g = gamma[j, i]
            substeps[j, i] = 0
            evals[j, i] = 0
            nfail[j, i] = 0
            ratio[j, i] = np.nan
            n_trust[j, i] = 0
            geff[j, i] = g
            for n in range(n_l):
                itin[j, i, n] = 0
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                status[j, i] = MARCH_CENTRE
                continue
            if wrap_gamma:                          # the pixel on the sheet of gamma nearest the reference's
                g = complex(g.real, g.imag + TWO_PI * np.floor((g_ref.imag - g.imag) / TWO_PI + 0.5))
            for n in range(n_lev):
                w_ref[n] = w_refs[r, n]
            for n in range(n_l):
                ell_ref[n] = w_ref[n + 1] - p * w_ref[n]
            failed = False
            count = 1
            n_eval = 1
            if rule == 0:                           # sub-stepped continuation along the straight segment
                fine, n_ok = _branch_state(g_ref, p, 0, n_l, ell_ref, dummy_w, dummy_i, theta_safe, w, dw, ell, s, kk)
                count = 0
                if fine and n_path <= 1:            # straight in gamma
                    failed, fine, n_ok, count, more = _edge_step(g_ref, g, p, tol, h_min, budget, theta_safe, n_ok,
                                                                 w, dw, ell, s, kk, wt, dwt, ellt, st, kt,
                                                                 dummy_w, dummy_i)
                    n_eval += more
                elif fine:                          # straight in c: a polyline in gamma with small turns
                    c_ref = np.exp(g_ref)
                    seg = np.exp(g) - c_ref
                    ga = g_ref
                    t = 0.0
                    h = 1.0 / n_path
                    while t < 1.0:
                        if t + h > 1.0:
                            h = 1.0 - t
                        tt = t + h
                        lg = np.log(c_ref + tt * seg)
                        gb = complex(lg.real, lg.imag + TWO_PI * np.floor((ga.imag - lg.imag) / TWO_PI + 0.5))
                        if np.abs(gb.imag - ga.imag) > 0.25 and h > 1e-9:
                            h = 0.5 * h             # near the origin the angle turns fast
                            continue
                        f2, fine, n_ok, cnt, more = _edge_step(ga, gb, p, tol, h_min, budget, theta_safe, n_ok,
                                                               w, dw, ell, s, kk, wt, dwt, ellt, st, kt,
                                                               dummy_w, dummy_i)
                        failed = failed or f2
                        count += cnt
                        n_eval += more
                        ga = gb
                        t = tt
                        h = min(2.0 * h, 1.0 / n_path)
                        if not fine:
                            break
                    g = ga                          # the sheet of gamma the path arrives on
            elif rule == 1:                         # log form: every L nearest the reference's L
                fine, n_ok = _branch_state(g, p, 0, known_refs[r], ell_ref, dummy_w, dummy_i, theta_safe,
                                           w, dw, ell, s, kk)
            else:                                   # z form: every w nearest the reference's w
                fine, n_ok = _branch_state(g, p, 2, known_refs[r], dummy_l, w_ref, dummy_i, theta_safe,
                                           w, dw, ell, s, kk)
            n_ok = min(n_ok, trust_refs[r])
            code = MARCH_OK
            if not fine:
                code = MARCH_CENTRE
            elif failed:
                code = MARCH_UNRESOLVED
            if code != MARCH_CENTRE:
                for n in range(n_ok):
                    if np.abs(kk[n]) > 127.0:
                        code = MARCH_OVERFLOW
            if code == MARCH_OK or code == MARCH_UNRESOLVED:
                for n in range(n_l):
                    itin[j, i, n] = np.int8(kk[n]) if n < n_ok else 0
                first = 0                           # the classical criterion |delta_n| < |Z_n|
                worst = 0.0
                for n in range(min(n_ok + 1, n_lev)):
                    if w[n].real > ESCAPE_RHO:
                        break
                    e = w[n] - w_ref[n]
                    a = np.exp(min(e.real, 700.0))
                    q = np.sqrt((a * np.cos(e.imag) - 1.0) ** 2 + (a * np.sin(e.imag)) ** 2)
                    if q > worst:
                        worst = q
                    if first == 0 and q >= 1.0:
                        first = n + 1
                nfail[j, i] = first
                ratio[j, i] = worst
            geff[j, i] = g
            substeps[j, i] = count
            evals[j, i] = n_eval
            status[j, i] = code
            n_trust[j, i] = n_ok


def perturb_branch(gamma, p, n_levels, gamma_ref, w_ref=None, ref_id=None, rule="z", path="gamma", n_path=64,
                   wrap_gamma=True, known=None, tol=0.25, budget=1 << 14, max_halvings=40, theta_safe=None):
    """The branch that perturbation from a reference selects, as an itinerary (float64 decisions).

    gamma: (ny, nx) grid of log c. gamma_ref: the reference, a number, or an array of R
    references with ref_id (ny, nx) naming the reference of each pixel (default 0).
    w_ref: the reference orbit(s) w_1 .. w_N, shape (N,) or (R, N); default the pointwise
    lift at each reference (lift_init). Any branch will do: lift_init(..., rule="principal"),
    ref_orbit(...)["w"], or the w of branch_state.
    rule:
      "z"        w_n nearest W_n: the z-space recursion delta' = Z^p expm1(p log1p(delta / Z)) + delta_c
      "log"      L_n nearest L_n^ref: eps' = p eps + Log((1 + X) / (1 + X_ref))
      "segment"  continuation along the straight segment from the reference in sub-steps (the step
                 of continue_along_path, at most `budget` accepted steps). path "gamma": straight
                 in gamma; "c": straight in c = exp(gamma), followed as a polyline of n_path pieces
                 or more, and the pixel takes the sheet of gamma the path arrives on.
    wrap_gamma: move each pixel to the sheet of gamma nearest its reference's (the c-plane reading);
    False keeps the sheet given (an unrolled grid).
    known ("z" and "log" only): None uses every level of the reference; "escape" uses its levels
    up to its escape and the pointwise z-anchored rule after that; or a number of levels, or one
    per reference.

    Returns the dict of march_branch (itin, substeps, evals, status, n_trust, gamma) and
      nfail   first level n with |delta_n| >= |Z_n| before the pixel escapes (0: none)
      ratio   max over those levels of |delta_n / Z_n|
    Render with branch_escape(out["gamma"], p, out["itin"], ...); seams with branch_seam_levels.
    """
    gamma = np.ascontiguousarray(np.asarray(gamma, dtype=np.complex128))
    if gamma.ndim != 2:
        raise ValueError("gamma must be a 2-D grid")
    if rule not in STAR_RULES:
        raise ValueError("unknown rule %r" % (rule,))
    if path not in ("gamma", "c"):
        raise ValueError("unknown path %r" % (path,))
    n_lev = int(n_levels)
    if n_lev < 2:
        raise ValueError("need at least two levels")
    p = complex(p)
    g_refs = np.ascontiguousarray(np.asarray(gamma_ref, dtype=np.complex128).ravel())
    n_refs = g_refs.size
    if w_ref is None:
        w_refs = np.array([lift_init(g, p, n_lev) for g in g_refs], dtype=np.complex128)
    else:
        w_refs = np.ascontiguousarray(np.asarray(w_ref, dtype=np.complex128).reshape(n_refs, -1))
    if w_refs.shape != (n_refs, n_lev):
        raise ValueError("w_ref must hold n_levels values per reference")
    if np.abs(w_refs[:, 0] - g_refs).max() > 1e-9 * (1.0 + np.abs(g_refs).max()):
        raise ValueError("w_ref[0] must equal gamma_ref (w_1 = gamma on the cover)")
    if ref_id is None:
        ref_id = np.zeros(gamma.shape, dtype=np.int64)
    ref_id = np.ascontiguousarray(np.asarray(ref_id, dtype=np.int64))
    if ref_id.shape != gamma.shape or ref_id.min() < 0 or ref_id.max() >= n_refs:
        raise ValueError("ref_id must name a reference for every pixel")
    ts = float(MARCH_THETA_SAFE if theta_safe is None else theta_safe)
    trust = np.full(n_refs, n_lev - 1, dtype=np.int64)       # levels of each reference float64 can be trusted for
    esc = np.full(n_refs, n_lev - 1, dtype=np.int64)         # index of its first escaped w
    for r in range(n_refs):
        for n in range(n_lev - 1):
            u = p * w_refs[r, n]
            if (g_refs[r] - u).real >= -36.0 and abs(u.imag) > ts:
                trust[r] = n
                break
        hit = np.nonzero(w_refs[r].real > ESCAPE_RHO)[0]
        if hit.size:
            esc[r] = min(int(hit[0]), n_lev - 1)
    if known is None:
        known_refs = np.full(n_refs, n_lev - 1, dtype=np.int64)
    elif isinstance(known, str):
        if known != "escape":
            raise ValueError("unknown value %r for known" % (known,))
        known_refs = esc
    else:
        known_refs = np.clip(np.broadcast_to(np.asarray(known, dtype=np.int64), (n_refs,)).copy(), 0, n_lev - 1)
    out = {"itin": np.zeros(gamma.shape + (n_lev - 1,), dtype=np.int8), "substeps": np.zeros(gamma.shape, dtype=np.int32),
           "evals": np.zeros(gamma.shape, dtype=np.int32), "status": np.zeros(gamma.shape, dtype=np.uint8),
           "n_trust": np.zeros(gamma.shape, dtype=np.int16), "gamma": gamma.copy(),
           "nfail": np.zeros(gamma.shape, dtype=np.int32), "ratio": np.zeros(gamma.shape, dtype=np.float64)}
    star_kernel(gamma, p, g_refs, w_refs, trust, np.ascontiguousarray(known_refs), ref_id, STAR_RULES[rule],
                int(n_path) if path == "c" else 1, bool(wrap_gamma), float(tol), int(max_halvings), int(budget), ts,
                out["itin"], out["substeps"], out["evals"], out["status"], out["n_trust"], out["gamma"],
                out["nfail"], out["ratio"])
    return out


@njit(cache=True)
def _clog1p(q):
    """log(1 + q) for complex q, accurate for small |q| (principal branch)."""
    return complex(0.5 * np.log1p(q.real * (2.0 + q.real) + q.imag * q.imag), np.arctan2(q.imag, 1.0 + q.real))


@njit(cache=True)
def _cexpm1(a):
    """exp(a) - 1 for complex a, accurate for small |a|."""
    er = np.expm1(a.real)
    sh = np.sin(0.5 * a.imag)
    return complex(er * np.cos(a.imag) - 2.0 * sh * sh, (er + 1.0) * np.sin(a.imag))


@njit(parallel=True, cache=True)
def perturb_z_kernel(par, par_ref, p, z_ref, zp_ref, tha_ref, n_ref, max_iter, rebase, family,
                     mu, n_out, nfail, ratio, zmin, nreb, lreb, sreb, status):
    """The z-space recursion in float64 deltas (see perturb_escape, form "delta"). Fills the output arrays.

    family 0: z -> z^p + c, z_1 = c, parameter c. family 1: zeta -> lam zeta^p + 1, zeta_1 = 1,
    parameter lam; zp_ref then holds lam_ref Z^p = Z' - 1 and the escape test is on ln|c zeta|.
    """
    ny, nx = par.shape
    lnp = np.log(np.abs(p))
    for j in prange(ny):
        for i in range(nx):
            v = par[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nfail[j, i] = 0
            ratio[j, i] = 0.0
            zmin[j, i] = np.inf
            nreb[j, i] = 0
            lreb[j, i] = 0
            sreb[j, i] = 0
            status[j, i] = PERTURB_OK
            if not (np.isfinite(v.real) and np.isfinite(v.imag)) or v == 0.0:
                continue                      # c = 0: interior by definition
            dpar = v - par_ref
            lq = 0.0 + 0.0j
            shift = 0.0
            if family == 1:
                lq = _clog1p(dpar / par_ref)
                shift = np.log(np.abs(v)) / (p - 1.0)
                d = 0.0 + 0.0j
                add = 0.0 + 0.0j
            else:
                d = dpar
                add = dpar
            m = 1                             # index of the reference value under the pixel; 0: the start, Z_0 = 0
            for n in range(1, max_iter + 1):
                if m == 0:
                    z = d
                else:
                    z = z_ref[m - 1] + d
                az = np.abs(z)
                if not np.isfinite(az):
                    break
                big_z = z
                a_ref = 0.0
                ad = np.abs(d)
                if m >= 1:
                    big_z = z_ref[m - 1]
                    a_ref = np.abs(big_z)
                    q = ad / a_ref if a_ref > 0.0 else np.inf
                    if q > ratio[j, i]:
                        ratio[j, i] = q
                    if nfail[j, i] == 0 and q >= 1.0:
                        nfail[j, i] = n
                    if a_ref > 0.0 and az / a_ref < zmin[j, i]:
                        zmin[j, i] = az / a_ref       # z = Z + delta has lost -log10 of this many digits
                rho = np.log(az) + shift if az > 0.0 else -np.inf
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if n == max_iter:
                    break
                if m >= 1:
                    if rebase and (az < ad or m >= n_ref):
                        if nreb[j, i] == 0:       # which sheet the rebase leaves: that of w_n minus the principal one
                            lreb[j, i] = n
                            if az > 0.0 and a_ref > 0.0:
                                turn = (tha_ref[m - 1] + np.angle(z / big_z) - np.angle(z)) / TWO_PI
                                sreb[j, i] = np.int8(max(-127.0, min(127.0, np.floor(turn + 0.5))))
                        nreb[j, i] += 1
                        d = z
                        m = 0
                    elif m >= n_ref:              # no Z_(m+1): the reference has ended
                        status[j, i] = PERTURB_REF_ENDED
                        lreb[j, i] = n
                        break
                if m == 0:                        # from the start of the reference: the power itself, principal
                    pw = np.exp(p * np.log(d)) if d != 0.0 else 0.0 + 0.0j
                    if family == 1:
                        d = v * pw
                    else:
                        d = pw + add
                else:
                    d = zp_ref[m - 1] * _cexpm1(lq + p * _clog1p(d / z_ref[m - 1])) + add
                m += 1


@njit(parallel=True, cache=True)
def perturb_eps_kernel(gamma, g_ref, p, thx_ref, elli_ref, rho_ref, max_iter, rule, wrap_gamma, theta_safe,
                       mu, n_out, nu_out, nfail, ratio, rho_out, ei_out, itin):
    """The log-space recursion in float64 deltas (see perturb_escape, form "eps"). Fills the output arrays.

    State: rho = ln|z_n| itself and ei = Im(w_n - W_n). The reference enters through the angle of
    X_n^ref (thx_ref) and Im L_n^ref (elli_ref) only; rho_ref is used for the criterion |delta| < |Z|.
    rule 0: wrap ei ("z"); 1: wrap the increment ("log"); 2: no wrap ("lift").
    """
    ny, nx = gamma.shape
    lnp = np.log(np.abs(p))
    n_itin = itin.shape[2]
    for j in prange(ny):
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nu_out[j, i] = 0
            nfail[j, i] = 0
            ratio[j, i] = 0.0
            rho_out[j, i] = np.nan
            ei_out[j, i] = np.nan
            for n in range(n_itin):
                itin[j, i, n] = 0
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            e1 = g.imag - g_ref.imag
            if wrap_gamma:
                e1 = e1 - TWO_PI * np.ceil((e1 - np.pi) / TWO_PI)
            rho = g.real
            ei = e1
            nu = 0
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                a = np.exp(min(rho - rho_ref[n - 1], 700.0))
                q = np.sqrt((a * np.cos(ei) - 1.0) ** 2 + (a * np.sin(ei)) ** 2)
                if q > ratio[j, i]:
                    ratio[j, i] = q
                if nfail[j, i] == 0 and q >= 1.0:
                    nfail[j, i] = n
                if n == max_iter:
                    break
                d_re = g.real - p * rho
                phi = thx_ref[n - 1] + e1 - p * ei          # the angle of X, on some sheet
                if d_re < -36.0:                            # |X| < 3e-16: its phase does not matter
                    a = np.exp(d_re)
                    l_re = a * np.cos(phi)
                    l_im = a * np.sin(phi)
                else:
                    if nu == 0 and np.abs(p * ei) > theta_safe:
                        nu = n                              # the phase of X is needed and is not trusted
                    phi = phi - TWO_PI * np.ceil((phi - np.pi) / TWO_PI)
                    if d_re > 36.0:
                        l_re = d_re
                        l_im = phi
                    else:
                        ell = np.log(1.0 + np.exp(complex(d_re, phi)))
                        l_re = ell.real
                        l_im = ell.imag
                dd0 = l_im - elli_ref[n - 1]
                dd = dd0
                if rule == 1:
                    dd = dd - TWO_PI * np.ceil((dd - np.pi) / TWO_PI)
                en = p * ei + dd
                if rule == 0:
                    en = en - TWO_PI * np.ceil((en - np.pi) / TWO_PI)
                if n - 1 < n_itin:                          # the sheet of L_n relative to the pointwise rule
                    k = np.floor((en - p * ei - dd0) / TWO_PI + 0.5)
                    itin[j, i, n - 1] = np.int8(max(-127.0, min(127.0, k)))
                rho = p * rho + l_re
                ei = en
            nu_out[j, i] = nu
            rho_out[j, i] = rho
            ei_out[j, i] = ei


@njit(parallel=True, cache=True)
def perturb_log_exact_kernel(gamma, g_ref_im, wrap_gamma, elli_ref, mode, a, b, pc, n_frac, p_re, max_iter, n_limbs,
                             mu, n_out, nu_out, rho_out, t_out, itin):
    """The log rule with an exact sheet index (see perturb_escape, form "exact"). Fills the output arrays.

    lifted_escape_exact_kernel with one change: L_n is put on the sheet nearest Im L_n^ref (elli_ref).
    mode 0: p = a / b; mode 1: fixed-point limbs pc.
    """
    ny, nx = gamma.shape
    lnp = np.log(np.abs(p_re))
    n_itin = itin.shape[2]
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nu_out[j, i] = 0
            rho_out[j, i] = np.nan
            t_out[j, i] = np.nan
            for n in range(n_itin):
                itin[j, i, n] = 0
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            gi = g.imag
            if wrap_gamma:                    # the pixel on the sheet of gamma nearest the reference's
                gi = gi + TWO_PI * np.floor((g_ref_im - gi) / TWO_PI + 0.5)
            x = gi / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            n_k = 0
            sign = 1
            if k0 != 0.0:
                mag[0] = np.int64(np.abs(k0))
                n_k = 1
                if k0 < 0.0:
                    sign = -1
            nu = 0
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if n == max_iter:
                    break
                rho_u = p_re * rho
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t
                d_re = g.real - rho_u
                fr = t0 - f
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    rho = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    rho = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    ell = np.log(1.0 + np.exp(complex(d_re, d_im)))
                    rho = rho_u + ell.real
                    l_im = ell.imag
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                t = s - m
                k = np.floor((elli_ref[n - 1] - l_im) / TWO_PI + 0.5)      # the sheet of L nearest the reference's L
                if n - 1 < n_itin:
                    itin[j, i, n - 1] = np.int8(max(-127.0, min(127.0, k)))
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m + k))
                if n_k < 0:
                    nu = n
                    break
            nu_out[j, i] = nu
            rho_out[j, i] = rho
            t_out[j, i] = t


def perturb_escape(gamma, p, max_iter, ref, form="eps", rule="z", rebase=False, ref_rho=ESCAPE_RHO, wrap_gamma=True,
                   theta_safe=None, n_itin=0, exact_p=None):
    """Escape data by perturbation from one reference orbit, in float64 deltas.

    gamma: array of log c (for a c-plane grid pass np.log(c)); p real; ref: the dict of
    ref_orbit, with at least max_iter levels for form "eps".
    form "delta": the z-space recursion delta' = Z^p expm1(p log1p(delta / Z)) + delta_c, literally
      (rule "z" only). It has the reference's data up to the first level with ln|Z_n| > ref_rho
      (default: the escape radius; None: as long as Z is finite). A pixel that outlives the
      reference has status PERTURB_REF_ENDED. z = Z + delta loses log10|Z / z| digits, so a pixel
      near a large Z is noise: see zmin. rebase=True: when |z_n| < |delta_n|, or the reference
      has ended, set delta = z_n and go on from the start of the reference (Z_0 = 0), which
      takes the principal power once.
    form "eps": the same recursion in eps = w - W with the modulus kept on its own, so that it
      runs on after the reference has escaped. rule "z", "log" or "lift" (see the comment above).
      A pixel whose phase was needed after |p Im eps| passed theta_safe is flagged in nu (never
      for rule "z": its eps stays wrapped).
    form "exact": rule "log" with the pixel's own sheet index kept exactly, as backend "exact"
      (p rational) or "fixed" of lifted_escape does, chosen by exact_p (None or a Fraction: exact;
      "phi", "plastic", a float given as exact_p, or a function: fixed). No pixel is flagged
      unless it runs out of limbs. With a real positive reference this is the lift itself.
    wrap_gamma: put each pixel on the sheet of gamma nearest the reference's (the c-plane reading).

    Returns a dict of arrays shaped like gamma: mu, n (conventions of principal_escape),
      nfail  first level with |delta_n| >= |Z_n| before escape (0: none), ratio  the largest |delta_n / Z_n|
             (forms "delta" and "eps")
    and for "delta": zmin (smallest |z_n / Z_n|: the digits lost), nreb (rebases), lreb (level of the
      first rebase, or of the end of the data), sreb (the sheet the first rebase leaves, relative to
      the principal one), status;
    for "eps": nu, rho and ei (ln|z| and Im(w - W) at the last level), and with n_itin > 0 `itin`,
      the itinerary of the first n_itin levels (as march_branch stores it; zero from the pixel's
      escape on, where the kernel stops);
    for "exact": nu, rho, t (Theta / 2 pi mod 1 at the last level) and `itin` as for "eps".
    """
    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    pc = complex(p)
    if pc.imag != 0.0:
        raise ValueError("perturb_escape takes a real exponent")
    if form not in ("delta", "eps", "exact"):
        raise ValueError("unknown form %r" % (form,))
    if rule not in EPS_RULES:
        raise ValueError("unknown rule %r" % (rule,))
    n_max = int(max_iter)
    out = {"mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
           "nfail": np.empty(g2.shape, dtype=np.int32), "ratio": np.empty(g2.shape, dtype=np.float64)}
    if form == "delta":
        if rule != "z":
            raise ValueError("form 'delta' is the z rule")
        good = np.isfinite(ref["z"]) & np.isfinite(ref["zp"])
        n_ref = int(good.size if good.all() else np.argmin(good))
        if ref_rho is not None:
            over = np.nonzero(ref["rho"] > float(ref_rho))[0]
            if over.size:
                n_ref = min(n_ref, int(over[0]) + 1)
        if n_ref < 1:
            raise ValueError("the reference orbit has no finite level")
        g_ref = complex(ref["gamma"])
        if wrap_gamma:
            c = np.exp(g2)
        else:
            raise ValueError("form 'delta' works in the c-plane: wrap_gamma must be True")
        out.update({"zmin": np.empty(g2.shape, dtype=np.float64), "nreb": np.empty(g2.shape, dtype=np.int32),
                    "lreb": np.empty(g2.shape, dtype=np.int32), "sreb": np.empty(g2.shape, dtype=np.int8),
                    "status": np.empty(g2.shape, dtype=np.uint8)})
        perturb_z_kernel(c, cmath.exp(g_ref), pc.real, np.ascontiguousarray(ref["z"]), np.ascontiguousarray(ref["zp"]),
                         np.ascontiguousarray(ref["w"].imag), n_ref, n_max, bool(rebase), 0,
                         out["mu"], out["n"], out["nfail"], out["ratio"], out["zmin"], out["nreb"], out["lreb"],
                         out["sreb"], out["status"])
    elif form == "exact":
        from fractions import Fraction

        if rule != "log":
            raise ValueError("form 'exact' is the log rule (rule 'z' needs no exact index: use form 'eps')")
        if rebase:
            raise ValueError("rebase belongs to form 'delta'")
        if ref["ell"].size < n_max - 1:
            raise ValueError("the reference orbit is shorter than max_iter")
        if pc.real <= 0.0:
            raise ValueError("the exact backends need p > 0")
        finite = g2.imag[np.isfinite(g2.imag)]
        if finite.size and np.abs(finite).max() > 1e8:
            raise ValueError("Im gamma is too large for the sheet index of the start value")
        n_limbs = int((n_max * max(0.0, math.log2(pc.real)) + 64.0) / LIMB_BITS) + 4          # as lifted_escape
        if exact_p is None or isinstance(exact_p, Fraction):
            fr = Fraction(pc.real if exact_p is None else exact_p)
            if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
                raise ValueError("p is not a small fraction: pass exact_p")
            if abs(float(fr) - pc.real) > 1e-12 * abs(pc.real):
                raise ValueError("exact_p does not match p")
            a, b, p_re = int(fr.numerator), int(fr.denominator), float(fr)
            limb_p, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
        else:
            n_frac = n_limbs + 3
            big_p = _exact_real(exact_p, LIMB_BITS * n_frac)
            if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - pc.real) > 1e-12 * abs(pc.real):
                raise ValueError("exact_p does not match p")
            limbs = []
            while big_p:
                limbs.append(big_p & LIMB_MASK)
                big_p >>= LIMB_BITS
            limb_p = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
            a, b, p_re, mode = 1, 1, pc.real, 1
        out.pop("nfail")
        out.pop("ratio")
        out.update({"nu": np.empty(g2.shape, dtype=np.int32), "rho": np.empty(g2.shape, dtype=np.float64),
                    "t": np.empty(g2.shape, dtype=np.float64),
                    "itin": np.zeros(g2.shape + (max(0, int(n_itin)),), dtype=np.int8)})
        perturb_log_exact_kernel(g2, complex(ref["gamma"]).imag, bool(wrap_gamma), np.ascontiguousarray(ref["ell"].imag),
                                 mode, a, b, limb_p, int(n_frac), p_re, n_max, n_limbs,
                                 out["mu"], out["n"], out["nu"], out["rho"], out["t"], out["itin"])
    else:
        if rebase:
            raise ValueError("rebase belongs to form 'delta'")
        if ref["thx"].size < n_max - 1:
            raise ValueError("the reference orbit is shorter than max_iter")
        ts = float(THETA_SAFE if theta_safe is None else theta_safe)
        out.update({"nu": np.empty(g2.shape, dtype=np.int32), "rho": np.empty(g2.shape, dtype=np.float64),
                    "ei": np.empty(g2.shape, dtype=np.float64),
                    "itin": np.zeros(g2.shape + (max(0, int(n_itin)),), dtype=np.int8)})
        perturb_eps_kernel(g2, complex(ref["gamma"]), pc.real, np.ascontiguousarray(ref["thx"]),
                           np.ascontiguousarray(ref["ell"].imag), np.ascontiguousarray(ref["rho"]), n_max,
                           EPS_RULES[rule], bool(wrap_gamma), ts, out["mu"], out["n"], out["nu"], out["nfail"],
                           out["ratio"], out["rho"], out["ei"], out["itin"])
    for key in list(out):
        out[key] = out[key].reshape(shape + out[key].shape[2:])
    return out


def perturb_escape_lambda(lam, p, max_iter, lam_ref, rebase=False, dps=None):
    """The z-space recursion for zeta -> lam zeta^p + 1, zeta_1 = 1 (the c-anchored rule in lam = c^(p-1)).

    delta' = (Z' - 1) expm1(log1p(delta_lam / lam_ref) + p log1p(delta / Z)); the reference orbit
    takes the principal power and is computed with mpmath. Escape is tested on
    ln|z| = ln|zeta| + ln|lam| / (p - 1), as sl.lifted_escape(np.log(lam) / (p - 1), p, ...,
    anchor="c") does. rebase as in perturb_escape. Returns the dict of form "delta".
    """
    import mpmath as mp

    lam = np.asarray(lam, dtype=np.complex128)
    shape = lam.shape
    l2 = np.ascontiguousarray(lam.reshape(-1, shape[-1]) if lam.ndim >= 2 else lam.reshape(1, -1))
    pc = complex(p)
    if pc.imag != 0.0 or pc.real <= 1.0:
        raise ValueError("perturb_escape_lambda takes a real exponent above 1")
    n_max = int(max_iter)
    z_ref = np.full(n_max, np.inf + 0.0j, dtype=np.complex128)
    zp_ref = np.full(n_max, np.inf + 0.0j, dtype=np.complex128)
    tha = np.zeros(n_max, dtype=np.float64)
    n_ref = 0
    with mp.workdps(int(dps) if dps is not None else 60):
        lr = mp.mpmathify(complex(lam_ref))
        pm = mp.mpf(pc.real)
        shift = mp.log(abs(lr)) / (pm - 1)
        zeta = mp.mpc(1)
        for n in range(n_max):
            if zeta == 0 or mp.log(abs(zeta)) + shift > ESCAPE_RHO:
                break
            term = lr * mp.exp(pm * mp.log(zeta))          # lam_ref Z^p with the principal power
            z_ref[n] = complex(zeta)
            zp_ref[n] = complex(term)
            tha[n] = float(mp.arg(zeta))
            n_ref = n + 1
            zeta = term + 1
    if n_ref < 1:
        raise ValueError("the reference orbit has no level")
    out = {"mu": np.empty(l2.shape, dtype=np.float64), "n": np.empty(l2.shape, dtype=np.int32),
           "nfail": np.empty(l2.shape, dtype=np.int32), "ratio": np.empty(l2.shape, dtype=np.float64),
           "zmin": np.empty(l2.shape, dtype=np.float64), "nreb": np.empty(l2.shape, dtype=np.int32),
           "lreb": np.empty(l2.shape, dtype=np.int32), "sreb": np.empty(l2.shape, dtype=np.int8),
           "status": np.empty(l2.shape, dtype=np.uint8)}
    perturb_z_kernel(l2, complex(lam_ref), pc.real, z_ref, zp_ref, tha, n_ref, n_max, bool(rebase), 1,
                     out["mu"], out["n"], out["nfail"], out["ratio"], out["zmin"], out["nreb"], out["lreb"],
                     out["sreb"], out["status"])
    for key in list(out):
        out[key] = out[key].reshape(shape)
    out["n_ref"] = n_ref
    return out


def edge_components(open_h, open_v):
    """Label the pixels of a grid by what can be reached through open 4-neighbour edges.

    open_h (ny, nx - 1) and open_v (ny - 1, nx): True where the edge may be crossed (the shapes
    of the masks of cut_metric). Returns an int32 array (ny, nx) of labels 1, 2, ...; two pixels
    carry the same label exactly when a path of open edges joins them. With the seams of a
    branch closed, the label of the reference pixel marks the region on which the branch is the
    continuation from the reference.
    """
    from scipy import ndimage

    open_h = np.asarray(open_h, dtype=bool)
    open_v = np.asarray(open_v, dtype=bool)
    ny, nx = open_h.shape[0], open_v.shape[1]
    if open_h.shape != (ny, nx - 1) or open_v.shape != (ny - 1, nx):
        raise ValueError("the masks must be (ny, nx - 1) and (ny - 1, nx)")
    big = np.zeros((2 * ny - 1, 2 * nx - 1), dtype=bool)
    big[::2, ::2] = True
    big[::2, 1::2] = open_h
    big[1::2, ::2] = open_v
    labels, _ = ndimage.label(big)
    return labels[::2, ::2].astype(np.int32)


@njit(parallel=True, cache=True)
def _ray_seam_kernel(lvl_h, lvl_v, j0, i0, level, unresolved):
    ny, nx = level.shape
    for j in prange(ny):
        for i in range(nx):
            best = 0
            open_edge = False
            di = i - i0
            dj = j - j0
            si = 1 if di >= 0 else -1
            sj = 1 if dj >= 0 else -1
            for k in range(abs(di)):                    # the lines between columns
                t = (k + 0.5) / abs(di)
                row = int(np.floor(j0 + t * dj + 0.5))
                col = i0 + si * k
                v = lvl_h[row, min(col, col + si)]
                if v < 0:
                    open_edge = True
                elif v > 0 and (best == 0 or v < best):
                    best = v
            for k in range(abs(dj)):                    # the lines between rows
                t = (k + 0.5) / abs(dj)
                col = int(np.floor(i0 + t * di + 0.5))
                row = j0 + sj * k
                v = lvl_v[min(row, row + sj), col]
                if v < 0:
                    open_edge = True
                elif v > 0 and (best == 0 or v < best):
                    best = v
            level[j, i] = best
            unresolved[j, i] = open_edge


def ray_seam_level(seams, seed):
    """The lowest level of a seam that the straight segment from a seed pixel to each pixel crosses.

    seams: the dict of branch_seam_levels (every seam, not only those in use); seed = (j, i).
    Returns (level, unresolved): level is int32 (ny, nx), 0 where the segment crosses no seam;
    unresolved is True where it crosses an edge that could not be classified (-1).
    A rule applied pixel by pixel is the continuation along the segment from the seed as far
    as the levels below `level` go: a pixel that escapes at level n uses w_1 .. w_(n-1), so it
    is on the continued branch if level == 0 or level > n - 1.
    """
    lvl_h = np.ascontiguousarray(np.asarray(seams["lvl_h"], dtype=np.int32))
    lvl_v = np.ascontiguousarray(np.asarray(seams["lvl_v"], dtype=np.int32))
    ny, nx = lvl_h.shape[0], lvl_v.shape[1]
    if lvl_h.shape != (ny, nx - 1) or lvl_v.shape != (ny - 1, nx):
        raise ValueError("the seam masks must be (ny, nx - 1) and (ny - 1, nx)")
    j0, i0 = int(seed[0]), int(seed[1])
    if not (0 <= j0 < ny and 0 <= i0 < nx):
        raise ValueError("the seed is not a pixel of the grid")
    level = np.zeros((ny, nx), dtype=np.int32)
    unresolved = np.zeros((ny, nx), dtype=np.bool_)
    _ray_seam_kernel(lvl_h, lvl_v, j0, i0, level, unresolved)
    return level, unresolved


# --------------------------------------------------------------------------
# the sheets of gamma: twists, sheet-aligned grids, the spiral view (session E6)
# --------------------------------------------------------------------------
# Move the parameter up by s sheets: gamma = gamma_0 + 2 pi i s, s any real number
# (a whole sheet for integer s; c itself turns by 2 pi s). Under the pointwise
# z-anchored lift, w_n = 2 pi i p^(n-1) s + v_n, and v is the lift at gamma_0 of
# the NON-AUTONOMOUS map
#     zhat_(n+1) = zhat_n^p + c_0 exp(-2 pi i tau_n),    tau_n = fract((p^n - 1) s),
# with |z_n| = |zhat_n|. The numbers tau_n are the "twists" of the shift
# (sheet_twists; for a whole sheet k they are fract(p^n k)). twisted_escape runs
# the lift with any twist sequence, so the sheets become members of a family of
# pictures indexed by the twist vector.

def sheet_twists(k, p, n_levels, exact_p=None):
    """The twists tau_n = (p^n - 1) k mod 1 of a shift by k sheets, n = 1 .. N - 1, as floats in (-1/2, 1/2].

    k: the shift of Im gamma in units of 2 pi. For an integer k (a whole sheet) tau_n is
    fract(p^n k); any real k is accepted (an int, a Fraction, or a float taken as the binary
    number it is) and then describes the picture at gamma_0 + 2 pi i k against the one at
    gamma_0. p real. exact_p as in lifted_escape: None (the float p as the binary number it
    is), a Fraction, "phi", "plastic", or a function of no arguments returning an mpmath
    real at the working precision. The products are formed exactly (Fractions) or with
    enough bits (mpmath), so the values are right at any depth. Entry n - 1 belongs to
    tau_n, the phase that enters z_(n+1).
    """
    from fractions import Fraction

    n_lev = int(n_levels)
    if n_lev < 1:
        raise ValueError("need at least one level")
    pc = complex(p)
    if pc.imag != 0.0:
        raise ValueError("sheet_twists takes a real exponent")
    out = np.zeros(max(0, n_lev - 1), dtype=np.float64)
    half = Fraction(1, 2)
    if exact_p is None or isinstance(exact_p, (int, Fraction)):
        fr = Fraction(pc.real) if exact_p is None else Fraction(exact_p)
        if abs(float(fr) - pc.real) > 1e-12 * abs(pc.real):
            raise ValueError("exact_p does not match p")
        k_fr = Fraction(k)
        x = k_fr
        for n in range(1, n_lev):
            x = x * fr
            y = x - k_fr
            out[n - 1] = float(y - math.ceil(y - half))
        return out
    import mpmath as mp

    kf = Fraction(k)
    size = max(1.0, abs(float(kf))) * max(1.0, abs(pc.real)) ** n_lev
    bits = int(math.log2(size)) + 96
    dps = int(bits * 0.30103) + 8
    with mp.workdps(dps):
        pm = _mp_exponent(pc.real, exact_p, dps)
        if abs(float(pm) - pc.real) > 1e-12 * abs(pc.real):
            raise ValueError("exact_p does not match p")
        k_mp = mp.mpf(kf.numerator) / mp.mpf(kf.denominator)
        x = k_mp
        for n in range(1, n_lev):
            x = x * pm
            y = x - k_mp
            out[n - 1] = float(y - mp.ceil(y - mp.mpf(1) / 2))
    return out


@njit(parallel=True, cache=True)
def twisted_escape_kernel(gamma, twist, mode, a, b, pc, n_frac, p_re, max_iter, n_limbs, band, full,
                          mu, n_out, nw_out, nu_out, b_out, rho_out, t_out):
    """lifted_escape_exact_kernel for a real exponent, with the phase 2 pi twist[n - 1] taken off X_n.

    mode 0: p = a / b; mode 1: fixed-point limbs pc. Levels beyond the twist array have twist 0.
    Fills the output arrays (see twisted_escape).
    """
    ny, nx = gamma.shape
    lnp = np.log(np.abs(p_re))
    n_tw = twist.shape[0]
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                b_out[j, i] = complex(np.nan, np.nan)
                rho_out[j, i] = np.nan
                t_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            x = g.imag / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            n_k = 0
            sign = 1
            if k0 != 0.0:
                mag[0] = np.int64(np.abs(k0))
                n_k = 1
                if k0 < 0.0:
                    sign = -1
            nw = 0
            nu = 0
            scale = 1.0                       # p^(n-1)
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if nw == 0:
                    if n_k > 1:
                        nw = n
                    elif n_k == 1:
                        if TWO_PI * np.abs(sign * mag[0] + t) > band:
                            nw = n
                    elif TWO_PI * np.abs(t) > band:
                        nw = n
                if n == max_iter:
                    break
                rho_u = p_re * rho
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t
                d_re = g.real - rho_u
                fr = t0 - f
                if n - 1 < n_tw:
                    fr -= twist[n - 1]        # the only place the twist enters: the phase of X_n
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    rho = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    rho = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    ell = np.log(1.0 + np.exp(complex(d_re, d_im)))
                    rho = rho_u + ell.real
                    l_im = ell.imag
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                t = s - m
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m))
                if n_k < 0:
                    nu = n
                    break
                scale = scale * p_re
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if full:
                kf = 0.0
                if n_k > 0:
                    kf = sign * _limbs_to_float(mag, n_k)
                b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                rho_out[j, i] = rho
                t_out[j, i] = t


def twisted_escape(gamma, p, max_iter, twist, backend="exact", exact_p=None, full=True):
    """The z-anchored lift with a phase sequence: zhat_(n+1) = zhat_n^p + c exp(-2 pi i twist[n - 1]).

    gamma: complex array of log c (any sheet; the sheet of gamma acts as in lifted_escape).
    p: real exponent. twist: floats, entry n - 1 is the twist tau_n in turns that enters
    z_(n+1); levels beyond the array have twist 0. backend "exact" (p rational) or "fixed",
    exact_p as in lifted_escape: the sheet index of the state is exact at any depth.

    With twist all zero this is lifted_escape(gamma, p, max_iter, backend=backend), field by
    field. With twist = sheet_twists(k, p, max_iter) it is the lift at gamma + 2 pi i k
    (sheet k for an integer k, any height for a real one): the same mu, n and rho, while the
    angle is the REDUCED one, Theta_n - 2 pi p^(n-1) k.

    Returns the dict of lifted_escape (mu, n, nw, nu, b, rho, t). nw, b and t belong to the
    reduced angle, so lift_classify gives the classes of the reduced state: 0 where it stays
    in the band (z_n then converges if the twists die out), 2 where it winds.
    """
    from fractions import Fraction

    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    pc_ = complex(p)
    if pc_.imag != 0.0:
        raise ValueError("twisted_escape takes a real exponent")
    p_re = pc_.real
    if p_re <= 0.0:
        raise ValueError("the exact backends need p > 0")
    if backend not in ("exact", "fixed"):
        raise ValueError("unknown backend %r" % (backend,))
    twist = np.ascontiguousarray(np.asarray(twist, dtype=np.float64).ravel())
    if twist.size and not np.isfinite(twist).all():
        raise ValueError("the twists must be finite")
    finite = g2.imag[np.isfinite(g2.imag)]
    if finite.size and np.abs(finite).max() > 1e8:
        raise ValueError("Im gamma is too large for the sheet index of the start value")
    big = g2.shape if full else (1, 1)
    out = {
        "mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
        "nw": np.empty(g2.shape, dtype=np.int32), "nu": np.empty(g2.shape, dtype=np.int32),
        "b": np.empty(big, dtype=np.complex128), "rho": np.empty(big, dtype=np.float64),
        "t": np.empty(big, dtype=np.float64),
    }
    n_limbs = int((int(max_iter) * max(0.0, math.log2(p_re)) + 64.0) / LIMB_BITS) + 4      # as lifted_escape
    if backend == "exact":
        fr = Fraction(p_re if exact_p is None else exact_p)
        if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
            raise ValueError("p is not a small fraction: pass exact_p=Fraction(a, b)")
        if abs(float(fr) - p_re) > 1e-12 * abs(p_re):
            raise ValueError("exact_p does not match p")
        a, b, p_use = int(fr.numerator), int(fr.denominator), float(fr)
        pc, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
    else:
        n_frac = n_limbs + 3
        big_p = _exact_real(p_re if exact_p is None else exact_p, LIMB_BITS * n_frac)
        if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - p_re) > 1e-12 * abs(p_re):
            raise ValueError("exact_p does not match p")
        limbs = []
        while big_p:
            limbs.append(big_p & LIMB_MASK)
            big_p >>= LIMB_BITS
        pc = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
        a, b, p_use, mode = 1, 1, p_re, 1
    tw = twist if twist.size else np.zeros(1, dtype=np.float64)
    twisted_escape_kernel(g2, tw, mode, a, b, pc, int(n_frac), p_use, int(max_iter), n_limbs, band_half_width(p_re),
                          bool(full), out["mu"], out["n"], out["nw"], out["nu"], out["b"], out["rho"], out["t"])
    for key in ("mu", "n", "nw", "nu"):
        out[key] = out[key].reshape(shape)
    for key in ("b", "rho", "t"):
        out[key] = out[key].reshape(shape) if full else None
    return out


def sheet_grid(re_range, sheets, nx=300, rows_per_sheet=None):
    """Unrolled gamma grid whose rows are aligned to the sheets, so that a shift by s sheets is s * R rows.

    Sheet k is the strip (2 k - 1) pi < Im gamma <= (2 k + 1) pi. sheets = (k_lo, k_hi), both
    included. Every sheet has the same R = rows_per_sheet rows, at Im gamma = 2 pi k + y_j with
    the same offsets y_j on every sheet (default R: the value that makes the pixels as square
    as possible). Returns (gamma, extent); gamma has shape (R * (k_hi - k_lo + 1), nx), row 0
    at the bottom, and row (k - k_lo) * R + j belongs to sheet k.
    """
    x0, x1 = float(re_range[0]), float(re_range[1])
    k_lo, k_hi = int(sheets[0]), int(sheets[1])
    if k_hi < k_lo or nx < 1:
        raise ValueError("need k_lo <= k_hi and at least one column")
    dx = (x1 - x0) / nx
    rows = max(1, int(round(TWO_PI / dx))) if rows_per_sheet is None else int(rows_per_sheet)
    if rows < 1:
        raise ValueError("need at least one row per sheet")
    x = x0 + (np.arange(nx) + 0.5) * dx
    y = -math.pi + (np.arange(rows) + 0.5) * (TWO_PI / rows)
    k = np.arange(k_lo, k_hi + 1, dtype=np.float64)
    yy = (TWO_PI * k[:, None] + y[None, :]).ravel()
    gamma = x[None, :] + 1j * yy[:, None]
    return gamma, (x0, x1, (2 * k_lo - 1) * math.pi, (2 * k_hi + 1) * math.pi)


def spiral_gamma(zeta, gamma_a, x0, dx):
    """The spiral view (plan section 5.7): the point of the unrolled gamma-plane shown at an image point zeta.

    The strip x0 <= Re gamma < x0 + dx, with all its sheets, is wrapped conformally into the
    punctured zeta-plane: g = gamma_a + (1 - i dx / 2 pi) Log zeta, turn = floor((Re g - x0) / dx),
    gamma = g - turn (dx + 2 pi i). gamma is continuous across the cut of Log zeta. Its only
    jump is on the spiral where Re g - x0 is a multiple of dx: there the right edge of the
    strip at one height meets the left edge 2 pi lower. Along a ray from the origin
    successive turns are 2 pi + dx^2 / 2 pi apart in Im gamma, and a factor e^dx apart in |zeta|.

    zeta: complex array (zeta = 0 gives a non-finite gamma, which the kernels take as
    interior). Returns (gamma, turn) with turn an int32 array.
    """
    zeta = np.asarray(zeta, dtype=np.complex128)
    dx = float(dx)
    if dx <= 0.0:
        raise ValueError("dx must be positive")
    with np.errstate(divide="ignore", invalid="ignore"):
        big_l = np.log(zeta)
        g = complex(gamma_a) + (1.0 - 1j * dx / TWO_PI) * big_l
        good = np.isfinite(g.real) & np.isfinite(g.imag)
        turn = np.floor((np.where(good, g.real, 0.0) - float(x0)) / dx)
        gamma = np.where(good, g - turn * (dx + 1j * TWO_PI), complex(np.nan, np.nan))
    return gamma, turn.astype(np.int32)


def star_discrepancy_1d(x):
    """Exact star discrepancy of points in [0, 1): sup over t of |#{x_i < t} / N - t|."""
    x = np.sort(np.asarray(x, dtype=np.float64).ravel())
    n = x.size
    if n == 0:
        raise ValueError("need at least one point")
    if x[0] < 0.0 or x[-1] > 1.0:
        raise ValueError("the points must lie in [0, 1]")
    i = np.arange(1, n + 1, dtype=np.float64)
    return float(max((i / n - x).max(), (x - (i - 1.0) / n).max()))


@njit(cache=True)
def _l2_star_kernel(pts):
    n, d = pts.shape
    s1 = 0.0
    for i in range(n):
        prod = 1.0
        for j in range(d):
            prod *= 1.0 - pts[i, j] * pts[i, j]
        s1 += prod
    s2 = 0.0
    for i in range(n):
        for l in range(i, n):
            prod = 1.0
            for j in range(d):
                prod *= 1.0 - max(pts[i, j], pts[l, j])
            s2 += prod if l == i else 2.0 * prod
    return 3.0 ** (-d) - 2.0 ** (1 - d) * s1 / n + s2 / (n * n)


def l2_star_discrepancy(points):
    """L2 star discrepancy of points in [0, 1)^d by Warnock's formula (exact, O(N^2 d)).

    points: (N, d), or (N,) for d = 1. A random set has the expected square
    (2^-d - 3^-d) / N; a low-discrepancy sequence falls about like 1 / N.
    """
    pts = np.asarray(points, dtype=np.float64)
    if pts.ndim == 1:
        pts = pts[:, None]
    if pts.ndim != 2 or pts.shape[0] < 1:
        raise ValueError("points must be (N, d)")
    if pts.min() < 0.0 or pts.max() > 1.0:
        raise ValueError("the points must lie in [0, 1]")
    return float(math.sqrt(max(0.0, _l2_star_kernel(np.ascontiguousarray(pts)))))


# --------------------------------------------------------------------------
# tetration and the exponential family on the cover (session E7)
# --------------------------------------------------------------------------
# Tetration z <- c^z is z <- exp(gamma z) with gamma = log c on some strip
# (2 k - 1) pi < Im gamma <= (2 k + 1) pi: branch k of c^z. On the cover, with
# w_n = log z_n, the map is ENTIRE:
#     w_1 = gamma,    w_(n+1) = gamma exp(w_n).
# There is no logarithm in it, so no branch is chosen after the strip of gamma,
# and w_(n+1) depends on w_n through z_n = exp(w_n) only: the sheet index
# round(Im w_n / 2 pi) can be read off, and it is never fed back.
# With kappa = log gamma and v_n = w_(n+1) + kappa this is v <- exp(v) + kappa,
# the orbit of the singular value kappa:  w_n = E^n(kappa) - kappa.

CAPTURE_RHO = 46.0                        # "captured" when ln|z_n| < -CAPTURE_RHO: z_(n+1) = 1 = z_0 to 1e-20


@njit(parallel=True, cache=True)
def exp_escape_kernel(gamma, max_iter, max_period, tol, theta_safe, full,
                      mu, n_out, nc_out, per_out, nu_out, lam_out, rmin_out, rho_out, th_out):
    """w_1 = gamma, w_(n+1) = gamma exp(w_n). Fills the output arrays (see exp_escape)."""
    ny, nx = gamma.shape
    for j in prange(ny):
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nc_out[j, i] = 0
            per_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                lam_out[j, i] = np.nan
                rmin_out[j, i] = np.nan
                rho_out[j, i] = np.nan
                th_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            ag = np.abs(g)
            lng = np.log(ag) if ag > 0.0 else -np.inf
            w = g                             # w_1
            rmin = w.real
            nc = 0
            nu = 0
            escaped = False
            for n in range(1, max_iter):
                # w is w_n here; the escape of w_1 is not tested (as in tetration_escape)
                if nc == 0 and w.real < -CAPTURE_RHO:
                    nc = n
                if nu == 0 and np.abs(w.imag) > theta_safe and w.real + lng > -37.0:
                    nu = n                    # the phase of z_n is needed and is not trusted
                rho_prev = w.real
                w = g * np.exp(w)             # w_(n+1); Re w_n <= 46 here, so nothing overflows
                if w.real < rmin:
                    rmin = w.real
                if w.real > ESCAPE_RHO:
                    f = 0.0
                    if rho_prev > 0.0:
                        f = np.log(w.real / ESCAPE_RHO) / np.log(w.real / rho_prev)
                    mu[j, i] = (n + 1) - f
                    n_out[j, i] = n + 1
                    escaped = True
                    break
                if not (np.isfinite(w.real) and np.isfinite(w.imag)):
                    break
            if (not escaped) and nc == 0 and w.real < -CAPTURE_RHO:
                nc = max_iter
            nc_out[j, i] = nc
            nu_out[j, i] = nu
            if full:
                rmin_out[j, i] = rmin
                rho_out[j, i] = w.real
                th_out[j, i] = w.imag
            if escaped or not (np.isfinite(w.real) and np.isfinite(w.imag)):
                continue
            # the orbit has not escaped: look for a cycle, w_(N + q) = w_N
            w0 = w
            scale = tol * (1.0 + np.abs(w0))
            s = 0.0
            for q in range(1, max_period + 1):
                if w.real > 700.0:
                    break
                w = g * np.exp(w)
                if w.real > ESCAPE_RHO or not (np.isfinite(w.real) and np.isfinite(w.imag)):
                    break                     # a late escape: no cycle
                s += w.real + lng             # ln|f'(z)| = ln|gamma z_(n+1)| along the orbit
                if np.abs(w - w0) <= scale:
                    per_out[j, i] = q
                    if full:
                        lam_out[j, i] = s
                    break


def exp_escape(gamma, max_iter, max_period=64, tol=1e-8, theta_safe=None, full=True):
    """Escape data of tetration z <- c^z = exp(gamma z), z_0 = 1, on the cover: w_1 = gamma, w' = gamma exp(w).

    gamma: complex array, log c on ANY strip (strip k is branch k of c^z; for the
    principal branch pass np.log(c)). A non-finite gamma (c = 0) is interior.
    The map is entire in w, so float64 needs no sheet arithmetic; `nu` flags the
    rare pixel at which the phase of z_n was needed while |Im w_n| > theta_safe
    (default THETA_SAFE).

    Returns a dict of arrays shaped like gamma:
      mu, n   smooth count and escape index (rho_n = Re w_n > 46), with the
              conventions and the formula of tetration_escape
      nc      first level n with rho_n < -CAPTURE_RHO ("captured": z_n = 0 and
              z_(n+1) = 1 = z_0 to 1e-20), 0 if none. The orbit is iterated on.
      per     for a pixel that has not escaped: the smallest q <= max_period
              with |w_(N+q) - w_N| <= tol (1 + |w_N|), N = max_iter; 0 if none
      nu      0 if resolved, else the first level whose phase was not trusted
      lam     ln|multiplier| of that cycle, sum of (rho_j + ln|gamma|) over it
              (NaN without a cycle, -inf or hugely negative after a capture)
      rmin    the smallest rho_n met up to the escape level or max_iter
      rho, th Re w_n and Im w_n (the UNWRAPPED angle of z_n) at the last level
              reached: the escape level, or max_iter
    full=False skips lam, rmin, rho and th.
    """
    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    if int(max_iter) < 1 or int(max_period) < 0:
        raise ValueError("need max_iter >= 1 and max_period >= 0")
    big = g2.shape if full else (1, 1)
    out = {
        "mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
        "nc": np.empty(g2.shape, dtype=np.int32), "per": np.empty(g2.shape, dtype=np.int32),
        "nu": np.empty(g2.shape, dtype=np.int32),
        "lam": np.empty(big, dtype=np.float64), "rmin": np.empty(big, dtype=np.float64),
        "rho": np.empty(big, dtype=np.float64), "th": np.empty(big, dtype=np.float64),
    }
    ts = float(THETA_SAFE if theta_safe is None else theta_safe)
    exp_escape_kernel(g2, int(max_iter), int(max_period), float(tol), ts, bool(full),
                      out["mu"], out["n"], out["nc"], out["per"], out["nu"],
                      out["lam"], out["rmin"], out["rho"], out["th"])
    for key in ("mu", "n", "nc", "per", "nu"):
        out[key] = out[key].reshape(shape)
    for key in ("lam", "rmin", "rho", "th"):
        out[key] = out[key].reshape(shape) if full else None
    return out


def exp_orbit_mp(gamma, n_levels, dps=60, stop_at_escape=True):
    """mpmath reference of the lifted exponential map: [w_1, ..., w_m], w_1 = gamma, w' = gamma exp(w).

    gamma: complex (taken as the binary number it is) or an mpmath number.
    Stops after the first w_n, n >= 2, with Re w_n > ESCAPE_RHO unless
    stop_at_escape is False (do not switch it off far from the set: the next
    value is a tower). dps must cover the size of Im w_n, up to about 1e20.
    """
    import mpmath as mp

    with mp.workdps(int(dps)):
        g = gamma if isinstance(gamma, (mp.mpf, mp.mpc)) else mp.mpmathify(complex(gamma))
        g = mp.mpc(g)
        ws = [g]
        for _ in range(int(n_levels) - 1):
            if stop_at_escape and len(ws) > 1 and ws[-1].real > ESCAPE_RHO:
                break
            ws.append(g * mp.exp(ws[-1]))
        return ws


@njit(parallel=True, cache=True)
def kappa_escape_kernel(kappa, max_iter, bail0, relative, mu, n_out):
    """v_0 = kappa, v_m = exp(v_(m-1)) + kappa; escape at the first m >= 2 with Re v_m > bailout."""
    ny, nx = kappa.shape
    for j in prange(ny):
        for i in range(nx):
            k = kappa[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            if not (np.isfinite(k.real) and np.isfinite(k.imag)):
                continue
            bail = bail0 + k.real if relative else bail0
            v = k
            x_prev = 0.0
            for m in range(1, max_iter + 1):
                if v.real > 700.0:
                    break
                v = np.exp(v) + k             # v_m
                x = v.real - k.real if relative else v.real
                if m >= 2 and v.real > bail:
                    f = 0.0
                    if x_prev > 0.0 and x > x_prev:
                        b = bail - k.real if relative else bail
                        if b > 0.0:
                            f = np.log(x / b) / np.log(x / x_prev)
                    mu[j, i] = m - f
                    n_out[j, i] = m
                    break
                if not (np.isfinite(v.real) and np.isfinite(v.imag)):
                    break
                x_prev = x


def kappa_escape(kappa, max_iter, bailout=None):
    """Escape data of the exponential family E(v) = exp(v) + kappa: the orbit of its singular value kappa.

    v_0 = kappa, v_m = E(v_(m-1)); the index n is the first m >= 2 with
    Re v_m > bailout (m = 1 is skipped, as tetration_escape skips z_1).
    bailout=None means ESCAPE_RHO + Re kappa at each pixel: with gamma = exp(kappa),
    w_m = v_m - kappa is the lifted tetration orbit of exp_escape, so this is the
    same test as rho_m > ESCAPE_RHO there and gives the same n. A number is used
    as it is (the usual way to draw this family).
    Returns (mu, n) with the conventions of principal_escape; mu is
    n - ln(x_n / b) / ln(x_n / x_(n-1)) with x = Re v (minus Re kappa, and
    b = ESCAPE_RHO, when bailout is None).
    """
    kappa = np.asarray(kappa, dtype=np.complex128)
    shape = kappa.shape
    k2 = np.ascontiguousarray(kappa.reshape(-1, shape[-1]) if kappa.ndim >= 2 else kappa.reshape(1, -1))
    mu = np.empty(k2.shape, dtype=np.float64)
    n_out = np.empty(k2.shape, dtype=np.int32)
    relative = bailout is None
    kappa_escape_kernel(k2, int(max_iter), float(ESCAPE_RHO if relative else bailout), relative, mu, n_out)
    return mu.reshape(shape), n_out.reshape(shape)


def lift_mu_modulus(res, p):
    """Smooth count of the lift from the MODULUS of w_n: n - ln(|w_n| / 46) / ln|p| = 1 - ln(|B| / 46) / ln|p|.

    res: the output of lifted_escape (z-anchored, full=True); B = res["b"] is
    w_n / p^(n-1) at the escape level. Far from the seams w_(n+1) = p w_n, so
    |w| grows by |p| per level whatever the direction of w, and this count is
    continuous across the edge of an escape band. For a complex p the kernel's
    own mu (from Re w_n) is not: Re w turns with arg p. For a real p this is a
    different colouring, not a better one. NaN where the pixel has not escaped.
    """
    b = np.abs(np.asarray(res["b"]))
    lnp = math.log(abs(complex(p)))
    out = np.full(b.shape, np.nan)
    ok = (np.asarray(res["n"]) > 0) & np.isfinite(b) & (b > 0.0)
    out[ok] = 1.0 - (np.log(b[ok]) - math.log(ESCAPE_RHO)) / lnp
    return out


# --------------------------------------------------------------------------
# hashes, value noise, the circle map (session E8)
# --------------------------------------------------------------------------
# Three ways to make "random" numbers from an integer or a real number:
#   int_hash   an integer mixer (shift, xor, multiply): bits are folded on purpose;
#   sin_hash   fract(K sin x), the hash of shader folklore: the argument (in turns)
#              of the entire function exp(2 pi i K sin z) on the real axis;
#   roberts    fract(n alpha): a rigid rotation, no mixing at all.
# value_noise is Perlin's construction in its simplest form: hash(floor x)
# blended by fade(fract x). The circle map x <- x + Omega - (K / 2 pi) sin(2 pi x)
# joins the two ends: K = 0 is the rotation, and one step at K = 2 pi * 43758.5453
# is the sin-hash (its displacement, along the rotation x_n = n / 2 pi).

HASH_GOLD = 0x9E3779B9


@njit(cache=True)
def _mul32(x, m):
    """(x * m) mod 2^32 for 0 <= x, m < 2^32, without leaving the range of int64."""
    lo = (x & 0xFFFF) * m
    hi = ((x >> 16) * m) & 0xFFFF
    return (lo + (hi << 16)) & 0xFFFFFFFF


@njit(cache=True)
def _mix32(x):
    """A 32-bit integer mixer (xor-shift, multiply, twice), on an int64 holding 0 .. 2^32 - 1."""
    x = x & 0xFFFFFFFF
    x = x ^ (x >> 16)
    x = _mul32(x, 0x7FEB352D)
    x = x ^ (x >> 15)
    x = _mul32(x, 0x846CA68B)
    x = x ^ (x >> 16)
    return x


@njit(cache=True)
def _hash_limbs(mag, n, sign, seed):
    """Hash (0 .. 2^32 - 1) of the integer sign * mag[0:n], limbs of 30 bits, zero is n = 0."""
    h = _mix32(seed + HASH_GOLD)
    for q in range(n):
        h = _mix32(h ^ mag[q])
    tail = 0
    if n > 0:
        tail = 2 * n + (1 if sign < 0 else 0)
    return _mix32(h + tail)


@njit(cache=True)
def _hash_pair(a, b, seed):
    """Hash (0 .. 2^32 - 1) of two integers and a seed: for a pixel and a level."""
    h = _mix32(seed + HASH_GOLD)
    h = _mix32(h ^ (a & 0xFFFFFFFF))
    return _mix32(h + (b & 0xFFFFFFFF))


@njit(cache=True)
def _int_hash_kernel(x, seed, out):
    mag = np.zeros(4, dtype=np.int64)
    for i in range(x.shape[0]):
        v = x[i]
        sign = 1
        if v < 0:
            sign = -1
            v = -v
        n = 0
        while v > 0:
            mag[n] = v & LIMB_MASK
            v = v >> LIMB_BITS
            n += 1
        out[i] = _hash_limbs(mag, n, sign, seed)


def int_hash(x, seed=0):
    """An integer hash: uint32 array shaped like the integer array x.

    The integer is hashed through its sign and its 30-bit limbs with a
    multiply-xorshift mixer, so that the kernels can hash a sheet index of any
    size the same way (profile_escape). seed: any integer (taken mod 2^32).
    """
    x = np.asarray(x)
    if x.dtype.kind not in "iu":
        raise TypeError("int_hash takes integers")
    flat = np.ascontiguousarray(x.astype(np.int64).ravel())
    if flat.size and flat.min() == np.iinfo(np.int64).min:
        raise ValueError("the integer is too large")
    out = np.empty(flat.shape, dtype=np.int64)
    _int_hash_kernel(flat, int(seed) & 0xFFFFFFFF, out)
    return out.astype(np.uint32).reshape(x.shape)


def hash01(x, seed=0):
    """int_hash as a float in [0, 1)."""
    return int_hash(x, seed).astype(np.float64) / 4294967296.0


def sin_hash(x, k=43758.5453, dtype=np.float64):
    """fract(k sin x), computed in the arithmetic of `dtype` (float64 or float32).

    The integer part of k sin x takes up to 16 bits of the mantissa: 37 bits are
    left of a float64 and 8 of a float32.
    """
    dt = np.dtype(dtype)
    if dt not in (np.dtype(np.float64), np.dtype(np.float32)):
        raise ValueError("dtype must be float64 or float32")
    xx = np.asarray(x, dtype=dt)
    y = (dt.type(k) * np.sin(xx)).astype(dt)
    return y - np.floor(y)


def fade(t):
    """Perlin's quintic fade 6 t^5 - 15 t^4 + 10 t^3: monotone on [0, 1], flat at both ends."""
    t = np.asarray(t, dtype=np.float64)
    return t * t * t * (t * (t * 6.0 - 15.0) + 10.0)


def value_noise(x, seed=0):
    """Value noise in one dimension: hash01(floor x) blended with hash01(floor x + 1) by fade(fract x).

    Continuous, with zero slope at the integers; between two integers it is monotone.
    """
    x = np.asarray(x, dtype=np.float64)
    k = np.floor(x)
    s = fade(x - k)
    ki = k.astype(np.int64)
    return (1.0 - s) * hash01(ki, seed) + s * hash01(ki + 1, seed)


@njit(cache=True)
def _circle_orbit_kernel(x0, omega, k, frac, turns):
    c = k / TWO_PI
    xi = np.floor(x0)
    xf = x0 - xi
    for i in range(frac.shape[0]):
        frac[i] = xf
        turns[i] = xi
        xf = xf + omega - c * np.sin(TWO_PI * xf)
        fl = np.floor(xf)
        xi += fl
        xf -= fl


def circle_map_orbit(x0, omega, k, n):
    """Orbit of the lifted circle map F(x) = x + omega - (k / 2 pi) sin(2 pi x), real x.

    Returns (frac, turns), two float arrays of length n: x_i = turns_i + frac_i with
    frac in [0, 1) and turns an integer (the "sheet index" of the lift: it is counted and
    never used, because F commutes with x -> x + 1). k = 0 is the rotation by omega;
    0 < k < 1 a circle diffeomorphism; k > 1 is not invertible.
    The rotation number is (turns[-1] + frac[-1] - x0) / (n - 1).
    """
    n = int(n)
    if n < 1:
        raise ValueError("need at least one point")
    frac = np.empty(n, dtype=np.float64)
    turns = np.empty(n, dtype=np.float64)
    _circle_orbit_kernel(float(x0), float(omega), float(k), frac, turns)
    return frac, turns


CIRCLE_Y_ESC = ESCAPE_RHO / TWO_PI        # escape when |Im z| > this: |exp(2 pi i z)| or its inverse > 1e20
CIRCLE_DX_SAFE = 1.0e9                    # after a step with |Re dz| above this, Re z mod 1 is good to 1e-7 only


@njit(parallel=True, cache=True)
def circle_escape_kernel(omega, kk, x0, y0, max_iter, max_period, tol, full,
                         mu, n_out, end_out, per_out, nu_out, lam_out, rot_out, x_out, y_out, yp_out):
    """z_0 = x0 + i y0, z <- z + omega - (kk / 2 pi) sin(2 pi z). Fills the output arrays (see circle_escape)."""
    ny, nx = omega.shape
    c = kk / TWO_PI
    for j in prange(ny):
        for i in range(nx):
            om = omega[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            end_out[j, i] = 0
            per_out[j, i] = 0
            nu_out[j, i] = 0
            if full:
                lam_out[j, i] = np.nan
                rot_out[j, i] = np.nan
                x_out[j, i] = np.nan
                y_out[j, i] = np.nan
                yp_out[j, i] = np.nan
            if not (np.isfinite(om.real) and np.isfinite(om.imag)):
                continue
            x = x0 - np.floor(x0 + 0.5)       # Re z mod 1, kept in [-1/2, 1/2)
            y = y0
            y_prev = y
            adv = 0.0                         # Re z_n - Re z_0, unwrapped
            nu = 0
            escaped = False
            steps = 0
            for n in range(1, max_iter + 1):
                a = TWO_PI * x
                b = TWO_PI * y                # |b| <= 46 here: nothing overflows
                dx = om.real - c * np.sin(a) * np.cosh(b)
                dy = om.imag - c * np.cos(a) * np.sinh(b)
                y_prev = y
                y = y + dy
                xs = x + dx
                x = xs - np.floor(xs + 0.5)
                adv += dx
                steps = n
                if not (np.abs(y) <= CIRCLE_Y_ESC):          # also catches a non-finite y
                    escaped = True
                    n_out[j, i] = n
                    end_out[j, i] = 1 if y > 0.0 else -1
                    r1 = TWO_PI * np.abs(y)
                    r0 = TWO_PI * np.abs(y_prev)
                    f = 0.0
                    if r0 > 0.0 and r1 > r0 and np.isfinite(r1):
                        f = np.log(r1 / ESCAPE_RHO) / np.log(r1 / r0)
                        if f > 1.0:
                            f = 1.0
                    mu[j, i] = n - f
                    break
                if nu == 0 and np.abs(dx) > CIRCLE_DX_SAFE:
                    nu = n                    # the orbit goes on with a Re z that is not trusted
            nu_out[j, i] = nu
            if full:
                x_out[j, i] = x
                y_out[j, i] = y
                yp_out[j, i] = y_prev
                if steps > 0 and not escaped:
                    rot_out[j, i] = adv / steps
            if escaped:
                continue
            # the orbit has not escaped: look for a cycle, z_(N+q) = z_N mod 1
            xr = x
            yr = y
            scale = tol * (1.0 + np.abs(yr))
            s = 0.0
            trn = 0.0
            for q in range(1, max_period + 1):
                a = TWO_PI * x
                b = TWO_PI * y
                ch = np.cosh(b)
                sh = np.sinh(b)
                d_re = 1.0 - kk * np.cos(a) * ch             # F'(z) = 1 - kk cos(2 pi z)
                d_im = kk * np.sin(a) * sh
                d2 = d_re * d_re + d_im * d_im
                s += 0.5 * np.log(d2) if d2 > 0.0 else -np.inf
                dx = om.real - c * np.sin(a) * ch
                dy = om.imag - c * np.cos(a) * sh
                y = y + dy
                xs = x + dx
                x = xs - np.floor(xs + 0.5)
                trn += dx
                if not (np.abs(y) <= CIRCLE_Y_ESC):
                    break                     # a late escape: no cycle
                ddx = x - xr
                ddx = ddx - np.floor(ddx + 0.5)
                if np.abs(ddx) + np.abs(y - yr) <= scale:
                    per_out[j, i] = q
                    if full:
                        lam_out[j, i] = s
                        rot_out[j, i] = np.floor(trn + 0.5) / q
                    break


def circle_critical_point(k, crit=1):
    """A critical point of F(z) = z + omega - (k / 2 pi) sin(2 pi z): cos(2 pi z) = 1 / k.

    k < 1: +-(i / 2 pi) arccosh(1 / k); k = 1: 0 (double); k > 1: +-(1 / 2 pi) arccos(1 / k).
    crit = +1 or -1 chooses the sign. The others differ by integers.
    """
    k = float(k)
    if k <= 0.0:
        raise ValueError("the map has critical points only for k > 0")
    s = 1.0 if crit >= 0 else -1.0
    if k < 1.0:
        return complex(0.0, s * math.acosh(1.0 / k) / TWO_PI)
    return complex(s * math.acos(1.0 / k) / TWO_PI, 0.0)


def circle_escape(omega, k, max_iter, crit=1, z0=None, max_period=64, tol=1e-9, full=True):
    """The complexified circle map z <- z + omega - (k / 2 pi) sin(2 pi z) over a grid of complex omega.

    The orbit starts at a critical point (crit = +1 or -1, see circle_critical_point), or at
    z0 if that is given. The map is entire and commutes with z -> z + 1: Re z is kept mod 1
    and its integer advance is only counted. Both ends of the cylinder are escape routes:
    the orbit has escaped at the first n with |Im z_n| > CIRCLE_Y_ESC (= 46 / 2 pi).

    Returns a dict of arrays shaped like omega:
      mu, n   smooth count and escape index (n = 0, mu = NaN: no escape within max_iter);
              mu = n - ln(r_n / 46) / ln(r_n / r_(n-1)) with r = 2 pi |Im z|, cut to [n - 1, n]
      end     +1 or -1: the end through which the orbit left (the sign of Im z_n); 0 if none
      per     for an orbit that has not escaped: the smallest q <= max_period with
              z_(N+q) = z_N mod 1 to tol (1 + |Im z_N|), N = max_iter; 0 if none
      nu      0 if resolved, else the first level after which the orbit went on with a
              Re z that had lost its digits (a step with |Re dz| > CIRCLE_DX_SAFE)
      lam     ln|multiplier| of that cycle (NaN without one; -inf at a centre)
      rot     rotation number: (advance of Re z over the cycle) / per, an exact fraction,
              where a cycle was found; else the mean advance of Re z per step (NaN after an escape)
      x, y    Re z mod 1 in [-1/2, 1/2) and Im z at the last level; yp: Im z one level earlier
    full=False skips lam, rot, x, y, yp.
    """
    omega = np.asarray(omega, dtype=np.complex128)
    shape = omega.shape
    o2 = np.ascontiguousarray(omega.reshape(-1, shape[-1]) if omega.ndim >= 2 else omega.reshape(1, -1))
    if int(max_iter) < 1 or int(max_period) < 0:
        raise ValueError("need max_iter >= 1 and max_period >= 0")
    zc = complex(z0) if z0 is not None else circle_critical_point(k, crit)
    if abs(zc.imag) > CIRCLE_Y_ESC:
        raise ValueError("the start point lies beyond the escape height")
    big = o2.shape if full else (1, 1)
    out = {
        "mu": np.empty(o2.shape, dtype=np.float64), "n": np.empty(o2.shape, dtype=np.int32),
        "end": np.empty(o2.shape, dtype=np.int8), "per": np.empty(o2.shape, dtype=np.int32),
        "nu": np.empty(o2.shape, dtype=np.int32),
        "lam": np.empty(big, dtype=np.float64), "rot": np.empty(big, dtype=np.float64),
        "x": np.empty(big, dtype=np.float64), "y": np.empty(big, dtype=np.float64),
        "yp": np.empty(big, dtype=np.float64),
    }
    circle_escape_kernel(o2, float(k), zc.real, zc.imag, int(max_iter), int(max_period), float(tol), bool(full),
                         out["mu"], out["n"], out["end"], out["per"], out["nu"], out["lam"], out["rot"],
                         out["x"], out["y"], out["yp"])
    for key in ("mu", "n", "end", "per", "nu"):
        out[key] = out[key].reshape(shape)
    for key in ("lam", "rot", "x", "y", "yp"):
        out[key] = out[key].reshape(shape) if full else None
    return out


# --------------------------------------------------------------------------
# twist profiles: one kernel for every pointwise rule on the cover (session E8)
# --------------------------------------------------------------------------
# State on the cover: rho = ln|z_n| and the unwrapped angle Theta_n = 2 pi (k_n + t_n),
# k_n an exact integer (the sheet index), t_n in (-1/2, 1/2]. A rule decides the phase
# of the power: in turns it is
#     p (j_n + t_n) + T_n,
# and then z_(n+1) = z_n^p + c is added with the z-anchored logarithm, as the lift does.
#   index  what j_n is. "lift": j = k (the analytic continuation of session E3).
#          "principal": j = 0. "levels": j = levels[n - 1], one sequence for all pixels.
#          "pixel_hash": j uniform in 0 .. n_symbols - 1 from an integer hash of
#          (pixel, level, seed): the random walk on the tree of branches.
#          "sheet_hash": j = hash(k) mod n_symbols, k the sheet the pointwise step
#          reached: a hash of the sheet index that stays a branch rule.
#          Every such rule takes a value of z^p, so it is a branch rule, and it has an
#          itinerary in the sense of march_branch: itin[n - 1] = j_(n+1) - (the sheet the
#          pointwise step gives w_(n+1)).
#   twist  a real number of turns T_n added to the phase; unless it is a multiple of p
#          (mod 1) the result is not a value of z^p.
#          "sheet_hash": amp * hash01(k) (optionally in `steps` equal steps): constant on
#          a sheet, a jump at every sheet edge. "value_noise": amp * value_noise(k + t + 1/2):
#          the hash of the sheet index blended by Perlin's fade, continuous everywhere.
#          "sine": omega - (k_sine / 2 pi) sin(2 pi t): with it the angle map is
#          x -> p x + omega - (K / 2 pi) sin(2 pi x), the circle map for p = 1.
#          "pixel_hash": amp * hash01(pixel, level, seed): independent uniform phases.
#          phases[n - 1] is added in every mode (a rotation of z^p at level n).

PROFILE_INDEX = {"lift": 0, "principal": 1, "levels": 2, "pixel_hash": 3, "sheet_hash": 4}
PROFILE_TWIST = {None: 0, "none": 0, "sheet_hash": 1, "value_noise": 2, "sine": 3, "pixel_hash": 4}


@njit(parallel=True, cache=True)
def profile_escape_kernel(gamma, index_mode, twist_mode, levels, phases, amp, steps, k_sine, omega_t, seed, n_sym,
                          mode, a, b, pc, n_frac, p_re, max_iter, n_limbs, band, full,
                          mu, n_out, nw_out, nu_out, b_out, rho_out, t_out, k1_out, itin):
    """The exact-index lift with an index rule and a twist (see the comment above). Fills the output arrays."""
    ny, nx = gamma.shape
    lnp = np.log(np.abs(p_re))
    n_lev = levels.shape[0]
    n_ph = phases.shape[0]
    n_itin = itin.shape[2]
    seed2 = _mix32(seed ^ 0x5BD1E995)
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        mag2 = np.zeros(n_limbs + 1, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            pix = j * nx + i
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            k1_out[j, i] = 0
            for q in range(n_itin):
                itin[j, i, q] = 0
            if full:
                b_out[j, i] = complex(np.nan, np.nan)
                rho_out[j, i] = np.nan
                t_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            x = g.imag / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            jv = np.int64(k0)
            if index_mode == 1:
                jv = 0
            elif index_mode == 2:
                jv = levels[0] if n_lev > 0 else 0
            elif index_mode == 3:
                jv = _hash_pair(pix, 1, seed) % n_sym
            elif index_mode == 4:
                mag[0] = abs(jv)
                jv = _hash_limbs(mag, 1 if jv != 0 else 0, 1 if jv >= 0 else -1, seed) % n_sym
            k1_out[j, i] = jv
            n_k = 0
            sign = 1
            if jv != 0:
                mag[0] = abs(jv)
                n_k = 1
                if jv < 0:
                    sign = -1
            nw = 0
            nu = 0
            scale = 1.0                       # p^(n-1)
            for n in range(1, max_iter + 1):
                if not np.isfinite(rho):
                    break
                if rho > ESCAPE_RHO:
                    mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                    n_out[j, i] = n
                    break
                if nw == 0:
                    if n_k > 1:
                        nw = n
                    elif n_k == 1:
                        if TWO_PI * np.abs(sign * mag[0] + t) > band:
                            nw = n
                    elif TWO_PI * np.abs(t) > band:
                        nw = n
                if n == max_iter:
                    break
                # the twist of this level, from the state before the power
                tw = 0.0
                if n - 1 < n_ph:
                    tw = phases[n - 1]
                if twist_mode == 1:
                    h = _hash_limbs(mag, n_k, sign, seed) / 4294967296.0
                    if steps > 0:
                        h = np.floor(steps * h) / steps
                    tw += amp * h
                elif twist_mode == 2:
                    h0 = _hash_limbs(mag, n_k, sign, seed) / 4294967296.0
                    for q in range(n_k):
                        mag2[q] = mag[q]
                    n2, s2 = _limbs_add_small(mag2, n_k, sign, 1)
                    h1 = _hash_limbs(mag2, n2, s2, seed) / 4294967296.0
                    u = t + 0.5
                    u = u * u * u * (u * (u * 6.0 - 15.0) + 10.0)
                    tw += amp * ((1.0 - u) * h0 + u * h1)
                elif twist_mode == 3:
                    tw += omega_t - k_sine / TWO_PI * np.sin(TWO_PI * t)
                elif twist_mode == 4:
                    tw += amp * (_hash_pair(pix, n, seed2) / 4294967296.0)
                rho_u = p_re * rho
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t + tw
                d_re = g.real - rho_u
                fr = t0 - f
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    rho = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    rho = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    ell = np.log(1.0 + np.exp(complex(d_re, d_im)))
                    rho = rho_u + ell.real
                    l_im = ell.imag
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                t = s - m
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m))
                if n_k < 0:
                    nu = n
                    break
                if index_mode != 0:           # put w_(n+1) on the sheet the rule names
                    jv = 0
                    if index_mode == 2:
                        jv = levels[n] if n < n_lev else 0
                    elif index_mode == 3:
                        jv = _hash_pair(pix, n + 1, seed) % n_sym
                    elif index_mode == 4:
                        jv = _hash_limbs(mag, n_k, sign, seed) % n_sym
                    if n - 1 < n_itin:
                        kpw = 0.0
                        if n_k == 1:
                            kpw = float(sign * mag[0])
                        elif n_k > 1:
                            kpw = sign * 1.0e9
                        itin[j, i, n - 1] = np.int8(max(-127.0, min(127.0, jv - kpw)))
                    n_k = 0
                    sign = 1
                    if jv != 0:
                        mag[0] = abs(jv)
                        n_k = 1
                        if jv < 0:
                            sign = -1
                scale = scale * p_re
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if full:
                kf = 0.0
                if n_k > 0:
                    kf = sign * _limbs_to_float(mag, n_k)
                b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                rho_out[j, i] = rho
                t_out[j, i] = t


def profile_escape(gamma, p, max_iter, index="lift", twist=None, amp=1.0, steps=0, k_sine=0.0, omega=0.0,
                   levels=None, phases=None, seed=0, n_symbols=None, backend="exact", exact_p=None, n_itin=0,
                   full=True):
    """Escape data of a pointwise rule given as an index rule and a twist profile, with an exact sheet index.

    gamma: complex array of log c (for a c-plane grid pass np.log(c)); p: real exponent.
    The phase of the power at level n is p (j_n + t_n) + T_n turns, with t_n the angle of z_n
    in (-1/2, 1/2] turns; the sum with c is taken as the lift takes it.
    index: "lift" (j = the sheet index k, the default), "principal" (j = 0), "levels"
      (j = levels[n - 1], an integer sequence; 0 beyond its end), "pixel_hash" (j uniform in
      0 .. n_symbols - 1 from a hash of pixel, level and seed; n_symbols defaults to the
      denominator of p), "sheet_hash" (j = hash(k) mod n_symbols, k the sheet index the
      pointwise step reached: a table from sheets to branches).
    twist: None, "sheet_hash" (amp * hash01(k), in `steps` equal steps if steps > 0),
      "value_noise" (amp * value_noise(k + t + 1/2)), "sine" (omega - (k_sine / 2 pi) sin(2 pi t)),
      "pixel_hash" (amp * a uniform number per pixel and level). phases: floats, entry n - 1
      is added to T_n in every mode.
    backend "exact" (p rational) or "fixed", exact_p as in lifted_escape.

    With the defaults this is lifted_escape(gamma, p, max_iter, backend=backend), field by
    field; index="principal" is the principal rule (the picture of principal_escape).

    Returns the dict of lifted_escape (mu, n, nw, nu, b, rho, t; nw, b and t belong to the
    state the rule keeps) and
      gamma  the grid on the cover as the rule starts it (the sheet of w_1 is j_1)
      itin   with n_itin > 0 and an index rule: int8 (ny, nx, n_itin), the itinerary in the
             sense of march_branch, zero from the pixel's escape on. With no twist,
             branch_escape(out["gamma"], p, out["itin"], N) is this rule up to level
             n_itin + 1, and branch_seam_levels finds its seams.
    """
    from fractions import Fraction

    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    pc_ = complex(p)
    if pc_.imag != 0.0:
        raise ValueError("profile_escape takes a real exponent")
    p_re = pc_.real
    if p_re <= 0.0:
        raise ValueError("the exact backends need p > 0")
    if backend not in ("exact", "fixed"):
        raise ValueError("unknown backend %r" % (backend,))
    if index not in PROFILE_INDEX:
        raise ValueError("unknown index rule %r" % (index,))
    if twist not in PROFILE_TWIST:
        raise ValueError("unknown twist %r" % (twist,))
    lev = np.zeros(0, dtype=np.int64)
    if index == "levels":
        if levels is None:
            raise ValueError("index='levels' needs the sequence `levels`")
        lev_in = np.asarray(levels)
        if lev_in.dtype.kind not in "iu":
            raise TypeError("levels must be integers")
        lev = np.ascontiguousarray(lev_in.astype(np.int64).ravel())
        if lev.size and np.abs(lev).max() >= 2 ** 29:
            raise ValueError("a level symbol is too large")
    ph = np.zeros(0, dtype=np.float64)
    if phases is not None:
        ph = np.ascontiguousarray(np.asarray(phases, dtype=np.float64).ravel())
        if ph.size and not np.isfinite(ph).all():
            raise ValueError("the phases must be finite")
    for name, val in (("amp", amp), ("k_sine", k_sine), ("omega", omega)):
        if not math.isfinite(float(val)):
            raise ValueError("%s must be finite" % name)
    finite = g2.imag[np.isfinite(g2.imag)]
    if finite.size and np.abs(finite).max() > 1e8:
        raise ValueError("Im gamma is too large for the sheet index of the start value")
    n_limbs = int((int(max_iter) * max(0.0, math.log2(p_re)) + 64.0) / LIMB_BITS) + 4      # as lifted_escape
    if backend == "exact":
        fr = Fraction(p_re if exact_p is None else exact_p)
        if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
            raise ValueError("p is not a small fraction: pass exact_p=Fraction(a, b)")
        if abs(float(fr) - p_re) > 1e-12 * abs(p_re):
            raise ValueError("exact_p does not match p")
        a, b, p_use = int(fr.numerator), int(fr.denominator), float(fr)
        pc, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
    else:
        n_frac = n_limbs + 3
        big_p = _exact_real(p_re if exact_p is None else exact_p, LIMB_BITS * n_frac)
        if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - p_re) > 1e-12 * abs(p_re):
            raise ValueError("exact_p does not match p")
        limbs = []
        while big_p:
            limbs.append(big_p & LIMB_MASK)
            big_p >>= LIMB_BITS
        pc = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
        a, b, p_use, mode = 1, 1, p_re, 1
    n_sym = 1
    if index in ("pixel_hash", "sheet_hash"):
        if n_symbols is None:
            if backend != "exact":
                raise ValueError("index=%r needs n_symbols for an irrational exponent" % (index,))
            n_symbols = b
        n_sym = int(n_symbols)
        if n_sym < 1:
            raise ValueError("need at least one symbol")
    n_it = max(0, int(n_itin)) if index != "lift" else 0
    big = g2.shape if full else (1, 1)
    out = {
        "mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
        "nw": np.empty(g2.shape, dtype=np.int32), "nu": np.empty(g2.shape, dtype=np.int32),
        "b": np.empty(big, dtype=np.complex128), "rho": np.empty(big, dtype=np.float64),
        "t": np.empty(big, dtype=np.float64),
    }
    k1 = np.empty(g2.shape, dtype=np.int64)
    itin = np.zeros(g2.shape + (n_it,), dtype=np.int8)
    profile_escape_kernel(g2, PROFILE_INDEX[index], PROFILE_TWIST[twist], lev, ph, float(amp), int(steps),
                          float(k_sine), float(omega), int(seed) & 0xFFFFFFFF, n_sym,
                          mode, a, b, pc, int(n_frac), p_use, int(max_iter), n_limbs, band_half_width(p_re),
                          bool(full), out["mu"], out["n"], out["nw"], out["nu"], out["b"], out["rho"], out["t"],
                          k1, itin)
    for key in ("mu", "n", "nw", "nu"):
        out[key] = out[key].reshape(shape)
    for key in ("b", "rho", "t"):
        out[key] = out[key].reshape(shape) if full else None
    with np.errstate(invalid="ignore"):
        k0 = np.ceil(g2.imag / TWO_PI - 0.5)
        shift = np.where(np.isfinite(k0), k1 - k0, 0.0)             # sheets between the input and the start
        out["gamma"] = (g2 + 1j * TWO_PI * shift).reshape(shape)
    if int(n_itin) > 0:
        out["itin"] = itin.reshape(shape + (n_it,)) if index != "lift" else \
            np.zeros(shape + (int(n_itin),), dtype=np.int8)
    return out


def lift_index_orbit(gamma, p, n_levels, exact_p=None):
    """The pointwise lift at ONE parameter with the sheet index as a Python integer (no limit on its size).

    gamma: log c (complex, any sheet); p real; exact_p: None (the float p as the binary
    number it is), a Fraction, "phi", "plastic", or a function returning an mpmath real.
    The state is w_n = rho_n + 2 pi i (k_n + t_n). One step is
        p k_n = q_n + sym_n   (q_n an integer, sym_n in (-1, 1) with the sign of k_n),
        k_(n+1) = q_n + m_n,
    where m_n is the small integer round(sym_n + p t_n + Im Log(1 + X_n) / 2 pi): the lift is
    the principal power turned by sym_n turns, and sym_n is all that is read of k_n.

    Returns a dict: "k" (list of Python ints k_1 .. k_L), "m" (int array, m_1 .. m_(L-1)),
    "sym" (float array, sym_1 .. sym_(L-1)), "t" and "rho" (float arrays of length L),
    "n" (the escape level, 0 if none within n_levels). L = n when the orbit escapes.
    """
    from fractions import Fraction

    g = complex(gamma)
    pc_ = complex(p)
    if pc_.imag != 0.0 or pc_.real <= 0.0:
        raise ValueError("lift_index_orbit takes a real exponent p > 0")
    p_re = pc_.real
    n_lev = int(n_levels)
    if n_lev < 1:
        raise ValueError("need at least one level")
    exact = exact_p is None or isinstance(exact_p, (int, Fraction))
    if exact:
        fr = Fraction(p_re) if exact_p is None else Fraction(exact_p)
        if abs(float(fr) - p_re) > 1e-12 * abs(p_re):
            raise ValueError("exact_p does not match p")
        pm = None
    else:
        import mpmath as mp

        fr = None
    x = g.imag / TWO_PI
    k = int(math.ceil(x - 0.5))
    t = x - k
    t0 = t
    rho = g.real
    ks, ms, syms, ts, rhos = [k], [], [], [t], [rho]
    n_esc = 0
    for n in range(1, n_lev + 1):
        if not math.isfinite(rho):
            break
        if rho > ESCAPE_RHO:
            n_esc = n
            break
        if n == n_lev:
            break
        sign = 1 if k >= 0 else -1
        ak = abs(k)
        if exact:
            num = ak * fr.numerator
            q = num // fr.denominator
            frac = (num - q * fr.denominator) / fr.denominator
        else:
            bits = max(1, ak.bit_length()) + 160
            with mp.workdps(int(bits * 0.30103) + 10):
                pm = _mp_exponent(p_re, exact_p, int(bits * 0.30103) + 10)
                if abs(float(pm) - p_re) > 1e-12 * abs(p_re):
                    raise ValueError("exact_p does not match p")
                prod = mp.mpf(ak) * pm
                qf = mp.floor(prod)
                q = int(qf)
                frac = float(prod - qf)
        f = sign * frac + p_re * t
        d_re = g.real - p_re * rho
        frc = t0 - f
        d_im = TWO_PI * (frc - math.ceil(frc - 0.5))
        if d_re > 36.0:
            rho_new = g.real
            l_im = d_im
        elif d_re < -36.0:
            e = math.exp(d_re)
            rho_new = p_re * rho + e * math.cos(d_im)
            l_im = e * math.sin(d_im)
        else:
            ell = cmath.log(1.0 + cmath.exp(complex(d_re, d_im)))
            rho_new = p_re * rho + ell.real
            l_im = ell.imag
        s = f + l_im / TWO_PI
        m = int(math.ceil(s - 0.5))
        t = s - m
        k = sign * q + m
        rho = rho_new
        ks.append(k)
        ms.append(m)
        syms.append(sign * frac)
        ts.append(t)
        rhos.append(rho)
    return {"k": ks, "m": np.array(ms, dtype=np.int64), "sym": np.array(syms, dtype=np.float64),
            "t": np.array(ts, dtype=np.float64), "rho": np.array(rhos, dtype=np.float64), "n": n_esc}


# --------------------------------------------------------------------------
# every branch at once: the correspondence (z' - c)^b = z^a (session E8)
# --------------------------------------------------------------------------
# z -> z^(a/b) + c has b values. A branch rule (principal, lift, c-anchored, a
# perturbation form, a marched branch) picks one of them at every level, so its
# orbit is ONE path in a tree with b children per node. Two sets bound them all:
#   M_all   every path from z_1 = c stays bounded   (inside the non-escaping set of any rule)
#   M_some  some path from z_1 = c stays bounded    (it contains that set)
# branch_reach follows all the paths at once on a bitmap of the z-plane: a cell
# keeps the first point that lands in it, and only that point is continued.

@njit(parallel=True, cache=True)
def branch_reach_kernel(c, p_re, nb, a_num, max_iter, n_grid, cap, first_out, all_out, cells_out, closed_out):
    ny, nx = c.shape
    ph_re = np.empty(nb, dtype=np.float64)
    ph_im = np.empty(nb, dtype=np.float64)
    for q in range(nb):
        ang = TWO_PI * ((a_num * q) % nb) / nb
        ph_re[q] = np.cos(ang)
        ph_im[q] = np.sin(ang)
    for j in prange(ny):
        cell_of = np.full(n_grid * n_grid, -1, dtype=np.int32)       # bitmap: index of the cell's point
        pts = np.empty(cap, dtype=np.complex128)
        where = np.empty(cap, dtype=np.int32)
        edges = np.empty((cap, nb), dtype=np.int32)                  # -1: escapes, -2: not expanded
        depth = np.empty(cap, dtype=np.int32)
        for i in range(nx):
            cc = c[j, i]
            first_out[j, i] = 0
            all_out[j, i] = 0
            cells_out[j, i] = 0
            closed_out[j, i] = 0
            if not (np.isfinite(cc.real) and np.isfinite(cc.imag)):
                continue
            ac = np.abs(cc)
            rad = (1.0 + ac) ** (1.0 / (p_re - 1.0))                 # beyond it every path runs away
            if ac > rad:
                first_out[j, i] = 1
                all_out[j, i] = 1
                closed_out[j, i] = 1
                continue
            h = 2.0 * rad / n_grid
            n_pts = 1
            pts[0] = cc
            ix = min(n_grid - 1, max(0, int((cc.real + rad) / h)))
            iy = min(n_grid - 1, max(0, int((cc.imag + rad) / h)))
            where[0] = iy * n_grid + ix
            cell_of[where[0]] = 0
            lo = 0
            hi = 1
            first = 0
            closed = 0
            for lev in range(2, max_iter + 1):                       # the points of [lo, hi) are z_(lev-1)
                for v in range(lo, hi):
                    z = pts[v]
                    az = np.abs(z)
                    zr = 0.0
                    zi = 0.0
                    if az > 0.0:
                        r = az ** p_re
                        th = p_re * np.arctan2(z.imag, z.real)
                        zr = r * np.cos(th)
                        zi = r * np.sin(th)
                    for q in range(nb):
                        wr = zr * ph_re[q] - zi * ph_im[q] + cc.real
                        wi = zr * ph_im[q] + zi * ph_re[q] + cc.imag
                        if wr * wr + wi * wi > rad * rad:
                            edges[v, q] = -1
                            if first == 0:
                                first = lev
                            continue
                        ix = min(n_grid - 1, max(0, int((wr + rad) / h)))
                        iy = min(n_grid - 1, max(0, int((wi + rad) / h)))
                        cid = iy * n_grid + ix
                        u = cell_of[cid]
                        if u < 0:
                            if n_pts == cap:
                                edges[v, q] = -2                    # out of room: left open
                                continue
                            u = n_pts
                            pts[u] = complex(wr, wi)
                            where[u] = cid
                            cell_of[cid] = u
                            n_pts += 1
                        edges[v, q] = u
                lo = hi
                hi = n_pts
                if lo == hi:
                    closed = 1
                    break
            for v in range(lo, hi):                                  # the last layer was not expanded
                for q in range(nb):
                    edges[v, q] = -2
            first_out[j, i] = first
            cells_out[j, i] = n_pts
            closed_out[j, i] = closed
            # longest path to an escape: depth[v] = 1 + max over children (0 for an escape); a point on
            # or before a cycle, or before an open edge, has none (-1) and keeps a bounded path
            for v in range(n_pts):
                depth[v] = -1
            changed = True
            sweeps = 0
            while changed and sweeps < 4 * max_iter:
                changed = False
                sweeps += 1
                for v in range(n_pts - 1, -1, -1):
                    if depth[v] >= 0:
                        continue
                    best = 0
                    known = True
                    for q in range(nb):
                        e = edges[v, q]
                        if e == -1:
                            continue
                        if e == -2 or depth[e] < 0:
                            known = False
                            break
                        if depth[e] + 1 > best:
                            best = depth[e] + 1
                    if known:
                        depth[v] = best
                        changed = True
            if depth[0] >= 0:
                all_out[j, i] = depth[0] + 2                         # the level of the last z that is still inside, plus one
            for v in range(n_pts):
                cell_of[where[v]] = -1


def branch_reach(c, p, max_iter=400, n_grid=1024, cap=None):
    """All branch sequences of z -> z^p + c at once, p = a / b rational: the sets M_all and M_some.

    From z_1 = c every one of the b values of z^p + c is followed, on a bitmap of n_grid^2
    cells over the square |Re z|, |Im z| <= R, R = (1 + |c|)^(1 / (p - 1)) (beyond R every
    path runs away). A cell keeps the first point that lands in it, and only that point is
    continued, so the reachable set is known to about one cell, 2 R / n_grid.

    c: complex array (the parameter itself, not its logarithm); p: a Fraction, or a float
    with a small denominator. Returns a dict of int32 arrays shaped like c:
      first_out  level n of the first z_n beyond R on some path; 0: none was found, the
                 parameter is in M_all at this resolution. A value > 0 is a true escaping
                 path (each kept point is a true orbit point).
      all_out    0 if some kept path stays inside for ever (it closes into a cycle of
                 cells): the parameter is in M_some at this resolution. Else one more than
                 the length of the longest path: every kept path has left by that level.
      cells      number of cells reached (the size of the reachable set)
      closed     1 if the reachable set closed up within max_iter levels and `cap` cells
                 (default n_grid^2 / 2); if not, open paths count as bounded.
    """
    from fractions import Fraction

    c = np.asarray(c, dtype=np.complex128)
    shape = c.shape
    c2 = np.ascontiguousarray(c.reshape(-1, shape[-1]) if c.ndim >= 2 else c.reshape(1, -1))
    fr = Fraction(p) if not isinstance(p, Fraction) else p
    if fr.denominator > 64 or fr <= 1:
        raise ValueError("p must be a fraction a / b > 1 with a small denominator")
    n_grid = int(n_grid)
    if n_grid < 8 or int(max_iter) < 2:
        raise ValueError("need n_grid >= 8 and max_iter >= 2")
    cap = int(n_grid * n_grid // 2 if cap is None else cap)
    out = {key: np.empty(c2.shape, dtype=np.int32) for key in ("first_out", "all_out", "cells", "closed")}
    branch_reach_kernel(c2, float(fr), int(fr.denominator), int(fr.numerator), int(max_iter), n_grid, cap,
                        out["first_out"], out["all_out"], out["cells"], out["closed"])
    return {key: val.reshape(shape) for key, val in out.items()}


# --------------------------------------------------------------------------
# colour fields of the lift (session E9)
# --------------------------------------------------------------------------
# One kernel for everything a picture of z <- z^p + c can be coloured with. It is
# the exact-index lift of session E3 with
#   * a RULE for the sheet on which the next power is taken (profile_escape's
#     index rules): "lift" (the sheet the orbit is on), "principal" (sheet 0),
#     "c" (the sheet nearest gamma: the c-anchored rule of E3), and optionally an
#     itinerary on top of the lift (a marched branch of E4, a form of E5);
#   * the derivative W'_n = dw_n / dgamma, W'_(n+1) = (p W'_n + X_n) / (1 + X_n),
#     kept as a mantissa and a logarithmic scale so that it cannot overflow;
#   * the angle one level before the last (tp), because a texture g of the angle
#     is continuous across the edge of an escape band only as the blend
#     (1 - f) g(Theta_n) + f g(Theta_(n-1)),  f = n - mu;
#   * the low 60 bits of the sheet index at the last two levels (klo, kp);
#   * an orbit trap, and the period of z_n after max_iter (session E6's class of
#     winding orbits whose z converges).

FIELD_RULES = {"lift": 0, "principal": 1, "c": 2}
FIELD_TRAPS = {"none": 0, "point": 1, "cross": 2, "circle": 3}
FIELD_DD_BIG = 1.0e150


@njit(cache=True)
def _limbs_low(mag, n, sign):
    """sign * mag[0:n] mod 2^60 as a signed int64 (the two lowest limbs)."""
    v = 0
    if n >= 1:
        v = mag[0]
    if n >= 2:
        v += mag[1] << LIMB_BITS
    return sign * v


@njit(parallel=True, cache=True, error_model="numpy")
def lift_fields_kernel(gamma, rule, itin, mode, a, b, pc, n_frac, p_re, p_im, max_iter, q_max, per_tol, n_limbs,
                       band, trap_mode, trap_re, trap_im,
                       mu, n_out, nw_out, nu_out, per_out, b_out, db_out, lde_out, ga_out, rho_out, t_out, tp_out,
                       klo_out, kp_out, trap_out):
    """The exact-index lift with a rule, an itinerary, the derivative and the colour fields (see lift_fields)."""
    ny, nx = gamma.shape
    n_itin = itin.shape[2]
    lnp = np.log(np.hypot(p_re, p_im))
    argp = np.arctan2(p_im, p_re)
    p_c = complex(p_re, p_im)
    n_total = max_iter + q_max
    ln_big = np.log(FIELD_DD_BIG)
    for j in prange(ny):
        mag = np.zeros(n_limbs, dtype=np.int64)
        work = np.zeros(n_limbs + pc.shape[0] + 2, dtype=np.int64)
        for i in range(nx):
            g = gamma[j, i]
            mu[j, i] = np.nan
            n_out[j, i] = 0
            nw_out[j, i] = 0
            nu_out[j, i] = 0
            per_out[j, i] = 0
            b_out[j, i] = complex(np.nan, np.nan)
            db_out[j, i] = complex(np.nan, np.nan)
            lde_out[j, i] = np.nan
            ga_out[j, i] = np.nan
            rho_out[j, i] = np.nan
            t_out[j, i] = np.nan
            tp_out[j, i] = np.nan
            klo_out[j, i] = 0
            kp_out[j, i] = 0
            trap_out[j, i] = np.nan
            if not (np.isfinite(g.real) and np.isfinite(g.imag)):
                continue                      # c = 0: interior by definition
            x = g.imag / TWO_PI
            k0 = np.ceil(x - 0.5)
            t = x - k0                        # Im gamma = 2 pi (k0 + t)
            t0 = t                            # Log c = Re gamma + 2 pi i t0
            rho = g.real
            n_k = 0
            sign = 1
            if rule != 1 and k0 != 0.0:       # the principal rule starts on the principal sheet
                mag[0] = np.int64(np.abs(k0))
                n_k = 1
                if k0 < 0.0:
                    sign = -1
            nw = 0
            nu = 0
            scale = 1.0 + 0.0j                # p^(n-1), as lifted_escape keeps it (for b)
            dd = 1.0 + 0.0j                   # W'_n = dd exp(ex)
            ex = 0.0
            tprev = t
            klo = _limbs_low(mag, n_k, sign)
            kprev = klo
            tr = np.inf
            written = False                   # the state of the last level has been stored
            rho_n = 0.0
            t_n = 0.0
            n_last = 1
            for n in range(1, n_total + 1):
                n_last = n
                if not np.isfinite(rho):
                    break
                if not written:
                    if rho > ESCAPE_RHO:
                        mu[j, i] = n - np.log(min(rho, 1e300) / ESCAPE_RHO) / lnp
                        n_out[j, i] = n
                        break
                    if nw == 0:
                        if n_k > 1:
                            nw = n
                        elif n_k == 1:
                            if TWO_PI * np.abs(sign * mag[0] + t) > band:
                                nw = n
                        elif TWO_PI * np.abs(t) > band:
                            nw = n
                    if trap_mode != 0 and n >= 2:
                        az = np.exp(rho)
                        if trap_mode == 3:
                            dist = np.abs(az - trap_re)
                        else:
                            zr = az * np.cos(TWO_PI * t)
                            zi = az * np.sin(TWO_PI * t)
                            if trap_mode == 1:
                                dist = np.hypot(zr - trap_re, zi - trap_im)
                            else:             # a cross with arms of length trap_re: two segments
                                dist = min(np.hypot(max(np.abs(zr) - trap_re, 0.0), zi),
                                           np.hypot(max(np.abs(zi) - trap_re, 0.0), zr))
                        if dist < tr:
                            tr = dist
                    if n == max_iter:         # store the state of level max_iter, then look for a period of z
                        written = True
                        kf = 0.0
                        if n_k > 0:
                            kf = sign * _limbs_to_float(mag, n_k)
                        b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                        db_out[j, i] = dd * np.exp(ex - (n - 1) * lnp) * np.exp(complex(0.0, -(n - 1) * argp))
                        ga_out[j, i] = np.arctan2(dd.imag, dd.real) - (n - 1) * argp
                        rho_out[j, i] = rho
                        t_out[j, i] = t
                        tp_out[j, i] = tprev
                        klo_out[j, i] = klo
                        kp_out[j, i] = kprev
                        trap_out[j, i] = tr
                        rho_n = rho
                        t_n = t
                        if q_max == 0:
                            break
                else:
                    if rho > ESCAPE_RHO:
                        break
                    dt = t - t_n
                    dt = dt - np.ceil(dt - 0.5)
                    if np.hypot(rho - rho_n, TWO_PI * dt) < per_tol:
                        per_out[j, i] = n - max_iter
                        break
                    if n == n_total:
                        break
                # ---- one step: w_(n+1) from w_n
                rho_u = p_re * rho
                if p_im != 0.0:
                    rho_u -= p_im * TWO_PI * (sign * _limbs_to_float(mag, n_k) + t)
                if mode == 0:
                    n_k = _limbs_mul_small(mag, n_k, a)
                    if n_k < 0:
                        nu = n
                        break
                    n_k, rem = _limbs_divmod_small(mag, n_k, b)
                    frac = rem / b
                else:
                    n_k, frac = _limbs_mul_fixed(mag, n_k, pc, n_frac, work)
                    if n_k < 0:
                        nu = n
                        break
                f = sign * frac + p_re * t + p_im * rho / TWO_PI
                d_re = g.real - rho_u
                fr = t0 - f
                d_im = TWO_PI * (fr - np.ceil(fr - 0.5))
                small = np.exp(-ex)           # the X term of W' in the units of dd (0 once the scale is large)
                if d_re > 36.0:               # |X| huge: Log(1 + X) = Log X to rounding
                    xi = np.exp(complex(-d_re, -d_im))
                    dd = (p_c * dd * xi + small) / (xi + 1.0)
                    rho_new = g.real
                    l_im = d_im
                elif d_re < -36.0:            # |X| tiny: Log(1 + X) = X to rounding
                    e = np.exp(d_re)
                    xx = complex(e * np.cos(d_im), e * np.sin(d_im))
                    dd = p_c * dd + xx * (small - p_c * dd)
                    rho_new = rho_u + e * np.cos(d_im)
                    l_im = e * np.sin(d_im)
                else:
                    xx = np.exp(complex(d_re, d_im))
                    one = 1.0 + xx
                    dd = (p_c * dd + xx * small) / one
                    ell = np.log(one)
                    rho_new = rho_u + ell.real
                    l_im = ell.imag
                ad = np.abs(dd)
                if ad > FIELD_DD_BIG:
                    dd = dd / FIELD_DD_BIG
                    ex += ln_big
                elif ad < 1.0 / FIELD_DD_BIG and ad > 0.0:
                    dd = dd * FIELD_DD_BIG
                    ex -= ln_big
                s = f + l_im / TWO_PI
                m = np.ceil(s - 0.5)
                tprev = t
                kprev = klo
                t = s - m
                rho = rho_new
                if rule == 0 and n - 1 < n_itin:
                    m += itin[j, i, n - 1]    # the branch: this many sheets above the pointwise rule
                n_k, sign = _limbs_add_small(mag, n_k, sign, np.int64(m))
                if n_k < 0:
                    nu = n
                    break
                if rule != 0:                 # put w_(n+1) on the sheet the rule names
                    jv = 0
                    if rule == 2:
                        jv = np.int64(k0 + np.floor(t0 - t + 0.5))
                    n_k = 0
                    sign = 1
                    if jv != 0:
                        mag[0] = abs(jv)
                        n_k = 1
                        if jv < 0:
                            sign = -1
                klo = _limbs_low(mag, n_k, sign)
                scale = scale * p_c
            nw_out[j, i] = nw
            nu_out[j, i] = nu
            if not written:                   # escaped, ran out of limbs, or not finite
                n = n_last
                kf = 0.0
                if n_k > 0:
                    kf = sign * _limbs_to_float(mag, n_k)
                b_out[j, i] = complex(rho, TWO_PI * (kf + t)) / scale
                db_out[j, i] = dd * np.exp(ex - (n - 1) * lnp) * np.exp(complex(0.0, -(n - 1) * argp))
                ga_out[j, i] = np.arctan2(dd.imag, dd.real) - (n - 1) * argp
                rho_out[j, i] = rho
                t_out[j, i] = t
                tp_out[j, i] = tprev
                klo_out[j, i] = klo
                kp_out[j, i] = kprev
                trap_out[j, i] = tr
                if n_out[j, i] > 0:
                    ad = np.abs(dd)
                    if ad > 0.0 and np.isfinite(ad) and rho > 0.0:
                        lde_out[j, i] = np.log(min(rho, 1e300)) - np.log(ad) - ex


def lift_fields(gamma, p, max_iter, rule="lift", backend="exact", exact_p=None, itin=None, trap=None,
                q_max=6, per_tol=1e-8):
    """Everything a picture of z <- z^p + c is coloured with, from one pass of the exact-index lift.

    gamma: complex array of log c on any sheet (for a c-plane grid pass np.log(c)); a non-finite
    gamma (c = 0) is interior. p: exponent, real or complex.
    rule: the sheet on which each power is taken.
      "lift"       the sheet the orbit is on: lifted_escape(gamma, p, N, backend=...) field by field
      "principal"  sheet 0: the picture of principal_escape (w_1 = Log c whatever the sheet of gamma)
      "c"          the sheet nearest gamma: lifted_escape(gamma, p, N, anchor="c")
    backend "exact" (Re p rational) or "fixed", exact_p as in lifted_escape.
    itin: optional int8 (ny, nx, L), an itinerary in the sense of march_branch, added to the lift
      (rule "lift" only): with it this is branch_escape plus the extra fields.
    trap: None, ("point", z0), ("cross", arm) or ("circle", r): the orbit trap whose smallest
      distance to z_2 .. z_n is returned. The cross is the two segments [-arm, arm] on the axes
      (arm defaults to 1): a trap must be bounded, or orbit points far out draw lines thinner
      than any pixel across the whole exterior.
    q_max, per_tol: a pixel that has not escaped is iterated q_max levels on; `per` is the smallest
      q with |log z_(N+q) - log z_N| < per_tol (mod 2 pi i), N = max_iter.

    Returns a dict of arrays shaped like gamma. As lifted_escape: mu, n, nw, nu, b, rho, t (nw is
    the band test of the lift: it means "winding" under rule "lift" only). New:
      tp      Theta / 2 pi mod 1 one level before the last one (equal to t at level 1)
      db      W'_n / p^(n-1), the approximation of dB / dgamma (it underflows with B at great depth)
      lde     ln of the distance estimate rho_n / |W'_n| in the gamma-plane (NaN if not escaped);
              times |c| it is the distance estimate in the c-plane
      ga      arg of W'_n / p^(n-1): the gradient of Re B points along exp(-i ga)
      klo,kp  the sheet index round(Theta / 2 pi) at the last level and one level earlier, mod 2^60,
              signed (int64). Under "principal" it is 0, under "c" the sheet of gamma or a neighbour.
      trap    the smallest trap distance (inf if the orbit never came near, NaN without a trap)
      per     the period of z after max_iter (0: escaped, or none up to q_max)
    """
    from fractions import Fraction

    gamma = np.asarray(gamma, dtype=np.complex128)
    shape = gamma.shape
    g2 = np.ascontiguousarray(gamma.reshape(-1, shape[-1]) if gamma.ndim >= 2 else gamma.reshape(1, -1))
    p = complex(p)
    if rule not in FIELD_RULES:
        raise ValueError("unknown rule %r" % (rule,))
    if backend not in ("exact", "fixed"):
        raise ValueError("unknown backend %r" % (backend,))
    if p.real <= 0.0:
        raise ValueError("the exact backends need Re p > 0")
    if int(max_iter) < 1 or int(q_max) < 0:
        raise ValueError("need max_iter >= 1 and q_max >= 0")
    finite = g2.imag[np.isfinite(g2.imag)]
    if finite.size and np.abs(finite).max() > 1e8:
        raise ValueError("Im gamma is too large for the sheet index of the start value")
    if itin is None:
        it = np.zeros(g2.shape + (0,), dtype=np.int8)
    else:
        if rule != "lift":
            raise ValueError("an itinerary goes with rule='lift'")
        it = np.ascontiguousarray(np.asarray(itin, dtype=np.int8))
        if it.ndim != 3 or it.shape[:2] != g2.shape:
            raise ValueError("itin must have the shape (ny, nx, L) of the grid")
    trap_mode, trap_re, trap_im = 0, 0.0, 0.0
    if trap is not None:
        kind = trap[0] if isinstance(trap, (tuple, list)) else trap
        if kind not in FIELD_TRAPS or kind == "none":
            raise ValueError("unknown trap %r" % (trap,))
        trap_mode = FIELD_TRAPS[kind]
        if kind == "point":
            z0 = complex(trap[1])
            trap_re, trap_im = z0.real, z0.imag
        elif kind == "circle":
            trap_re = float(trap[1])
        elif kind == "cross":
            trap_re = float(trap[1]) if isinstance(trap, (tuple, list)) and len(trap) > 1 else 1.0
    n_limbs = int((int(max_iter) * max(0.0, math.log2(p.real)) + 64.0) / LIMB_BITS) + 4      # as lifted_escape
    if backend == "exact":
        fr = Fraction(p.real if exact_p is None else exact_p)
        if fr.denominator >= 2 ** 31 or fr.numerator >= 2 ** 31:
            raise ValueError("Re p is not a small fraction: pass exact_p=Fraction(a, b)")
        if abs(float(fr) - p.real) > 1e-12 * abs(p.real):
            raise ValueError("exact_p does not match p")
        a, b, p_re = int(fr.numerator), int(fr.denominator), float(fr)
        pc, n_frac, mode = np.zeros(1, dtype=np.int64), 0, 0
    else:
        n_frac = n_limbs + 3
        big_p = _exact_real(p.real if exact_p is None else exact_p, LIMB_BITS * n_frac)
        if abs(big_p / float(2 ** (LIMB_BITS * n_frac)) - p.real) > 1e-12 * abs(p.real):
            raise ValueError("exact_p does not match p")
        limbs = []
        while big_p:
            limbs.append(big_p & LIMB_MASK)
            big_p >>= LIMB_BITS
        pc = np.array(limbs + [0] * max(0, n_frac + 1 - len(limbs)), dtype=np.int64)
        a, b, p_re, mode = 1, 1, p.real, 1
    out = {
        "mu": np.empty(g2.shape, dtype=np.float64), "n": np.empty(g2.shape, dtype=np.int32),
        "nw": np.empty(g2.shape, dtype=np.int32), "nu": np.empty(g2.shape, dtype=np.int32),
        "per": np.empty(g2.shape, dtype=np.int32),
        "b": np.empty(g2.shape, dtype=np.complex128), "db": np.empty(g2.shape, dtype=np.complex128),
        "lde": np.empty(g2.shape, dtype=np.float64), "ga": np.empty(g2.shape, dtype=np.float64),
        "rho": np.empty(g2.shape, dtype=np.float64), "t": np.empty(g2.shape, dtype=np.float64),
        "tp": np.empty(g2.shape, dtype=np.float64),
        "klo": np.empty(g2.shape, dtype=np.int64), "kp": np.empty(g2.shape, dtype=np.int64),
        "trap": np.empty(g2.shape, dtype=np.float64),
    }
    lift_fields_kernel(g2, FIELD_RULES[rule], it, mode, a, b, pc, int(n_frac), p_re, p.imag, int(max_iter),
                       int(q_max), float(per_tol), n_limbs, band_half_width(p), trap_mode, trap_re, trap_im,
                       out["mu"], out["n"], out["nw"], out["nu"], out["per"], out["b"], out["db"], out["lde"],
                       out["ga"], out["rho"], out["t"], out["tp"], out["klo"], out["kp"], out["trap"])
    if trap_mode == 0:
        out["trap"][:] = np.nan
    return {key: val.reshape(shape) for key, val in out.items()}


# --------------------------------------------------------------------------
# colour (session E9)
# --------------------------------------------------------------------------
# Colours are sRGB-coded floats in [0, 1] (what `palette` returns). Samples of
# one pixel are averaged in LINEAR light (srgb_to_linear, linear_to_srgb): a
# pixel that is half black and half white is 188 of 255, not 128.

BROWN = (0.35, 0.18, 0.05)                 # not escaped, the angle has left the band (winding)
TEAL = (0.05, 0.40, 0.42)                  # winding, and z_n periodic (Pisot exponents, session E6)
GREY = (0.16, 0.16, 0.18)                  # no cycle found (tetration, circle map)
STUCK = (0.42, 0.40, 0.36)                 # complex exponent: z_n = c for ever
UNRESOLVED = (1.0, 0.0, 1.0)               # nu > 0, or a class that should be empty
PERIOD_COLOURS = np.array([                # colour of a cycle by its period, 1 .. 12, then cycling (entries E7, E8)
    (0.93, 0.90, 0.80), (0.55, 0.20, 0.45), (0.12, 0.35, 0.60), (0.10, 0.55, 0.50), (0.45, 0.65, 0.25),
    (0.80, 0.70, 0.20), (0.85, 0.45, 0.15), (0.75, 0.22, 0.20), (0.60, 0.40, 0.70), (0.35, 0.60, 0.80),
    (0.60, 0.75, 0.60), (0.85, 0.60, 0.60)])
CLS_TRAPPED, CLS_ESCAPED, CLS_WINDING, CLS_UNRESOLVED, CLS_PERIODIC, CLS_STUCK = 0, 1, 2, 3, 4, 5
CLASS_COLOURS = {CLS_TRAPPED: (0.0, 0.0, 0.0), CLS_WINDING: BROWN, CLS_UNRESOLVED: UNRESOLVED,
                 CLS_PERIODIC: TEAL, CLS_STUCK: STUCK}


def srgb_to_linear(v):
    """sRGB-coded values in [0, 1] to linear light."""
    v = np.clip(np.asarray(v, dtype=np.float64), 0.0, 1.0)
    return np.where(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ** 2.4)


def linear_to_srgb(v):
    """Linear light in [0, 1] to sRGB-coded values."""
    v = np.clip(np.asarray(v, dtype=np.float64), 0.0, 1.0)
    return np.where(v <= 0.0031308, 12.92 * v, 1.055 * v ** (1.0 / 2.4) - 0.055)


def band_weight(mu, n, smooth=True):
    """f = n - mu in [0, 1]: where a pixel sits in its escape band (0 at the inner edge, 1 at the outer).

    A texture g of the angle is continuous across band edges as (1 - f) g(Theta_n) + f g(Theta_(n-1)):
    at the inner edge the neighbour escapes one level later with f = 1, and its previous level
    is this pixel's escape level. smooth=True returns f^2 (3 - 2 f), which also has no kink there.
    Zero where the pixel has not escaped.
    """
    mu = np.asarray(mu, dtype=np.float64)
    f = np.clip(np.where(np.isfinite(mu), np.asarray(n) - mu, 0.0), 0.0, 1.0)
    return f * f * (3.0 - 2.0 * f) if smooth else f


def atlas_rgb(res, period=8.0, name="ember"):
    """Picture of exp_escape output (entry E7): escaping pixels by the smooth count, the others by the
    period of their cycle (darker where it attracts more strongly), dark grey where none was found."""
    img = palette(res["mu"], period=period, name=name)
    ne, per = np.asarray(res["n"]) == 0, np.asarray(res["per"])
    col = PERIOD_COLOURS[(np.maximum(per, 1) - 1) % len(PERIOD_COLOURS)]
    lam = np.where(np.isfinite(res["lam"]), res["lam"], -60.0)
    col = col * (0.55 + 0.45 * np.exp(np.clip(lam, -60.0, 0.0) / 6.0))[..., None]
    img[ne & (per > 0)] = col[ne & (per > 0)]
    img[ne & (per == 0)] = GREY
    return img


def circle_rgb(res, period=6.0):
    """Picture of circle_escape output (entry E8): escaping pixels by the smooth count, one palette per end
    of the cylinder; the others by the period of their cycle, shaded by the multiplier; grey: none found."""
    up = palette(res["mu"], period=period, name="ember")
    dn = palette(res["mu"], period=period, name="dusk", phase=0.3)
    img = np.where((np.asarray(res["end"]) > 0)[..., None], up, dn)
    ne, per = np.asarray(res["n"]) == 0, np.asarray(res["per"])
    col = PERIOD_COLOURS[(np.maximum(per, 1) - 1) % len(PERIOD_COLOURS)]
    lam = np.where(np.isfinite(res["lam"]), res["lam"], -60.0)
    col = col * (0.55 + 0.45 * np.exp(np.clip(lam, -60.0, 0.0) / 6.0))[..., None]
    img[ne & (per > 0)] = col[ne & (per > 0)]
    img[ne & (per == 0)] = GREY
    return img


def count_rgb(n, period=24.0, inside=BROWN):
    """Picture of an escape index (entry E8): escaped pixels by the index, the others in one colour."""
    n = np.asarray(n)
    img = np.zeros(n.shape + (3,))
    img[n > 0] = palette(n[n > 0].astype(np.float64), period=period)
    img[n == 0] = inside
    return img


def complex_classes(res, gamma, p, n_levels):
    """Classes of the lift for a complex exponent, from the last state (entry E7).

    0 body (not escaping, angle bounded), 1 radial escape, 2 stuck at c (z_N = c and |w_N| > 10^6:
    the angle ran away and z^p went to zero), 3 angle run away but z_N not c (found empty in E7).
    res: lifted_escape or lift_fields at n_levels; b underflows for n_levels far above 200.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        lnw = np.log(np.abs(res["b"])) + (int(n_levels) - 1) * math.log(abs(complex(p)))
    away = lnw > math.log(1e6)
    at_c = np.abs(res["rho"] - np.asarray(gamma).real) < 1e-9
    return np.where(np.asarray(res["n"]) > 0, 1, np.where(away & at_c, 2, np.where(away, 3, 0))).astype(np.uint8)


def picture_fields(res, p, rule="lift", dgamma=1.0, pixel=1.0, gamma=None, max_iter=None):
    """The fields a picture is coloured from, out of lift_fields output and the view.

    dgamma: d gamma / d zeta, the derivative of the kernel's coordinate by the image coordinate
    (1 for an unrolled picture, 1 / c for the c-plane; scalar or array), pixel: the pixel size in
    the image coordinate. Returns a dict (kind "power"):
      mu, n, t, tp, klo, kp, trap   as lift_fields gives them (for a complex p under the lift mu is
                                    lift_mu_modulus, the count without band cliffs)
      de_px   the distance estimate in pixels of the picture
      gang    the direction (radians, in the picture) in which the potential Re B rises
      cls     0 trapped, 1 escaped, 2 winding, 3 unresolved, 4 winding with z periodic, 5 stuck
              at c (complex exponent; needs gamma and max_iter). Winding is told from trapped
              under rule "lift" only.
      lnp     ln|p|
    """
    pcx = complex(p)
    n = np.asarray(res["n"])
    esc = n > 0
    mu = np.asarray(res["mu"])
    cls = np.where(esc, CLS_ESCAPED, CLS_TRAPPED).astype(np.uint8)
    if rule == "lift":
        if pcx.imag != 0.0:
            mu = lift_mu_modulus(res, pcx)
            if gamma is not None and max_iter is not None:
                cc = complex_classes(res, gamma, pcx, max_iter)
                cls[cc == 2] = CLS_STUCK
                cls[cc == 3] = CLS_UNRESOLVED
        else:
            wind = ~esc & (np.asarray(res["nw"]) > 0)
            cls[wind] = CLS_WINDING
            cls[wind & (np.asarray(res["per"]) > 0)] = CLS_PERIODIC
    cls[np.asarray(res["nu"]) > 0] = CLS_UNRESOLVED
    dg = np.asarray(dgamma, dtype=np.complex128)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        de_px = np.exp(np.minimum(res["lde"], 700.0)) / (np.abs(dg) * float(pixel))
        gang = -(np.asarray(res["ga"]) + np.angle(dg))
    return {"kind": "power", "mu": mu, "n": n, "t": res["t"], "tp": res["tp"], "klo": res["klo"], "kp": res["kp"],
            "trap": res["trap"], "de_px": de_px, "gang": gang, "cls": cls, "lnp": math.log(abs(pcx))}


COLOUR_DEFAULTS = {
    "base": "count",                       # count | stripes | phase | sheet | trap
    "palette": "dusk", "period": 16.0, "phase": 0.0,
    "mult": 1, "odd": False, "sharp": 0.0, "depth": 0.6,          # stripes
    "seed": 0, "even": False, "span": 0.8, "bands": 0.2,          # sheet (bands also for phase)
    "trap_scale": 0.25, "trap_span": 1.5,                         # trap
    "shade": None,                         # None | de | relief
    "glow": 1.5, "dark": 0.0,                                     # de
    "height": 1.0, "azimuth": 135.0, "elevation": 40.0, "ambient": 0.25,     # relief
}


def _sheet_value(k, t, seed, even):
    """Value noise of the unrolled angle k + t (turns): hash01 of the sheet index, blended by the fade."""
    k = np.asarray(k, dtype=np.int64)
    t = np.where(np.isfinite(t), t, 0.0)
    if even:
        t = np.where(k > 0, t, np.where(k < 0, -t, np.abs(t)))
        k = np.abs(k)
    u = fade(np.clip(t + 0.5, 0.0, 1.0))
    return (1.0 - u) * hash01(k, seed) + u * hash01(k + 1, seed)


def colour_fields(pf, spec=None, interior="class"):
    """Colour a picture from its fields. Returns sRGB-coded floats, shape + (3,).

    pf: picture_fields output, or the dict of exp_escape with kind "tetration" (atlas_rgb), or
    of circle_escape with kind "circle" (circle_rgb). spec: a dict over COLOUR_DEFAULTS.
    base, for escaped pixels of the power map (every one is continuous wherever the orbit is):
      "count"    palette(mu): the potential Re B, since mu = 1 - ln(Re B / 46) / ln p
      "stripes"  palette(mu) darkened by a wave of the angle of z at escape, cos (or sin with
                 odd=True) of mult times the angle, band-blended; sharp > 0 squares the wave
                 (odd=True, sharp=6 is the binary decomposition)
      "phase"    hue = angle of z at escape, band-blended, with a soft band rhythm
      "sheet"    value noise of the unrolled angle: a hashed colour per sheet of z at escape,
                 blended by Perlin's fade inside the sheet (even=True: of |angle|)
      "trap"     palette of 1 / (1 + d / trap_scale), d the trap distance: bounded, so that it has
                 no pole on the trap (a palette of -ln d cycles without end there)
    shade: "de" darkens within `glow` pixels of the set; "relief" lights the surface of height
      `height` * mu from `azimuth`, `elevation` (degrees).
    interior: "class" (black trapped, brown winding, teal winding with periodic z, grey stuck,
      magenta unresolved) or None (NaN, for picture_cut_metric).
    """
    opt = dict(COLOUR_DEFAULTS)
    if spec:
        unknown = set(spec) - set(opt)
        if unknown:
            raise ValueError("unknown colour options %s" % sorted(unknown))
        opt.update(spec)
    kind = pf.get("kind", "power")
    if kind == "tetration":
        return atlas_rgb(pf, period=opt["period"] if spec and "period" in spec else 8.0,
                         name=opt["palette"] if spec and "palette" in spec else "ember")
    if kind == "circle":
        return circle_rgb(pf, period=opt["period"] if spec and "period" in spec else 6.0)
    if kind != "power":
        raise ValueError("unknown kind %r" % (kind,))
    mu = np.asarray(pf["mu"], dtype=np.float64)
    n = np.asarray(pf["n"])
    esc = n > 0
    base = opt["base"]
    f = band_weight(mu, n)

    def pal(x, **kw):
        return palette(x, period=kw.get("period", opt["period"]), phase=opt["phase"], name=opt["palette"])

    def clean(a):
        return np.where(np.isfinite(a), a, 0.0)

    rhythm = (1.0 - float(opt["bands"]) * (0.5 - 0.5 * np.cos(TWO_PI * clean(mu))))[..., None]
    if base == "count":
        rgb = pal(mu)
    elif base == "stripes":
        m = int(opt["mult"])
        wave = np.sin if opt["odd"] else np.cos

        def g(x):
            s = wave(TWO_PI * m * clean(np.asarray(x, dtype=np.float64)))
            if opt["sharp"] > 0.0:
                s = np.tanh(opt["sharp"] * s) / math.tanh(opt["sharp"])
            return s

        s = (1.0 - f) * g(pf["t"]) + f * g(pf["tp"])
        rgb = pal(mu) * (1.0 - float(opt["depth"]) * (0.5 - 0.5 * s))[..., None]
    elif base == "phase":
        from matplotlib.colors import hsv_to_rgb

        def hue(x):
            h = clean(np.asarray(x, dtype=np.float64)) % 1.0
            return hsv_to_rgb(np.stack([h, np.full(h.shape, 0.85), np.ones(h.shape)], axis=-1))

        rgb = ((1.0 - f)[..., None] * hue(pf["t"]) + f[..., None] * hue(pf["tp"])) * rhythm
    elif base == "sheet":
        v = (1.0 - f) * _sheet_value(pf["klo"], pf["t"], opt["seed"], opt["even"]) \
            + f * _sheet_value(pf["kp"], pf["tp"], opt["seed"], opt["even"])
        rgb = pal(v, period=1.0 / float(opt["span"])) * rhythm
    elif base == "trap":
        d = np.asarray(pf["trap"], dtype=np.float64)
        v = 1.0 / (1.0 + np.where(np.isfinite(d), d, np.inf) / float(opt["trap_scale"]))
        rgb = pal(v * float(opt["trap_span"]), period=1.0)
    else:
        raise ValueError("unknown base colouring %r" % (base,))
    shade = opt["shade"]
    if shade == "de":
        fac = np.sqrt(np.clip(clean(pf["de_px"]) / float(opt["glow"]), 0.0, 1.0))
        rgb = rgb * (opt["dark"] + (1.0 - opt["dark"]) * fac)[..., None]
    elif shade == "relief":
        with np.errstate(divide="ignore", invalid="ignore"):
            s = float(opt["height"]) / (np.asarray(pf["de_px"], dtype=np.float64) * float(pf["lnp"]))
        s = np.where(np.isfinite(s), s, 0.0)
        az, el = math.radians(opt["azimuth"]), math.radians(opt["elevation"])
        lam = (s * np.cos(clean(pf["gang"]) - az) * math.cos(el) + math.sin(el)) / np.sqrt(1.0 + s * s)
        fac = opt["ambient"] + (1.0 - opt["ambient"]) * np.maximum(lam, 0.0) / math.sin(el)
        rgb = rgb * fac[..., None]
    elif shade is not None:
        raise ValueError("unknown shade %r" % (shade,))
    rgb = np.clip(np.where(np.isfinite(rgb), rgb, 0.0), 0.0, 1.0)
    if interior is None:
        rgb[~esc] = np.nan
    elif interior == "class":
        cls = np.asarray(pf["cls"])
        for code, colour in CLASS_COLOURS.items():
            rgb[~esc & (cls == code)] = colour
    else:
        raise ValueError("unknown interior %r" % (interior,))
    return rgb


# --------------------------------------------------------------------------
# the cut metric of a picture (session E9)
# --------------------------------------------------------------------------

def _img_jumps(img):
    """Jumps of an image across 4-neighbour edges: the largest channel difference. NaN if either pixel is NaN."""
    a = np.asarray(img, dtype=np.float64)
    if a.ndim == 2:
        a = a[..., None]
    return np.abs(np.diff(a, axis=1)).max(axis=2), np.abs(np.diff(a, axis=0)).max(axis=2)


def _block_max(fh, fv, nx):
    """_fine_block_max from the jumps of the fine field: the largest in the 2 x 4 block under a horizontal edge."""
    m = nx - 1
    parts = [fh[r::2, k:k + 2 * m:2][:, :m] for r in (0, 1) for k in (0, 1, 2)]
    parts += [fv[0::2, k:k + 2 * m:2][:, :m] for k in (0, 1, 2, 3)]
    with np.errstate(invalid="ignore"):
        return np.fmax.reduce(parts)


def picture_cut_metric(img_lo, img_hi, j_min=8.0 / 255.0, persist=0.7, rough_max=0.25, rough_win=12):
    """The cut metric of plan section 7.2 applied to a PICTURE: what a colouring shows of the seams.

    img_lo: (ny, nx, 3) colours (or a 2-D field), img_hi: the same window and colouring at
    exactly twice the resolution; NaN = not escaped (colour_fields(..., interior=None)).
    The jump of an edge is the largest channel difference. An edge is a CUT EDGE when both pixels
    escaped, both are eligible (the share of fine pixels with a jump above j_min / 2 in a
    rough_win window is below rough_max), the jump exceeds j_min (default 8 of 255 levels) and
    the largest fine jump in the 2 x 4 block under it exceeds persist times the jump. For a 2-D
    field and j_min = 0.25 this is cut_metric. A colouring must be continuous where the orbit
    is, or its own steps are counted: check it on an integer exponent first.

    Returns the dict of cut_metric (cut_edges, exterior_edges, eligible_edges, candidate_edges,
    cut_fraction, the masks cut_h, cut_v, elig_h, elig_v, rough).
    """
    from scipy.ndimage import uniform_filter

    lo = np.asarray(img_lo, dtype=np.float64)
    hi = np.asarray(img_hi, dtype=np.float64)
    if lo.ndim == 2:
        lo = lo[..., None]
    if hi.ndim == 2:
        hi = hi[..., None]
    ny, nx = lo.shape[:2]
    if hi.shape[:2] != (2 * ny, 2 * nx) or hi.shape[2] != lo.shape[2]:
        raise ValueError("img_hi must have exactly twice the resolution of img_lo")
    jh, jv = _img_jumps(lo)
    fh, fv = _img_jumps(hi)
    esc = np.isfinite(hi).all(axis=2)
    tau = 0.5 * j_min
    jr = np.zeros(esc.shape)
    ju = np.zeros(esc.shape)
    jr[:, :-1] = np.where(np.isnan(fh), np.inf, fh)
    jr[:, -1] = jr[:, -2]
    ju[:-1, :] = np.where(np.isnan(fv), np.inf, fv)
    ju[-1, :] = ju[-2, :]
    rough_px = esc & ((jr > tau) | (ju > tau))
    num = uniform_filter(rough_px.astype(np.float64), size=int(rough_win), mode="nearest")
    den = uniform_filter(esc.astype(np.float64), size=int(rough_win), mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        fr = np.where(den > 1e-12, num / den, 1.0)
    rough = 0.25 * (fr[0::2, 0::2] + fr[1::2, 0::2] + fr[0::2, 1::2] + fr[1::2, 1::2])
    ok = rough < rough_max
    cuts, eligs = [], []
    counts = np.zeros(4, dtype=np.int64)
    for jump, bm, good in ((jh, _block_max(fh, fv, nx), ok), (jv.T, _block_max(fv.T, fh.T, ny), ok.T)):
        with np.errstate(invalid="ignore"):
            ext = np.isfinite(jump)
            elig = ext & good[:, :-1] & good[:, 1:]
            cand = elig & (jump > j_min)
            cut = cand & (bm > persist * jump)
        counts += (cut.sum(), ext.sum(), elig.sum(), cand.sum())
        cuts.append(cut)
        eligs.append(elig)
    return {
        "cut_edges": int(counts[0]), "exterior_edges": int(counts[1]),
        "eligible_edges": int(counts[2]), "candidate_edges": int(counts[3]),
        "cut_fraction": float(counts[0]) / max(1, int(counts[1])),
        "j_min": float(j_min), "persist": float(persist), "rough_max": float(rough_max), "rough_win": int(rough_win),
        "cut_h": cuts[0], "cut_v": cuts[1].T, "elig_h": eligs[0], "elig_v": eligs[1].T, "rough": rough,
    }


# --------------------------------------------------------------------------
# sampling and dither (session E9)
# --------------------------------------------------------------------------
# A sample position inside a pixel and a dither value under a quantiser are the
# same thing: a number in [0, 1) added before a step function. Three sources:
#   hash01          white noise;
#   roberts / R2    a rotation of the torus, as a sequence (sub-pixel samples) or
#                   as a mask over the pixels, fract(alpha_1 x + alpha_2 y);
#   blue noise      a void-and-cluster mask: white noise with its low frequencies
#                   moved up.
# roberts_int is the sequence in integers: x <- x + A mod 2^bits, the "integer
# add" of the chat. It is exact; the float form rounds n * alpha.

def roberts_constants(d=2, bits=64):
    """round(alpha_j 2^bits) for Roberts' constants alpha_j = g^-(j+1), g the root of x^(d+1) = x + 1.

    Python integers. d = 1, bits = 32 gives 0x9E3779B9, the constant of multiplicative
    (Fibonacci) hashing: HASH_GOLD.
    """
    import mpmath as mp

    with mp.workdps(max(40, int(bits * 0.31) + 30)):
        g = mp.findroot(lambda x: x ** (d + 1) - x - 1, mp.mpf("1.5"))
        return [int(mp.nint(g ** -(j + 1) * mp.mpf(2) ** int(bits))) for j in range(int(d))]


def roberts_int(n, d=2, bits=64, start=1):
    """The Roberts sequence by integer addition: point i is (2^(bits-1) + i A) mod 2^bits, i = start, ...

    A = roberts_constants(d, bits). Returns unsigned integers, shape (n, d), dtype uint64
    (bits = 64) or uint32 (bits = 32); divide by 2^bits for the point in [0, 1). The arithmetic
    is exact: this is the rotation by A / 2^bits, with no rounding at any n.
    """
    if bits not in (32, 64):
        raise ValueError("bits must be 32 or 64")
    consts = roberts_constants(d, bits)
    i = np.arange(int(start), int(start) + int(n), dtype=np.uint64)[:, None]
    a = np.array([c % (1 << 64) for c in consts], dtype=np.uint64)[None, :]
    with np.errstate(over="ignore"):
        x = i * a + np.uint64(1 << (bits - 1))
    if bits == 32:
        return (x & np.uint64(0xFFFFFFFF)).astype(np.uint32)
    return x


def lattice_generator(s):
    """The generator g of the rank-1 lattice (i / s, i g / s mod 1), i = 0 .. s - 1, whose points are farthest apart.

    g is coprime to s, so that the s points have s different columns and s different rows.
    For a Fibonacci number s = F_k this is F_(k-2) (or its mirror image F_(k-1)): the Fibonacci
    lattice, which is Roberts' R1 sequence fract(i / phi) drawn against its index, with the
    rotation number rounded to the fraction F_(k-1) / F_k.
    """
    s = int(s)
    if s < 1:
        raise ValueError("need at least one sample")
    if s < 3:
        return 1 if s == 2 else 0
    i = np.arange(1, s)
    dx = np.minimum(i, s - i).astype(np.float64)
    best, best_d = 1, -1.0
    for g in range(1, s // 2 + 1):
        if math.gcd(g, s) != 1:
            continue
        y = (i * g) % s
        dy = np.minimum(y, s - y)
        d = float(np.min(dx * dx + dy * dy))
        if d > best_d:
            best, best_d = g, d
    return best


def sample_offsets(s, sampler="r2"):
    """The pattern of s sub-pixel positions, offsets from the pixel centre in [-1/2, 1/2), shape (s, 2).

    "grid": the regular sqrt(s) x sqrt(s) grid (s a square). "lattice": the rank-1 lattice
    ((i + 1/2) / s, (i g mod s + 1/2) / s) with g = lattice_generator(s), centred on the pixel:
    s different columns and rows; made for s = 5, 8, 13, 21, 34 (the Fibonacci lattice).
    "r2": the first s points of Roberts' R2, starting at the pixel centre, so that s = 1 is the
    plain picture and a longer prefix keeps the shorter one. "white" has no pattern (None): see
    pixel_offsets.
    """
    s = int(s)
    if s < 1:
        raise ValueError("need at least one sample")
    if sampler == "lattice":
        i = np.arange(s)
        return np.stack([(i + 0.5) / s - 0.5, ((i * lattice_generator(s)) % s + 0.5) / s - 0.5], axis=1)
    if sampler == "grid":
        m = int(round(math.sqrt(s)))
        if m * m != s:
            raise ValueError("the regular grid needs a square number of samples")
        q = (np.arange(m) + 0.5) / m - 0.5
        return np.stack([np.tile(q, m), np.repeat(q, m)], axis=1)
    if sampler == "r2":
        return roberts(s, 2, start=0) - 0.5
    if sampler == "white":
        return None
    raise ValueError("unknown sampler %r" % (sampler,))


_BLUE_CACHE = {}


def blue_noise_mask(n=64, seed=0, sigma=1.5):
    """A blue-noise threshold mask by void and cluster (Ulichney): (n, n) floats (rank + 1/2) / n^2, on a torus.

    Every value occurs once, so the mask is uniform; thresholded at any level it gives a
    pattern without low frequencies. sigma: the width of the Gaussian that measures voids and
    clusters. Deterministic for a seed; about 0.2 s for n = 64 (cached).
    """
    key = (int(n), int(seed), float(sigma))
    if key in _BLUE_CACHE:
        return _BLUE_CACHE[key].copy()
    n = int(n)
    if n < 4:
        raise ValueError("need n >= 4")
    nn = n * n
    rng = np.random.default_rng(int(seed))
    d = np.minimum(np.arange(n), n - np.arange(n)).astype(np.float64)
    ker = np.exp(-(d[:, None] ** 2 + d[None, :] ** 2) / (2.0 * float(sigma) ** 2))      # centred at (0, 0)

    def add(energy, idx, sgn):
        jj, ii = divmod(idx, n)
        energy += sgn * np.roll(np.roll(ker, jj, axis=0), ii, axis=1)

    n_ones = max(1, nn // 10)
    pat = np.zeros(nn, dtype=bool)
    pat[rng.choice(nn, n_ones, replace=False)] = True
    energy = np.real(np.fft.ifft2(np.fft.fft2(pat.reshape(n, n).astype(np.float64)) * np.fft.fft2(ker)))
    for _ in range(10 * nn):                 # move the tightest cluster into the largest void until it stays
        i1 = int(np.argmax(np.where(pat, energy.ravel(), -np.inf)))
        pat[i1] = False
        add(energy, i1, -1.0)
        i0 = int(np.argmin(np.where(pat, np.inf, energy.ravel())))
        pat[i0] = True
        add(energy, i0, 1.0)
        if i0 == i1:
            break
    rank = np.zeros(nn, dtype=np.int64)
    p1, e1 = pat.copy(), energy.copy()
    for r in range(n_ones - 1, -1, -1):      # the initial points, tightest cluster first
        idx = int(np.argmax(np.where(p1, e1.ravel(), -np.inf)))
        p1[idx] = False
        add(e1, idx, -1.0)
        rank[idx] = r
    for r in range(n_ones, nn // 2):         # fill the largest voids
        idx = int(np.argmin(np.where(pat, np.inf, energy.ravel())))
        pat[idx] = True
        add(energy, idx, 1.0)
        rank[idx] = r
    ez = ker.sum() - energy                  # from half on the zeros are the minority: remove their clusters
    for r in range(nn // 2, nn):
        idx = int(np.argmax(np.where(pat, -np.inf, ez.ravel())))
        pat[idx] = True
        add(ez, idx, -1.0)
        rank[idx] = r
    mask = ((rank + 0.5) / nn).reshape(n, n)
    _BLUE_CACHE[key] = mask
    return mask.copy()


def r2_mask(shape, phase=0.0, triangle=False):
    """Roberts' R2 as a mask over the pixels: fract(phase + alpha_1 x + alpha_2 y), x the column, y the row.

    Uniform in [0, 1) and a rigid rotation along both axes: its spectrum is a set of lines at
    the multiples of (alpha_1, alpha_2) mod 1. triangle=True folds it (2 v or 2 - 2 v), which
    removes the jump of the sawtooth and keeps the values uniform.
    """
    ny, nx = int(shape[0]), int(shape[1])
    a1, a2 = roberts_alpha(2)
    v = (float(phase) + a1 * np.arange(nx)[None, :] + a2 * np.arange(ny)[:, None]) % 1.0
    if triangle:
        v = np.where(v < 0.5, 2.0 * v, 2.0 - 2.0 * v)
        v = np.minimum(v, np.nextafter(1.0, 0.0))
    return v


def _tile(mask, shape, oy=0, ox=0):
    """A mask tiled over shape, shifted by (oy, ox) pixels."""
    n = mask.shape[0]
    jj = (np.arange(int(shape[0])) + int(oy)) % n
    ii = (np.arange(int(shape[1])) + int(ox)) % mask.shape[1]
    return mask[jj[:, None], ii[None, :]]


def pixel_shift(shape, kind="hash", seed=0):
    """A shift in [0, 1)^2 for every pixel, to decorrelate the sample pattern between pixels.

    None: no shift (every pixel has the same pattern); "hash": white, from hash01 of the pixel
    index; "blue": two reads of a blue-noise mask, so that the errors of neighbouring pixels
    are anticorrelated. Returns (sx, sy), arrays of the shape or two zeros.
    """
    ny, nx = int(shape[0]), int(shape[1])
    if kind is None or kind == "none":
        return 0.0, 0.0
    if kind == "hash":
        pix = np.arange(ny * nx, dtype=np.int64).reshape(ny, nx)
        return hash01(pix, int(seed) + 101), hash01(pix + ny * nx, int(seed) + 101)
    if kind == "blue":
        m = blue_noise_mask(64, int(seed))
        return _tile(m, (ny, nx)), _tile(m, (ny, nx), 37, 19)
    raise ValueError("unknown shift %r" % (kind,))


def pixel_offsets(shape, i, s, sampler="r2", shift="hash", seed=0):
    """Where sample i of s sits in every pixel: (dx, dy), offsets from the centre in [-1/2, 1/2).

    sampler "grid", "lattice" or "r2": the pattern of sample_offsets, moved in each pixel by pixel_shift
    (wrapped inside the pixel). sampler "white": independent uniform positions for every pixel
    and sample, from hash01 (shift is ignored). Scalars when no pixel differs from another.
    """
    ny, nx = int(shape[0]), int(shape[1])
    if not 0 <= int(i) < int(s):
        raise ValueError("sample index out of range")
    if sampler == "white":
        pix = np.arange(ny * nx, dtype=np.int64).reshape(ny, nx)
        return (hash01(pix + ny * nx * (2 * int(i)), seed) - 0.5,
                hash01(pix + ny * nx * (2 * int(i) + 1), seed) - 0.5)
    bx, by = sample_offsets(s, sampler)[int(i)]
    sx, sy = pixel_shift(shape, shift, seed)
    if isinstance(sx, float):
        return float(bx), float(by)
    return (bx + 0.5 + sx) % 1.0 - 0.5, (by + 0.5 + sy) % 1.0 - 0.5


def quantise(img, dither="none", bits=8, seed=0):
    """Float image in [0, 1] to integers: floor(v (2^bits - 1) + d), d the dither. Returns uint8.

    img: (ny, nx) or (ny, nx, channels). dither: "none" (d = 1/2, rounding), "white" (hash01 of
    pixel and channel), "r2" (r2_mask, channels a third of a turn apart), "blue" (the
    void-and-cluster mask, shifted per channel). Every dither is uniform in [0, 1), so the
    expectation of the output is the input; they differ in where the error goes. bits < 8
    quantises coarser (to show a dither at work) and scales the result back to 0 .. 255.
    """
    a = np.asarray(img, dtype=np.float64)
    flat = a.ndim == 2
    if flat:
        a = a[..., None]
    ny, nx, nc = a.shape
    levels = (1 << int(bits)) - 1
    v = np.clip(np.where(np.isfinite(a), a, 0.0), 0.0, 1.0) * levels
    if dither == "none":
        d = 0.5
    elif dither == "white":
        pix = np.arange(ny * nx, dtype=np.int64).reshape(ny, nx)
        d = np.stack([hash01(pix + ny * nx * c, seed) for c in range(nc)], axis=2)
    elif dither == "r2":
        d = np.stack([r2_mask((ny, nx), phase=c / 3.0) for c in range(nc)], axis=2)
    elif dither == "blue":
        m = blue_noise_mask(64, int(seed))
        d = np.stack([_tile(m, (ny, nx), 23 * c, 41 * c) for c in range(nc)], axis=2)
    else:
        raise ValueError("unknown dither %r" % (dither,))
    q = np.clip(np.floor(v + d), 0, levels)
    if levels != 255:
        q = np.floor(q * (255.0 / levels) + 0.5)
    q = q.astype(np.uint8)
    return q[..., 0] if flat else q


def _pil_image(img, scale=1):
    from PIL import Image as _PI

    a = np.asarray(img)
    if a.dtype != np.uint8:
        a = quantise(a, "none")
    im = _PI.fromarray(np.ascontiguousarray(a[::-1]))
    if int(scale) != 1:
        im = im.resize((a.shape[1] * int(scale), a.shape[0] * int(scale)), _PI.NEAREST)
    return im


def png_bytes(img, scale=1):
    """An image (row 0 at the bottom; uint8, or floats that are rounded) as PNG bytes, pixel for pixel."""
    import io

    buf = io.BytesIO()
    _pil_image(img, scale).save(buf, format="png", optimize=True)
    return buf.getvalue()


def show_image(img, name=None, scale=1):
    """Show an image at exact pixels (PNG, no resampling), row 0 at the bottom; scale repeats each pixel.

    matplotlib resamples and JPEG smooths: both remove what a dither or a sampling pattern
    looks like. name: also write results/fig/<name>.png. Returns nothing.
    """
    data = png_bytes(img, scale)
    if name:
        FIG.mkdir(parents=True, exist_ok=True)
        with open(str(FIG / (name + ".png")), "wb") as fh:
            fh.write(data)
    try:
        from IPython.display import Image as _Image
        _display(_Image(data=data, format="png"))
    except ImportError:
        pass


# --------------------------------------------------------------------------
# the render pipeline (session E9)
# --------------------------------------------------------------------------
# render(params) = for every sample: a grid of positions (view_grid, moved by
# pixel_offsets) -> fields (render_fields: one of the kernels) -> colours
# (colour_fields) -> linear light; then the mean over the samples, back to sRGB,
# dither and 8 bits (quantise). The fields are the expensive half and do not
# depend on the colouring: they are cached in results/gallery/<name>-<key>.npz,
# the key being a hash of the parameters that reach the kernels. The cache is
# only a cache: a missing file is computed again.

GALLERY = RESULTS / "gallery"
RENDER_VERSION = 1                          # part of the cache key: raise it when a kernel changes its output
RENDER_CACHE_MAX = 768 * 1024 * 1024        # bytes of fields above which a render is not cached
RENDER_DEFAULTS = {
    "name": "render",
    "map": "power",                         # power | tetration | circle
    "p": 2.5,                               # power: a number, "a/b", "phi", "plastic", "sqrt3", "2+0.3i"
    "rule": "lift",                         # power: lift | principal | c | zform | logform
    "ref": None,                            # zform, logform: {"gamma": [re, im], "orbit": "lift" | "principal"}
    "trap": None,                           # power: None | ["point", [re, im]] | ["cross", arm] | ["circle", r]
    "K": 1.0, "crit": 1,                    # circle map
    "max_iter": 200, "tol": None, "max_period": 64,
    "view": {"kind": "c", "center": [0.0, 0.0], "width": 4.0},
    "size": [600, 600],                     # [nx, ny]; ny None: square pixels; view "sheets": rows per sheet
    "samples": 1, "sampler": "lattice", "shift": None, "seed": 0,
    "colour": None, "interior": "class", "dither": "r2",
}
RENDER_COMPUTE_KEYS = ("map", "p", "rule", "ref", "trap", "K", "crit", "max_iter", "tol", "max_period", "view",
                       "size", "samples", "sampler", "shift", "seed")
VIEW_KINDS = ("c", "gamma", "sheets", "spiral", "lambda", "kappa", "omega")


def _cx(v):
    """A complex number from a number or a pair [re, im]."""
    if isinstance(v, (list, tuple)):
        return complex(float(v[0]), float(v[1]))
    return complex(v)


def exponent(p):
    """An exponent given as a number or a name -> (value, backend, exact_p) for the exact kernels.

    Names: "phi", "plastic", "sqrt3", a fraction "a/b", a complex number "2+0.3i". A float with
    a small denominator (2.5) takes the exact rational backend, any other the fixed-point one.
    """
    from fractions import Fraction

    if isinstance(p, str):
        s = p.strip().replace(" ", "")
        if s == "phi":
            return PHI, "fixed", "phi"
        if s == "plastic":
            return PLASTIC, "fixed", "plastic"
        if s == "sqrt3":
            import mpmath as mp

            return math.sqrt(3.0), "fixed", (lambda: mp.sqrt(3))
        if "/" in s and "i" not in s and "j" not in s:
            fr = Fraction(s)
            return float(fr), "exact", fr
        p = complex(s.replace("i", "j"))
    if isinstance(p, Fraction):
        return float(p), "exact", p
    z = complex(p)
    fr = Fraction(z.real).limit_denominator(64)
    value = z if z.imag != 0.0 else z.real
    if float(fr) == z.real:
        return value, "exact", fr
    return value, "fixed", z.real


def view_grid(view, size, offset=(0.0, 0.0), p=None):
    """The image plane of a view and the coordinate that the kernels take.

    view: a dict with "kind" and
      "c"       center, width [, sheet]: the c-plane; the kernels get log c + 2 pi i sheet
      "gamma"   re, im: a window of the unrolled plane
      "sheets"  re, sheets (k_lo, k_hi): sheet_grid; size[1] is the number of rows per sheet
      "spiral"  center, width (of zeta), x0, dx, gamma_a: spiral_gamma
      "lambda"  center, width: lambda = c^(p-1), the plane of the c-anchored rule (needs p)
      "kappa"   re, im: kappa = log gamma, the chart of exp(v) + kappa (tetration)
      "omega"   center, width: the parameter of the circle map
    size: [nx, ny]; offset: (dx, dy) in pixels, scalars or arrays of the grid's shape, added to
    the pixel centres (sub-pixel samples).
    Returns a dict: zeta (the image coordinate, complex (ny, nx)), gamma (the kernel's
    coordinate), dgamma (d gamma / d zeta), pixel (size of a pixel in zeta), extent, shape,
    and turn for a spiral.
    """
    kind = view.get("kind")
    if kind not in VIEW_KINDS:
        raise ValueError("unknown view %r" % (kind,))
    nx = int(size[0])
    ny = None if size[1] is None else int(size[1])
    if kind in ("c", "spiral", "lambda", "omega"):
        grid, extent = grid_c(_cx(view["center"]), float(view["width"]), nx, ny)
        hx = hy = float(view["width"]) / nx
    elif kind in ("gamma", "kappa"):
        grid, extent = grid_gamma(view["re"], view["im"], nx, ny)
        hx = (extent[1] - extent[0]) / grid.shape[1]
        hy = (extent[3] - extent[2]) / grid.shape[0]
    else:
        grid, extent = sheet_grid(view["re"], view["sheets"], nx, ny)
        hx = (extent[1] - extent[0]) / grid.shape[1]
        hy = (extent[3] - extent[2]) / grid.shape[0]
    dx, dy = offset
    zeta = grid + (np.asarray(dx, dtype=np.float64) * hx + 1j * np.asarray(dy, dtype=np.float64) * hy)
    out = {"zeta": zeta, "pixel": math.sqrt(hx * hy), "extent": extent, "shape": grid.shape}
    with np.errstate(divide="ignore", invalid="ignore"):
        if kind == "c":
            out["gamma"] = np.log(zeta) + 2j * math.pi * int(view.get("sheet", 0))
            out["dgamma"] = 1.0 / zeta
        elif kind in ("gamma", "sheets", "omega"):
            out["gamma"] = zeta
            out["dgamma"] = 1.0
        elif kind == "spiral":
            ddx = float(view["dx"])
            out["gamma"], out["turn"] = spiral_gamma(zeta, _cx(view["gamma_a"]), float(view["x0"]), ddx)
            out["dgamma"] = (1.0 - 1j * ddx / TWO_PI) / zeta
        elif kind == "lambda":
            if p is None:
                raise ValueError("the lambda view needs the exponent")
            out["gamma"] = np.log(zeta) / (complex(p) - 1.0)
            out["dgamma"] = 1.0 / ((complex(p) - 1.0) * zeta)
        else:                               # kappa
            out["gamma"] = np.exp(zeta)
            out["dgamma"] = out["gamma"]
    return out


def render_params(params):
    """params over RENDER_DEFAULTS, checked."""
    unknown = set(params) - set(RENDER_DEFAULTS) - {"fields_id"}
    if unknown:
        raise ValueError("unknown render parameters %s" % sorted(unknown))
    prm = dict(RENDER_DEFAULTS)
    prm.update(params)
    if prm["map"] not in ("power", "tetration", "circle"):
        raise ValueError("unknown map %r" % (prm["map"],))
    if int(prm["samples"]) < 1:
        raise ValueError("need at least one sample")
    return prm


def render_key(params):
    """The cache key of a render: a hash of the parameters that reach the kernels (not of the colouring)."""
    import hashlib

    prm = render_params(params)
    doc = {k: prm[k] for k in RENDER_COMPUTE_KEYS}
    doc["version"] = RENDER_VERSION
    doc["fields_id"] = prm.get("fields_id")
    text = json.dumps(doc, sort_keys=True, default=str)
    return hashlib.sha1(text.encode("utf-8")).hexdigest()[:12]


def render_fields(params, offset=(0.0, 0.0)):
    """The fields of one sample of a render: the grid of the view moved by `offset`, through its kernel.

    Returns (pf, grid): pf is what colour_fields takes (picture_fields for the power map; mu, n,
    per, lam with kind "tetration"; mu, n, end, per, lam with kind "circle"), grid the dict of
    view_grid. Rules "zform" and "logform" (a reference orbit, session E5) give mu, n and the
    class only: they take the count colouring.
    """
    prm = render_params(params)
    n_it = int(prm["max_iter"])
    if prm["map"] == "power":
        pv, backend, ex = exponent(prm["p"])
        grid = view_grid(prm["view"], prm["size"], offset, p=pv)
        rule = prm["rule"]
        if rule in FIELD_RULES:
            trap = prm["trap"]
            if trap is not None:
                trap = tuple(trap) if isinstance(trap, (list, tuple)) else (trap,)
                if trap[0] == "point":
                    trap = ("point", _cx(trap[1]))
            res = lift_fields(grid["gamma"], pv, n_it, rule=rule, backend=backend, exact_p=ex, trap=trap)
            pf = picture_fields(res, pv, rule, grid["dgamma"], grid["pixel"], gamma=grid["gamma"], max_iter=n_it)
        elif rule in ("zform", "logform"):
            spec = prm["ref"]
            if not spec:
                raise ValueError("rule %r needs a reference: ref={'gamma': [re, im], 'orbit': 'lift'}" % (rule,))
            if complex(pv).imag != 0.0:
                raise ValueError("a reference form takes a real exponent")
            ref = ref_orbit(_cx(spec["gamma"]), pv, n_it, rule=spec.get("orbit", "lift"), exact_p=ex)
            wrap = prm["view"]["kind"] in ("c", "lambda")
            if rule == "zform":
                r = perturb_escape(grid["gamma"], pv, n_it, ref, form="eps", rule="z", wrap_gamma=wrap)
            else:
                r = perturb_escape(grid["gamma"], pv, n_it, ref, form="exact", rule="log", wrap_gamma=wrap,
                                   exact_p=ex)
            esc = np.asarray(r["n"]) > 0
            cls = np.where(esc, CLS_ESCAPED, CLS_TRAPPED).astype(np.uint8)
            cls[np.asarray(r["nu"]) > 0] = CLS_UNRESOLVED
            pf = {"kind": "power", "mu": r["mu"], "n": r["n"], "cls": cls, "lnp": math.log(abs(pv))}
        else:
            raise ValueError("unknown rule %r" % (rule,))
    elif prm["map"] == "tetration":
        grid = view_grid(prm["view"], prm["size"], offset)
        r = exp_escape(grid["gamma"], n_it, max_period=int(prm["max_period"]),
                       tol=1e-8 if prm["tol"] is None else float(prm["tol"]))
        pf = {"kind": "tetration", "mu": r["mu"], "n": r["n"], "per": r["per"], "lam": r["lam"]}
    else:
        grid = view_grid(prm["view"], prm["size"], offset)
        r = circle_escape(grid["gamma"], float(prm["K"]), n_it, crit=int(prm["crit"]),
                          max_period=int(prm["max_period"]), tol=1e-9 if prm["tol"] is None else float(prm["tol"]))
        pf = {"kind": "circle", "mu": r["mu"], "n": r["n"], "end": r["end"], "per": r["per"], "lam": r["lam"]}
    return pf, grid


def _pack_fields(pf):
    """Fields in the types the cache keeps: float32, the smallest integers; klo and kp stay int64."""
    out = {}
    for key, val in pf.items():
        if isinstance(val, str) or np.isscalar(val):
            out[key] = val
            continue
        a = np.asarray(val)
        if key in ("klo", "kp"):
            out[key] = a.astype(np.int64)
        elif a.dtype.kind == "f":
            out[key] = a.astype(np.float32)
        elif a.dtype.kind in "iu":
            big = int(np.abs(a).max()) if a.size else 0
            out[key] = a.astype(np.int16 if big < 32000 else np.int32) if key != "cls" else a.astype(np.uint8)
        else:
            out[key] = a
    return out


def render(params, cache=True, fields=None):
    """A picture from its parameters: fields per sample (cached), colour, mean in linear light, dither, 8 bits.

    params: a dict over RENDER_DEFAULTS (name, map, p, rule, view, size, max_iter, samples,
    sampler, shift, seed, colour, interior, dither, ...). colour is a spec of colour_fields.
    samples: sub-pixel samples per pixel, placed by pixel_offsets(sampler, shift).
    cache: read and write results/gallery/<name>-<key>.npz (key: render_key, the compute
      parameters only, so a new colouring or dither reuses the file). A render whose fields
      exceed RENDER_CACHE_MAX bytes is computed sample by sample and not cached.
    fields: optional function (params, offset, i) -> pf, in place of render_fields: the hook
      for a marched branch (continue each sample from its pixel with refine_branch and give
      lift_fields its itinerary). It is cached only if params carries a "fields_id".

    Returns a dict: image (uint8 (ny, nx, 3), row 0 at the bottom), linear (the mean in linear
    light, float), extent, and info (key, cache: "hit" | "miss" | "off", seconds for the fields
    and for the colour, samples, shape).
    """
    import time as _time

    prm = render_params(params)
    s = int(prm["samples"])
    key = render_key(prm)
    path = GALLERY / ("%s-%s.npz" % (prm["name"], key))
    pv = exponent(prm["p"])[0] if prm["map"] == "power" else None
    g0 = view_grid(prm["view"], prm["size"], (0.0, 0.0), p=pv)
    shape = g0["shape"]
    use_cache = bool(cache) and (fields is None or prm.get("fields_id") is not None) \
        and shape[0] * shape[1] * s * 48 <= RENDER_CACHE_MAX
    data, status = None, "off"
    if use_cache:
        status = "miss"
        if path.exists():
            try:
                data = np.load(str(path), allow_pickle=False)
                status = "hit" if int(data["samples"]) == s else "miss"
            except Exception:
                data, status = None, "miss"
    acc = np.zeros(shape + (3,), dtype=np.float64)
    store = {"samples": np.array(s)}
    t_fields = t_colour = 0.0
    for i in range(s):
        t0 = _time.time()
        if status == "hit":
            pre = "s%d_" % i
            pf = {name[len(pre):]: data[name] for name in data.files if name.startswith(pre)}
            for name in ("kind", "lnp"):
                if name in pf:
                    pf[name] = pf[name].item()
        else:
            off = pixel_offsets(shape, i, s, prm["sampler"], prm["shift"], int(prm["seed"]))
            pf = fields(prm, off, i) if fields is not None else render_fields(prm, off)[0]
            pf = _pack_fields(pf)
            if use_cache:
                for name, val in pf.items():
                    store["s%d_%s" % (i, name)] = np.asarray(val)
        t1 = _time.time()
        acc += srgb_to_linear(colour_fields(pf, prm["colour"], prm["interior"]))
        t_fields += t1 - t0
        t_colour += _time.time() - t1
    if data is not None:
        data.close()
    if use_cache and status == "miss":
        GALLERY.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.stem + ".tmp.npz")
        np.savez(str(tmp), **store)
        os.replace(str(tmp), str(path))
    lin = acc / s
    t0 = _time.time()
    image = quantise(linear_to_srgb(lin), prm["dither"], seed=int(prm["seed"]))
    t_colour += _time.time() - t0
    return {"image": image, "linear": lin, "extent": g0["extent"],
            "info": {"key": key, "cache": status, "file": "results/gallery/" + path.name if use_cache else None,
                     "seconds_fields": t_fields, "seconds_colour": t_colour, "samples": s,
                     "shape": [int(shape[0]), int(shape[1])]}}
