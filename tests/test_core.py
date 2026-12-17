"""Tests for sheetlib (session S0)."""
import cmath
import math

import numpy as np
import pytest

import sheetlib as sl


def safe_depth(p):
    """Depth to which float64 keeps the lifted phase to about 1e-9.

    The unwrapped angle grows like p^n, so the absolute phase error is about
    eps * p^n (plan section 5.5). exp(16) * 1.1e-16 is about 1e-9. Measured in
    session S0 (notebook section 1.8, results/S0.json): beyond roughly twice this
    depth the float64 lift disagrees with the classic iteration, and interior
    points escape falsely.
    """
    return int(16.0 / math.log(abs(p)))


def random_disc(n, radius, seed):
    rng = np.random.default_rng(seed)
    r = radius * np.sqrt(rng.random(n))
    th = 2.0 * np.pi * rng.random(n)
    return [complex(v) for v in r * np.exp(1j * th)]


# ---------------------------------------------------------------- constants

def test_constants():
    assert abs(sl.PHI ** 2 - sl.PHI - 1.0) < 1e-15
    assert abs(sl.PLASTIC ** 3 - sl.PLASTIC - 1.0) < 1e-15
    assert sl.SCENES == {} or isinstance(sl.SCENES, dict)
    assert math.exp(sl.ESCAPE_RHO) > 9e19


# -------------------------------------------------------------------- grids

def test_grid_c_square():
    c, extent = sl.grid_c(0j, 4.0, 8)
    assert c.shape == (8, 8) and c.dtype == np.complex128
    assert extent == (-2.0, 2.0, -2.0, 2.0)
    assert c[0, 0] == complex(-1.75, -1.75)            # pixel centre, bottom left
    assert c[-1, -1] == complex(1.75, 1.75)
    assert c[0, 0].imag < c[-1, 0].imag                # row 0 is the bottom


def test_grid_c_rectangular():
    c, extent = sl.grid_c(1 + 1j, 4.0, 8, 4)
    assert c.shape == (4, 8)
    assert extent == (-1.0, 3.0, 0.0, 2.0)
    assert abs(c.mean() - (1 + 1j)) < 1e-14


def test_grid_gamma():
    g, extent = sl.grid_gamma((-2.5, 1.5), (-math.pi, 7 * math.pi), 100)
    assert g.shape == (628, 100)                       # 8*pi / 0.04 rounded
    assert extent == (-2.5, 1.5, -math.pi, 7 * math.pi)
    assert abs(g[0, 0].real - (-2.5 + 0.02)) < 1e-14
    assert g.imag.min() > -math.pi and g.imag.max() < 7 * math.pi
    g2, _ = sl.grid_gamma((0, 1), (0, 1), 10, 5)
    assert g2.shape == (5, 10)


# ------------------------------------------------------ lifted reference

def test_wrap_pi():
    assert sl.wrap_pi(math.pi) == math.pi
    assert sl.wrap_pi(-math.pi) == math.pi
    assert abs(sl.wrap_pi(3.0 + 4 * math.pi) - 3.0) < 1e-14
    assert abs(sl.wrap_pi(-3.0 - 6 * math.pi) + 3.0) < 1e-13
    for x in np.linspace(-50, 50, 1001):
        y = sl.wrap_pi(float(x))
        assert -math.pi < y <= math.pi
        assert abs(cmath.exp(1j * y) - cmath.exp(1j * x)) < 1e-12


@pytest.mark.parametrize("p", [2, 3, 2.5, sl.PHI, 2 + 0.3j])
def test_lift_step_identity(p):
    """exp(w') = exp(p*w) + c for any exponent, on any sheet."""
    rng = np.random.default_rng(7)
    for _ in range(500):
        w = complex(rng.uniform(-2.0, 1.5), rng.uniform(-40.0, 40.0))
        c = complex(rng.normal(), rng.normal())
        w2 = sl.lift_step_py(w, c, p)
        zp = cmath.exp(p * w)
        assert abs(cmath.exp(w2) - (zp + c)) <= 1e-12 * (abs(zp) + abs(c))


def test_lift_step_is_z_anchored():
    """Small c leaves w' next to p*w: the branch is tied to z^p, not to c."""
    w = complex(0.7, 123.4)
    for p in (2.5, sl.PHI):
        w2 = sl.lift_step_py(w, 1e-6 * cmath.exp(2.0j), p)
        assert abs(w2 - p * w) < 1e-5


def test_lift_step_overflow_branches():
    c = 0.3 - 0.8j
    p = 2.5
    # |z^p| negligible: w' is a logarithm of c, on the sheet nearest to p*w
    w = complex(-30.0, 17.0)
    w2 = sl.lift_step_py(w, c, p)
    assert abs(cmath.exp(w2) - c) < 1e-14
    assert abs(w2.imag - (p * w).imag) <= math.pi + 1e-12
    # |z^p| huge: w' = p*w
    w = complex(30.0, 17.0)
    assert abs(sl.lift_step_py(w, c, p) - p * w) < 1e-15
    # the three formulas join continuously at Re d = +-36
    g0 = cmath.log(c)
    for target in (36.0, -36.0):
        vals = []
        for eps in (-1e-9, 1e-9):
            re_u = g0.real - (target + eps)
            vals.append(sl.lift_step_py(complex(re_u / p, 3.3), c, p))
        assert abs(vals[0] - vals[1]) < 1e-8


def test_lift_orbit_basics():
    ws, n, mu = sl.lift_orbit_py(cmath.log(2.0 + 0j), 2, 50)
    assert ws[0] == cmath.log(2.0 + 0j)
    assert n == len(ws) and n > 0 and ws[-1].real > sl.ESCAPE_RHO
    assert n - 1 < mu <= n
    ws, n, mu = sl.lift_orbit_py(cmath.log(0.1 + 0.1j), 2, 20)       # interior point
    assert n == 0 and math.isnan(mu) and len(ws) == 20


@pytest.mark.parametrize("p", [2, 3])
def test_lift_equals_classic_integer_p(p):
    """Claim C2: for integer p the lift reproduces the classic iteration."""
    depth = safe_depth(p)
    pts = random_disc(600, 2.0, seed=11 + p)
    escaped = 0
    for c in pts:
        zs, n1, mu1 = sl.classic_orbit_py(c, p, depth)
        ws, n2, mu2 = sl.lift_orbit_py(cmath.log(c), p, depth)
        assert n1 == n2
        assert len(zs) == len(ws)
        if n1:
            escaped += 1
            assert abs(mu1 - mu2) < 1e-8
        for z, w in zip(zs, ws):
            if w.real < 300.0:
                # rounding is amplified by the dynamics, hence the loose 1e-6
                assert abs(cmath.exp(w) - z) <= 1e-6 * max(abs(z), 1e-3)
    assert escaped > 300                              # the comparison is not vacuous


def test_sheet_independence_p2():
    """Claim C2: for p = 2 the sheet of gamma does not matter."""
    depth = safe_depth(2)
    for c in random_disc(40, 2.0, seed=5):
        g0 = cmath.log(c)
        ref = sl.lift_orbit_py(g0, 2, depth)
        for k in range(-2, 5):
            ws, n, mu = sl.lift_orbit_py(g0 + 2j * math.pi * k, 2, depth)
            assert n == ref[1]
            if n:
                assert abs(mu - ref[2]) < 1e-8
            assert abs(ws[0].imag - g0.imag - 2 * math.pi * k) < 1e-12


def test_classic_orbit_rejects_fractional_p():
    with pytest.raises(ValueError):
        sl.classic_orbit_py(0.3 + 0.1j, 2.5, 10)


# ------------------------------------------------------ principal kernel

@pytest.mark.parametrize("p", [2, 3])
def test_principal_escape_matches_classic(p):
    """For integer p the principal branch is the classic iteration."""
    depth = safe_depth(p)
    pts = np.array(random_disc(600, 2.0, seed=23 + p))
    mu, n = sl.principal_escape(pts, p, depth)
    assert mu.shape == pts.shape and n.shape == pts.shape and n.dtype == np.int32
    for k, c in enumerate(pts):
        _, n1, mu1 = sl.classic_orbit_py(complex(c), p, depth)
        assert n[k] == n1
        if n1:
            assert abs(mu[k] - mu1) < 1e-8
        else:
            assert math.isnan(mu[k])
    assert (n > 0).sum() > 300


def test_principal_escape_shapes_and_interior():
    c, _ = sl.grid_c(0j, 4.0, 16, 12)
    mu, n = sl.principal_escape(c, 2.5, 60)
    assert mu.shape == (12, 16) and n.shape == (12, 16)
    assert np.isnan(mu[n == 0]).all() and np.isfinite(mu[n > 0]).all()
    assert (n > 0).any() and (n == 0).any()
    mu0, n0 = sl.principal_escape(np.complex128(0.0), 2.5, 60)        # c = 0 is interior
    assert mu0.shape == () and n0 == 0 and np.isnan(mu0)
    mu1, n1 = sl.principal_escape(np.array([0j, 3.0 + 0j]), 2.0, 60)
    assert n1[0] == 0 and n1[1] > 0


def test_principal_escape_overflow_guard_and_last_iteration():
    # z_1 = 1e10 has ln|z| = 23 < 46, and 40 * 23 > 700 would overflow exp
    mu, n = sl.principal_escape(np.array([1e10 + 0j]), 40.0, 10)
    rho = 40.0 * math.log(1e10)
    assert n[0] == 2
    assert abs(mu[0] - (2 - math.log(rho / sl.ESCAPE_RHO) / math.log(40.0))) < 1e-12
    # escape exactly at max_iter is still an escape; one fewer is not
    _, n_ref, _ = sl.classic_orbit_py(0.5 + 0.5j, 2, 100)
    assert n_ref > 1
    assert sl.principal_escape(np.array([0.5 + 0.5j]), 2, n_ref)[1][0] == n_ref
    assert sl.principal_escape(np.array([0.5 + 0.5j]), 2, n_ref - 1)[1][0] == 0


def test_principal_escape_complex_exponent_runs():
    c, _ = sl.grid_c(0j, 4.0, 24)
    mu, n = sl.principal_escape(c, 2 + 0.3j, 80)
    assert np.isfinite(mu[n > 0]).all() and (n > 0).any()


# ------------------------------------------------------------------ Roberts

def test_roberts_constants_and_values():
    assert abs(sl.roberts_alpha(1)[0] - 1.0 / sl.PHI) < 1e-15
    a = sl.roberts_alpha(2)
    assert abs(a[0] - 1.0 / sl.PLASTIC) < 1e-15 and abs(a[1] - sl.PLASTIC ** -2) < 1e-15
    pts = sl.r2(1024)
    assert pts.shape == (1024, 2)
    assert pts.min() >= 0.0 and pts.max() < 1.0
    assert np.allclose(pts[0], [0.2548776662466927, 0.0698402909980532], atol=1e-14)
    assert np.allclose(sl.roberts(3, 1)[:, 0], (0.5 + np.arange(1, 4) / sl.PHI) % 1.0)
    assert sl.roberts(5, 4).shape == (5, 4)
    assert np.allclose(sl.roberts(10, 2, start=4), sl.r2(13)[3:])


def test_r2_is_evenly_spread():
    pts = sl.r2(1024)
    counts, _, _ = np.histogram2d(pts[:, 0], pts[:, 1], bins=4, range=[[0, 1], [0, 1]])
    assert counts.min() >= 56 and counts.max() <= 72          # 64 expected per cell


# ------------------------------------------------------- colour and display

def test_palette():
    t = np.linspace(0.0, 40.0, 50).reshape(5, 10)
    t[2, 3] = np.nan
    rgb = sl.palette(t, period=8.0, interior=(1.0, 0.0, 1.0))
    assert rgb.shape == (5, 10, 3)
    assert rgb.min() >= 0.0 and rgb.max() <= 1.0
    assert tuple(rgb[2, 3]) == (1.0, 0.0, 1.0)
    assert np.allclose(sl.palette(np.array([1.0]), period=8.0), sl.palette(np.array([9.0]), period=8.0))
    for name in sl.PALETTES:
        assert sl.palette(np.array([0.3, 2.0]), name=name).shape == (2, 3)


def test_show_and_save_fig(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(sl, "FIG", tmp_path / "fig")
    field = np.random.default_rng(0).random((20, 30))
    sl.show(field, extent=(-1, 2, 0, 2), title="t", save="field")
    sl.show(sl.palette(field), save="rgb")
    sl.show(field, cmap="viridis", colorbar=True, xlabel="x", ylabel="y", save="mapped")
    for name in ("field", "rgb", "mapped"):
        assert (tmp_path / "fig" / (name + ".png")).stat().st_size > 500
    assert plt.get_fignums() == []                    # every figure was closed
    fig = plt.figure()
    path = sl.save_fig(fig, "direct")
    plt.close(fig)
    assert path == tmp_path / "fig" / "direct.png" and path.exists()


def test_show_source(capsys):
    sl.show_source(sl.lift_step_py, sl.principal_escape_kernel)
    out = capsys.readouterr().out
    assert "def lift_step_py(w, c, p):" in out
    assert "def principal_escape_kernel(" in out and "prange" in out


# ---------------------------------------------------------- results on disk

def test_save_and_load_result(tmp_path, monkeypatch):
    monkeypatch.setattr(sl, "RESULTS", tmp_path / "results")
    data = {
        "count": np.int64(7),
        "value": np.float64(0.25),
        "flag": np.bool_(True),
        "arr": np.arange(3),
        "z": 1 + 2j,
        "nested": {"list": [1, 2.5, "x"]},
    }
    path = sl.save_result("T1", data)
    assert path == tmp_path / "results" / "T1.json"
    back = sl.load_result("T1")
    assert back == {
        "count": 7, "value": 0.25, "flag": True, "arr": [0, 1, 2],
        "z": {"re": 1.0, "im": 2.0}, "nested": {"list": [1, 2.5, "x"]},
    }
    with pytest.raises(TypeError):
        sl.save_result("T2", {"bad": object()})


def test_add_candidate_is_idempotent(tmp_path, monkeypatch):
    monkeypatch.setattr(sl, "RESULTS", tmp_path)
    assert sl.load_candidates() == []
    sl.add_candidate("a", "E1", {"p": 2.5}, "results/fig/a.png", "first")
    sl.add_candidate("b", "E2", {"p": 3}, "results/fig/b.png", "second")
    sl.add_candidate("a", "E1", {"p": 2.5}, "results/fig/a.png", "first, revised")
    items = sl.load_candidates()
    assert [it["id"] for it in items] == ["a", "b"]
    assert items[0]["note"] == "first, revised"
    assert set(items[0]) == {"id", "session", "params", "thumb", "note"}
