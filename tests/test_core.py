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


# ------------------------------------------------------------ session E1
# tetration, predicted cut loci, cut metric, scenes

def tetration_py(c, max_iter):
    """Scalar reference for sl.tetration_escape."""
    g = cmath.log(c)
    z = c
    rho_prev = math.log(abs(c))
    for n in range(1, max_iter):
        u = g * z
        if u.real > sl.ESCAPE_RHO:
            f = math.log(u.real / sl.ESCAPE_RHO) / math.log(u.real / rho_prev) if rho_prev > 0 else 0.0
            return n + 1, (n + 1) - f
        z = cmath.exp(u)
        rho_prev = u.real
    return 0, float("nan")


def test_tetration_matches_scalar_reference():
    rng = np.random.default_rng(3)
    pts = rng.uniform(-4, 4, 1500) + 1j * rng.uniform(-4, 4, 1500)
    mu, n = sl.tetration_escape(pts, 60)
    assert mu.shape == pts.shape and n.dtype == np.int32
    for k, c in enumerate(pts):
        n1, mu1 = tetration_py(complex(c), 60)
        assert n[k] == n1
        if n1:
            assert abs(mu[k] - mu1) < 1e-9
        else:
            assert math.isnan(mu[k])
    assert (n > 0).sum() > 50 and (n == 0).sum() > 50


def test_tetration_special_points():
    mu, n = sl.tetration_escape(np.array([0j, 1 + 0j, 3 + 0j, 1.2 + 0j]), 100)
    assert n[0] == 0 and n[1] == 0                    # c = 0 by definition, c = 1 is a fixed point
    assert n[3] == 0                                  # 1.2 < e^(1/e): the tower converges
    # 3, 27, 7.6e12, then 3^(7.6e12): escapes at n = 4
    rho3 = 27.0 * math.log(3.0)
    rho4 = 3.0 ** 27 * math.log(3.0)
    assert n[2] == 4
    assert abs(mu[2] - (4 - math.log(rho4 / sl.ESCAPE_RHO) / math.log(rho4 / rho3))) < 1e-12
    mu2, n2 = sl.tetration_escape(np.complex128(3.0), 100)        # scalar input
    assert mu2.shape == () and n2 == 4
    assert sl.tetration_escape(np.array([3 + 0j]), 3)[1][0] == 0   # needs n = 4


def test_tetration_smooth_count_is_continuous_across_bands():
    c = np.linspace(2.0, 3.0, 20001) + 0j              # escape index drops from 5 to 4 on the way
    mu, n = sl.tetration_escape(c, 50)
    assert n[0] == 5 and n[-1] == 4
    assert np.abs(np.diff(mu)).max() < 0.01
    assert mu[0] > mu[-1]


@pytest.mark.parametrize("p", [2.5, sl.PHI, 2 + 0.3j])
def test_principal_orbit_and_side_codes(p):
    rng = np.random.default_rng(17)
    c = rng.uniform(-2, 2, 300) + 1j * rng.uniform(-2, 2, 300)
    levels = 9
    zs = sl.principal_orbit_np(c, p, levels)
    codes = sl.principal_side_codes(c, p, levels)
    assert zs.shape == (levels, 300) and codes.shape == (levels, 300) and codes.dtype == np.int8
    r_esc = math.exp(sl.ESCAPE_RHO)
    seen = set()
    for k in range(300):
        z = complex(c[k])
        escaped = False
        for lv in range(levels):
            if escaped:
                assert np.isnan(zs[lv, k].real) and codes[lv, k] == 0
                continue
            assert abs(zs[lv, k] - z) <= 1e-9 * abs(z)
            if abs(z) > r_esc:
                escaped = True
                assert codes[lv, k] == 0              # the escaping z_n is never raised to p
                continue
            want = 0 if z.real >= 0 else (1 if z.imag >= 0 else -1)
            assert codes[lv, k] == want
            seen.add(want)
            z = cmath.exp(p * cmath.log(z)) + complex(c[k])
    assert seen == {-1, 0, 1}
    # 2-D input keeps its shape; c = 0 stays at 0
    assert sl.principal_side_codes(c.reshape(15, 20), p, 3).shape == (3, 15, 20)
    assert np.all(sl.principal_orbit_np(np.array([0j]), p, 4) == 0)


def test_first_crossing_level():
    codes = np.zeros((3, 2, 3), dtype=np.int8)
    codes[0] = [[1, 1, 0], [1, -1, -1]]               # level 1
    codes[1] = [[1, -1, -1], [0, 0, 1]]               # level 2
    codes[2] = [[-1, 1, 1], [1, -1, 0]]               # level 3
    lvl_h, lvl_v = sl.first_crossing_level(codes)
    assert lvl_h.shape == (2, 2) and lvl_v.shape == (1, 3)
    assert lvl_h.tolist() == [[2, 0], [1, 0]]         # first level wins; 0 where no crossing
    assert lvl_v.tolist() == [[3, 1, 2]]


def test_edge_jumps_and_edge_pixels():
    mu = np.array([[0.0, 1.0, np.nan], [0.5, 3.0, 4.0]])
    jh, jv = sl.edge_jumps(mu)
    assert jh.shape == (2, 2) and jv.shape == (1, 3)
    assert jh[0, 0] == 1.0 and np.isnan(jh[0, 1]) and jh[1, 1] == 1.0
    assert jv[0, 0] == 0.5 and jv[0, 1] == 2.0 and np.isnan(jv[0, 2])
    mh = np.zeros((3, 3), dtype=bool)
    mv = np.zeros((2, 4), dtype=bool)
    mh[0, 1] = True                                   # edge between (0, 1) and (0, 2)
    mv[1, 3] = True                                   # edge between (1, 3) and (2, 3)
    px = sl.edge_pixels(mh, mv)
    assert px.shape == (3, 4)
    assert sorted(zip(*np.nonzero(px))) == [(0, 1), (0, 2), (1, 3), (2, 3)]


def sampled(fn, ny, nx):
    """fn(x, y) at pixel centres, in coarse-pixel units, at 1x and 2x resolution."""
    out = []
    for k in (1, 2):
        x = (np.arange(nx * k) + 0.5) / k
        y = (np.arange(ny * k) + 0.5) / k
        out.append(fn(x[None, :], y[:, None]))
    return out


def test_cut_metric_rejects_a_resolved_gradient():
    lo, hi = sampled(lambda x, y: 0.4 * x + 0.0 * y, 40, 50)
    r = sl.cut_metric(lo, hi, rough_max=None)
    assert r["exterior_edges"] == 40 * 49 + 39 * 50
    assert r["candidate_edges"] == 40 * 49            # J = 0.4 on every horizontal edge
    assert r["cut_edges"] == 0                        # but the fine jumps are 0.2 < 0.7 * 0.4
    assert r["rough"] is None and r["cap"] is None
    r = sl.cut_metric(lo, hi)                         # default rule: nothing is even eligible
    assert r["eligible_edges"] == 0 and r["cut_edges"] == 0
    assert r["rough"].shape == (40, 50) and r["rough"].min() > 0.9


def test_cut_metric_finds_exactly_the_step():
    def side(x, y):
        return (y > 0.37 * x + 10.3).astype(float)

    lo, hi = sampled(lambda x, y: 0.05 * x + 0.03 * y + 0.5 * side(x, y), 60, 80)
    s = side((np.arange(80) + 0.5)[None, :], (np.arange(60) + 0.5)[:, None])
    want_h = s[:, :-1] != s[:, 1:]
    want_v = s[:-1, :] != s[1:, :]
    assert want_h.sum() > 10 and want_v.sum() > 50
    for kw in ({}, {"rough_max": None}):
        r = sl.cut_metric(lo, hi, **kw)
        assert np.array_equal(r["cut_h"], want_h)
        assert np.array_equal(r["cut_v"], want_v)
        assert r["cut_edges"] == want_h.sum() + want_v.sum()
        assert abs(r["cut_fraction"] - r["cut_edges"] / r["exterior_edges"]) < 1e-15
    assert sl.cut_metric(lo, hi)["rough"].max() < 0.25
    # a step below j_min is not a cut
    lo2, hi2 = sampled(lambda x, y: 0.2 * side(x, y), 60, 80)
    assert sl.cut_metric(lo2, hi2)["cut_edges"] == 0


def test_cut_metric_nan_cap_and_shape():
    def fn(x, y):
        f = 0.02 * x + 0.5 * (x > 20.2)
        return np.where((x - 8) ** 2 + (y - 15) ** 2 < 16, np.nan, f + 0.0 * y)

    lo, hi = sampled(fn, 30, 40)
    r = sl.cut_metric(lo, hi, rough_max=None)
    assert r["exterior_edges"] < 30 * 39 + 29 * 40    # edges into the hole do not count
    assert r["cut_edges"] == 30 and r["cut_v"].sum() == 0
    assert np.array_equal(np.nonzero(r["cut_h"].any(axis=0))[0], [19])
    # the percentile rule of the original section 7.2: the upper side of the step is above the cap
    r = sl.cut_metric(lo, hi, rough_max=None, pct=40)
    assert abs(r["cap"] - np.nanpercentile(lo, 40)) < 1e-15
    assert r["cut_edges"] == 0 and 0 < r["eligible_edges"] < r["exterior_edges"]
    assert sl.cut_metric(lo, hi, rough_max=None, cap=100.0)["cut_edges"] == 30
    with pytest.raises(ValueError):
        sl.cut_metric(lo, lo)


def test_roughness():
    lo, hi = sampled(lambda x, y: 0.01 * x + 0.01 * y, 20, 20)
    assert sl.roughness(hi).shape == (20, 20) and sl.roughness(hi).max() == 0.0
    noise = np.random.default_rng(1).normal(0.0, 5.0, (40, 40))
    assert sl.roughness(noise).min() > 0.8
    assert np.all(sl.roughness(np.full((40, 40), np.nan)) == 1.0)
    # a pixel next to a non-escaped pixel is rough
    hole = hi.copy()
    hole[18:22, 18:22] = np.nan
    assert sl.roughness(hole, win=4)[9, 8] > 0.0


def test_scenes_are_frozen():
    assert sorted(sl.SCENES) == ["A", "B", "C", "D"]
    assert sl.SCENES["A"]["p"] == 2.5 and sl.SCENES["B"]["p"] == 2.5
    assert sl.SCENES["C"]["p"] == sl.PHI and sl.SCENES["D"]["map"] == "tetration"
    shapes = {"A": (600, 600), "B": (600, 600), "C": (3770, 600), "D": (600, 600)}
    for name, shape in shapes.items():
        g, extent = sl.scene_grid(name)
        assert g.shape == shape
        g2, extent2 = sl.scene_grid(name, 1200)
        assert g2.shape == (2 * shape[0], 2 * shape[1]) and extent2 == extent
    assert sl.scene_grid("A")[1] == (-2.0, 2.0, -2.0, 2.0)
    assert sl.scene_grid("C")[1] == (-2.5, 1.5, -math.pi, 7 * math.pi)


def test_scene_principal_runs_every_scene():
    for name in sl.SCENES:
        mu, n, extent = sl.scene_principal(name, 60)
        g, _ = sl.scene_grid(name, 60)
        assert mu.shape == g.shape == n.shape
        assert (n > 0).any() and np.isfinite(mu[n > 0]).all() and np.isnan(mu[n == 0]).all()
    # the unrolled scene ignores the sheet on the principal branch: period 2*pi in Im gamma
    mu, n, _ = sl.scene_principal("C", 600)
    period = 3770 // 4
    assert 3770 % 4 != 0 or np.array_equal(n[:period], n[period:2 * period])


# ------------------------------------------------- session E2: orbits with derivatives

@pytest.mark.parametrize("p", [2, 2.5, sl.PHI, 2 + 0.3j])
def test_lift_orbit_np_matches_scalar_and_derivative(p):
    rng = np.random.default_rng(5)
    gamma = (rng.uniform(-1.5, 1.0, 40) + 1j * rng.uniform(-3.0, 9.0, 40))
    w, dw = sl.lift_orbit_np(gamma, p, 5)
    assert w.shape == (5, 40) and dw.shape == (5, 40)
    for k in range(40):
        ref = sl.lift_init(gamma[k], p, 5)
        assert np.allclose(w[:, k], ref, rtol=1e-12, atol=1e-12)
    # derivative against a central difference (the pointwise rule is analytic away from its cuts)
    h = 1e-6
    wp, _ = sl.lift_orbit_np(gamma + h, p, 5)
    wm, _ = sl.lift_orbit_np(gamma - h, p, 5)
    fd = (wp - wm) / (2 * h)
    smooth = np.abs(wp - wm).max(axis=0) < 1e-2          # no cut between the two samples
    assert smooth.sum() > 25
    assert np.allclose(dw[:, smooth], fd[:, smooth], rtol=2e-5, atol=2e-5)


def test_lift_orbit_np_overflow_branch():
    # deep inside the unit disc X_1 is huge: w_2 = gamma + log(1 + c^(p-1)) must come out finite
    gamma = np.array([-40.0 + 0.3j, -80.0 - 2.0j])
    w, dw = sl.lift_orbit_np(gamma, 2.5, 4)
    assert np.all(np.isfinite(w)) and np.all(np.isfinite(dw))
    assert np.allclose(np.exp(w[1] - gamma), 1.0, atol=1e-12)        # z_2 / c = 1 + c^1.5


@pytest.mark.parametrize("p", [2.5, sl.PHI, 2 + 0.3j])
def test_principal_orbit_d_np(p):
    rng = np.random.default_rng(6)
    c = rng.uniform(-1.2, 1.2, 60) + 1j * rng.uniform(-1.2, 1.2, 60)
    z, dz = sl.principal_orbit_d_np(c, p, 5)
    ref = sl.principal_orbit_np(c, p, 5)
    both = np.isfinite(ref) & np.isfinite(z)
    assert both.sum() > 200
    assert np.allclose(z[both], ref[both], rtol=1e-12, atol=1e-12)
    h = 1e-7
    zp, _ = sl.principal_orbit_d_np(c + h, p, 5)
    zm, _ = sl.principal_orbit_d_np(c - h, p, 5)
    fd = (zp - zm) / (2 * h)
    smooth = (np.abs(zp - zm) < 1e-4 * (1 + np.abs(z))).all(axis=0)
    assert smooth.sum() > 30
    assert np.allclose(dz[:, smooth], fd[:, smooth], rtol=1e-4, atol=1e-4)


def test_principal_loci_matches_first_crossing():
    c, _ = sl.grid_c(0j, 4.0, 80)
    mu, n = sl.principal_escape(c, 2.5, 60)
    lvl_h, lvl_v = sl.principal_loci(c, 2.5, n, 6)
    raw_h, raw_v = sl.first_crossing_level(sl.principal_side_codes(c, 2.5, 6))
    assert lvl_h.shape == raw_h.shape and lvl_v.shape == raw_v.shape
    assert ((lvl_h == raw_h) | (lvl_h == 0)).all() and ((lvl_v == raw_v) | (lvl_v == 0)).all()
    assert (lvl_h > 0).sum() > 50
    # integer p: z_n does cross the negative axis, but the function also runs there
    assert sl.principal_loci(c, 2, sl.principal_escape(c, 2, 60)[1], 4)[0].shape == raw_h.shape


# ------------------------------------------------------------- session E2: centres

def test_find_centres_mandelbrot():
    grid, _ = sl.grid_c(-0.6 + 0j, 3.2, 400)
    res = sl.find_centres(grid, 2, 5)
    # z_n is a polynomial of degree 2^(n-1) with simple zeros, all inside this window
    assert [len(res["zeros"][n]) for n in range(1, 6)] == [1, 2, 4, 8, 16]
    # exact periods 1 (c = 0, left out), 2, 3, 4, 5
    assert [len(res["centres"][n]) for n in range(1, 6)] == [0, 1, 3, 6, 15]
    assert abs(res["centres"][2][0] + 1.0) < 1e-12
    want3 = np.array([-1.754877666246693, -0.122561166876654 - 0.744861766619744j,
                      -0.122561166876654 + 0.744861766619744j])
    got3 = res["centres"][3]
    assert all(np.abs(got3 - v).min() < 1e-10 for v in want3)
    # every reported centre really is a zero of z_n
    for n in (3, 4, 5):
        z, _ = sl.principal_orbit_d_np(res["centres"][n], 2, n)
        assert np.abs(z[n - 1]).max() < 1e-8


def test_find_centres_level_two_is_exact():
    p = 2.5
    grid, _ = sl.grid_c(0j, 4.0, 300)
    res = sl.find_centres(grid, p, 3)
    got = res["centres"][2]
    assert len(got) == 2
    for sign in (1, -1):
        assert np.abs(got - cmath.exp(sign * 2j * math.pi / 3)).min() < 1e-12
    # the lift, three sheets: gamma = i pi (2j + 1) / (p - 1)
    gam, _ = sl.grid_gamma((-1.0, 1.0), (-math.pi, 5 * math.pi), 200)
    lift = sl.find_centres(gam, p, 2, rule="lift")
    want = [math.pi * (2 * j + 1) / (p - 1) for j in range(-1, 4)]
    want = [v for v in want if -math.pi < v < 5 * math.pi]
    assert len(lift["centres"][2]) == len(want)
    for v in want:
        assert np.abs(lift["centres"][2] - 1j * v).min() < 1e-12
    with pytest.raises(ValueError):
        sl.find_centres(grid, p, 2, rule="other")


def test_polish_centres_and_merge():
    x, last = sl.polish_centres(np.array([-0.9 + 0.05j, 0.3 + 0.2j]), 2, 2)       # z_2 = c^2 + c
    assert np.allclose(x, [-1.0, 0.0], atol=1e-12) and (last < 1e-12).all()
    # a start far from any zero is abandoned when it drifts
    x, last = sl.polish_centres(np.array([5.0 + 5.0j]), 2, 2, max_step=0.01, max_drift=0.05)
    assert np.isinf(last[0])
    merged = sl.merge_points(np.array([1.0, 1.0 + 1e-9, 2.0j, 1.0 - 1e-9j]), 1e-7)
    assert len(merged) == 2


# -------------------------------------------------- session E2: continuation along a path

def test_lift_init_rules():
    g = 0.2 + 2.5j
    c = cmath.exp(g)
    w = sl.lift_init(g, 2.5, 6)
    wp = sl.lift_init(g, 2.5, 6, rule="principal")
    for arr in (w, wp):
        for n in range(5):
            assert abs(cmath.exp(arr[n + 1]) - (cmath.exp(2.5 * arr[n]) + c)) < 1e-9 * abs(cmath.exp(arr[n + 1]))
    z = sl.principal_orbit_np(np.array([c]), 2.5, 6)[:, 0]
    assert np.allclose(wp, np.log(z), atol=1e-10)
    assert np.all(np.abs(wp.imag) <= math.pi)
    with pytest.raises(ValueError):
        sl.lift_init(0.2 + 4.0j, 2.5, 4, rule="principal")
    with pytest.raises(ValueError):
        sl.lift_init(g, 2.5, 4, rule="other")


def test_circle_path():
    path = sl.circle_path(1 + 1j, 0.5, 9)
    assert path.shape == (9,) and path[0] == path[-1] == 1.5 + 1j
    assert np.allclose(np.abs(path - (1 + 1j)), 0.5)
    half = sl.circle_path(0j, 2.0, 5, turns=0.5, start=math.pi / 2)
    assert abs(half[0] - 2j) < 1e-12 and abs(half[-1] + 2j) < 1e-12


def _recurrence_residual(w, gammas, p):
    """Largest relative error of exp(w_{n+1}) = exp(p w_n) + c, in the log domain."""
    worst = 0.0
    for k in range(len(gammas)):
        for n in range(w.shape[1] - 1):
            u = p * w[k, n]
            if (gammas[k] - u).real < -30 or w[k, n + 1].real > 600:
                continue
            lhs = cmath.exp(w[k, n + 1] - u)                  # (z^p + c) / z^p
            rhs = 1.0 + cmath.exp(gammas[k] - u)
            worst = max(worst, abs(lhs - rhs) / abs(rhs))
    return worst


@pytest.mark.parametrize("p", [2.5, sl.PHI, 2 + 0.3j])
def test_continuation_keeps_the_recurrence_and_is_continuous(p):
    gammas = np.linspace(2.0 + 0.4j, -0.3 + 1.7j, 60)
    w, info = sl.continue_along_path(gammas, p, 7)
    assert info["ok"].all()
    assert w.shape == (60, 7) and info["dw"].shape == (60, 7) and info["itin"].shape == (60, 6)
    assert np.allclose(w[:, 0], gammas)
    assert _recurrence_residual(w, gammas, p) < 1e-9
    # L_n = w_{n+1} - p w_n moves by less than 2 tol between accepted steps, so between samples
    # it cannot jump by a multiple of 2 pi unnoticed: compare with a 20 times finer sampling
    fine = np.linspace(2.0 + 0.4j, -0.3 + 1.7j, 60 * 20 - 19)
    wf, info_f = sl.continue_along_path(fine, p, 7)
    assert info_f["ok"].all()
    assert np.allclose(wf[::20], w, rtol=1e-9, atol=1e-9)


def test_continuation_from_far_out_is_the_z_anchored_lift():
    # for large Re gamma every X_n is small and the z-anchored lift is the continuation
    gammas = 3.0 + 1j * np.linspace(-3.0, 3.0, 40)
    w, info = sl.continue_along_path(gammas, 2.5, 8)
    assert info["ok"].all() and (info["itin"] == 0).all()
    for k in (0, 17, 39):
        assert np.allclose(w[k], sl.lift_init(gammas[k], 2.5, 8), rtol=1e-12)


def test_monodromy_around_the_level_two_centre():
    p = 2.5
    centre = 2j * math.pi / 3                          # zero of z_2 = e^(p gamma) + e^gamma
    path = sl.circle_path(centre, 0.05, 181)
    w, info = sl.continue_along_path(path, p, 6)
    assert info["ok"].all()
    d = w[-1] - w[0]
    assert abs(d[0]) < 1e-12                           # w_1 = gamma
    assert abs(d[1] - 2j * math.pi) < 1e-9             # z_2 has a simple zero inside
    predicted = (cmath.exp(2j * math.pi * p) - 1.0) * cmath.exp(p * w[0, 1])
    measured = cmath.exp(w[-1, 2]) - cmath.exp(w[0, 2])
    assert abs(measured - predicted) < 1e-11
    assert abs(measured) > 1e-3                        # z_3 does not come back
    # a second turn undoes it: e^(2 pi i p * 2) = 1 for p = 5/2
    w2, info2 = sl.continue_along_path(path, p, 6, w0=w[-1])
    assert info2["ok"].all()
    d2 = w2[-1] - w[0]
    assert abs(d2[1] - 4j * math.pi) < 1e-9
    assert np.abs(np.exp(d2[2:]) - 1.0).max() < 1e-9
    # two turns in one call give the same end state as the chained calls
    w3, _ = sl.continue_along_path(sl.circle_path(centre, 0.05, 361, turns=2), p, 6)
    assert np.allclose(w3[-1], w2[-1], rtol=1e-10, atol=1e-10)


def test_monodromy_is_trivial_without_a_centre_and_for_integer_p():
    # no centre inside: everything returns
    path = sl.circle_path(1.5 + 0.5j, 0.3, 121)
    w, info = sl.continue_along_path(path, 2.5, 8)
    assert info["ok"].all()
    assert np.abs(w[-1] - w[0]).max() < 1e-9 * np.abs(w[0]).max()
    # integer p around the centre c = -1 of z_2 (gamma = i pi): w_2 winds once, every z_n returns
    path = sl.circle_path(1j * math.pi, 0.05, 181)
    w, info = sl.continue_along_path(path, 2, 6)
    assert info["ok"].all()
    d = w[-1] - w[0]
    assert abs(d[1] - 2j * math.pi) < 1e-9
    assert np.abs(np.exp(d) - 1.0).max() < 1e-9


def test_continuation_flags_a_path_through_a_centre():
    centre = 2j * math.pi / 3
    gammas = np.array([centre + 0.2, centre, centre - 0.2])
    w, info = sl.continue_along_path(gammas, 2.5, 4, max_halvings=20)
    assert info["ok"][0] and not info["ok"][-1]
    with pytest.raises(ValueError):
        sl.continue_along_path(gammas, 2.5, 4, w0=np.zeros(4, dtype=complex))
    with pytest.raises(ValueError):
        sl.continue_along_path(gammas, 2.5, 4, w0=np.zeros(3, dtype=complex))


@pytest.mark.parametrize("p", [2.5, sl.PHI])
def test_continuation_matches_mpmath_twin(p):
    import mpmath as mp

    # around a zero of z_2; the start angle keeps the samples off the cut of the pointwise rule
    # (the ray to the left of the centre), where the sheet number `itin` is a matter of rounding
    path = sl.circle_path(1j * math.pi / (p - 1), 0.08, 25, start=0.3)
    w, info = sl.continue_along_path(path, p, 6)
    wm, info_m = sl.continue_along_path_mp(path, p, 6, dps=30)
    assert info["ok"].all() and all(info_m["ok"])
    assert (info["itin"] == info_m["itin"]).all()
    for k in range(len(path)):
        for n in range(6):
            assert abs(complex(wm[k][n]) - w[k, n]) < 1e-9 * (1 + abs(w[k, n]))
    # the twin also takes mpmath input and a start state
    with mp.workdps(30):
        wm2, info2 = sl.continue_along_path_mp([mp.mpc(g) for g in path[:5]], mp.mpf(p), 6, w0=wm[0], dps=30)
    assert all(info2["ok"]) and abs(complex(wm2[4][5]) - w[4, 5]) < 1e-9 * (1 + abs(w[4, 5]))
