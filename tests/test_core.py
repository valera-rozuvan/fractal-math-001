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


# ------------------------------------------------- session E3: limb arithmetic

def _to_limbs(value, size):
    mag = np.zeros(size, dtype=np.int64)
    n = 0
    value = abs(int(value))
    while value:
        mag[n] = value & sl.LIMB_MASK
        value >>= sl.LIMB_BITS
        n += 1
    return mag, n


def _from_limbs(mag, n):
    return sum(int(mag[i]) << (sl.LIMB_BITS * i) for i in range(n))


def test_limb_helpers_match_python_integers():
    import random

    rnd = random.Random(5)
    for _ in range(300):
        k = rnd.getrandbits(rnd.choice([0, 1, 29, 30, 31, 59, 60, 61, 200, 400]))
        a = rnd.randrange(0, 2 ** 31)
        b = rnd.randrange(1, 2 ** 31)
        mag, n = _to_limbs(k, 20)
        n2 = sl._limbs_mul_small(mag, n, a)
        assert _from_limbs(mag, n2) == k * a and (n2 == 0 or mag[n2 - 1] != 0)
        n3, rem = sl._limbs_divmod_small(mag, n2, b)
        assert _from_limbs(mag, n3) == (k * a) // b and rem == (k * a) % b
        assert sl._limbs_to_float(mag, n3) == float((k * a) // b)
    # signed additions, including sign changes, zero and carries over a limb boundary
    for k in (0, 1, -1, 5, -5, 2 ** 30 - 1, -(2 ** 30 - 1), 2 ** 30, -(2 ** 30), 2 ** 60 - 1, -(2 ** 60), 2 ** 90 + 7):
        for m in (0, 1, -1, 6, -6, 2 ** 30 - 1, -(2 ** 30 - 1)):
            mag, n = _to_limbs(k, 6)
            n2, sign = sl._limbs_add_small(mag, n, 1 if k >= 0 else -1, m)
            assert sign * _from_limbs(mag, n2) == k + m, (k, m)
    # overflow is reported, not wrapped
    mag, n = _to_limbs(2 ** 60 - 1, 2)
    assert sl._limbs_mul_small(mag, n, 5) == -1
    mag, n = _to_limbs(2 ** 60 - 1, 2)
    assert sl._limbs_add_small(mag, n, 1, 1)[0] == -1


def test_limbs_mul_fixed_matches_python_integers():
    import random
    from fractions import Fraction

    rnd = random.Random(8)
    n_frac = 9
    for p in (Fraction(5, 2), Fraction(7, 3), "phi", "plastic", 1.75):
        big_p = sl._exact_real(p, sl.LIMB_BITS * n_frac)
        pc, n_pc = _to_limbs(big_p, n_frac + 1)
        assert n_pc <= n_frac + 1
        for _ in range(60):
            k = rnd.getrandbits(rnd.choice([1, 30, 61, 150]))
            mag, n = _to_limbs(k, 8)
            work = np.zeros(8 + n_frac + 3, dtype=np.int64)
            n2, frac = sl._limbs_mul_fixed(mag, n, pc, n_frac, work)
            prod = k * big_p
            assert _from_limbs(mag, n2) == prod >> (sl.LIMB_BITS * n_frac)
            exact = Fraction(prod & ((1 << (sl.LIMB_BITS * n_frac)) - 1), 1 << (sl.LIMB_BITS * n_frac))
            assert abs(frac - float(exact)) < 1e-15
    mag, n = _to_limbs(2 ** 60 - 1, 2)                              # times 1.75 needs a third limb
    assert sl._limbs_mul_fixed(mag, n, pc, n_frac, np.zeros(20, dtype=np.int64))[0] == -1


def test_exact_real():
    from fractions import Fraction

    import mpmath as mp

    assert sl._exact_real(Fraction(7, 3), 10) == (7 * 1024) // 3
    assert sl._exact_real(2.5, 4) == 40 and sl._exact_real(3, 2) == 12
    bits = 400
    one = 1 << bits
    phi = sl._exact_real("phi", bits)
    assert abs(phi * phi - phi * one - one * one) < 4 * one               # x^2 = x + 1 to 2^-398
    pl = sl._exact_real("plastic", bits)
    assert abs(pl ** 3 - pl * one * one - one ** 3) < 8 * one * one       # x^3 = x + 1
    assert abs(phi / one - sl.PHI) < 1e-15 and abs(pl / one - sl.PLASTIC) < 1e-15
    with mp.workprec(300):
        assert sl._exact_real(lambda: mp.sqrt(2), 100) == int(mp.floor(mp.ldexp(mp.sqrt(2), 100)))
    with pytest.raises(ValueError):
        sl._exact_real("silver", 10)


# ------------------------------------------------- session E3: the lifted kernels

def _sheet_sample(n, seed, lo=-1.5, hi=0.3, sheets=(-1.0, 3.0)):
    rng = np.random.default_rng(seed)
    return (rng.uniform(lo, hi, n) + 1j * math.pi * rng.uniform(sheets[0], sheets[1], n))[None, :]


@pytest.mark.parametrize("p", [2.5, sl.PHI, 2 + 0.3j, 3])
def test_lifted_escape_float_matches_the_scalar_reference(p):
    g = _sheet_sample(200, 21, lo=-1.0, hi=1.0)
    depth = 18
    res = sl.lifted_escape(g, p, depth)
    escaped = 0
    for i in range(g.shape[1]):
        ws, n, mu = sl.lift_orbit_py(g[0, i], p, depth)
        assert res["n"][0, i] == n
        if n:
            escaped += 1
            assert abs(res["mu"][0, i] - mu) < 1e-9
            assert abs(res["b"][0, i] - ws[-1] / complex(p) ** (n - 1)) < 1e-9 * abs(ws[-1])
        else:
            assert math.isnan(res["mu"][0, i])
            assert abs(res["rho"][0, i] - ws[-1].real) < 1e-6
    assert escaped > 40 and (res["nu"] == 0).all()


def test_lifted_escape_shapes_and_arguments():
    from fractions import Fraction

    g1 = np.array([0.5 + 0.3j, -np.inf, 1.0 + 2.0j])                     # 1-D, with c = 0
    for backend in ("float", "exact", "fixed"):
        res = sl.lifted_escape(g1, 2.5, 30, backend=backend)
        assert res["mu"].shape == (3,) and res["n"].dtype == np.int32
        assert res["n"][1] == 0 and math.isnan(res["mu"][1]) and res["nu"][1] == 0   # interior by definition
        assert res["n"][0] > 0 and res["n"][2] > 0
    slim = sl.lifted_escape(g1.reshape(1, 3), 2.5, 30, full=False, n_codes=5)
    assert slim["b"] is None and slim["rho"] is None and slim["t"] is None
    assert slim["codes"].shape == (5, 1, 3) and slim["codes"].dtype == np.int8
    assert "codes" not in sl.lifted_escape(g1, 2.5, 30)
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 2.5, 30, anchor="x")
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 2.5, 30, backend="quad")
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 2.5, 30, anchor="c", backend="exact")
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 7 / 3, 30, backend="exact")                 # 7/3 is not a small binary fraction
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 2.5, 30, backend="exact", exact_p=Fraction(7, 3))
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, 2.5, 30, backend="fixed", exact_p="phi")
    with pytest.raises(ValueError):
        sl.lifted_escape(g1, -2.5, 30, backend="exact")
    assert sl.lifted_escape(g1, 7 / 3, 30, backend="exact", exact_p=Fraction(7, 3))["n"][0] > 0


def _mp_final(gamma, p, depth, dps=80):
    import mpmath as mp

    ws = sl.lift_orbit_mp(gamma, p, depth, dps=dps)
    with mp.workdps(dps):
        n = len(ws) if ws[-1].real > sl.ESCAPE_RHO else 0
        t = ws[-1].imag / (2 * mp.pi)
        t = t - mp.ceil(t - mp.mpf(1) / 2)
        return n, float(ws[-1].real), float(t)


@pytest.mark.parametrize("case", ["5/2 exact", "5/2 fixed", "7/3 exact", "7/3 fixed", "phi fixed", "2+0.3i exact"])
def test_exact_backends_match_mpmath_beyond_the_float64_horizon(case):
    from fractions import Fraction

    import mpmath as mp

    name, backend = case.split()
    depth = 70
    with mp.workdps(80):
        p, pm, exact_p = {"5/2": (2.5, mp.mpf(5) / 2, None), "7/3": (7 / 3, mp.mpf(7) / 3, Fraction(7, 3)),
                          "phi": (sl.PHI, "phi", "phi"), "2+0.3i": (2 + 0.3j, mp.mpc(2, mp.mpf(3) / 10), None)}[name]
    if name == "phi":
        depth = 110
    g = _sheet_sample(40, 33)
    res = sl.lifted_escape(g, p, depth, backend=backend, exact_p=exact_p)
    assert (res["nu"] == 0).all()
    bounded = 0
    for i in range(g.shape[1]):
        n, rho, t = _mp_final(g[0, i], pm, depth)
        assert res["n"][0, i] == n
        if n == 0:
            bounded += 1
            dt = abs(t - res["t"][0, i])
            assert abs(rho - res["rho"][0, i]) < 1e-7 and min(dt, 1.0 - dt) < 1e-7
    assert bounded >= 8                                # orbits that really ran to the full depth


def test_float_backend_loses_the_phase_and_says_so():
    # winding-escaped, radially bounded points: |c| small, 120 deg < |arg c| < 180 deg
    th = np.radians(np.linspace(125.0, 175.0, 40))
    g = (math.log(0.2) + 1j * th)[None, :]
    ex = sl.lifted_escape(g, 2.5, 120, backend="exact")
    fl = sl.lifted_escape(g, 2.5, 120)
    # outside the band from the first level on (|Im gamma| > 120 deg), and never escaping radially
    assert (ex["n"] == 0).all() and (ex["nw"] == 1).all() and (ex["nu"] == 0).all()
    assert (fl["nu"] > 0).all()
    # the flag comes about 28 / ln p levels after the orbit left the band, before the measured horizon (33)
    assert np.all(np.abs(fl["nu"] - (1 + 28.0 / math.log(2.5))) <= 3)
    # before the flag the float kernel is right, after it it is not
    short = sl.lifted_escape(g, 2.5, 25)
    ex_short = sl.lifted_escape(g, 2.5, 25, backend="exact")
    assert (short["nu"] == 0).all() and np.allclose(short["rho"], ex_short["rho"], atol=1e-6)
    assert np.abs(fl["rho"] - ex["rho"]).max() > 1e-3 or (fl["n"] > 0).any()
    # inside the band there is no horizon at all
    g_in = (math.log(0.2) + 1j * np.radians(np.linspace(-110.0, 110.0, 30)))[None, :]
    deep = sl.lifted_escape(g_in, 2.5, 2000)
    assert (deep["nu"] == 0).all() and (deep["nw"] == 0).all() and (deep["n"] == 0).all()


@pytest.mark.parametrize("p", [2, 3])
def test_lift_is_classic_for_integer_p(p):
    """Claim C2 with the compiled kernels, far beyond the float64 horizon."""
    c, _ = sl.grid_c(0j, 4.0, 120)
    g = np.log(c)
    n0 = sl.principal_escape(c, p, 200)[1]
    for backend in ("exact", "fixed"):
        ex = sl.lifted_escape(g, p, 200, backend=backend)
        assert (ex["n"] == n0).all() and (ex["nu"] == 0).all()
        for k in (-2, 1, 4):                                       # the sheet of gamma does not matter
            assert (sl.lifted_escape(g + 2j * math.pi * k, p, 200, backend=backend)["n"] == n0).all()
    fl = sl.lifted_escape(g, p, 200)
    wrong = fl["n"] != n0
    assert wrong.any()                                             # float64 does go wrong at this depth ...
    assert (fl["nu"][wrong] > 0).all()                             # ... and every wrong pixel is flagged
    safe = sl.lift_safe_depth(p)
    assert (sl.lifted_escape(g, p, safe)["n"] == sl.principal_escape(c, p, safe)[1]).all()


def test_c_anchored_lift_is_a_function_of_lambda():
    rng = np.random.default_rng(2)
    g = (rng.uniform(-1.5, 1.0, 400) + 1j * rng.uniform(-math.pi, 5 * math.pi, 400))[None, :]
    for p in (2.5, sl.PHI):
        a = sl.lifted_escape(g, p, 60, anchor="c")
        b = sl.lifted_escape(g + 2j * math.pi / (p - 1), p, 60, anchor="c")
        assert (a["n"] == b["n"]).all() and (a["nw"] == 0).all() and (a["nu"] == 0).all()
        esc = a["n"] > 0
        assert esc.sum() > 100 and np.allclose(a["mu"][esc], b["mu"][esc], atol=1e-6)
        # the same escape index from zeta -> lambda zeta^p + 1 with the principal power, zeta = z / c
        lam = np.exp((p - 1) * g[0])
        for i in range(0, g.shape[1], 7):
            zeta, n_direct = 1.0 + 0j, 0
            for n in range(1, 61):
                if g[0, i].real + math.log(abs(zeta)) > sl.ESCAPE_RHO:
                    n_direct = n
                    break
                zeta = lam[i] * cmath.exp(p * cmath.log(zeta)) + 1.0
            assert n_direct == a["n"][0, i]


def test_lift_side_codes_mark_the_jumps_of_the_pointwise_rule():
    p, levels = 2.5, 8
    theta = -math.pi + 2 * math.pi * (np.arange(20000) + 0.5) / 20000
    path = math.log(1.2) + 1j * theta
    codes = sl.lift_side_codes(path[None, :], p, levels)
    assert codes.shape == (levels, 1, 20000) and (codes[0] == 0).all()
    lvl = sl.first_crossing_level(codes)[0][0]
    w, _ = sl.lift_orbit_np(path, p, levels)
    with np.errstate(all="ignore"):
        jump = np.abs(np.diff((w[1:] - p * w[:-1]).imag, axis=1)) > math.pi
    k = np.nonzero(jump.any(axis=0))[0]
    assert k.size == 28                                            # the count of entry E2 on |c| = 1.2
    assert np.array_equal(np.nonzero(lvl > 0)[0], k)
    assert np.array_equal(lvl[k], jump[:, k].argmax(axis=0) + 2)
    # the exact backend gives the same codes inside the float64 horizon
    assert np.array_equal(codes, sl.lift_side_codes(path[None, :], p, levels, backend="exact"))
    # no seam at any level outside |c| = 2^(1 / (p - 1))
    far = math.log(2.0 ** (1.0 / (p - 1)) * 1.001) + 1j * theta[::10]
    assert (sl.lift_side_codes(far[None, :], p, 60, backend="exact") == 0).all()


def test_lift_classify_band_and_safe_depth():
    res = {"n": np.array([0, 5, 0, 7, 0]), "nw": np.array([0, 2, 3, 0, 4]), "nu": np.array([0, 0, 0, 9, 6])}
    assert sl.lift_classify(res).tolist() == [0, 1, 2, 3, 3]
    assert abs(sl.band_half_width(2.5) - 2 * math.pi / 3) < 1e-15
    assert abs(sl.band_half_width(sl.PHI) - math.pi * sl.PHI) < 1e-12
    assert sl.band_half_width(1.0) == float("inf") and sl.band_half_width(0.5 + 2j) == float("inf")
    # below the first false escapes seen in session S0 (n = 59 for p = 2, n = 38 for p = 3)
    assert sl.lift_safe_depth(2) == 37 and sl.lift_safe_depth(3) == 24
    assert sl.lift_safe_depth(2.5) == 28 and sl.lift_safe_depth(sl.PHI) == 53
    assert sl.lift_safe_depth(2, theta1=40 * math.pi) < sl.lift_safe_depth(2)
    assert sl.lift_safe_depth(0.9) == 10 ** 9
    # the trapped band at small |c|: |arg c| < 120 deg for p = 2.5, exactly
    th = np.radians(np.array([-179.0, -121.0, -119.0, 0.0, 119.0, 121.0, 179.0]))
    cls = sl.lift_classify(sl.lifted_escape((math.log(0.1) + 1j * th)[None, :], 2.5, 300, backend="exact"))[0]
    assert cls.tolist() == [2, 2, 0, 0, 0, 2, 2]


def test_lift_orbit_mp():
    import mpmath as mp

    g = 0.3 + 2.0j
    ws = sl.lift_orbit_mp(g, 2.5, 12, dps=40)
    ref, n, _ = sl.lift_orbit_py(g, 2.5, 12)
    assert len(ws) == len(ref) == n                                # both stop at the escaping term
    for a, b in zip(ws, ref):
        assert abs(complex(a) - b) < 1e-9 * (1 + abs(b))
    assert len(sl.lift_orbit_mp(g, 2.5, 12, dps=40, stop_at_escape=False)) == 12
    inside = sl.lift_orbit_mp(-2.0 + 0.5j, "phi", 30, dps=40)
    assert len(inside) == 30 and isinstance(inside[-1], mp.mpc)
    assert abs(complex(inside[-1]) - sl.lift_orbit_py(-2.0 + 0.5j, sl.PHI, 30)[0][-1]) < 1e-9


def test_phase_rgb_and_show_as_jpeg(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    rgb = sl.phase_rgb(np.array([[0.0, 1.0], [np.nan, -3.0]]), np.array([[0.0, 2 * math.pi + 1.0], [1.0, np.inf]]))
    assert rgb.shape == (2, 2, 3) and rgb.min() >= 0.0 and rgb.max() <= 1.0
    assert np.allclose(rgb[1, 0], 0.5) and np.allclose(rgb[1, 1], 0.5)          # non-finite input is grey
    same = sl.phase_rgb(np.zeros(3), np.array([1.0, 1.0 + 2 * math.pi, 1.0 - 4 * math.pi]))
    assert np.allclose(same, same[0])                                           # the hue is the angle mod 2 pi
    assert not np.allclose(sl.phase_rgb(np.zeros(1), np.array([2.0])), same[0])
    monkeypatch.setattr(sl, "FIG", tmp_path / "fig")
    fig, ax = plt.subplots()
    ax.imshow(rgb)
    path = sl.show_as_jpeg(fig, "portrait")
    assert path == tmp_path / "fig" / "portrait.png" and path.stat().st_size > 500
    assert plt.get_fignums() == []


# ------------------------------------------------- session E4: neighbour continuation

E4_WINDOW = ((-0.75, 0.55), (1.35, 3.05))            # the seam-tree window of plan section 7.1
E4_CENTRE = 2j * math.pi / 3                          # zero of z_2 for p = 2.5


def _valid_tree(shape, order, parent):
    ny, nx = shape
    order = np.asarray(order)
    parent = np.asarray(parent)
    assert np.array_equal(np.sort(order), np.arange(ny * nx))
    pos = np.empty(ny * nx, dtype=np.int64)
    pos[order] = np.arange(ny * nx)
    child = np.nonzero(parent >= 0)[0]
    assert (pos[parent[child]] < pos[child]).all()
    step = np.abs(child // nx - parent[child] // nx) + np.abs(child % nx - parent[child] % nx)
    assert (step == 1).all()


def test_tree_builders():
    shape = (7, 9)
    for towards, seeds in (("left", 7), ("right", 7), ("up", 9), ("down", 9)):
        order, parent = sl.tree_sweep(shape, towards)
        _valid_tree(shape, order, parent)
        assert (parent < 0).sum() == seeds
    order, parent = sl.tree_sweep(shape, "left")
    assert parent[0] == 1 and parent[8] == -1 and order[0] == 8
    with pytest.raises(ValueError):
        sl.tree_sweep(shape, "sideways")
    order, parent = sl.tree_bfs(shape, [31])
    _valid_tree(shape, order, parent)
    assert order[0] == 31 and (parent < 0).sum() == 1
    # the flood takes the pixels in the order of the key: with key = column it goes column by column
    key = np.tile(np.arange(9.0), (7, 1))
    order, parent = sl.tree_priority(key, np.arange(7) * 9)
    _valid_tree(shape, order, parent)
    assert (np.diff(order % 9) >= 0).all() and (parent < 0).sum() == 7
    assert (parent[parent >= 0] % 9 == np.nonzero(parent >= 0)[0] % 9 - 1).all()      # parent: the neighbour with the smallest key
    key[3, 4] = np.nan                                 # NaN counts as the largest key
    order, parent = sl.tree_priority(key, [0])
    _valid_tree(shape, order, parent)
    assert order[-1] == 3 * 9 + 4
    for bad in ([], [-1], [63]):
        with pytest.raises(ValueError):
            sl.tree_bfs(shape, bad)
        with pytest.raises(ValueError):
            sl.tree_priority(key, bad)


def test_tree_inherit_and_tree_edges():
    shape = (4, 5)
    order, parent = sl.tree_sweep(shape, "left")
    flag = np.zeros(shape, dtype=bool)
    flag[1, 3] = True
    out = sl.tree_inherit(order, parent, flag)
    expect = np.zeros(shape, dtype=bool)
    expect[1, :4] = True                               # the pixel and everything to its left in the row
    assert np.array_equal(out, expect)
    tree_h, tree_v = sl.tree_edges(shape, parent)
    assert tree_h.all() and not tree_v.any() and tree_h.shape == (4, 4) and tree_v.shape == (3, 5)
    order, parent = sl.tree_bfs(shape, [7])
    tree_h, tree_v = sl.tree_edges(shape, parent)
    assert tree_h.sum() + tree_v.sum() == 19           # a spanning tree of 20 pixels


def test_branch_escape_with_a_zero_itinerary_is_the_exact_lift():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60)
    zero = np.zeros(g.shape + (11,), dtype=np.int8)
    cases = ((g, 2.5, "exact", None, 200), (g + 2j * math.pi, sl.PHI, "fixed", "phi", 120), (g, 2 + 0.3j, "exact", None, 80))
    for grid, p, backend, exact_p, depth in cases:
        a = sl.lifted_escape(grid, p, depth, backend=backend, exact_p=exact_p)
        b = sl.branch_escape(grid, p, zero, depth, backend=backend, exact_p=exact_p)
        for key in ("mu", "n", "nw", "nu", "rho", "t", "b"):
            assert np.array_equal(a[key], b[key], equal_nan=True), key
    slim = sl.branch_escape(g, 2.5, zero, 50, full=False)
    assert slim["b"] is None and slim["mu"].shape == g.shape
    with pytest.raises(ValueError):
        sl.branch_escape(g, 2.5, zero[:5], 50)
    with pytest.raises(ValueError):
        sl.branch_escape(g, 2.5, zero, 50, backend="float")
    with pytest.raises(ValueError):
        sl.branch_escape(g, 7 / 3, zero, 50)             # 7 / 3 as a float is not a small fraction


def test_branch_escape_follows_the_itinerary():
    # one sheet added to L_1 at one pixel: w_2 moves by 2 pi i, so z_3 = z_2^p + c changes sign in z_2^p (p = 5/2)
    g = np.array([[0.1 + 2.0j, 0.1 + 2.0j]])
    itin = np.zeros((1, 2, 4), dtype=np.int8)
    itin[0, 1, 0] = 1
    res = sl.branch_escape(g, 2.5, itin, 3)
    w = sl.lift_init(g[0, 0], 2.5, 3)
    z2 = cmath.exp(w[1])
    assert abs(res["rho"][0, 0] - math.log(abs(cmath.exp(2.5 * w[1]) + cmath.exp(g[0, 0])))) < 1e-12
    assert abs(res["rho"][0, 1] - math.log(abs(-cmath.exp(2.5 * w[1]) + cmath.exp(g[0, 0])))) < 1e-12
    ws, dws, ell, n_ok = sl.branch_state(g[0, 1], 2.5, itin[0, 1])
    assert n_ok == 4 and abs(ws[1] - (w[1] + 2j * math.pi)) < 1e-12 and abs(cmath.exp(ws[1]) - z2) < 1e-12
    assert abs(ws[2].real - res["rho"][0, 1]) < 1e-12 and abs(ell[0] - (ws[1] - 2.5 * ws[0])) < 1e-12


def test_row_march_is_continue_along_path():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 48)
    order, parent = sl.tree_sweep(g.shape, "left")
    m = sl.march_branch(g, 2.5, 10, order, parent, budget=10 ** 6)
    assert m["itin"].shape == g.shape + (9,) and m["itin"].dtype == np.int8
    assert (m["status"][:, -1] == sl.MARCH_SEED).all() and (m["status"][:, :-1] == sl.MARCH_OK).all()
    assert (m["n_trust"] == 9).all() and np.array_equal(m["gamma"], g)
    assert (m["itin"] != 0).any()                      # the rows cross seams of the lift
    for j in range(g.shape[0]):
        w, info = sl.continue_along_path(g[j, ::-1], 2.5, 10)
        assert info["ok"].all()
        assert np.array_equal(info["itin"][::-1], m["itin"][j])
        assert np.array_equal(info["substeps"][::-1], m["substeps"][j])
    assert m["evals"][:, :-1].min() >= 2 and (m["evals"][:, -1] == 1).all()


def test_row_march_matches_the_mpmath_twin():
    g, _ = sl.grid_gamma((-0.2, 0.4), (2.3, 2.6), 30)
    order, parent = sl.tree_sweep(g.shape, "left")
    m = sl.march_branch(g, 2.5, 8, order, parent, budget=10 ** 6)
    rows = [j for j in range(g.shape[0]) if (m["itin"][j] != 0).any()][:2]
    assert rows                                        # a row that leaves the pointwise lift
    for j in rows:
        wm, info = sl.continue_along_path_mp(g[j, ::-1], 2.5, 8, dps=30)
        assert all(info["ok"])
        assert np.array_equal(info["itin"][::-1], m["itin"][j])


def test_march_arguments_and_rules():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 40)
    order, parent = sl.tree_sweep(g.shape, "left")
    full = sl.march_branch(g, 2.5, 16, order, parent, budget=10 ** 6)
    assert (full["status"] != sl.MARCH_UNRESOLVED).all()
    hyb = sl.march_branch(g, 2.5, 16, order, parent, rule="hybrid", budget=1)
    reset = hyb["status"] == sl.MARCH_RESET
    assert reset.any() and (hyb["status"] != sl.MARCH_UNRESOLVED).all()
    assert not hyb["itin"][reset].any()                # a reset pixel carries the pointwise lift
    one = sl.march_branch(g, 2.5, 16, order, parent, budget=0)
    assert (one["substeps"][:, :-1] == 1).all() and (one["status"] == sl.MARCH_UNRESOLVED).any()
    ok = (one["status"] == sl.MARCH_OK) & ~sl.tree_inherit(order, parent, one["status"] == sl.MARCH_UNRESOLVED)
    assert np.array_equal(one["itin"][ok], full["itin"][ok])      # a resolved single step is the continuation
    for rule in ("naive", "naive_w"):
        nv = sl.march_branch(g, 2.5, 16, order, parent, rule=rule)
        assert (nv["status"][:, :-1] == sl.MARCH_OK).all() and (nv["evals"][:, :-1] == 2).all()
    # with the bailout of the naive rule at |z| = 2 the parent's data end sooner: more sheets fall back to the lift
    far = g.real > 0.5                                 # out there the continuation is the lift anyway
    nv2 = sl.march_branch(g, 2.5, 16, order, parent, rule="naive", known_rho=math.log(2.0))
    assert not nv2["itin"][far].any() and not full["itin"][far].any()
    with pytest.raises(ValueError):
        sl.march_branch(g, 2.5, 16, order, parent, rule="other")
    with pytest.raises(ValueError):
        sl.march_branch(g, 2.5, 1, order, parent)
    with pytest.raises(ValueError):
        sl.march_branch(g[0], 2.5, 16, order, parent)
    with pytest.raises(ValueError):
        sl.march_branch(g, 2.5, 16, order, parent[:-1])


def test_march_cuts_the_itinerary_at_the_float64_horizon():
    # a winding orbit (Im gamma above the band, small |c|): the angle grows like p^n and the phase is lost
    g = np.array([[-1.2 + 2.6j, -1.2 + 2.6j + 1e-3]])
    order, parent = sl.tree_sweep(g.shape, "right")
    m = sl.march_branch(g, 2.5, 60, order, parent)
    assert 20 <= m["n_trust"].min() <= 30 and m["n_trust"].max() < 59
    assert not m["itin"][0, 1, m["n_trust"][0, 1]:].any()
    tight = sl.march_branch(g, 2.5, 60, order, parent, theta_safe=math.exp(10.0))
    assert tight["n_trust"].max() < m["n_trust"].min()
    w, dw, ell, n_ok = sl.branch_state(g[0, 0], 2.5, np.zeros(59, dtype=np.int8))
    assert n_ok == m["n_trust"][0, 0]


def test_a_sweep_leaves_one_slit_behind_the_level_two_centre():
    # levels 1 and 2 only: the one centre in the window is the zero of z_2 at 2 pi i / 3, on a pixel corner
    g, _ = sl.grid_gamma((-0.1, 0.1), (E4_CENTRE.imag - 0.1, E4_CENTRE.imag + 0.1), 40)
    left_of_centre = g[0].real < 0
    below = int((g[:, 0].imag < E4_CENTRE.imag).sum()) - 1          # the row just below the centre
    for towards in ("left", "up"):
        order, parent = sl.tree_sweep(g.shape, towards)
        m = sl.march_branch(g, 2.5, 2, order, parent, budget=10 ** 6)
        se = sl.branch_seam_levels(m["gamma"], 2.5, m["itin"], m["n_trust"], budget=10 ** 6)
        assert se["lvl_h"].shape == (40, 39) and se["lvl_v"].shape == (39, 40)
        assert (se["lvl_h"] >= 0).all() and (se["lvl_v"] >= 0).all()
        if towards == "left":                           # rays from the right: the slit runs left from the centre
            assert not se["lvl_h"].any()
            jj, ii = np.nonzero(se["lvl_v"])
            assert set(jj.tolist()) == {below} and (se["lvl_v"][jj, ii] == 2).all()
            assert np.array_equal(np.sort(ii), np.nonzero(left_of_centre)[0])
            assert not m["itin"].any()                  # along a row the lift has no seam: the branch is the lift
        else:                                           # from below: the slit runs up from the centre
            assert not se["lvl_v"].any()
            jj, ii = np.nonzero(se["lvl_h"])
            assert (g[jj, 0].imag > E4_CENTRE.imag).all() and len(set(ii.tolist())) == 1 and (se["lvl_h"][jj, ii] == 2).all()
            assert m["itin"].any()                      # the columns left of the centre cross the seam of the lift
    # with a third level z_3 jumps across the slit for p = 5/2, and for an integer exponent nothing does
    order, parent = sl.tree_sweep(g.shape, "up")
    m = sl.march_branch(g, 2.5, 3, order, parent, budget=10 ** 6)
    se = sl.branch_seam_levels(m["gamma"], 2.5, m["itin"], m["n_trust"], budget=10 ** 6)
    slit = se["lvl_h"] == 2
    assert slit.sum() >= 15 and (se["zl_h"][slit] == 3).all()
    g2, _ = sl.grid_gamma((-0.1, 0.1), (math.pi - 0.1, math.pi + 0.1), 40)      # p = 2: the zero of z_2 is c = -1
    m = sl.march_branch(g2, 2, 6, order, parent, budget=10 ** 6)
    se = sl.branch_seam_levels(m["gamma"], 2, m["itin"], m["n_trust"], budget=10 ** 6)
    assert (se["lvl_h"] == 2).sum() >= 15 and not se["zl_h"].any() and not se["zl_v"].any()
    with pytest.raises(ValueError):
        sl.branch_seam_levels(g2, 2, m["itin"][:, :5])


def test_seam_levels_report_unresolved_edges_and_sheets_of_gamma():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 40)
    zero = np.zeros(g.shape + (15,), dtype=np.int8)
    quick = sl.branch_seam_levels(g, 2.5, zero)        # budget 0: one step per edge
    slow = sl.branch_seam_levels(g, 2.5, zero, budget=10 ** 6)
    assert (quick["lvl_h"] < 0).any() and (slow["lvl_h"] >= 0).all() and (slow["lvl_v"] >= 0).all()
    known = quick["lvl_h"] >= 0
    assert np.array_equal(quick["lvl_h"][known], slow["lvl_h"][known])
    assert (slow["lvl_h"] > 0).any() and (slow["lvl_v"] > 0).any()     # the seams of the pointwise lift
    # two rows on different sheets of gamma: a seam of level 1; z differs from level 2 on unless p is an integer
    far = np.array([[1.0 + 0.5j, 1.1 + 0.5j], [1.0 + 0.5j + 2j * math.pi, 1.1 + 0.5j + 2j * math.pi]])
    for p, z_level in ((2.5, 2), (2, 0)):
        se = sl.branch_seam_levels(far, p, np.zeros((2, 2, 5), dtype=np.int8), budget=64)
        assert (se["lvl_v"] == 1).all() and (se["zl_v"] == z_level).all() and not se["lvl_h"].any()


@pytest.mark.parametrize("p", [2, 3])
def test_any_tree_gives_the_classic_picture_for_integer_p(p):
    c, _ = sl.grid_c(0j, 4.0, 60)
    gl = np.log(c)
    mu0, n0 = sl.principal_escape(c, p, 100)
    border = np.zeros(c.shape, dtype=bool)
    border[0, :] = border[-1, :] = border[:, 0] = border[:, -1] = True
    seeds = np.nonzero(border.ravel())[0]
    trees = [sl.tree_bfs(c.shape, [0]), sl.tree_sweep(c.shape, "left"), sl.tree_priority(np.where(n0 > 0, mu0, 1e6), seeds)]
    runs = [sl.march_branch(gl, p, 20, o, pa) for o, pa in trees]
    runs.append(sl.march_flood(gl, p, 20, seeds, key="count"))
    runs.append(sl.march_flood(gl, p, 20, [0], key="-de"))
    sheets = set()
    for m in runs:
        res = sl.branch_escape(m["gamma"], p, m["itin"], 100)
        assert np.array_equal(res["n"], n0)
        assert np.nanmax(np.abs(res["mu"] - mu0)) < 1e-2
        se = sl.branch_seam_levels(m["gamma"], p, m["itin"], m["n_trust"], budget=64)
        assert not se["zl_h"].any() and not se["zl_v"].any()         # seams of w, never of z
        sheets |= set(np.rint((m["gamma"].imag - gl.imag) / (2 * math.pi)).astype(int).ravel().tolist())
    assert len(sheets) > 1                             # some tree carried gamma around the origin


def test_march_flood():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 40)
    ny, nx = g.shape
    right = np.arange(ny) * nx + nx - 1
    m = sl.march_flood(g, 2.5, 16, right, key="count", budget=10 ** 6)
    _valid_tree(g.shape, m["order"], m["parent"])
    assert set(m["order"][:ny].tolist()) == set(right.tolist())      # the seeds are flooded first
    assert (m["status"].ravel()[right] == sl.MARCH_SEED).all()
    assert (np.delete(m["status"].ravel(), right) == sl.MARCH_OK).all()
    assert np.isfinite(m["key"]).all()
    # every tree edge of the flood is a resolved continuation: no seam on a tree edge
    se = sl.branch_seam_levels(m["gamma"], 2.5, m["itin"], m["n_trust"], budget=10 ** 6)
    tree_h, tree_v = sl.tree_edges(g.shape, m["parent"])
    assert not (se["lvl_h"][tree_h] != 0).any() and not (se["lvl_v"][tree_v] != 0).any()
    # the same tree through march_branch gives the same branch
    again = sl.march_branch(g, 2.5, 16, m["order"], m["parent"], budget=10 ** 6)
    assert np.array_equal(again["itin"], m["itin"])
    # the key of a pixel is the escape count of its own branch within the levels of the flood
    res = sl.branch_escape(m["gamma"], 2.5, m["itin"], 16)
    esc = res["n"] > 0
    assert np.allclose(m["key"][esc], res["mu"][esc], atol=1e-6) and (m["key"][~esc] == 1e9).all()
    inside = sl.march_flood(g, 2.5, 16, [0], key="-count")
    _valid_tree(g.shape, inside["order"], inside["parent"])
    assert inside["order"][0] == 0
    hole = g.copy()
    hole[5, 5] = complex(-np.inf, 0.0)                 # c = 0 is never reached
    part = sl.march_flood(hole, 2.5, 16, right, key="-de")
    assert part["order"].size == g.size - 1 and part["status"][5, 5] == sl.MARCH_CENTRE
    with pytest.raises(ValueError):
        sl.march_flood(g, 2.5, 16, right, key="other")
    with pytest.raises(ValueError):
        sl.march_flood(g, 2.5, 16, [])


def test_refine_branch_keeps_the_branch():
    lo, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 30, 40)
    hi, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60, 80)
    order, parent = sl.tree_sweep(lo.shape, "left")
    m = sl.march_branch(lo, 2.5, 12, order, parent, budget=10 ** 6)
    rf = sl.refine_branch(m["gamma"], m["itin"], hi, 2.5, n_trust_lo=m["n_trust"], budget=10 ** 6)
    assert rf["itin"].shape == hi.shape + (11,) and (rf["status"] == sl.MARCH_OK).all()
    # continuing a fine pixel back to its coarse pixel gives the coarse branch
    for j, i in ((7, 9), (40, 3), (63, 30), (20, 55)):
        w0, _, _, _ = sl.branch_state(rf["gamma"][j, i], 2.5, rf["itin"][j, i])
        w, info = sl.continue_along_path(np.array([hi[j, i], lo[j // 2, i // 2]]), 2.5, 12, w0=w0)
        wc, _, _, _ = sl.branch_state(lo[j // 2, i // 2], 2.5, m["itin"][j // 2, i // 2])
        assert info["ok"].all() and np.allclose(w[-1], wc, rtol=1e-9, atol=1e-9)
    # where the coarse branch is the lift and no seam is near, the refined one is the lift too
    far = hi.real > 0.5
    assert not rf["itin"][far].any()
    mu_lo = sl.branch_escape(m["gamma"], 2.5, m["itin"], 100)["mu"]
    mu_hi = sl.branch_escape(rf["gamma"], 2.5, rf["itin"], 100)["mu"]
    assert sl.cut_metric(mu_lo, mu_hi)["exterior_edges"] > 0
    with pytest.raises(ValueError):
        sl.refine_branch(m["gamma"], m["itin"], hi[:, :-1], 2.5)


def test_lift_difficulty():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 40)
    d = sl.lift_difficulty(g, 2.5, 10)
    w0, _ = sl.lift_orbit_np(g, 2.5, 10)
    h = 1e-6
    w1, _ = sl.lift_orbit_np(g + h, 2.5, 10)
    with np.errstate(all="ignore"):
        fd = np.abs(((w1[1:] - 2.5 * w1[:-1]) - (w0[1:] - 2.5 * w0[:-1])) / h)
    fd = np.where(np.isfinite(fd), fd, 0.0).max(axis=0)
    calm = d["d"] < 20
    assert calm.sum() > 1000 and np.allclose(d["d"][calm], fd[calm], rtol=1e-3, atol=1e-6)
    assert (d["level"][d["d"] > 0] >= 2).all() and d["level"].max() <= 10
    n = sl.lifted_escape(g, 2.5, 10)["n"]
    assert np.array_equal(np.isfinite(d["de"]), n > 0) and (d["de"][n > 0] > 0).all()
    # next to a centre the logarithm moves like 1 / distance
    near = sl.lift_difficulty(np.array([[E4_CENTRE + 1e-3, E4_CENTRE + 1e-5]]), 2.5, 3)["d"][0]
    assert 500 < near[0] < 5000 and 50 < near[1] / near[0] < 200
    hole = sl.lift_difficulty(np.array([[complex(-np.inf, 0.0)]]), 2.5, 5)
    assert np.isnan(hole["d"][0, 0]) and np.isnan(hole["de"][0, 0])
    with pytest.raises(ValueError):
        sl.lift_difficulty(g, 2.5, 10, itin=np.zeros(g.shape + (3,), dtype=np.int8))


def test_seams_in_use():
    seams = {"lvl_h": np.array([[3, 3, -1, 0]]), "zl_h": np.array([[4, 4, 0, 0]]),
             "lvl_v": np.zeros((0, 5), dtype=np.int32), "zl_v": np.zeros((0, 5), dtype=np.int32)}
    n = np.array([[3, 2, 5, 0, 7]])                    # escape index; 0 = never
    out = sl.seams_in_use(seams, n)
    # edge 0: level 3 is not below 3 or 2: dropped. edge 1: below 5: kept. edge 2: unresolved stays
    assert out["lvl_h"].tolist() == [[0, 3, -1, 0]] and out["zl_h"].tolist() == [[0, 4, 0, 0]]
    assert out["lvl_v"].shape == (0, 5)
    seams["lvl_h"][0, 3] = 40                          # next to a pixel that never escapes every level is in use
    assert sl.seams_in_use(seams, n)["lvl_h"][0, 3] == 40
    with pytest.raises(ValueError):
        sl.seams_in_use(seams, n[:, :4])
    # on a marched branch: the seams in use are a subset, and the slit behind a centre is partly out of use
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60)
    order, parent = sl.tree_sweep(g.shape, "left")
    m = sl.march_branch(g, 2.5, 20, order, parent, budget=10 ** 6)
    res = sl.branch_escape(m["gamma"], 2.5, m["itin"], 200)
    se = sl.branch_seam_levels(m["gamma"], 2.5, m["itin"], m["n_trust"], budget=10 ** 6)
    used = sl.seams_in_use(se, res["n"])
    assert 0 < (used["lvl_v"] > 0).sum() < (se["lvl_v"] > 0).sum()
    assert ((used["lvl_v"] > 0) <= (se["lvl_v"] > 0)).all()


# ------------------------------------------------------- perturbation (session E5)

E5_REF = 0.5 + 2.2j                                    # exterior reference used in entry E5


def test_ref_orbit_matches_the_other_references():
    g0, p = 0.3 + 0.7j, 2.5
    ref = sl.ref_orbit(g0, p, 12)
    w = sl.lift_init(g0, p, 12)
    assert ref["gamma"] == g0 and ref["p"] == p and ref["rule"] == "lift"
    assert np.abs(ref["w"] - w).max() < 1e-9 * np.abs(w).max()
    mpw = sl.lift_orbit_mp(g0, p, 12, stop_at_escape=False)
    assert abs(complex(mpw[7]) - ref["w"][7]) < 1e-10 * abs(ref["w"][7])
    c = cmath.exp(g0)
    fin = np.isfinite(ref["z"][1:]) & (np.abs(ref["z"][1:]) < 1e100)
    assert fin.sum() >= 4
    assert np.allclose(ref["zp"][:-1][fin], ref["z"][1:][fin] - c, rtol=1e-12, atol=1e-12)      # Z^p = Z' - C
    assert np.allclose(ref["ell"], ref["w"][1:] - p * ref["w"][:-1], rtol=1e-6, atol=1e-6)
    lev = 3
    assert abs(sl.wrap_pi(ref["thx"][lev] - (g0 - p * w[lev]).imag)) < 1e-9
    assert abs(sl.wrap_pi(ref["th"][lev] - w[lev].imag)) < 1e-9 and abs(ref["rho"][lev] - w[lev].real) < 1e-9
    assert ref["n_escape"] == 1 + int(np.argmax(ref["rho"] > sl.ESCAPE_RHO))
    # the principal rule keeps every angle in (-pi, pi] and moves gamma to the principal sheet
    pr = sl.ref_orbit(-0.6 + 2.7j + 2j * math.pi, p, 30, rule="principal")
    assert abs(pr["gamma"] - (-0.6 + 2.7j)) < 1e-12 and np.abs(pr["w"].imag).max() <= math.pi
    assert np.abs(pr["w"] - sl.lift_init(-0.6 + 2.7j, p, 30, rule="principal")).max() < 1e-6
    # a branch given by an itinerary
    itin = np.array([1, 0, -1, 0, 0], dtype=np.int8)
    br = sl.ref_orbit(g0, p, 6, itin=itin)
    ws, _, _, _ = sl.branch_state(g0, p, itin)
    assert np.abs(br["w"] - ws).max() < 1e-9 * np.abs(ws).max()
    # long after the escape the orbit is still returned (mpmath's complex log must not be asked for log(1 + 1e-(1e80)))
    far = sl.ref_orbit(E5_REF, p, 200)
    assert far["n_escape"] == 7 and np.isfinite(far["thx"]).all() and far["rho"][-1] > 1e70
    assert np.isinf(far["z"][-1].real) and abs(far["ell"][-1]) == 0.0
    phi = sl.ref_orbit(0.2 + 1.0j, sl.PHI, 40, exact_p="phi")
    assert np.isfinite(phi["thx"]).all()
    with pytest.raises(ValueError):
        sl.ref_orbit(g0, 2 + 0.3j, 5)
    with pytest.raises(ValueError):
        sl.ref_orbit(g0, p, 5, rule="nearest")
    with pytest.raises(ValueError):
        sl.ref_orbit(g0, p, 1)


def test_perturb_branch_segment_is_continue_along_path():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 14)
    seg = sl.perturb_branch(g, 2.5, 10, E5_REF, rule="segment", wrap_gamma=False, budget=10 ** 6)
    assert seg["itin"].shape == g.shape + (9,) and (seg["status"] == sl.MARCH_OK).all()
    assert (seg["itin"] != 0).any()                    # some segments cross seams of the lift
    for j in range(0, g.shape[0], 3):
        for i in range(g.shape[1]):
            w, info = sl.continue_along_path(np.array([E5_REF, g[j, i]]), 2.5, 10)
            assert info["ok"].all()
            assert np.array_equal(info["itin"][-1], seg["itin"][j, i])
            assert info["substeps"][-1] == seg["substeps"][j, i]
    # straight in c is another path: it arrives on some sheet of gamma and can pass a centre on the other side
    sc = sl.perturb_branch(g, 2.5, 10, E5_REF, rule="segment", path="c", budget=10 ** 6)
    assert (sc["status"] == sl.MARCH_OK).all()
    assert np.abs(np.exp(sc["gamma"]) - np.exp(g)).max() < 1e-12
    assert 0 < (sc["itin"] != seg["itin"]).any(axis=2).sum() < g.size
    # a short segment is the same on both paths, and equal to the two one-evaluation rules
    near, _ = sl.grid_gamma((0.49995, 0.50005), (2.19995, 2.20005), 6)
    a = sl.perturb_branch(near, 2.5, 10, E5_REF, rule="segment", wrap_gamma=False)
    for rule, kw in (("segment", {"path": "c"}), ("z", {}), ("log", {})):
        b = sl.perturb_branch(near, 2.5, 10, E5_REF, rule=rule, **kw)
        assert np.array_equal(a["itin"], b["itin"]), rule
    # a hundred times further out the log form still is, the z form is not: its angle has turned by more than pi
    wider, _ = sl.grid_gamma((0.49, 0.51), (2.19, 2.21), 6)
    a = sl.perturb_branch(wider, 2.5, 10, E5_REF, rule="segment", wrap_gamma=False)
    assert np.array_equal(a["itin"], sl.perturb_branch(wider, 2.5, 10, E5_REF, rule="log", wrap_gamma=False)["itin"])
    assert not np.array_equal(a["itin"], sl.perturb_branch(wider, 2.5, 10, E5_REF, rule="z", wrap_gamma=False)["itin"])


def test_perturb_branch_is_the_naive_march_on_a_star_tree():
    # every pixel continued from one reference pixel in one evaluation: march_branch calls these rules naive / naive_w
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 40)
    ny, nx = g.shape
    ref_idx = (ny // 2) * nx + nx - 2
    order = np.concatenate([[ref_idx], np.delete(np.arange(ny * nx), ref_idx)])
    parent = np.full(ny * nx, ref_idx, dtype=np.int64)
    parent[ref_idx] = -1
    gref = g.ravel()[ref_idx]
    for rule, march_rule in (("log", "naive"), ("z", "naive_w")):
        m = sl.march_branch(g, 2.5, 12, order, parent, rule=march_rule, known_rho=1e300)
        s = sl.perturb_branch(g, 2.5, 12, gref, rule=rule, wrap_gamma=False)
        assert np.array_equal(m["itin"], s["itin"]), rule
        assert (s["evals"] == 1).all() and (s["status"] == sl.MARCH_OK).all()
    z = sl.perturb_branch(g, 2.5, 12, gref, rule="z", wrap_gamma=False)
    lg = sl.perturb_branch(g, 2.5, 12, gref, rule="log", wrap_gamma=False)
    assert (z["itin"] != lg["itin"]).any()             # the two forms are two rules
    assert z["nfail"].ravel()[ref_idx] == 0 and z["ratio"].ravel()[ref_idx] < 1e-12
    assert (z["nfail"] > 0).mean() > 0.5               # far from the reference |delta| < |Z| fails
    # known = "escape": the reference's levels up to its escape, the pointwise lift after it
    k = sl.perturb_branch(g, 2.5, 12, gref, rule="z", wrap_gamma=False, known="escape")
    n_esc = int(np.argmax(sl.lift_init(gref, 2.5, 12).real > sl.ESCAPE_RHO))
    assert 0 < n_esc < 11
    assert np.array_equal(k["itin"][..., :n_esc], z["itin"][..., :n_esc]) and not k["itin"][..., n_esc:].any()
    assert np.array_equal(sl.perturb_branch(g, 2.5, 12, gref, rule="z", wrap_gamma=False, known=n_esc)["itin"], k["itin"])


def test_perturb_branch_anchors_tiles_and_arguments():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 30)
    # the log form from a real positive reference is the pointwise lift: L_ref is real
    lg = sl.perturb_branch(g, 2.5, 14, math.log(0.3), rule="log", wrap_gamma=False)
    assert not lg["itin"].any()
    # and from far out as well
    assert not sl.perturb_branch(g, 2.5, 14, 8.0 + 2.2j, rule="log", wrap_gamma=False)["itin"].any()
    # one reference per pixel, each on the lift: both forms give the lift back
    ids = np.arange(g.size).reshape(g.shape)
    for rule in ("z", "log"):
        t = sl.perturb_branch(g, 2.5, 14, g.ravel(), ref_id=ids, rule=rule, wrap_gamma=False)
        assert not t["itin"].any() and (t["nfail"] == 0).all()
    # two references: each half of the grid is what its own reference gives
    half = (np.arange(g.shape[1])[None, :] >= g.shape[1] // 2).astype(np.int64) * np.ones((g.shape[0], 1), dtype=np.int64)
    refs = np.array([-0.5 + 2.0j, 0.5 + 2.2j])
    two = sl.perturb_branch(g, 2.5, 14, refs, ref_id=half, rule="z", wrap_gamma=False)
    for r in (0, 1):
        one = sl.perturb_branch(g, 2.5, 14, refs[r], rule="z", wrap_gamma=False)
        assert np.array_equal(two["itin"][half == r], one["itin"][half == r])
    # wrap_gamma moves a pixel to the sheet nearest the reference's
    up = sl.perturb_branch(g + 2j * math.pi, 2.5, 14, E5_REF, rule="z")
    same = sl.perturb_branch(g, 2.5, 14, E5_REF, rule="z", wrap_gamma=False)
    assert np.abs(up["gamma"] - g).max() < 1e-12 and np.array_equal(up["itin"], same["itin"])
    # a reference orbit on another branch can be given
    wp = sl.lift_init(-0.6 + 2.7j, 2.5, 14, rule="principal")
    pr = sl.perturb_branch(g, 2.5, 14, -0.6 + 2.7j, w_ref=wp, rule="z", wrap_gamma=False)
    ws, _, _, _ = sl.branch_state(pr["gamma"][3, 4], 2.5, pr["itin"][3, 4])
    assert np.abs(ws.imag - wp.imag).max() <= math.pi + 1e-9
    for bad in ({"rule": "nearest"}, {"path": "z"}, {"known": "always"}, {"w_ref": wp[:5]}, {"ref_id": ids},
                {"w_ref": wp + 1.0}):
        with pytest.raises(ValueError):
            sl.perturb_branch(g, 2.5, 14, -0.6 + 2.7j, **bad)
    with pytest.raises(ValueError):
        sl.perturb_branch(g[0], 2.5, 14, E5_REF)
    with pytest.raises(ValueError):
        sl.perturb_branch(g, 2.5, 1, E5_REF)


def test_z_form_from_a_positive_reference_is_the_principal_rule():
    c, _ = sl.grid_c(0j, 4.0, 120)
    mu0, n0 = sl.principal_escape(c, 2.5, 60)
    for cref in (0.3, 0.05, 1.9):
        ref = sl.ref_orbit(math.log(cref), 2.5, 60)
        e = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="eps", rule="z")
        assert np.array_equal(e["n"], n0) and (e["nu"] == 0).all()
        both = n0 > 0
        assert np.abs(e["mu"][both] - mu0[both]).max() < 1e-3
    # the literal recursion needs a reference that does not escape before the pixel
    ref = sl.ref_orbit(math.log(0.3), 2.5, 60)
    d = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="delta")
    assert np.array_equal(d["n"], n0) and (d["status"] == sl.PERTURB_OK).all()
    assert d["zmin"].min() > 1e-6 and (d["nreb"] == 0).all()


def test_delta_form_data_end_digits_and_rebasing():
    c, _ = sl.grid_c(0j, 4.0, 120)
    mu0, n0 = sl.principal_escape(c, 2.5, 60)
    ref = sl.ref_orbit(math.log(1.9), 2.5, 60)         # escapes at level 6
    d = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="delta")
    ended = d["status"] == sl.PERTURB_REF_ENDED
    assert 0.05 < ended.mean() < 0.6 and (d["lreb"][ended] == ref["n_escape"]).all()
    wrong = ~ended & (d["n"] != n0)
    assert wrong.sum() > 100 and (d["zmin"][wrong] < 1e-6).mean() > 0.95      # false escapes: z = Z + delta is noise
    short = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="delta", ref_rho=math.log(10.0))
    assert (short["status"] == sl.PERTURB_REF_ENDED).all()
    longer = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="delta", ref_rho=None)
    assert (longer["status"] == sl.PERTURB_REF_ENDED).sum() < ended.sum()
    # rebasing takes the principal power: from a real positive reference nothing changes, and every pixel is right
    rb = sl.perturb_escape(np.log(c), 2.5, 60, ref, form="delta", rebase=True)
    assert np.array_equal(rb["n"], n0) and (rb["sreb"] == 0).all() and (rb["nreb"] > 0).mean() > 0.9
    assert (rb["status"] == sl.PERTURB_OK).all()
    # from another reference the first rebase leaves the reference's sheet for the principal one on part of the picture
    other = sl.ref_orbit(cmath.log(0.3j), 2.5, 60, rule="principal")
    ro = sl.perturb_escape(np.log(c), 2.5, 60, other, form="delta", rebase=True)
    assert 0.02 < (ro["sreb"] != 0).mean() < 0.9 and set(np.unique(ro["sreb"])) <= {-1, 0, 1}
    plain = sl.perturb_escape(np.log(c), 2.5, 60, other, form="delta")
    assert (ro["n"] == n0).mean() > (plain["n"] == n0).mean()


@pytest.mark.parametrize("p", [2.0, 3.0])
def test_perturbation_is_classic_for_integer_p(p):
    c, _ = sl.grid_c(0j, 4.0, 100)
    mu0, n0 = sl.principal_escape(c, p, 80)
    for cref in (0.3 + 0.1j, -0.6 + 0.4j, 1.5 + 1.5j):
        ref = sl.ref_orbit(cmath.log(cref), p, 80)
        ez = sl.perturb_escape(np.log(c), p, 80, ref, form="eps", rule="z")
        assert np.array_equal(ez["n"], n0)
        el = sl.perturb_escape(np.log(c), p, 80, ref, form="eps", rule="log")
        good = el["nu"] == 0
        assert good.mean() > 0.8 and np.array_equal(el["n"][good], n0[good])
        rb = sl.perturb_escape(np.log(c), p, 80, ref, form="delta", rebase=True)
        assert np.array_equal(rb["n"], n0)


def test_eps_kernel_matches_the_star_itinerary_and_the_exact_renderer():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60)
    for gref, rrule in ((E5_REF, "lift"), (-0.6 + 2.7j, "principal")):
        ref = sl.ref_orbit(gref, 2.5, 200, rule=rrule)
        w28 = sl.ref_orbit(gref, 2.5, 28, rule=rrule)["w"]
        for rule in ("z", "log"):
            e = sl.perturb_escape(g, 2.5, 200, ref, form="eps", rule=rule, wrap_gamma=False, n_itin=27)
            m = sl.perturb_branch(g, 2.5, 28, gref, w_ref=w28, rule=rule, wrap_gamma=False)
            assert (m["n_trust"] >= 20).all()
            lev = np.arange(27)[None, None, :]
            used = (lev < m["n_trust"][..., None]) & ((e["n"][..., None] == 0) | (lev <= e["n"][..., None] - 2))
            assert used.mean() > 0.2                           # the kernel stops at the escape: compare up to there
            assert np.array_equal(np.where(used, e["itin"], 0), np.where(used, m["itin"], 0)), (rrule, rule)
            res = sl.branch_escape(m["gamma"], 2.5, m["itin"], 200)
            early = (res["n"] > 0) & (res["n"] <= 20)          # escaped on levels the itinerary covers
            assert early.sum() > 500 and np.array_equal(e["n"][early], res["n"][early])
            assert np.abs(e["mu"][early] - res["mu"][early]).max() < 1e-6
            assert np.array_equal(e["nfail"][early] > 0, m["nfail"][early] > 0)
            if rule == "z":
                assert (e["nu"] == 0).all() and np.abs(e["ei"][np.isfinite(e["ei"])]).max() <= math.pi + 1e-12
    # the lift in delta arithmetic: where it is not flagged it is the exact lift
    ref = sl.ref_orbit(E5_REF, 2.5, 200)
    el = sl.perturb_escape(g, 2.5, 200, ref, form="eps", rule="lift", wrap_gamma=False, n_itin=5)
    ex = sl.lifted_escape(g, 2.5, 200, backend="exact")
    good = el["nu"] == 0
    assert good.mean() > 0.5 and np.array_equal(el["n"][good], ex["n"][good]) and not el["itin"].any()


def test_perturb_escape_shapes_and_arguments():
    ref = sl.ref_orbit(math.log(0.3), 2.5, 40)
    line = np.log(np.linspace(0.2, 1.8, 9) * np.exp(0.4j))
    e = sl.perturb_escape(line, 2.5, 40, ref)
    assert e["mu"].shape == (9,) and e["itin"].shape == (9, 0) and e["n"].dtype == np.int32
    assert sl.perturb_escape(line, 2.5, 40, ref, n_itin=3)["itin"].shape == (9, 3)
    d = sl.perturb_escape(line.reshape(3, 3), 2.5, 40, ref, form="delta")
    assert d["status"].shape == (3, 3) and np.array_equal(d["n"].ravel(), e["n"])
    zero = sl.perturb_escape(np.array([-np.inf + 0j, 0j]), 2.5, 40, ref)
    assert zero["n"][0] == 0 and np.isnan(zero["mu"][0])                # c = 0 is interior by definition
    for bad in ({"form": "z"}, {"rule": "principal"}, {"form": "delta", "rule": "log"}, {"rebase": True},
                {"form": "delta", "wrap_gamma": False}):
        with pytest.raises(ValueError):
            sl.perturb_escape(line, 2.5, 40, ref, **bad)
    with pytest.raises(ValueError):
        sl.perturb_escape(line, 2.5, 80, ref)                           # the reference is too short
    with pytest.raises(ValueError):
        sl.perturb_escape(line, 2 + 0.3j, 40, ref)


def test_perturb_escape_lambda_and_the_c_anchored_rule():
    lam, _ = sl.grid_c(-0.4 + 0j, 5.0, 100)
    ca = sl.lifted_escape(np.log(lam) / 1.5, 2.5, 60, anchor="c", full=False)
    # a reference whose orbit is real and positive: the rule is the principal power of zeta, which is the c-anchored rule
    a = sl.perturb_escape_lambda(lam, 2.5, 60, -0.5)
    assert a["n_ref"] == 60 and np.array_equal(a["n"], ca["n"]) and (a["status"] == sl.PERTURB_OK).all()
    both = ca["n"] > 0
    assert np.abs(a["mu"][both] - ca["mu"][both]).max() < 1e-3
    # an escaping reference runs out of data; rebasing gives the principal power back everywhere
    out = sl.perturb_escape_lambda(lam, 2.5, 60, 2 + 2j)
    assert out["n_ref"] < 10 and (out["status"] == sl.PERTURB_REF_ENDED).mean() > 0.9
    rb = sl.perturb_escape_lambda(lam, 2.5, 60, 2 + 2j, rebase=True)
    assert np.array_equal(rb["n"], ca["n"])
    # another bounded reference is another rule
    b = sl.perturb_escape_lambda(lam, 2.5, 60, 0.3j)
    assert b["n_ref"] == 60 and 0 < (b["n"] != ca["n"]).sum() < 0.2 * lam.size
    with pytest.raises(ValueError):
        sl.perturb_escape_lambda(lam, 1.0, 60, -0.5)


def test_edge_components():
    open_h = np.ones((3, 3), dtype=bool)
    open_v = np.ones((2, 4), dtype=bool)
    assert (sl.edge_components(open_h, open_v) == 1).all()
    open_h[:, 1] = False                               # a wall between columns 1 and 2
    lab = sl.edge_components(open_h, open_v)
    assert lab.shape == (3, 4) and lab.dtype == np.int32
    assert (lab[:, :2] == lab[0, 0]).all() and (lab[:, 2:] == lab[0, 3]).all() and lab[0, 0] != lab[0, 3]
    open_h[2, 1] = True                                # a door in the wall
    assert len(np.unique(sl.edge_components(open_h, open_v))) == 1
    lab = sl.edge_components(np.zeros((2, 2), dtype=bool), np.zeros((1, 3), dtype=bool))
    assert len(np.unique(lab)) == 6                    # no open edge: every pixel on its own
    with pytest.raises(ValueError):
        sl.edge_components(open_h, open_v[:, :3])


def test_ray_seam_level():
    ny, nx = 7, 9
    seams = {"lvl_h": np.zeros((ny, nx - 1), dtype=np.int32), "lvl_v": np.zeros((ny - 1, nx), dtype=np.int32)}
    seams["lvl_h"][:, 4] = 3                           # a seam of level 3 between columns 4 and 5, top to bottom
    seams["lvl_h"][2, 6] = 2                           # a short seam of level 2 further right, in row 2
    seams["lvl_v"][4, 1] = -1                          # an edge that could not be classified, above the seed's row
    level, unresolved = sl.ray_seam_level(seams, (3, 1))
    assert level.shape == (ny, nx) and level.dtype == np.int32 and unresolved.dtype == np.bool_
    assert (level[:, :5] == 0).all() and (level[:, 5:] >= 2).all()
    assert level[3, 8] == 3 and level[3, 5] == 3       # along the seed's row only the wall is crossed
    assert level[2, 8] == 2 or level[1, 8] == 2        # a segment that passes through the short seam takes the lower level
    assert unresolved[6, 1] and not unresolved[0, 1] and not unresolved[3, 8]
    assert level[3, 1] == 0 and not unresolved[3, 1]
    # on a real branch: the one-evaluation rule is the segment continuation where no seam is crossed
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60)
    j0, i0 = 39, 57
    gref = complex(g[j0, i0])
    lg = sl.perturb_branch(g, 2.5, 12, gref, rule="log", wrap_gamma=False)
    seg = sl.perturb_branch(g, 2.5, 12, gref, rule="segment", wrap_gamma=False, budget=10 ** 6)
    se = sl.branch_seam_levels(lg["gamma"], 2.5, lg["itin"], lg["n_trust"], budget=10 ** 6)
    level, unresolved = sl.ray_seam_level(se, (j0, i0))
    clear = (level == 0) & ~unresolved & (seg["status"] == sl.MARCH_OK)
    assert clear.mean() > 0.2 and (level > 0).mean() > 0.2
    assert (lg["itin"][clear] == seg["itin"][clear]).all(axis=1).mean() > 0.95     # a coarse grid: segments graze seam ends
    assert (lg["itin"][level > 0] == seg["itin"][level > 0]).all(axis=1).mean() < 0.5
    with pytest.raises(ValueError):
        sl.ray_seam_level(seams, (7, 0))
    with pytest.raises(ValueError):
        sl.ray_seam_level({"lvl_h": seams["lvl_h"], "lvl_v": seams["lvl_v"][:, :5]}, (0, 0))


def test_log_form_with_an_exact_sheet_index():
    g, _ = sl.grid_gamma(E4_WINDOW[0], E4_WINDOW[1], 60)
    exact = sl.lifted_escape(g, 2.5, 200, backend="exact")
    # a real positive reference has a real L: the log rule is the pointwise lift, field by field
    ref = sl.ref_orbit(math.log(0.3), 2.5, 200)
    a = sl.perturb_escape(g, 2.5, 200, ref, form="exact", rule="log", wrap_gamma=False, n_itin=27)
    for key in ("mu", "n", "rho", "t"):
        assert np.array_equal(a[key], exact[key], equal_nan=True), key
    assert not a["itin"].any() and (a["nu"] == 0).all() and "nfail" not in a
    # an escaping reference: the 28-level itinerary of the star kernel is the whole rule
    ref = sl.ref_orbit(E5_REF, 2.5, 200)
    b = sl.perturb_escape(g, 2.5, 200, ref, form="exact", rule="log", wrap_gamma=False, n_itin=27)
    m = sl.perturb_branch(g, 2.5, 28, E5_REF, rule="log", wrap_gamma=False)
    res = sl.branch_escape(m["gamma"], 2.5, m["itin"], 200)
    assert np.array_equal(b["n"], res["n"]) and np.array_equal(b["mu"], res["mu"], equal_nan=True)
    assert (b["itin"] != 0).any()
    # a bounded reference off the real axis: the rule holds at every level; float64 deltas agree where they are not flagged
    for gref, rrule in ((-0.6 + 2.7j, "principal"), (-0.7 + 1.5j, "lift")):
        ref = sl.ref_orbit(gref, 2.5, 200, rule=rrule)
        c = sl.perturb_escape(g, 2.5, 200, ref, form="exact", rule="log", wrap_gamma=False)
        e = sl.perturb_escape(g, 2.5, 200, ref, form="eps", rule="log", wrap_gamma=False)
        good = e["nu"] == 0
        early = good & (e["n"] > 0) & (e["n"] <= 60)       # past that two float routes can differ on chaotic pixels
        assert good.mean() > 0.9 and early.sum() > 500 and np.array_equal(c["n"][early], e["n"][early])
        assert (c["n"][good] == e["n"][good]).mean() > 0.995 and (c["nu"] == 0).all()
    # the c-plane reading, and an irrational exponent
    up = sl.perturb_escape(g + 2j * math.pi, 2.5, 200, ref, form="exact", rule="log")
    assert np.array_equal(up["n"], c["n"])
    rphi = sl.ref_orbit(math.log(0.3), sl.PHI, 120, exact_p="phi")
    f = sl.perturb_escape(g, sl.PHI, 120, rphi, form="exact", rule="log", wrap_gamma=False, exact_p="phi")
    assert np.array_equal(f["n"], sl.lifted_escape(g, sl.PHI, 120, backend="fixed", exact_p="phi")["n"])
    for bad in ({"rule": "z"}, {"rebase": True}, {"exact_p": __import__("fractions").Fraction(7, 3)}):
        with pytest.raises(ValueError):
            sl.perturb_escape(g, 2.5, 200, ref, form="exact", **{"rule": "log", **bad})
    with pytest.raises(ValueError):
        sl.perturb_escape(g, 2.5, 400, ref, form="exact", rule="log")


# ------------------------------------------- sheets, twists, spiral view (E6)

def _random_gamma(n, re_range, seed):
    rng = np.random.default_rng(seed)
    return (rng.uniform(re_range[0], re_range[1], n) + 1j * rng.uniform(-math.pi, math.pi, n))[None, :]


def test_sheet_twists_are_exact():
    from fractions import Fraction

    import mpmath as mp

    # a rational exponent against Python integers, far beyond what a float product could give
    for a, b, k in ((5, 2, 7), (7, 3, -4), (3, 2, 1000)):
        tw = sl.sheet_twists(k, a / b, 120, exact_p=Fraction(a, b))
        assert tw.shape == (119,) and (tw > -0.5).all() and (tw <= 0.5).all()
        for n in (1, 2, 5, 40, 119):
            want = Fraction((a ** n * k) % b ** n, b ** n)
            want = want - 1 if want > Fraction(1, 2) else want
            assert abs(tw[n - 1] - float(want)) < 1e-15
    # 2.5 is a short binary fraction: no exact_p needed
    assert np.array_equal(sl.sheet_twists(7, 2.5, 30), sl.sheet_twists(7, 2.5, 30, exact_p=Fraction(5, 2)))
    assert np.array_equal(sl.sheet_twists(3, 2, 12), np.zeros(11))             # integer p: no twist on any sheet
    # the golden ratio against mpmath; the twists of a sheet die out like k phi^-n (a Pisot number)
    tw = sl.sheet_twists(13, sl.PHI, 80, exact_p="phi")
    with mp.workdps(80):
        for n in (1, 2, 9, 30, 79):
            v = 13 * mp.phi ** n
            assert abs(tw[n - 1] - float(v - mp.nint(v))) < 1e-13
    assert np.abs(tw[40:]).max() < 13 * sl.PHI ** -40
    fib = [0, 1]
    while len(fib) < 30:
        fib.append(fib[-1] + fib[-2])
    x = 13 * sl.PHI - round(13 * sl.PHI)
    for n in (1, 2, 3, 6):                                                      # tau_n = fract(F_n fract(k phi))
        d = tw[n - 1] - fib[n] * x
        assert abs(d - round(d)) < 1e-11
    # a shift by a real number of sheets: tau_n = (p^n - 1) k mod 1
    tw = sl.sheet_twists(Fraction(2, 3), 2.5, 5)
    assert np.allclose(tw, [0.0, 0.5, -0.25, 0.375])
    assert np.allclose(sl.sheet_twists(0.25, 2.5, 3), [0.375, 0.3125])
    f = sl.sheet_twists(1, math.sqrt(3.0), 9, exact_p=lambda: mp.sqrt(3))
    assert np.abs(f[1::2]).max() < 1e-12 and abs(f[0] - (math.sqrt(3.0) - 2.0)) < 1e-12    # even powers are integers
    assert sl.sheet_twists(5, 2.5, 1).shape == (0,)
    for bad in ({"p": 2.5 + 0.1j}, {"n_levels": 0}, {"exact_p": Fraction(7, 3)}, {"exact_p": "phi"}):
        kw = {"p": 2.5, "n_levels": 5, **bad}
        with pytest.raises(ValueError):
            sl.sheet_twists(1, kw["p"], kw["n_levels"], exact_p=kw.get("exact_p"))


def test_twisted_escape_with_zero_twist_is_the_exact_lift():
    from fractions import Fraction

    g = _random_gamma(3000, (-1.5, 0.8), 61) + 2j * math.pi * 3
    for p, backend, ex in ((2.5, "exact", None), (7.0 / 3.0, "exact", Fraction(7, 3)), (sl.PHI, "fixed", "phi")):
        a = sl.lifted_escape(g, p, 150, backend=backend, exact_p=ex)
        for twist in (np.zeros(149), np.zeros(4), []):
            b = sl.twisted_escape(g, p, 150, twist, backend=backend, exact_p=ex)
            for key in ("mu", "n", "nw", "nu", "b", "rho", "t"):
                assert np.array_equal(a[key], b[key], equal_nan=True), (p, key)
        assert (a["n"] > 0).sum() > 500 and (a["n"] == 0).sum() > 100


@pytest.mark.parametrize("case", [(2.5, "exact", None, (-1.4, 0.8)), (sl.PHI, "fixed", "phi", (-2.5, 1.5))])
def test_a_sheet_is_the_principal_sheet_with_its_twists(case):
    p, backend, ex, re_range = case
    g = _random_gamma(4000, re_range, 62)
    for k in (1, 2, -3, 34, 0.37):
        a = sl.lifted_escape(g + 2j * math.pi * k, p, 200, backend=backend, exact_p=ex)
        b = sl.twisted_escape(g, p, 200, sl.sheet_twists(k, p, 200, exact_p=ex), backend=backend, exact_p=ex)
        same = a["n"] == b["n"]
        assert same.mean() > 0.998                      # a pixel on the boundary can fall either way by rounding
        both = same & (a["n"] > 0)
        assert both.sum() > 1000 and np.median(np.abs(a["mu"][both] - b["mu"][both])) < 1e-10
        early = both & (a["n"] <= 12)
        assert np.abs(a["mu"][early] - b["mu"][early]).max() < 1e-6
    # another sheet is another picture, and for an integer exponent it is not
    other = sl.lifted_escape(g + 2j * math.pi, p, 200, backend=backend, exact_p=ex)
    assert (other["n"] != sl.lifted_escape(g, p, 200, backend=backend, exact_p=ex)["n"]).mean() > 0.1
    two = sl.twisted_escape(g, 2, 60, sl.sheet_twists(5, 2, 60))
    assert np.array_equal(two["n"], sl.lifted_escape(g, 2, 60, backend="exact")["n"])


def test_twisted_escape_shapes_classes_and_arguments():
    g = _random_gamma(500, (-1.4, 0.8), 63)[0]
    r = sl.twisted_escape(g, 2.5, 80, sl.sheet_twists(1, 2.5, 80))
    assert r["mu"].shape == (500,) and r["n"].dtype == np.int32 and r["b"].shape == (500,)
    lean = sl.twisted_escape(g, 2.5, 80, [0.25, 0.5], full=False)
    assert lean["b"] is None and lean["rho"] is None and lean["t"] is None and lean["mu"].shape == (500,)
    # the reduced angle: with zero twist, small |c| inside the band is trapped; one large twist throws it out
    small = np.array([[-3.0 + 0.2j, -3.0 - 0.5j]])
    assert (sl.lift_classify(sl.twisted_escape(small, 2.5, 100, [])) == 0).all()
    assert (sl.lift_classify(sl.twisted_escape(small, 2.5, 100, [0.5])) == 2).all()
    for kw in ({"p": 2.5 + 0.2j}, {"backend": "float"}, {"twist": [np.nan]}, {"p": -1.5}, {"exact_p": __import__("fractions").Fraction(7, 3)}):
        args = {"p": 2.5, "twist": [0.1], "backend": "exact", "exact_p": None, **kw}
        with pytest.raises(ValueError):
            sl.twisted_escape(g, args["p"], 50, args["twist"], backend=args["backend"], exact_p=args["exact_p"])


def test_sheet_grid_rows_are_aligned_to_the_sheets():
    g, ext = sl.sheet_grid((-1.4, 0.8), (-1, 3), 22, 16)
    assert g.shape == (5 * 16, 22) and ext == (-1.4, 0.8, -3.0 * math.pi, 7.0 * math.pi)
    assert abs(g[0, 0].real - (-1.4 + 0.05)) < 1e-12 and abs(g[0, -1].real - (0.8 - 0.05)) < 1e-12
    for k in range(-1, 4):
        rows = g[(k + 1) * 16:(k + 2) * 16]
        assert np.abs(rows.imag - (g[16:32].imag + 2.0 * math.pi * k)).max() < 1e-12       # sheet 0 is the second block
        assert (np.ceil(rows.imag / (2.0 * math.pi) - 0.5) == k).all()                     # the kernels' sheet index
    assert abs(g[16, 0].imag - (-math.pi + math.pi / 16)) < 1e-12
    # the default makes the pixels as square as possible
    g2, _ = sl.sheet_grid((0.0, 1.0), (0, 0), 100)
    assert g2.shape == (628, 100)
    # a shift by whole sheets is a shift by whole rows: the depth-3 picture of z^(5/2) + c has the period 4
    g3, _ = sl.sheet_grid((-1.0, 0.5), (0, 7), 12, 16)
    r = sl.lifted_escape(g3, 2.5, 3, backend="exact")
    z3 = np.exp(r["rho"] + 2j * math.pi * r["t"])
    assert np.abs(z3[64:] - z3[:64]).max() < 1e-9 and np.abs(z3[32:] - z3[:-32]).max() > 1e-3
    for bad in (((0, 1), (2, 1), 10, 8), ((0, 1), (0, 1), 0, 8), ((0, 1), (0, 1), 10, 0)):
        with pytest.raises(ValueError):
            sl.sheet_grid(*bad)


def test_spiral_gamma():
    x0, dx, ga = -1.25, 2.0, 0.75 + 0.3j
    rng = np.random.default_rng(64)
    zeta = np.exp(rng.uniform(-6.0, 1.0, 4000)) * np.exp(1j * rng.uniform(-math.pi, math.pi, 4000))
    gamma, turn = sl.spiral_gamma(zeta, ga, x0, dx)
    assert turn.dtype == np.int32 and gamma.shape == zeta.shape
    assert (gamma.real >= x0 - 1e-12).all() and (gamma.real < x0 + dx + 1e-12).all()
    # the defining formula, and several turns are in view
    g = ga + (1.0 - 1j * dx / (2.0 * math.pi)) * np.log(zeta)
    assert np.abs(gamma - (g - turn * (dx + 2j * math.pi))).max() < 1e-12 and np.ptp(turn) >= 3
    # continuous across the cut of Log zeta: a point just above the negative real axis and its mirror image
    r = np.exp(rng.uniform(-5.0, 1.0, 400))
    up, tu = sl.spiral_gamma(-r + 1e-9j * r, ga, x0, dx)
    dn, td = sl.spiral_gamma(-r - 1e-9j * r, ga, x0, dx)
    away = (np.minimum(up.real - x0, x0 + dx - up.real) > 1e-6)
    assert away.sum() > 300 and np.abs(up - dn)[away].max() < 1e-7 and (tu - td)[away].min() == 1 == (tu - td)[away].max()
    # along a ray, a factor e^dx in |zeta| is one turn: Re gamma comes back, Im gamma moves by 2 pi + dx^2 / 2 pi
    out, t_out = sl.spiral_gamma(zeta * math.exp(dx), ga, x0, dx)
    ok = t_out == turn + 1                               # a point on the edge of the strip can fall either way by rounding
    assert ok.mean() > 0.999
    assert np.abs(out[ok] - gamma[ok] + 1j * (2.0 * math.pi + dx * dx / (2.0 * math.pi))).max() < 1e-9
    # the origin is interior, and the kernels take it as such
    g0, t0 = sl.spiral_gamma(np.array([0j, 1.0]), ga, x0, dx)
    assert not np.isfinite(g0[0].real) and t0[0] == 0 and np.isfinite(g0[1].real)
    assert sl.lifted_escape(g0, 2.5, 50, backend="exact")["n"][0] == 0
    with pytest.raises(ValueError):
        sl.spiral_gamma(zeta, ga, x0, 0.0)


def test_discrepancies():
    n = 64
    mid = (np.arange(n) + 0.5) / n
    assert abs(sl.star_discrepancy_1d(mid) - 0.5 / n) < 1e-15                    # the best possible set
    assert abs(sl.star_discrepancy_1d([0.3]) - 0.7) < 1e-15
    assert abs(sl.star_discrepancy_1d(np.zeros(5)) - 1.0) < 1e-15
    # Warnock's formula for one point x: D^2 = x^2 - x + 1 / 3
    for x in (0.0, 0.25, 0.5, 0.9):
        assert abs(sl.l2_star_discrepancy([x]) ** 2 - (x * x - x + 1.0 / 3.0)) < 1e-14
    # one point (x, y): 1/9 - (1 - x^2)(1 - y^2)/2 + (1 - x)(1 - y)
    x, y = 0.3, 0.8
    want = 1.0 / 9.0 - (1 - x * x) * (1 - y * y) / 2.0 + (1 - x) * (1 - y)
    assert abs(sl.l2_star_discrepancy([[x, y]]) ** 2 - want) < 1e-14
    # random sets have the mean square (2^-d - 3^-d) / N; Roberts' sequences are far below
    rng = np.random.default_rng(65)
    for d in (1, 2):
        sq = np.mean([sl.l2_star_discrepancy(rng.random((200, d))) ** 2 for _ in range(300)])
        assert abs(sq / ((2.0 ** -d - 3.0 ** -d) / 200) - 1.0) < 0.15
        assert sl.l2_star_discrepancy(sl.roberts(1000, d)) < 0.3 * math.sqrt((2.0 ** -d - 3.0 ** -d) / 1000)
    assert sl.star_discrepancy_1d(sl.roberts(1000, 1)[:, 0]) < 0.004 < sl.star_discrepancy_1d(rng.random(1000))
    for bad in ([], [1.5], [-0.1]):
        with pytest.raises(ValueError):
            sl.star_discrepancy_1d(bad)
    with pytest.raises(ValueError):
        sl.l2_star_discrepancy([[0.5, 1.5]])
    with pytest.raises(ValueError):
        sl.l2_star_discrepancy(np.zeros((2, 2, 2)))


# ------------------------------------------- exponential family (session E7)

def test_exp_escape_is_tetration_on_the_principal_strip():
    c, _ = sl.grid_c(0j, 8.0, 160)                       # scene D, coarse
    mu, n = sl.tetration_escape(c, 200)
    res = sl.exp_escape(np.log(c), 200)
    assert res["n"].dtype == np.int32 and res["mu"].shape == c.shape
    # z_1 = exp(log c) differs from c by a rounding error: only chaotic pixels may change
    assert (res["n"] == n).mean() > 0.998
    both = (n > 0) & (res["n"] == n)
    assert both.sum() > 2000
    assert np.median(np.abs(mu[both] - res["mu"][both])) < 1e-12
    assert np.isnan(res["mu"][res["n"] == 0]).all()
    assert (res["nu"] == 0).all()                         # the map is entire: no phase is lost


def test_exp_escape_against_mpmath():
    rng = np.random.default_rng(71)
    g = rng.uniform(-2.0, 3.0, 60) + 1j * rng.uniform(-5 * math.pi, 5 * math.pi, 60)      # strips -2 .. 2
    levels = 12
    res = sl.exp_escape(g, levels)
    compared = 0
    for i, gg in enumerate(g):
        ws = sl.exp_orbit_mp(gg, levels)
        n_mp = 0
        for m, w in enumerate(ws, start=1):
            if m >= 2 and w.real > sl.ESCAPE_RHO:
                n_mp = m
                break
        assert n_mp == res["n"][i]
        if n_mp == 0:
            assert len(ws) == levels
            w = complex(ws[-1])
            assert abs(w - complex(res["rho"][i], res["th"][i])) < 1e-10 * (1.0 + abs(w))
            compared += 1
        else:
            assert len(ws) == n_mp                        # the reference stops at the escape level
    assert compared > 30 and (res["n"] > 0).sum() > 5


def test_exp_escape_classes_and_fields():
    # attracting fixed point: gamma = t exp(-t) has the fixed point z = exp(t) with multiplier t
    for t in (0.5, 0.5j, -0.3 + 0.4j):
        r = sl.exp_escape(np.array([t * cmath.exp(-t)]), 400)
        assert r["n"][0] == 0 and r["per"][0] == 1 and r["nc"][0] == 0
        assert abs(r["lam"][0] - math.log(abs(t))) < 1e-9
    g = np.array([-3.5 + 0j, 3 + 2j, 3 + 0j, complex(-np.inf, 0.0), 0j])
    r = sl.exp_escape(g, 200)
    assert list(r["n"]) == [0, 0, 2, 0, 0]
    assert list(r["per"]) == [2, 3, 0, 0, 1]              # 2-cycle; captured at level 2: period 3; c = 1: z = 1
    assert list(r["nc"]) == [0, 2, 0, 0, 0]
    x = 3.0 * math.exp(3.0)                               # rho_2 of gamma = 3
    assert abs(r["mu"][2] - (2.0 - math.log(x / 46.0) / math.log(x / 3.0))) < 1e-12
    assert abs(r["rho"][2] - x) < 1e-9 and r["th"][2] == 0.0
    assert r["lam"][0] < 0.0 and r["lam"][1] < -40.0 and np.isnan(r["lam"][2])
    assert abs(r["rmin"][1] - math.exp(3.0) * (3.0 * math.cos(2.0) - 2.0 * math.sin(2.0))) < 1e-9
    assert np.isnan(r["rho"][3]) and r["per"][3] == 0     # c = 0 is interior by definition
    # the period after a capture at level n is n + 1 (the orbit restarts at z_0 = 1)
    gg, _ = sl.sheet_grid((-2.0, 3.0), (-1, 1), 90, 64)
    r = sl.exp_escape(gg, 200, max_period=64)
    cap = (r["n"] == 0) & (r["nc"] > 0) & (r["nc"] < 60)
    assert cap.sum() > 500 and (r["per"][cap] == r["nc"][cap] + 1).mean() > 0.999
    # arguments and shapes
    r1 = sl.exp_escape(gg[5], 50, full=False)
    assert r1["n"].shape == gg[5].shape and r1["rho"] is None and r1["lam"] is None
    assert (sl.exp_escape(gg, 200, theta_safe=1.0)["nu"] > 0).any() and (r["nu"] == 0).all()
    with pytest.raises(ValueError):
        sl.exp_escape(gg, 0)


def test_exp_escape_mirror_law_and_the_twist_of_a_strip():
    rows = 48
    g, _ = sl.sheet_grid((-2.0, 3.0), (-2, 2), 70, rows)
    r = sl.exp_escape(g, 200)
    rc = sl.exp_escape(np.conj(g), 200)
    assert (r["n"] == rc["n"]).all() and (r["per"] == rc["per"]).all()       # strip -k is the mirror image of strip k
    assert (r["n"][:rows] != r["n"][2 * rows:3 * rows]).mean() > 0.05         # and the strips are different pictures
    # z_2 on strip k is z_2 on strip 0 times exp(2 pi i k c): w_2 gains 2 pi i k c
    r2 = sl.exp_escape(g, 2)
    w2 = r2["rho"] + 1j * r2["th"]
    base, c = w2[2 * rows:3 * rows], np.exp(g[2 * rows:3 * rows])
    for k in (-2, -1, 1, 2):
        wk = w2[(k + 2) * rows:(k + 3) * rows]
        assert np.max(np.abs(wk - base - 2j * math.pi * k * c) / (1.0 + np.abs(wk))) < 1e-13


def test_kappa_escape_is_the_tetration_orbit():
    kap, _ = sl.grid_gamma((-2.0, 2.5), (-math.pi, math.pi), 120)
    mu_k, n_k = sl.kappa_escape(kap, 200)
    res = sl.exp_escape(np.exp(kap), 200)
    assert n_k.dtype == np.int32 and mu_k.shape == kap.shape
    assert (n_k > 0).mean() > 0.05
    assert (n_k == res["n"]).mean() > 0.998               # the same test on the same orbit, other arithmetic
    both = (n_k > 0) & (n_k == res["n"])
    assert np.median(np.abs(mu_k[both] - res["mu"][both])) < 1e-9
    assert np.isnan(mu_k[n_k == 0]).all()
    # a fixed bailout is another test: close for 46, not for 10
    n_46 = sl.kappa_escape(kap, 200, bailout=46.0)[1]
    n_10 = sl.kappa_escape(kap, 200, bailout=10.0)[1]
    assert (n_46 == res["n"]).mean() > 0.99 > (n_10 == res["n"]).mean()
    # one value by hand: kappa = 1: v = 1, e + 1, exp(e + 1) + 1 = 42.2, then far beyond any bailout
    mu1, n1 = sl.kappa_escape(np.array([1.0 + 0j, complex(np.nan, 0.0)]), 50, bailout=40.0)
    assert list(n1) == [2, 0] and np.isnan(mu1[1])
    assert sl.kappa_escape(np.array([1.0 + 0j]), 50, bailout=46.0)[1][0] == 3


def test_lift_mu_modulus_is_continuous_across_band_edges():
    p = 2 + 0.3j
    x = np.linspace(3.0, 6.0, 6001)
    for y, step_min in ((1.2, 0.25), (2.0, 0.35)):
        res = sl.lifted_escape((x + 1j * y)[None, :], p, 200, backend="exact")
        mu_abs = sl.lift_mu_modulus(res, p)
        n = res["n"][0]
        edge = np.nonzero((n[1:] != n[:-1]) & (n[1:] > 0) & (n[:-1] > 0))[0]
        assert len(edge) >= 1
        assert np.abs(np.diff(res["mu"][0]))[edge].max() > step_min      # the kernel's count steps at a band edge
        assert np.abs(np.diff(mu_abs[0]))[edge].max() < 1e-3             # the modulus count does not
        assert np.isnan(mu_abs[0][n == 0]).all() and np.isfinite(mu_abs[0][n > 0]).all()
    # definition: n - ln(|w_n| / 46) / ln|p|, checked against the pure-Python orbit
    g = 2.0 + 0.4j
    res = sl.lifted_escape(np.array([g]), p, 60)
    orbit, n, _ = sl.lift_orbit_py(g, p, 60)
    assert n == res["n"][0] > 0
    want = n - math.log(abs(orbit[n - 1]) / sl.ESCAPE_RHO) / math.log(abs(p))
    assert abs(sl.lift_mu_modulus(res, p)[0] - want) < 1e-9


# ------------------------------------------------- session E8: hashes, noise

def test_int_hash_and_hash01():
    x = np.arange(-50, 50)
    h = sl.int_hash(x)
    assert h.dtype == np.uint32 and h.shape == x.shape
    assert np.array_equal(h, sl.int_hash(x))                       # deterministic
    assert len(set(h.tolist())) == x.size                          # no collision on 100 small integers
    assert not np.array_equal(h, sl.int_hash(x, seed=1))
    assert sl.int_hash(np.array([5]))[0] != sl.int_hash(np.array([-5]))[0]
    assert sl.int_hash(np.array([[1, 2], [3, 4]])).shape == (2, 2)
    big = np.array([2 ** 40 + 7, 2 ** 40 + 8, 2 ** 61])           # more than one limb
    assert len(set(sl.int_hash(big).tolist())) == 3
    u = sl.hash01(np.arange(200000))
    assert u.min() >= 0.0 and u.max() < 1.0
    assert abs(u.mean() - 0.5) < 0.005
    assert sl.star_discrepancy_1d(u[:3000]) < 0.04                 # the level of random numbers, 0.84 / sqrt(N) = 0.015
    with pytest.raises(TypeError):
        sl.int_hash(np.array([0.5]))


def test_sin_hash_is_the_argument_of_an_entire_function():
    x = np.linspace(-20.0, 20.0, 20001)
    k = 43758.5453
    h = sl.sin_hash(x)
    arg = np.angle(np.exp(2j * np.pi * k * np.sin(x))) / (2.0 * np.pi) % 1.0
    d = np.abs(h - arg)
    d = np.minimum(d, 1.0 - d)                                     # distance on the circle
    assert d.max() < 1e-9
    # float32: the integer part takes the mantissa. 2^15 <= |k sin x| < 2^16 leaves steps of 1 / 256
    h32 = sl.sin_hash(x, dtype=np.float32)
    assert h32.dtype == np.float32
    coarse = np.abs(np.sin(x)) >= 2.0 ** 15 / k + 1e-4
    assert coarse.mean() > 0.4
    assert np.all((h32[coarse].astype(np.float64) * 256.0) % 1.0 == 0.0)
    assert len(set(h32[coarse].tolist())) <= 256
    assert len(set(h[coarse].tolist())) > 5000
    with pytest.raises(ValueError):
        sl.sin_hash(x, dtype=np.int32)


def test_value_noise_is_a_blended_hash():
    k = np.arange(-5, 6)
    assert np.allclose(sl.value_noise(k.astype(float), seed=3), sl.hash01(k, seed=3))
    x = np.linspace(-3.0, 3.0, 6001)
    v = sl.value_noise(x, seed=3)
    assert np.abs(np.diff(v)).max() < 2.0 * 1.875 * (x[1] - x[0])  # continuous: the slope is at most 15 / 8
    for cell in (-2, 0, 1):
        seg = v[(x >= cell) & (x <= cell + 1)]
        dd = np.diff(seg)
        assert np.all(dd >= -1e-15) or np.all(dd <= 1e-15)         # monotone between two integers
    eps = 1e-4
    assert abs(sl.value_noise(np.array([2.0 + eps]), 3)[0] - sl.value_noise(np.array([2.0 - eps]), 3)[0]) < 1e-9
    assert np.allclose(sl.fade(np.array([0.0, 0.5, 1.0])), [0.0, 0.5, 1.0])


def test_circle_map_orbit_rotation_tongues_and_the_sin_hash():
    om = 1.0 / sl.PHI
    frac, turns = sl.circle_map_orbit(0.0, om, 0.0, 500)
    n = np.arange(500)
    assert np.allclose(frac + turns, n * om, atol=1e-12)           # k = 0: the rotation
    assert np.allclose(frac, (n * om) % 1.0, atol=1e-12)
    # the sin-hash is the displacement of one step at k = 2 pi * 43758.5453 along x_n = n / 2 pi
    kh = 43758.5453
    for m in (1, 2, 17, 355, 100000):
        f, t = sl.circle_map_orbit(m / (2.0 * math.pi), om, 2.0 * math.pi * kh, 2)
        disp = (f[0] + t[0]) + om - (f[1] + t[1])                  # x + Omega - F(x) = K_h sin n
        d = abs(disp % 1.0 - float(sl.sin_hash(np.array([float(m)]))[0]))
        assert min(d, 1.0 - d) < 1e-6
    # mode locking: rotation number 0 inside |Omega| < k / 2 pi, 1 / 2 at Omega = 1 / 2
    for omega, k, rot in ((0.05, 0.5, 0.0), (0.5, 0.5, 0.5), (0.5 + 0.9 * 0.5 ** 2 / (8 * math.pi), 0.5, 0.5)):
        f, t = sl.circle_map_orbit(0.1, omega, k, 4001)
        assert abs((f[-1] + t[-1] - 0.1) / 4000 - rot) < 2e-3
    with pytest.raises(ValueError):
        sl.circle_map_orbit(0.0, 0.3, 0.5, 0)


def test_circle_escape_tongues_centre_and_symmetries():
    k = 0.5
    om = np.array([[0.02 + 0j, 0.5 + 0j, 1j * math.sqrt(1.0 - k * k) / (2 * math.pi), 0.3 + 0.2j]])
    r = sl.circle_escape(om, k, 3000)
    assert r["n"].tolist() == [[0, 0, 0, r["n"][0, 3]]] and r["n"][0, 3] > 0
    assert r["per"][0, :3].tolist() == [1, 2, 1]
    assert r["rot"][0, 0] == 0.0 and r["rot"][0, 1] == 0.5
    xs = math.asin(2 * math.pi * 0.02 / k) / (2 * math.pi)         # the attracting fixed point of the 0/1 tongue
    assert abs(r["lam"][0, 0] - math.log(abs(1.0 - k * math.cos(2 * math.pi * xs)))) < 1e-6
    assert r["lam"][0, 2] < -20.0                                  # a centre: the critical point is the fixed point
    assert r["end"][0, 3] in (-1, 1) and r["end"][0, :3].tolist() == [0, 0, 0]
    assert np.isfinite(r["mu"][0, 3]) and r["n"][0, 3] - 1 <= r["mu"][0, 3] <= r["n"][0, 3]
    assert not r["nu"].any()
    zc = sl.circle_critical_point(k)
    assert abs(math.cos(2 * math.pi * zc.real) * math.cosh(2 * math.pi * zc.imag) - 1.0 / k) < 1e-12
    assert sl.circle_critical_point(2.0).imag == 0.0 and sl.circle_critical_point(1.0) == 0j
    # the two critical points: mirror pictures, and the picture of -Omega
    g, _ = sl.grid_c(0.1 + 0.15j, 0.5, 40)
    a = sl.circle_escape(g, k, 300, crit=1, full=False)
    b = sl.circle_escape(np.conj(g), k, 300, crit=-1, full=False)
    c = sl.circle_escape(-g, k, 300, crit=-1, full=False)
    assert (a["n"] > 0).mean() > 0.2
    for other in (b, c):
        assert np.array_equal(a["n"], other["n"]) and np.array_equal(a["end"], -other["end"])
    # an attracting fixed point exists exactly for Omega = +-sqrt(k^2 - (1 - mu)^2) / 2 pi, |mu| < 1
    g, _ = sl.grid_c(0j, 0.9, 48)
    s = np.sqrt(k * k - (2 * np.pi * g) ** 2 + 0j)
    mult = np.minimum(np.abs(1.0 - s), np.abs(1.0 + s))
    p1 = (sl.circle_escape(g, k, 3000, crit=1, full=False)["per"] == 1) | \
         (sl.circle_escape(g, k, 3000, crit=-1, full=False)["per"] == 1)
    assert (mult < 0.9).sum() > 100 and (mult > 1.1).sum() > 100
    assert p1[mult < 0.9].all() and not p1[mult > 1.1].any()
    with pytest.raises(ValueError):
        sl.circle_critical_point(0.0)
    assert sl.circle_escape(np.array([0.3 + 0.2j, 0.1j]), k, 50)["n"].shape == (2,)


# ------------------------------------------------- session E8: twist profiles

def test_profile_escape_defaults_are_the_exact_lift():
    c, _ = sl.grid_c(0j, 4.0, 96)
    g = np.log(c)
    for p, kw in ((2.5, {}), (sl.PHI, {"backend": "fixed", "exact_p": "phi"})):
        a = sl.lifted_escape(g, p, 120, backend=kw.get("backend", "exact"), exact_p=kw.get("exact_p"))
        b = sl.profile_escape(g, p, 120, **kw)
        for key in ("mu", "n", "nw", "nu", "rho", "t", "b"):
            assert np.array_equal(a[key], b[key], equal_nan=True), key
        assert np.array_equal(b["gamma"], g)
    lift = sl.profile_escape(g, 2.5, 120)
    for kw in ({"twist": "sine"}, {"twist": "value_noise", "amp": 0.0}, {"twist": "sheet_hash", "amp": 0.0},
               {"twist": "pixel_hash", "amp": 0.0}, {"phases": np.zeros(7)}):
        other = sl.profile_escape(g, 2.5, 120, **kw)
        assert np.array_equal(lift["n"], other["n"]) and np.array_equal(lift["rho"], other["rho"], equal_nan=True)
    row = sl.profile_escape(g[40], 2.5, 60)
    assert row["n"].shape == (96,) and np.array_equal(row["n"], sl.profile_escape(g, 2.5, 60)["n"][40])


def test_profile_escape_index_rules_are_branch_rules():
    c, _ = sl.grid_c(0j, 4.0, 120)
    g = np.log(c)
    mu_p, n_p = sl.principal_escape(c, 2.5, 150)
    pr = sl.profile_escape(g, 2.5, 150, index="principal")
    assert (pr["n"] != n_p).mean() < 2e-3                          # the principal rule, up to rounding at the edge
    same = (pr["n"] == n_p) & (n_p > 0) & (n_p < 60)                # a late escape amplifies the last bit
    assert same.sum() > 10000
    assert np.abs(pr["mu"][same] - mu_p[same]).max() < 1e-6
    lv = sl.profile_escape(g, 2.5, 150, index="levels", levels=np.zeros(5, dtype=int))
    assert np.array_equal(lv["n"], pr["n"])
    # every index rule is an itinerary: branch_escape draws the same branch from it
    rules = ({"index": "principal"}, {"index": "levels", "levels": np.array([1, 0, 1, 1, 0, 0, 1] * 5)},
             {"index": "pixel_hash", "seed": 4}, {"index": "sheet_hash", "seed": 2})
    for kw in rules:
        a = sl.profile_escape(g, 2.5, 30, n_itin=29, **kw)
        b = sl.branch_escape(a["gamma"], 2.5, a["itin"], 30)
        assert np.array_equal(a["n"], b["n"])
        assert np.allclose(a["rho"], b["rho"], rtol=1e-9, atol=1e-9, equal_nan=True)     # gamma moved a sheet: last bits
        assert a["itin"].shape == (120, 120, 29) and np.abs(a["itin"]).max() <= 4
    # symbols 0 / 1 of 5 / 2 are the two signs of the root: z' = +-Pow(z) + c
    sym = np.array([1, 0, 1, 1, 0, 1, 0, 0])
    a = sl.profile_escape(g, 2.5, 9, index="levels", levels=sym)
    z = c.copy()
    with np.errstate(all="ignore"):
        for s in sym:
            z = (-1.0) ** s * np.exp(2.5 * np.log(z)) + c
        ok = np.isfinite(a["rho"]) & (a["n"] == 0) & np.isfinite(z)
        assert ok.sum() > 2000
        assert np.abs(np.log(np.abs(z[ok])) - a["rho"][ok]).max() < 1e-8
    h1 = sl.profile_escape(g, 2.5, 60, index="pixel_hash", seed=1)
    h2 = sl.profile_escape(g, 2.5, 60, index="pixel_hash", seed=2)
    assert np.array_equal(h1["n"], sl.profile_escape(g, 2.5, 60, index="pixel_hash", seed=1)["n"])
    assert (h1["n"] != h2["n"]).mean() > 0.02
    s1 = sl.profile_escape(g, 2.5, 60, index="sheet_hash", seed=1)                       # a table from sheets to signs
    assert np.array_equal(s1["n"], sl.profile_escape(g, 2.5, 60, index="sheet_hash", seed=1)["n"])
    assert (s1["n"] != sl.profile_escape(g, 2.5, 60, index="sheet_hash", seed=3)["n"]).mean() > 0.01
    assert np.array_equal(sl.profile_escape(g, 2.5, 60, index="sheet_hash", n_symbols=1)["n"],
                          sl.profile_escape(g, 2.5, 60, index="principal")["n"])
    assert sl.profile_escape(g, 2.5, 20, n_itin=5)["itin"].shape == (120, 120, 5)        # the lift: all zero
    assert not sl.profile_escape(g, 2.5, 20, n_itin=5)["itin"].any()
    for bad in ({"index": "nearest"}, {"twist": "perlin"}, {"index": "levels"}, {"backend": "float"},
                {"index": "pixel_hash", "backend": "fixed", "exact_p": "phi"}, {"amp": float("nan")}):
        with pytest.raises(ValueError):
            sl.profile_escape(g, 2.5 if "exact_p" not in bad else sl.PHI, 20, **bad)
    with pytest.raises(ValueError):
        sl.profile_escape(g, 2.5 + 0.1j, 20)


def test_a_rotation_of_the_power_is_a_rotation_of_c():
    # z' = e^(2 pi i tau_n) z^p + c under the lift is zhat' = zhat^p + c e^(-2 pi i sigma_(n+1)),
    # sigma_(n+1) = tau_n + p sigma_n: profile_escape(phases=tau) against twisted_escape(twist=sigma)
    c, _ = sl.grid_c(0j, 4.0, 80)
    g = np.log(c)
    tau = np.array([0.21, -0.13, 0.4, 0.05, -0.33, 0.17, 0.3, -0.45, 0.11, 0.26])
    sigma = np.zeros(tau.size)
    s = 0.0
    for q in range(tau.size):
        s = tau[q] + 2.5 * s
        sigma[q] = s
    a = sl.profile_escape(g, 2.5, 11, phases=tau)
    b = sl.twisted_escape(g, 2.5, 11, sigma)
    assert (a["n"] != b["n"]).mean() < 2e-3
    ok = (a["n"] == b["n"]) & np.isfinite(a["rho"]) & np.isfinite(b["rho"])
    assert np.abs(a["rho"][ok] - b["rho"][ok]).max() < 1e-6 * (1.0 + np.abs(a["rho"][ok]).max())


def test_value_noise_twist_is_continuous_and_not_conformal():
    p, amp, seed = 2.5, 1.0, 5
    # two points on either side of Im gamma = pi (the edge of sheets 0 and 1): w_2 is continuous for
    # the value noise, and jumps for the plain hash of the sheet index
    eps = 1e-7
    pair = np.array([[0.3 + 1j * (math.pi - eps), 0.3 + 1j * (math.pi + eps)]])
    vn = sl.profile_escape(pair, p, 2, twist="value_noise", amp=amp, seed=seed)
    sh = sl.profile_escape(pair, p, 2, twist="sheet_hash", amp=amp, seed=seed)
    w_vn = vn["b"] * p                                             # w_2 = B p^(2-1)
    w_sh = sh["b"] * p
    assert abs(w_vn[0, 1] - w_vn[0, 0]) < 1e-5
    jump = amp * (sl.hash01(np.array([1]), seed)[0] - sl.hash01(np.array([0]), seed)[0])
    z_ratio = np.exp(w_sh[0, 1] - w_sh[0, 0])                      # z_2 above / z_2 below: the power is turned by the jump
    assert abs(w_sh[0, 1] - w_sh[0, 0]) > 0.05
    c0 = np.exp(pair[0, 0])
    u0 = p * pair[0, 0] + 2j * math.pi * amp * sl.hash01(np.array([0]), seed)[0]
    pred = (np.exp(u0 + 2j * math.pi * jump) + c0) / (np.exp(u0) + c0)
    assert abs(z_ratio - pred) < 1e-5
    # Beltrami coefficient of gamma -> w_2: -T' / (2 p + T' + 2 X_1), T' = dT / d(Theta / 2 pi)
    h = 1e-5
    g0 = 0.4 + 1.1j
    pts = np.array([[g0 - h, g0 + h, g0 - 1j * h, g0 + 1j * h]])
    w = sl.profile_escape(pts, p, 2, twist="value_noise", amp=amp, seed=seed)["b"] * p
    d_a = (w[0, 1] - w[0, 0]) / (2 * h)
    d_b = (w[0, 3] - w[0, 2]) / (2 * h)
    measured = (d_a + 1j * d_b) / (d_a - 1j * d_b)
    x = g0.imag / (2 * math.pi)                                    # sheet 0: T = amp * value_noise(x + 1/2)
    dx = 1e-6
    t_prime = (sl.value_noise(np.array([x + 0.5 + dx]), seed)[0] - sl.value_noise(np.array([x + 0.5 - dx]), seed)[0]) / (2 * dx) * amp
    u = p * g0 + 2j * math.pi * amp * sl.value_noise(np.array([x + 0.5]), seed)[0]
    x1 = np.exp(g0 - u)
    assert abs(t_prime) > 0.05
    assert abs(measured - (-t_prime / (2 * p + t_prime + 2 * x1))) < 1e-4
    lift = sl.profile_escape(pts, p, 2)["b"] * p                   # the lift is conformal
    d_a = (lift[0, 1] - lift[0, 0]) / (2 * h)
    d_b = (lift[0, 3] - lift[0, 2]) / (2 * h)
    assert abs((d_a + 1j * d_b) / (d_a - 1j * d_b)) < 1e-6


def test_lift_index_orbit_is_the_exact_kernel_and_reads_one_symbol():
    from fractions import Fraction

    for gam, p, ex, backend in ((math.log(0.42) + 3.0j, 2.5, None, "exact"), (-0.6 + 2.9j, 1.5, None, "exact"),
                                (0.1 + 2.5j, 7.0 / 3.0, Fraction(7, 3), "exact"),
                                (-0.9 + 3.0j, sl.PHI, "phi", "fixed")):
        for depth in (25, 60):
            o = sl.lift_index_orbit(gam, p, depth, exact_p=ex)
            r = sl.lifted_escape(np.array([[gam]]), p, depth, backend=backend, exact_p=ex)
            assert int(r["n"][0, 0]) == o["n"]
            assert abs(o["rho"][-1] - r["rho"][0, 0]) < 1e-9 * (1.0 + abs(r["rho"][0, 0]))
            assert abs(o["t"][-1] - r["t"][0, 0]) < 1e-9
            assert len(o["k"]) == len(o["t"]) == len(o["rho"]) == len(o["m"]) + 1
    o = sl.lift_index_orbit(math.log(0.42) + 3.0j, 2.5, 300)
    k = o["k"]
    assert o["n"] == 0 and abs(k[-1]) > 2 ** 300                   # winding: the index grows like p^n
    for n in range(len(k) - 1):                                    # 5 / 2: the symbol is the parity,
        assert abs(o["sym"][n]) == 0.5 * (abs(k[n]) & 1)           # and the next parity is a bit nobody has read
        assert (abs(k[n + 1]) & 1) == ((abs(k[n]) >> 1) & 1) ^ (int(o["m"][n]) & 1)
    # the lift is the principal power turned by the symbol
    c = cmath.exp(math.log(0.42) + 3.0j)
    z = c
    for n in range(60):
        assert abs(math.log(abs(z)) - o["rho"][n]) < 1e-7
        z = cmath.exp(2j * math.pi * o["sym"][n]) * cmath.exp(2.5 * cmath.log(z)) + c
    trapped = sl.lift_index_orbit(math.log(0.2) + 0.3j, 2.5, 200)
    assert trapped["n"] == 0 and not any(trapped["k"])
    with pytest.raises(ValueError):
        sl.lift_index_orbit(0.1 + 1j, 2.5 + 1j, 10)


def test_branch_reach_bounds_every_branch_rule():
    from fractions import Fraction

    p = Fraction(5, 2)
    c_star = 1.5 / 2.5 ** (5.0 / 3.0)                              # (p - 1) / p^(p / (p - 1)) = 0.3257
    w = cmath.exp(2j * math.pi / 3.0)
    cs = np.array([[0.2 + 0j, (c_star - 0.02) * w, (c_star + 0.03) * w, -(c_star - 0.02) + 0j, 1.0 + 0j, 1.7 + 0j,
                    2.5 + 0j]])
    r = sl.branch_reach(cs, p, n_grid=512)
    assert r["first_out"].dtype == np.int32 and r["closed"].all()
    assert r["first_out"][0, :2].tolist() == [0, 0]                # inside c*: every path is bounded
    assert r["first_out"][0, 2] > 5                                # on the ray 120 degrees the threshold is c*
    assert r["first_out"][0, 3] == 0
    assert r["all_out"][0, :5].tolist() == [0, 0, 0, 0, 0]         # c = 1: the path 1 -> 0 -> 1 is bounded
    assert r["first_out"][0, 4] == 2
    assert r["all_out"][0, 5] > 0 and r["all_out"][0, 6] == 1      # outside 2^(1/(p-1)) = 1.587 every path escapes
    # threefold symmetry of the correspondence (order a - b)
    c, _ = sl.grid_c(-0.2 + 0.3j, 0.5, 10)
    a = sl.branch_reach(c, p, n_grid=512)
    b = sl.branch_reach(c * w, p, n_grid=512)
    assert ((a["first_out"] > 0) == (b["first_out"] > 0)).mean() > 0.9
    # the non-escaping set of a rule lies between the two sets
    c, _ = sl.grid_c(0j, 3.6, 24)
    rr = sl.branch_reach(c, p, max_iter=200, n_grid=512)
    for res in (sl.lifted_escape(np.log(c), 2.5, 200, backend="exact"), sl.profile_escape(np.log(c), 2.5, 200, index="principal")):
        inside = res["n"] == 0
        assert inside[rr["first_out"] == 0].all()                  # M_all is in it
        assert (rr["all_out"][inside] == 0).mean() > 0.97          # and it is in M_some (to the resolution of the bitmap)
    assert sl.branch_reach(np.array([0.2, 2.0]), p, n_grid=64)["first_out"].shape == (2,)
    with pytest.raises(ValueError):
        sl.branch_reach(cs, Fraction(1, 2))


# ---------------------------------------------------------------- session E9: colour fields, sampling, dither, render
def test_lift_fields_is_the_three_old_kernels():
    c, _ = sl.grid_c(0j, 4.0, 96)
    g = np.log(c)
    for p, kw in ((2.5, {}), (sl.PHI, {"backend": "fixed", "exact_p": "phi"}), (2 + 0.3j, {})):
        a = sl.lifted_escape(g, p, 120, backend=kw.get("backend", "exact"), exact_p=kw.get("exact_p"))
        b = sl.lift_fields(g, p, 120, **kw)
        for key in ("mu", "n", "nw", "nu", "rho", "t", "b"):
            assert np.array_equal(a[key], b[key], equal_nan=True), (p, key)
    mu_p, n_p = sl.principal_escape(c, 2.5, 120)
    f = sl.lift_fields(g, 2.5, 120, rule="principal")
    assert (f["n"] == n_p).mean() > 0.998 and (f["klo"] == 0).all()
    same = f["n"] == n_p
    assert np.nanmedian(np.abs(f["mu"] - mu_p)[same & (n_p > 0)]) < 1e-9
    # the principal rule does not know the sheet of gamma; the lift does
    up = sl.lift_fields(g + 2j * np.pi, 2.5, 120, rule="principal")
    assert np.array_equal(up["n"], f["n"])
    assert (sl.lift_fields(g + 2j * np.pi, 2.5, 120)["n"] != sl.lift_fields(g, 2.5, 120)["n"]).mean() > 0.1
    fc = sl.lift_fields(g, 2.5, 120, rule="c")
    oc = sl.lifted_escape(g, 2.5, 120, anchor="c")
    assert (fc["n"] == oc["n"]).mean() > 0.998
    assert np.abs(fc["klo"]).max() <= 1                             # the sheet of gamma or a neighbour
    # an itinerary on top of the lift: branch_escape plus the new fields
    pr = sl.profile_escape(g, 2.5, 120, index="principal", n_itin=119)
    br = sl.branch_escape(pr["gamma"], 2.5, pr["itin"], 120)
    fi = sl.lift_fields(pr["gamma"], 2.5, 120, itin=pr["itin"])
    for key in ("mu", "n", "rho", "t"):
        assert np.array_equal(br[key], fi[key], equal_nan=True), key
    zero = sl.lift_fields(g, 2.5, 120, itin=np.zeros(g.shape + (5,), dtype=np.int8))
    assert np.array_equal(zero["n"], sl.lift_fields(g, 2.5, 120)["n"])
    row = sl.lift_fields(g[40], 2.5, 60)
    assert row["n"].shape == (96,) and np.array_equal(row["n"], sl.lift_fields(g, 2.5, 60)["n"][40])
    for bad in ({"rule": "nope"}, {"backend": "float"}, {"rule": "c", "itin": np.zeros(g.shape + (3,), dtype=np.int8)},
                {"trap": ("square",)}, {"q_max": -1}):
        with pytest.raises(ValueError):
            sl.lift_fields(g, 2.5, 50, **bad)


def test_lift_fields_potential_and_derivative():
    rng = np.random.default_rng(9)
    for p, kw in ((2.5, {}), (2.0, {}), (sl.PHI, {"backend": "fixed", "exact_p": "phi"})):
        r_min = 2.0 ** (1.0 / (p - 1.0)) + 0.2                      # outside this radius the lift has no seam
        g = np.log(rng.uniform(r_min, r_min + 3.0, 400)) + 1j * rng.uniform(-3.0, 3.0, 400)
        f = sl.lift_fields(g, p, 200, **kw)
        assert (f["n"] > 0).all()
        # the smooth count is the potential
        assert np.abs(f["mu"] - (1.0 - np.log(f["b"].real / sl.ESCAPE_RHO) / math.log(p))).max() < 1e-11
        # db is dB / dgamma
        h = 1e-6
        d = (sl.lift_fields(g + h, p, 200, **kw)["b"] - sl.lift_fields(g - h, p, 200, **kw)["b"]) / (2.0 * h)
        assert np.abs(f["db"] / d - 1.0).max() < 1e-6
        assert np.abs(np.exp(f["lde"]) - f["b"].real / np.abs(f["db"])).max() < 1e-9 * np.exp(f["lde"]).max()
        assert np.abs(np.exp(1j * f["ga"]) - f["db"] / np.abs(f["db"])).max() < 1e-9
    inside = sl.lift_fields(np.array([np.log(0.2 + 0j)]), 2.5, 100)
    assert inside["n"][0] == 0 and np.isnan(inside["lde"][0]) and np.isnan(inside["mu"][0])
    # the derivative survives a depth at which p^n overflows
    deep = sl.lift_fields(np.array([np.log(0.33 + 0.02j)]), 2.5, 1500)
    assert np.isfinite(deep["ga"][0])


def test_lift_fields_previous_level_sheet_index_trap_and_period():
    c, _ = sl.grid_c(0j, 40.0, 16)
    g = np.log(c)
    f = sl.lift_fields(g, 2.5, 50)
    n = f["n"]
    assert n.min() >= 3 and n.max() <= 8              # the far field: escape after a few levels
    # the sheet index is round(Theta / 2 pi), Theta = Im b p^(n-1)
    k = np.round(f["b"].imag * 2.5 ** (n - 1) / (2.0 * np.pi) - f["t"]).astype(np.int64)
    assert np.array_equal(k, f["klo"])
    # tp and kp are the angle and the sheet index one level earlier
    for j, i in ((0, 0), (5, 11), (9, 3)):
        prev = sl.lift_fields(g[j, i:i + 1], 2.5, int(n[j, i]) - 1)
        assert prev["n"][0] == 0 and prev["t"][0] == f["tp"][j, i] and prev["klo"][0] == f["kp"][j, i]
    # mirror law: conjugating c negates the angle and the sheet index
    assert np.array_equal(f["klo"][::-1], -f["klo"]) and np.allclose(f["t"][::-1], -f["t"], atol=1e-12)
    # orbit traps against the classic iteration (integer p: the lift is the classic orbit)
    pts = np.array([0.3 + 0.5j, -0.6 + 0.2j, 0.26 + 0.01j, -1.3 + 0.05j])
    z0 = 0.1 - 0.2j
    tp_ = sl.lift_fields(np.log(pts), 2.0, 60, trap=("point", z0), q_max=0)
    tc_ = sl.lift_fields(np.log(pts), 2.0, 60, trap=("cross",), q_max=0)
    tr_ = sl.lift_fields(np.log(pts), 2.0, 60, trap=("circle", 0.5), q_max=0)
    for q, cc in enumerate(pts):
        z, best = cc, [np.inf, np.inf, np.inf]
        n_esc = int(tp_["n"][q]) or 61
        for m in range(2, min(n_esc, 61)):
            z = z * z + cc
            cross = min(math.hypot(max(abs(z.real) - 1.0, 0.0), z.imag), math.hypot(max(abs(z.imag) - 1.0, 0.0), z.real))
            best = [min(best[0], abs(z - z0)), min(best[1], cross), min(best[2], abs(abs(z) - 0.5))]
        for got, want in zip((tp_["trap"][q], tc_["trap"][q], tr_["trap"][q]), best):
            assert abs(got - want) < 1e-9 * max(1.0, want)
    assert np.isnan(sl.lift_fields(np.log(pts), 2.0, 60)["trap"]).all()
    # the period of z after max_iter
    per = sl.lift_fields(np.log(np.array([0.2 + 0j, -1.1 + 0j, -0.11 + 0.76j, 0.3 + 0.6j])), 2.0, 300)
    assert per["per"].tolist() == [1, 2, 3, 0] and per["n"][3] > 0
    assert (sl.lift_fields(np.log(np.array([0.2 + 0j])), 2.0, 300, q_max=0)["per"] == 0).all()


def test_srgb_band_weight_and_class_pictures():
    v = np.linspace(0.0, 1.0, 101)
    assert np.abs(sl.linear_to_srgb(sl.srgb_to_linear(v)) - v).max() < 1e-12
    assert abs(255.0 * float(sl.linear_to_srgb(0.5)) - 187.5) < 0.1          # half black, half white is 188
    assert float(sl.srgb_to_linear(0.0)) == 0.0 and abs(float(sl.srgb_to_linear(1.0)) - 1.0) < 1e-12
    mu = np.array([np.nan, 4.0, 4.5, 5.0])
    n = np.array([0, 5, 5, 5])
    assert sl.band_weight(mu, n, smooth=False).tolist() == [0.0, 1.0, 0.5, 0.0]
    assert sl.band_weight(mu, n).tolist() == [0.0, 1.0, 0.5, 0.0]
    g, _ = sl.sheet_grid((-3.0, 2.0), (0, 0), 40, 32)
    t = sl.exp_escape(g, 200)
    img = sl.atlas_rgb(t)
    assert img.shape == g.shape + (3,) and img.min() >= 0.0 and img.max() <= 1.0
    om, _ = sl.grid_c(0j, 1.0, 32)
    assert sl.circle_rgb(sl.circle_escape(om, 1.0, 200)).shape == (32, 32, 3)
    cr = sl.count_rgb(np.array([[0, 3], [7, 0]]))
    assert np.allclose(cr[0, 0], sl.BROWN) and np.allclose(cr[1, 1], sl.BROWN)
    c, _ = sl.grid_c(0j, 4.0, 48)
    res = sl.lift_fields(np.log(c), 2 + 0.3j, 200)
    cc = sl.complex_classes(res, np.log(c), 2 + 0.3j, 200)
    assert (cc == 2).mean() > 0.2 and (cc == 3).sum() == 0 and ((cc == 1) == (res["n"] > 0)).all()


def test_colourings_are_continuous_where_the_orbit_is():
    nx = 150
    c, _ = sl.grid_c(0j, 4.0, nx)
    c2, _ = sl.grid_c(0j, 4.0, 2 * nx)
    specs = ({"base": "count"}, {"base": "stripes"}, {"base": "stripes", "odd": True}, {"base": "sheet"},
             {"base": "trap"}, {"base": "count", "shade": "relief"}, {"base": "count", "shade": "de"})

    def scores(p, rule):
        lo = sl.lift_fields(np.log(c), p, 120, rule=rule, trap=("cross",))
        hi = sl.lift_fields(np.log(c2), p, 120, rule=rule, trap=("cross",))
        pl = sl.picture_fields(lo, p, rule, 1.0 / c, 4.0 / nx)
        ph = sl.picture_fields(hi, p, rule, 1.0 / c2, 2.0 / nx)
        return [sl.picture_cut_metric(sl.colour_fields(pl, s, None), sl.colour_fields(ph, s, None)) for s in specs]

    for p in (2.0, 3.0):                      # an integer exponent has no seam in z: no colouring may show one
        got = [m["cut_edges"] for m in scores(p, "lift")]
        assert got[:4] == [0, 0, 0, 0] and got[5:] == [0, 0]
        assert got[4] <= 3                     # an orbit trap draws lines that get thinner than a pixel near the set
    lift, prin = scores(2.5, "lift"), scores(2.5, "principal")
    assert lift[0]["cut_edges"] > prin[0]["cut_edges"]              # the count shows the lift's seams ...
    assert prin[2]["cut_edges"] > 100 and lift[2]["cut_edges"] < 10  # ... an odd angle colouring the principal rule's
    assert prin[1]["cut_edges"] < 10                                # across its cuts the orbit is mirrored: cos hides them
    # shapes, classes, options
    f = sl.lift_fields(np.log(c), 2.5, 120)
    pf = sl.picture_fields(f, 2.5, "lift", 1.0 / c, 4.0 / nx)
    assert set(np.unique(pf["cls"])) <= {0, 1, 2, 4} and (pf["cls"] == sl.CLS_WINDING).any()
    img = sl.colour_fields(pf, {"base": "phase", "shade": "relief"})
    assert img.shape == c.shape + (3,) and np.isfinite(img).all() and img.min() >= 0.0 and img.max() <= 1.0
    assert np.allclose(img[pf["cls"] == sl.CLS_WINDING], sl.BROWN)
    assert np.isnan(sl.colour_fields(pf, None, None)[f["n"] == 0]).all()
    assert np.allclose(sl.colour_fields(pf)[f["n"] > 0], sl.palette(f["mu"])[f["n"] > 0])
    for bad in ({"base": "nope"}, {"shade": "nope"}, {"colour": 1}):
        with pytest.raises(ValueError):
            sl.colour_fields(pf, bad)
    with pytest.raises(ValueError):
        sl.colour_fields(pf, None, "nope")
    # the even sheet colouring is mirror symmetric, the signed one is not
    ev = sl.colour_fields(pf, {"base": "sheet", "even": True}, None)
    od = sl.colour_fields(pf, {"base": "sheet"}, None)
    far = np.abs(c) > 1.7
    assert np.nanmax(np.abs(ev - ev[::-1])[far]) < 1e-9 and np.nanmax(np.abs(od - od[::-1])[far]) > 0.1


def test_picture_cut_metric_is_cut_metric_for_a_field():
    mu_lo, _, _ = sl.scene_principal("A", 100)
    mu_hi, _, _ = sl.scene_principal("A", 200)
    a = sl.cut_metric(mu_lo, mu_hi)
    b = sl.picture_cut_metric(mu_lo, mu_hi, j_min=0.25)
    for key in ("cut_edges", "exterior_edges", "eligible_edges", "candidate_edges"):
        assert a[key] == b[key], key
    assert np.array_equal(a["cut_h"], b["cut_h"]) and np.array_equal(a["cut_v"], b["cut_v"])
    # a planted step in one channel of a smooth picture is found, and nothing else
    y, x = np.mgrid[0:60, 0:80] / 80.0
    y2, x2 = np.mgrid[0:120, 0:160] / 160.0
    lo = np.stack([0.3 + 0.2 * x, 0.5 * y, 0.4 + 0.1 * (x > 0.5)], axis=2)
    hi = np.stack([0.3 + 0.2 * x2, 0.5 * y2, 0.4 + 0.1 * (x2 > 0.5)], axis=2)
    m = sl.picture_cut_metric(lo, hi)
    assert m["cut_edges"] == 60 and m["cut_h"].sum() == 60 and m["cut_v"].sum() == 0
    assert sl.picture_cut_metric(lo[..., :2], hi[..., :2])["cut_edges"] == 0
    with pytest.raises(ValueError):
        sl.picture_cut_metric(lo, hi[:, :100])


def test_roberts_int_is_the_rotation_without_rounding():
    import mpmath as mp

    assert sl.roberts_constants(1, 32) == [sl.HASH_GOLD]                    # Fibonacci hashing
    assert len(sl.roberts_constants(2, 64)) == 2
    with mp.workdps(60):
        g = mp.findroot(lambda x: x ** 3 - x - 1, mp.mpf("1.3"))
        for bits in (32, 64):
            a = sl.roberts_constants(2, bits)
            assert abs(mp.mpf(a[0]) / mp.mpf(2) ** bits - 1 / g) <= mp.mpf(2) ** (-bits - 1)
            assert abs(mp.mpf(a[1]) / mp.mpf(2) ** bits - 1 / g ** 2) <= mp.mpf(2) ** (-bits - 1)
        # the integer sequence is the exact rotation by A / 2^bits
        x = sl.roberts_int(5, 2, 64, start=10 ** 6)
        a = sl.roberts_constants(2, 64)
        for q in range(5):
            for d in range(2):
                assert int(x[q, d]) == ((1 << 63) + (10 ** 6 + q) * a[d]) % (1 << 64)
        exact = float(mp.frac(mp.mpf("0.5") + 10 ** 6 / g))
    assert abs(float(x[0, 0]) / 2.0 ** 64 - exact) < 1e-13
    # adding A again and again is the same sequence
    x64 = sl.roberts_int(1000, 2, 64)
    a64 = np.array(sl.roberts_constants(2, 64), dtype=np.uint64)
    with np.errstate(over="ignore"):
        run = np.uint64(1 << 63) + np.cumsum(np.tile(a64, (1000, 1)), axis=0, dtype=np.uint64)
    assert x64.dtype == np.uint64 and np.array_equal(x64, run)
    assert np.abs(x64 / 2.0 ** 64 - sl.roberts(1000, 2)).max() < 1e-12
    x32 = sl.roberts_int(1000, 2, 32)
    assert x32.dtype == np.uint32 and x32.shape == (1000, 2)
    d32 = np.abs(x32 / 2.0 ** 32 - sl.roberts(1000, 2))
    assert 1e-9 < d32.max() < 1000 * 2.0 ** -33 + 1e-9                       # it drifts by n |A / 2^32 - alpha|
    assert sl.roberts_int(4, 1, 64).shape == (4, 1)
    with pytest.raises(ValueError):
        sl.roberts_int(4, 2, 16)


def test_sample_patterns_and_pixel_offsets():
    g = sl.sample_offsets(16, "grid")
    assert g.shape == (16, 2) and np.allclose(g.mean(axis=0), 0.0) and len(np.unique(g[:, 0])) == 4
    assert np.allclose(sorted(np.unique(g[:, 0])), [-0.375, -0.125, 0.125, 0.375])
    r = sl.sample_offsets(7, "r2")
    assert r.shape == (7, 2) and np.allclose(r[0], 0.0) and r.min() >= -0.5 and r.max() < 0.5
    assert np.allclose(r, sl.roberts(7, 2, start=0) - 0.5)
    assert sl.sample_offsets(3, "white") is None
    for bad in ((5, "grid"), (0, "r2"), (4, "nope")):
        with pytest.raises(ValueError):
            sl.sample_offsets(*bad)
    shape = (40, 50)
    assert sl.pixel_offsets(shape, 2, 4, "r2", None) == tuple(float(v) for v in sl.sample_offsets(4, "r2")[2])
    for sampler, shift in (("r2", "hash"), ("r2", "blue"), ("grid", "hash"), ("white", None)):
        dx, dy = sl.pixel_offsets(shape, 1, 4, sampler, shift, seed=3)
        assert dx.shape == shape and dx.min() >= -0.5 and dx.max() < 0.5 and dy.min() >= -0.5 and dy.max() < 0.5
        assert abs(dx.mean()) < 0.03 and abs(dy.mean()) < 0.03 and abs(np.corrcoef(dx.ravel(), dy.ravel())[0, 1]) < 0.1
    # a shift moves the whole pattern of a pixel: differences between samples are kept (mod 1)
    a = sl.pixel_offsets(shape, 0, 4, "r2", "hash")
    b = sl.pixel_offsets(shape, 3, 4, "r2", "hash")
    want = sl.sample_offsets(4, "r2")[3] - sl.sample_offsets(4, "r2")[0]
    assert np.allclose((b[0] - a[0] - want[0] + 0.5) % 1.0, 0.5) and np.allclose((b[1] - a[1] - want[1] + 0.5) % 1.0, 0.5)
    w0, w1 = sl.pixel_offsets(shape, 0, 4, "white"), sl.pixel_offsets(shape, 1, 4, "white")
    assert abs(np.corrcoef(w0[0].ravel(), w1[0].ravel())[0, 1]) < 0.1
    sx, sy = sl.pixel_shift(shape, "blue")
    assert sx.shape == shape and not np.array_equal(sx, sy)
    assert sl.pixel_shift(shape, None) == (0.0, 0.0)
    with pytest.raises(ValueError):
        sl.pixel_shift(shape, "nope")
    with pytest.raises(ValueError):
        sl.pixel_offsets(shape, 4, 4)


def test_blue_noise_and_r2_masks():
    m = sl.blue_noise_mask(32, seed=1)
    assert m.shape == (32, 32) and np.allclose(np.sort(m.ravel()), (np.arange(1024) + 0.5) / 1024.0)
    assert np.array_equal(m, sl.blue_noise_mask(32, seed=1)) and not np.array_equal(m, sl.blue_noise_mask(32, seed=2))
    fy, fx = np.meshgrid(np.fft.fftfreq(32), np.fft.fftfreq(32), indexing="ij")
    low = np.hypot(fx, fy) < 0.15

    def low_share(mask):
        power = np.abs(np.fft.fft2(mask - mask.mean())) ** 2
        return power[low].sum() / power.sum()

    white = sl.hash01(np.arange(1024).reshape(32, 32))
    assert low_share(m) < 0.01 < 0.03 < low_share(white)            # blue: no low frequencies
    r = sl.r2_mask((32, 32))
    assert r.min() >= 0.0 and r.max() < 1.0 and low_share(r) < 0.01
    assert sl.star_discrepancy_1d(r.ravel()) < 0.01 and sl.star_discrepancy_1d(sl.r2_mask((32, 32), triangle=True).ravel()) < 0.02
    a1, a2 = sl.roberts_alpha(2)
    assert abs(r[3, 5] - (5 * a1 + 3 * a2) % 1.0) < 1e-12 and abs(sl.r2_mask((4, 4), phase=0.25)[0, 0] - 0.25) < 1e-12
    with pytest.raises(ValueError):
        sl.blue_noise_mask(2)


def test_quantise_is_unbiased_with_any_dither():
    v = 100.37 / 255.0
    flat = np.full((96, 96), v)
    assert (sl.quantise(flat) == 100).all() and sl.quantise(flat).dtype == np.uint8
    for d in ("white", "r2", "blue"):
        q = sl.quantise(flat, d)
        assert set(np.unique(q)) == {100, 101}
        assert abs(q.mean() - 100.37) < (0.03 if d == "white" else 0.01), d
    ramp = np.linspace(0.2, 0.3, 256)[None, :] * np.ones((64, 1))
    err = {d: (sl.quantise(ramp, d).astype(float) - 255.0 * ramp) for d in ("none", "white", "r2", "blue")}
    assert abs(np.sqrt((err["none"] ** 2).mean()) - 12 ** -0.5) < 0.02          # rounding: 1 / sqrt(12) of a level
    for d in ("white", "r2", "blue"):
        assert abs(np.sqrt((err[d] ** 2).mean()) - 6 ** -0.5) < 0.03             # a uniform dither: 1 / sqrt(6)
        assert abs(err[d].mean()) < 0.02
    rgb = np.stack([ramp, ramp, ramp], axis=2)
    q3 = sl.quantise(rgb, "r2")
    assert q3.shape == rgb.shape and not np.array_equal(q3[..., 0], q3[..., 1])  # the channels are a third of a turn apart
    assert abs(q3.astype(float).mean(axis=2) - 255.0 * ramp).mean() < 0.2        # so their sum is finer than one channel
    q4 = sl.quantise(ramp, "blue", bits=4)
    assert set(np.unique(q4)) <= {0, 17, 34, 51, 68, 85, 102} and abs(q4.mean() / 255.0 - 0.25) < 0.005
    assert sl.quantise(np.array([[np.nan, 2.0, -1.0]])).tolist() == [[0, 255, 0]]
    with pytest.raises(ValueError):
        sl.quantise(flat, "nope")


def test_png_bytes_and_show_image_keep_every_pixel():
    import io

    from PIL import Image

    img = (np.arange(6 * 8 * 3) % 251).astype(np.uint8).reshape(6, 8, 3)
    back = np.asarray(Image.open(io.BytesIO(sl.png_bytes(img))))
    assert np.array_equal(back[::-1], img)                                       # row 0 is the bottom row
    big = np.asarray(Image.open(io.BytesIO(sl.png_bytes(img, scale=3))))
    assert big.shape == (18, 24, 3) and np.array_equal(big[::3, ::3][::-1], img)
    grey = np.asarray(Image.open(io.BytesIO(sl.png_bytes(np.full((4, 4), 0.5)))))
    assert grey.shape == (4, 4) and (grey == 128).all()
    assert sl.show_image(img) is None


def test_exponent_and_view_grid():
    from fractions import Fraction

    assert sl.exponent(2.5) == (2.5, "exact", Fraction(5, 2))
    assert sl.exponent("7/3")[1:] == ("exact", Fraction(7, 3))
    assert sl.exponent("phi") == (sl.PHI, "fixed", "phi") and sl.exponent("plastic")[2] == "plastic"
    assert sl.exponent("2+0.3i")[0] == 2 + 0.3j and sl.exponent("2+i")[:2] == (2 + 1j, "exact")
    assert sl.exponent(math.sqrt(3.0))[1] == "fixed" and sl.exponent("sqrt3")[1] == "fixed"
    v = sl.view_grid({"kind": "c", "center": [0.5, -0.25], "width": 2.0}, [40, 30])
    c, ext = sl.grid_c(0.5 - 0.25j, 2.0, 40, 30)
    assert np.array_equal(v["zeta"], c) and v["extent"] == ext and v["shape"] == (30, 40) and abs(v["pixel"] - 0.05) < 1e-15
    assert np.allclose(v["gamma"], np.log(c)) and np.allclose(v["dgamma"], 1.0 / c)
    up = sl.view_grid({"kind": "c", "center": [0.5, -0.25], "width": 2.0, "sheet": 2}, [40, 30])
    assert np.allclose(up["gamma"], np.log(c) + 4j * np.pi)
    moved = sl.view_grid({"kind": "c", "center": [0.5, -0.25], "width": 2.0}, [40, 30], (0.5, -0.25))
    assert np.allclose(moved["zeta"] - c, 0.05 * (0.5 - 0.25j))
    arr = sl.view_grid({"kind": "gamma", "re": [-1, 1], "im": [0, 1]}, [20, None], (np.full((10, 20), 0.25), 0.0))
    g, _ = sl.grid_gamma((-1, 1), (0, 1), 20)
    assert arr["shape"] == (10, 20) and np.allclose(arr["zeta"] - g, 0.025) and arr["dgamma"] == 1.0
    sh = sl.view_grid({"kind": "sheets", "re": [-1.4, 0.8], "sheets": [0, 2]}, [30, 16])
    assert sh["shape"] == (48, 30) and np.array_equal(sh["gamma"], sl.sheet_grid((-1.4, 0.8), (0, 2), 30, 16)[0])
    sp = sl.view_grid({"kind": "spiral", "center": [0, 0], "width": 2.0, "x0": -1.25, "dx": 2.0, "gamma_a": 0.75}, [24, 24])
    gs, turn = sl.spiral_gamma(sp["zeta"], 0.75, -1.25, 2.0)
    assert np.array_equal(sp["gamma"], gs, equal_nan=True) and np.array_equal(sp["turn"], turn)
    lam = sl.view_grid({"kind": "lambda", "center": [-0.4, 0.2], "width": 5.0}, [16, 16], p=2.5)
    assert np.allclose(np.exp(1.5 * lam["gamma"]), lam["zeta"])
    ka = sl.view_grid({"kind": "kappa", "re": [-1, 1], "im": [-1, 1]}, [8, 8])
    assert np.allclose(ka["gamma"], np.exp(ka["zeta"])) and np.allclose(ka["dgamma"], ka["gamma"])
    with pytest.raises(ValueError):
        sl.view_grid({"kind": "nope"}, [8, 8])
    with pytest.raises(ValueError):
        sl.view_grid({"kind": "lambda", "center": [0, 0], "width": 1.0}, [8, 8])


def test_render_cache_recolour_and_maps(tmp_path, monkeypatch):
    monkeypatch.setattr(sl, "GALLERY", tmp_path / "gallery")
    prm = {"name": "t", "p": "5/2", "rule": "lift", "size": [48, 40], "samples": 3, "max_iter": 80,
           "colour": {"base": "stripes", "odd": True}}
    a = sl.render(prm)
    b = sl.render(prm)
    assert a["info"]["cache"] == "miss" and b["info"]["cache"] == "hit" and a["info"]["key"] == b["info"]["key"]
    assert a["image"].shape == (40, 48, 3) and a["image"].dtype == np.uint8 and np.array_equal(a["image"], b["image"])
    assert len(list((tmp_path / "gallery").glob("t-*.npz"))) == 1
    # another colouring or dither reads the same fields; another view does not
    c = sl.render(dict(prm, colour={"base": "sheet", "shade": "relief"}, dither="blue"))
    assert c["info"]["cache"] == "hit" and not np.array_equal(c["image"], a["image"])
    assert sl.render_key(dict(prm, colour=None, dither="none", interior="class", name="x")) == a["info"]["key"]
    assert sl.render_key(dict(prm, max_iter=81)) != a["info"]["key"] and sl.render_key(dict(prm, samples=4)) != a["info"]["key"]
    off = sl.render(prm, cache=False)
    assert off["info"]["cache"] == "off" and np.array_equal(off["image"], a["image"])
    # one sample, no shift, no dither: the plain picture of the pixel centres
    one = sl.render(dict(prm, samples=1, shift=None, dither="none", colour=None), cache=False)
    cg, _ = sl.grid_c(0j, 4.0, 48, 40)
    f = sl.lift_fields(np.log(cg), 2.5, 80)
    plain = sl.quantise(sl.colour_fields(sl.picture_fields(f, 2.5, "lift", 1.0 / cg, 4.0 / 48)))
    assert (np.abs(one["image"].astype(int) - plain.astype(int)) <= 1).all() and (one["image"] == plain).mean() > 0.99
    # averaging is in linear light: more samples change a boundary pixel, not a flat one
    assert np.abs(a["linear"] - sl.srgb_to_linear(a["image"] / 255.0)).max() < 0.02
    # the other rules, maps and the hook
    for extra in ({"rule": "principal"}, {"rule": "c", "view": {"kind": "lambda", "center": [-0.4, 0], "width": 5.0}},
                  {"rule": "zform", "ref": {"gamma": [-0.699, 1.501], "orbit": "lift"}, "colour": None},
                  {"p": "phi", "view": {"kind": "sheets", "re": [-2.5, 1.5], "sheets": [0, 1]}, "size": [24, 16]},
                  {"p": "2+0.3i", "colour": None},
                  {"map": "tetration", "view": {"kind": "kappa", "re": [-3, 3.6], "im": [-3.1, 3.1]}, "colour": None},
                  {"map": "circle", "K": 1.0, "view": {"kind": "omega", "center": [0, 0], "width": 1.0}, "colour": None}):
        r = sl.render(dict(prm, samples=1, **extra), cache=False)
        assert r["image"].ndim == 3 and r["image"].shape[2] == 3 and r["image"].std() > 1.0, extra
    calls = []

    def hook(p_, offset, i):
        calls.append(i)
        return sl.render_fields(p_, offset)[0]

    h = sl.render(prm, fields=hook)
    assert calls == [0, 1, 2] and h["info"]["cache"] == "off" and np.array_equal(h["image"], a["image"])
    assert sl.render(dict(prm, fields_id="mine"), fields=hook)["info"]["cache"] == "miss"
    for bad in ({"map": "nope"}, {"samples": 0}, {"colour_spec": 1}, {"rule": "zform"}, {"rule": "nope"}):
        with pytest.raises(ValueError):
            sl.render(dict(prm, **bad), cache=False)


def test_lattice_sampler_has_as_many_columns_and_rows_as_points():
    def min_dist(p):
        d = np.abs(p[:, None, :] - p[None, :, :])
        d = np.minimum(d, 1.0 - d)
        r = np.hypot(d[..., 0], d[..., 1])
        return r[~np.eye(len(p), dtype=bool)].min()

    for s in (5, 8, 13, 21, 34):
        lat = sl.sample_offsets(s, "lattice")
        assert lat.shape == (s, 2) and np.allclose(lat.mean(axis=0), 0.0) and lat.min() >= -0.5 and lat.max() < 0.5
        assert len(np.unique(np.round(lat[:, 0], 12))) == s and len(np.unique(np.round(lat[:, 1], 12))) == s
        assert min_dist(lat) > min_dist(sl.sample_offsets(s, "r2"))             # farther apart than the R2 prefix
    # Fibonacci numbers of points: the Fibonacci lattice (generator F_(k-2), or its mirror image F_(k-1))
    assert sl.lattice_generator(13) in (5, 8) and sl.lattice_generator(21) in (8, 13) and sl.lattice_generator(34) in (13, 21)
    assert [sl.lattice_generator(s) for s in (1, 2, 3)] == [0, 1, 1] and math.gcd(sl.lattice_generator(16), 16) == 1
    assert np.allclose(sl.sample_offsets(1, "lattice"), 0.0)
    dx, dy = sl.pixel_offsets((8, 9), 3, 13, "lattice", None)
    assert (dx, dy) == tuple(float(v) for v in sl.sample_offsets(13, "lattice")[3])
    assert sl.RENDER_DEFAULTS["sampler"] == "lattice" and sl.RENDER_DEFAULTS["shift"] is None
    # an edge along an axis: 13 columns against the 4 of a 4 x 4 grid
    rng = np.random.default_rng(0)
    a = rng.random(20000)

    def edge_rmse(xs):
        covered = ((xs[None, :] + 0.5) < a[:, None]).mean(axis=1)                # the estimate of the coverage a
        return float(np.sqrt(((covered - a) ** 2).mean()))

    assert edge_rmse(sl.sample_offsets(13, "lattice")[:, 0]) < 0.4 * edge_rmse(sl.sample_offsets(16, "grid")[:, 0])
    with pytest.raises(ValueError):
        sl.lattice_generator(0)
