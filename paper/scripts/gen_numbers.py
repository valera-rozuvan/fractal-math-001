#!/usr/bin/env python3
"""Numbers, tables and chart data of the paper, read from ../jupyter-notebook/results/*.json.

Writes (all under paper/generated/):
    numbers.tex        one \\resdef{key}{value} per number that the text uses as \\res{key}
    tables/*.tex       table bodies
    data/*.dat         columns for the pgfplots charts

Python standard library only. A key that the text uses and this script does not define stops
the LaTeX run with "Unknown result key"; a path that a results file does not hold stops this
script. Nothing is typed in by hand except the block MANUAL at the end, which gives its sources.
"""
import json
import math
import re
import sys
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent          # paper/
ROOT = HERE.parent                                     # the repository
NOTEBOOK = ROOT / "jupyter-notebook"                   # the notebook project
RESULTS = NOTEBOOK / "results"
OUT = HERE / "generated"
(OUT / "tables").mkdir(parents=True, exist_ok=True)
(OUT / "data").mkdir(parents=True, exist_ok=True)


def load(name):
    with open(RESULTS / (name + ".json")) as f:
        return json.load(f)


S0, E1, E2, E3, E4, E5, E6, E7, E8, E9, F1, F2 = (load(k) for k in
                                                   ("S0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "F1", "F2"))

NUM = {}                                               # key -> LaTeX
SRC = {}                                               # key -> results file it came from


def put(key, tex, src=None):
    assert key not in NUM, "defined twice: " + key
    NUM[key] = tex
    SRC[key] = src or key.split(".")[0]


# ---------------------------------------------------------------- formats
def I(x):
    """An integer with thin thousands separators."""
    x = int(round(x))
    s = "{:,}".format(abs(x)).replace(",", "{,}")
    return ("-" if x < 0 else "") + s


def F(x, d=2):
    """A fixed number of decimals."""
    s = "%.*f" % (d, x)
    return s.replace("-", "$-$") if s.startswith("-") else s


def FM(x, d=2):
    """A fixed number of decimals, safe in math and text (signed)."""
    return "\\ensuremath{%.*f}" % (d, x)


def P(x, d=1):
    """A share as a percentage."""
    return "%.*f\\,\\%%" % (d, 100.0 * x)


def S(x, d=1):
    """Mantissa and power of ten."""
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10.0 ** e
    if round(abs(m), d) >= 10.0:
        m, e = m / 10.0, e + 1
    return "\\ensuremath{%.*f\\times10^{%d}}" % (d, m, e)


def one(rows, **want):
    hit = [r for r in rows if all(r.get(k) == v for k, v in want.items())]
    assert len(hit) == 1, (want, len(hit))
    return hit[0]


# ---------------------------------------------------------------- constants of the theory (computed, not measured)
def cstar(p):
    return (p - 1.0) / p ** (p / (p - 1.0))


PHI = (1.0 + 5.0 ** 0.5) / 2.0
put("c.cstar.52", F(cstar(2.5), 4), "theory")
put("c.cstar.phi", F(cstar(PHI), 4), "theory")
put("c.rout.52", F(2.0 ** (1.0 / 1.5), 4), "theory")
put("c.rout.phi", F(2.0 ** (1.0 / (PHI - 1.0)), 4), "theory")
put("c.shell.max", F(max(math.exp(-math.cos(th)) * math.sin(th - math.sin(th))
                         for th in (i * math.pi / 200000.0 for i in range(200001))), 4), "theory")

# ---------------------------------------------------------------- S0
put("S0.python", S0["versions"]["python"])
put("S0.numpy", S0["versions"]["numpy"])
put("S0.numba", S0["versions"]["numba"])

# ---------------------------------------------------------------- E1: the principal rule
sc = E1["scenes"]
put("E1.loci.all", I(sum(sc[s]["cut_edges"] for s in "ABC")))
put("E1.loci.on", I(sum(sc[s]["on_predicted_crossing"] for s in "ABC")))
ctl = E1["validation"]["controls"]
put("E1.controls", I(sum(c["roughness_rule"] for c in ctl)))
put("E1.controls.fields", I(len(ctl)))
put("E1.controls.pct", I(sum(c["percentile_rule"] for c in ctl)))
put("E1.controls.none", I(one(E1["validation"]["sensitivity"], setting="no roughness, no cap")["false_total"]))
pc = E1["validation"]["positive_control"]
assert pc["reported_elsewhere"] == 0
put("E1.planted.found", I(pc["found"]))
put("E1.planted.all", I(pc["edges_across_the_step"]))
inel = [1.0 - sc[s]["eligible_edges"] / sc[s]["exterior_edges"] for s in "ABC"]
put("E1.inelig.lo", P(min(inel), 0))
put("E1.inelig.hi", P(max(inel), 0))
ff = [r for r in E1["far_field"] if r["p"] == "2.5" and r["level"] == 2]
near = min((r for r in ff if r["r"] == 1.5), key=lambda r: r["angle_deg"])
far = min((r for r in ff if r["r"] == 100.0), key=lambda r: r["angle_deg"])
put("E1.far.jump.near", F(near["dmu"], 2))
put("E1.far.jump.far", S(far["dmu"], 0).replace("2.\\times", "2\\times"))
put("E1.far.dir100", "\\ensuremath{%.2f^{\\circ}}" % far["angle_deg"])
sym = E1["symmetry"]
put("E1.axis.52.cut", I(sym["p = 2.5 (A)"]["seam_cut_edges"]))
put("E1.axis.52.all", I(sym["p = 2.5 (A)"]["seam_exterior_edges"]))
put("E1.axis.cx.cut", I(sym["p = 2+0.3i"]["seam_cut_edges"]))
put("E1.axis.cx.all", I(sym["p = 2+0.3i"]["seam_exterior_edges"]))

# ---------------------------------------------------------------- E2: centres and monodromy
turn = [l for l in E2["loops_one_turn"] if l["p"] == 2.5 and "dz_next_error" in l and "principal rule" not in l["loop"]]
none = [l for l in E2["loops_one_turn"] if "dz_next_error" not in l and l["p"] == 2.5]
put("E2.loops.turn", I(len(turn)))
put("E2.loops.err", S(max(l["dz_next_error"] for l in turn), 0))
put("E2.loops.none", I(len(none)))
put("E2.loops.none.err", S(max(max(l["relative_change"]) for l in none), 0) if max(max(l["relative_change"]) for l in none) else "exactly zero")
put("E2.order.52", I(E2["orders"]["5/2"]["returns_at"][0]))
put("E2.order.73", I(E2["orders"]["7/3"]["returns_at"][0]))
assert "returns_at" not in E2["orders"]["phi"] or not E2["orders"]["phi"]["returns_at"]
put("E2.order.phi", I(E2["orders"]["phi"]["turns"]))
sl_ = E2["moved_cut"]["slits"]
put("E2.moved.err", S(max(max(abs(s["dz3_over_predicted_min"] - 1), abs(s["dz3_over_predicted_max"] - 1)) for s in sl_), 0))
put("E2.moved.exp.lo", F(min(s["dz3_slope_inner"] for s in sl_), 2))
put("E2.moved.exp.hi", F(max(s["dz3_slope_inner"] for s in sl_), 2))
put("E2.moved.mu", F(max(s["jump_of_mu_max"] for s in sl_), 3))
put("E2.phi.circle.turns", I(max(E2["phi_circles"]["10.0"]["closest_turns"])))
put("E2.near0.52", F(E2["staircases"]["5/2"]["radii"][1], 2))
cA = E2["centres_scene_A"]
put("E2.A.centres", I(sum(r["centres"] for r in cA)))
put("E2.A.own", I(sum(r["own_cut_leaves"] for r in cA)))
put("E2.disc.first", F(cA[0]["disc_radius_median"], 3))
put("E2.disc.last", S(cA[-1]["disc_radius_median"], 1))
com = E2["rules_in_common"][-1]
put("E2.common.level", I(com["level"]))
put("E2.common.principal", I(com["principal"]))
put("E2.common.lift", I(com["lift"]))
put("E2.common.both", I(com["common"]))
g = E2["growth"]
put("E2.growth.principal", F(g["A_principal"]["mean_ratio_last_three"], 1))
put("E2.growth.lift", F(g["A_lift"]["mean_ratio_last_three"], 1))
put("E2.growth.phi", F(g["C_lift"]["mean_ratio_last_three"], 1))
z2 = E2["finder"]["control_integer_p"][0]["zeros_found"]
put("E2.growth.two", F(z2[-1] / z2[-2], 2))
acc = E2["accumulation"]["A"]
put("E2.acc.first", F(acc[0]["median"], 2))
put("E2.acc.first.level", I(acc[0]["level"]))
put("E2.acc.last", F(acc[-1]["median"], 3))
put("E2.acc.last.level", I(acc[-1]["level"]))
nb = E2["lift_centre_neighbourhoods"]
put("E2.lift.centres", I(sum(r["centres"] for r in nb)))
put("E2.lift.escape", I(sum(r["fully_escaping"] for r in nb)))
put("E2.lift.bounded", I(sum(r["fully_bounded"] for r in nb)))

# ---------------------------------------------------------------- E3: the lift
x2, x3 = one(E3["c2_integer_p"], p=2, backend="exact"), one(E3["c2_integer_p"], p=3, backend="exact")
f2, f3 = one(E3["c2_integer_p"], p=2, backend="float"), one(E3["c2_integer_p"], p=3, backend="float")
assert x2["sheets_minus2_to_4_same_escape_index"] and x3["sheets_minus2_to_4_same_escape_index"]
put("E3.c2.pixels", I(x2["pixels"]))
put("E3.c2.same2", I(x2["same_escape_index"]))
put("E3.c2.same3", I(x3["same_escape_index"]))
put("E3.c2.false2", I(f2["false_escapes"]))
put("E3.c2.false3", I(f3["false_escapes"]))
put("E3.c2.trapped", I(x2["interior_trapped_winding_sheet0"][0]))
put("E3.c2.winding", I(x2["interior_trapped_winding_sheet0"][1]))
assert x2["interior_trapped_winding_sheet1"][0] == 0
put("E3.c2.sheet1", I(x2["interior_trapped_winding_sheet1"][1]))
bo = E3["boettcher_p2"]
put("E3.boettcher.re", S(bo["re_b_minus_potential_max"], 0))
put("E3.boettcher.cr", S(bo["cauchy_riemann_residual_max"], 1))
ratios = [s["median_jump_ratio"] for s in bo["seams_by_level"] if 3 <= s["level"] <= 11]
put("E3.boettcher.ratio", F(sum(ratios) / len(ratios), 4))
assert max(abs(r - 1) for r in ratios) < 5e-5
put("E3.boettcher.cut", I(bo["cut_edges_mu"]))
put("E3.boettcher.pairs", I(bo["eligible_edges"]))
circ = [r for r in E3["band"]["p_2.5_circles"] if r["r"] < E3["band"]["c_star_2.5"]]
put("E3.band.circles", I(len(circ)))
put("E3.band.in.trapped", I(sum(r["inside_trapped"] for r in circ)))
put("E3.band.in.total", I(sum(r["inside_band"] for r in circ)))
put("E3.band.out.winding", I(sum(r["outside_winding"] for r in circ)))
put("E3.band.out.total", I(sum(r["outside_band"] for r in circ)))
hz52, hzphi = one(E3["horizon"], p="2.5"), one(E3["horizon"], p="phi")
put("E3.band.steps", I(hz52["steps_outside_band"] + hzphi["steps_outside_band"]))
put("E3.band.shrink", I(hz52["steps_outside_band_that_shrink"] + hzphi["steps_outside_band_that_shrink"]))
put("E3.band.ratio", F(hz52["growth_ratio_median"], 6))
bc = E3["b_by_class"][-1]
put("E3.b.levels", I(bc["levels"]))
put("E3.b.trapped", S(bc["trapped_abs_b_max"], 0))
put("E3.b.winding", S(bc["winding_abs_re_b_max"], 0))
put("E3.b.imag", F(bc["winding_abs_im_b_median_max"][0], 2))
rc = E3["ring_census"]
put("E3.ring.centres", I(sum(r["centres"] for r in rc)))
put("E3.ring.own", I(sum(r["one_own_level_seam"] for r in rc)))
put("E3.ring.next", I(sum(r["two_or_three_next_level"] for r in rc)))
put("E3.reach.max", F(max(r["max_abs_c"] for r in E3["seam_reach"]["by_level"]), 4))
put("E3.reach.bound", F(E3["seam_reach"]["bound_abs_c"], 4))
ray = one(E3["rays"], p="2.5")
put("E3.rays.total", I(ray["rays"]))
put("E3.rays.kept", I(ray["rays"] - ray["rays_given_up_before_departure"]))
put("E3.rays.err", S(ray["max_relative_difference_before_departure"], 0))
put("E3.rays.share", P(ray["share_of_escaping_pixels_before_departure"], 0))
MET = {(r["scene"], r["rule"]): r for r in E3["metric"]["rows"]}
for scene in "ABC":
    for rule, name in (("principal", "principal"), ("z-lift exact", "lift"), ("c-anchored", "c")):
        put("E3.%s.%s.cut" % (scene, name), I(MET[(scene, rule)]["cut_edges"]))
for rule, name in (("principal", "principal"), ("z-lift exact", "lift"), ("c-anchored", "c")):
    r = MET[("A", rule)]
    put("E3.A.%s.seam" % name, I(r["seam_edges_exterior"]))
    put("E3.A.%s.resolved" % name, I(r["seam_edges_eligible"]))
    put("E3.A.%s.seen" % name, I(r["seam_edges_seen"]))
    put("E3.A.%s.esc" % name, P(r["escaped_share"]))
put("E3.A.lift.jump", F(MET[("A", "z-lift exact")]["seam_median_jump"], 2))
va = E3["scene_A_view"]["exact_classes_trapped_radial_winding"]
put("E3.A.trapped", P(va[0], 2))
put("E3.A.winding", P(va[2], 2))
ns = E3["winding_region"]["neighbour_statistics_scene_A"]
put("E3.coh.first", F(ns[0]["neighbour_coherence_of_angle"], 3))
put("E3.coh.first.level", I(ns[0]["levels"]))
put("E3.coh.last", F(ns[-1]["neighbour_coherence_of_angle"], 3))
put("E3.coh.last.level", I(ns[-1]["levels"]))
put("E3.f64.20", P(one(ns, levels=20)["float_equals_exact_share"], 0))
put("E3.f64.30", P(one(ns, levels=30)["float_equals_exact_share"], 1))
put("E3.f64.40", P(one(ns, levels=40)["float_equals_exact_share"], 2))
for tag, hz in (("52", hz52), ("phi", hzphi)):
    put("E3.hor.%s.points" % tag, I(hz["horizon_points"]))
    put("E3.hor.%s.grid" % tag, I(hz["points"]))
    put("E3.hor.%s.median" % tag, I(hz["horizon_minus_winding_min_median_max"][1]))
    assert hz["horizon_points_without_winding"] == 0
bk = [r for r in E3["backends_against_mpmath"] if r["backend"] in ("exact", "fixed")]
put("E3.backend.same", I(sum(r["same_escape_index"] for r in bk)))
put("E3.backend.points", I(sum(r["points"] for r in bk)))
sec = E3["seconds_1200px_200_levels"]
put("E3.sec.exact", F(sec["z-lift exact (5/2)"], 2))
put("E3.sec.principal", F(sec["principal"], 2))
lam = [r for r in E3["c_anchored_lambda_family"] if "points" in r]
assert all(r["same_n_after_shift"] == r["points"] for r in lam)
put("E3.lam.points", I(lam[0]["points"]))
put("E3.lam.dmu", S(max(r["max_d_mu_after_shift"] for r in lam), 0))

# ---------------------------------------------------------------- E4: propagation over a grid
put("E4.levels", I(E4["levels"]))
SB = {r["variant"]: r for r in E4["scoreboard"]}
marched = [r for r in E4["scoreboard"] if r["evaluations_per_pixel"] > 1.5]
trees = [r for r in marched if not r["variant"].startswith(("2n", "4"))]
put("E4.trees", I(len(trees)))
put("E4.seam.min", I(min(r["seam_edges"] for r in trees)))
put("E4.seam.max", I(max(r["seam_edges"] for r in trees)))
put("E4.seam.lift", I(E4["rows"]["lift_seams"]["seam_edges"]))
p1 = E4["rows"]["P1"]
assert p1["of_which_not_the_lift"] == 0 and p1["of_which_not_the_lift_after"] == p1["pixels_after_it"]
put("E4.rows.before", I(p1["pixels_before_the_first_seam"]))
put("E4.rows.after", I(p1["pixels_after_it"]))
put("E4.slits.start", I(E4["rows"]["slits"]["slits_that_start"]))
put("E4.slits.end", I(E4["rows"]["slits"]["slits_that_end"]))
put("E4.esc.principal", P(SB["principal branch (E1)"]["escaped_share"]))
put("E4.esc.lift", P(SB["pointwise lift (E3)"]["escaped_share"]))
put("E4.esc.rays", P(SB["2 rows from infinity"]["escaped_share"]))
put("E4.esc.fmm", P(SB["3b fast marching, key = own distance estimate"]["escaped_share"], 2))
deep = one(E4["depth"]["rows"], tree="inside-out, breadth first", levels_carried=200)
put("E4.esc.inside", P(deep["escaped_share"]))
io = one(E4["inside_out"]["rows"], variant="1 inside-out, breadth first")
assert io["winding_share"] == 0.0
put("E4.inside.bounded", I(io["non_escaping_pixels"]))
put("E4.inside.offband", I(io["bounded_pixels_whose_angle_leaves_the_band"]))
cost = E4["cost"]
put("E4.cost.onestep", P(cost["share_of_edges_with_one_step"]))
put("E4.cost.min", F(min(r["evaluations_per_pixel"] for r in trees), 1))
put("E4.cost.max", F(max(r["evaluations_per_pixel"] for r in trees), 1))
put("E4.cost.factor", F(cost["steps_over_hD_over_tol_median_p10_p90"][0], 2))
md = E4["naive"]["missing_data"]
put("E4.missing.up", I(md["count_jumps_up"]))
put("E4.missing.edges", I(md["tree_edges"]))
put("E4.missing.right", I(md["count_jumps_up"] - md["z_anchored_default_is_wrong"]))
nv = one(E4["naive"]["rows"], variant="2n naive, neighbour known to |z| = 1e20")
put("E4.naive.wrong", I(nv["seams_on_tree_edges"]))
put("E4.naive.share", P(nv["seams_on_tree_edges"] / md["tree_edges"]))
put("E4.naive.pixels", P(nv["same_itinerary_as_the_row_march"]))
put("E4.naivew.wrong", I(one(E4["naive"]["rows"], variant="2w naive on w itself")["seams_on_tree_edges"]))
ip = E4["checks"]["integer_p"]
assert all(r["same_escape_index_as_classic"] == r["pixels"] and r["edges_where_z_differs"] == 0 for r in ip)
put("E4.int.same", I(ip[0]["same_escape_index_as_classic"]))
put("E4.int.pixels", I(ip[0]["pixels"]))

# ---------------------------------------------------------------- E5: reference forms
zf, lf = E5["one_reference"]["forms"]
assert zf["rule"] == "z form" and lf["rule"] == "log form"
for tag, f in (("z", zf), ("log", lf)):
    put("E5.%s.in" % tag, I(f["of_which_equal_to_the_continuation"]))
    put("E5.%s.in.all" % tag, I(f["sub_grid_pixels_no_seam_crossed"]))
    put("E5.%s.out" % tag, I(f["of_which_equal"]))
    put("E5.%s.out.all" % tag, I(f["sub_grid_pixels_seam_crossed"]))
    put("E5.%s.share" % tag, P(f["segment_crosses_no_seam_share"], 1 if tag == "z" else 0))
put("E5.crit.share", P(zf["criterion_region_share"], 2))
vr = E5["validity_radius"]
put("E5.radius.z.refs", I(vr["z_form"]["references"]))
put("E5.radius.z", F(vr["z_form"]["measured_over_pi_over_max_dw_quartiles"][1], 2))
put("E5.radius.z.de", P(vr["z_form"]["measured_over_distance_estimate_quartiles"][1], 0))
put("E5.radius.log", F(vr["log_form"]["measured_over_nearest_centre_quartiles"][1], 2))
FW = {r["variant"]: r for r in E5["test_window"]["rows"]}
put("E5.W.cut.trapped", I(FW["trapped: z form"]["cut_edges"]))
put("E5.W.cut.body", I(FW["principal body: z form"]["cut_edges"]))
put("E5.W.cut.principal", I(FW["positive real, c = 0.3: z form"]["cut_edges"]))
put("E5.W.seam.trapped", I(FW["trapped: z form"]["seam_edges"]))
put("E5.W.seam.body", I(FW["principal body: z form"]["seam_edges"]))
put("E5.W.seam.principal", I(FW["positive real, c = 0.3: z form"]["seam_edges"]))
put("E5.seam.min", I(min(r["seam_edges"] for r in FW.values())))
put("E5.seam.max", I(max(r["seam_edges"] for r in FW.values())))
E5B = {r["variant"]: r for r in E5["scenes"]["B"]["rows"]}
zB = E5B["deepest pixel, c = -0.3996+0.8504i: z form"]
put("E5.B.cut.principal", I(E5B["c = 0.3: z form"]["cut_edges"]))
put("E5.B.cut.zform", I(zB["cut_edges"]))
put("E5.B.esc.zform", P(zB["escaped_share"]))
put("E5.B.esc.principal", P(E5B["c = 0.3: z form"]["escaped_share"]))
rb = [r["rebased_same_as_principal"] for r in E5["data_and_rebasing"]]
put("E5.rebase.min", P(min(rb), 0))
put("E5.rebase.max", P(max(rb), 0))
put("E5.segment.evals", I(E5["one_reference"]["segment"]["evaluations_per_pixel"]))

# ---------------------------------------------------------------- E6: the sheets
ident = [s for e in E6["identity"] for s in e["sheets"]]
put("E6.id.cases", I(len(ident)))
put("E6.id.differs", I(sum(s["n_differs"] for s in ident)))
put("E6.id.pixels", I(E6["identity"][0]["pixels"]))
put("E6.id.z2", S(max(e["z2_identity_max_relative_error"] for e in E6["identity"]), 0))
per = [r for r in E6["sheet_periods"] if "level" in r]
put("E6.per.cases", I(len(per)))
put("E6.per.ok", I(sum(1 for r in per if r["measured"] == r["predicted"] and r["mismatch_at_the_period"] == 0)))
afd = E6["autocorrelation_full_depth"]
put("E6.ac.phi.one", F(dict(map(tuple, afd["phi"]))[1.0], 2))
put("E6.ac.52.first", F(afd["5/2"][0][1], 2))
tw = E6["twists"]
put("E6.r1.err", S(tw["r1_max_error"], 0))
put("E6.r2.err", S(tw["r2_max_error"], 0))
assert tw["r2_matrix"] == [[0, 1], [1, -1]] and tw["N"][-1] == 3000
sd = tw["star_discrepancy_level_1"]
put("E6.disc.phi", F(sd["phi"][-1], 4))
put("E6.disc.sqrt3", F(sd["sqrt3"][-1], 4))
put("E6.disc.random", F(sd["random"][-1], 4))
zc = E6["z_convergence"]
pw = {p: [r["periodic_winding"] for r in zc if r["p"] == p and r["sheet"] >= 1] for p in ("phi", "plastic", "5/2", "3/2", "7/3", "sqrt3")}
put("E6.conv.phi.lo", P(min(pw["phi"]), 0))
put("E6.conv.phi.hi", P(max(pw["phi"]), 0))
put("E6.conv.pl.lo", P(min(pw["plastic"]), 0))
put("E6.conv.pl.hi", P(max(pw["plastic"]), 0))
other = max(max(pw[p]) for p in ("5/2", "3/2", "7/3", "sqrt3"))
put("E6.conv.other", "zero" if other == 0 else P(other, 1))
ax = E6["positive_real_axis_threshold"]["phi"]
assert max(ax) - min(ax) < 1e-9 and len(ax) == 8
put("E6.axis.phi", F(ax[0], 4))
put("E6.family.dev", F(E6["similarity"]["phi"]["family"]["sheets_on_the_curve_max_deviation"], 4))
for tag, key in (("phi", "phi"), ("sqrt3", "sqrt3"), ("plastic", "plastic")):
    put("E6.slope.%s" % tag, F(E6["best_returns"][key][-1]["fit_depth_against_log_p_k"][0], 2))
bm = one(E6["beta_map"], p="5/2")
put("E6.beta.52", ", ".join(str(v) for v in bm["beta_map_levels_1_to_8"]))
assert one(bm["circles"], R=100.0)["cuts_levels_1_to_8"] == bm["beta_map_levels_1_to_8"]
put("E6.beta.52.near", ", ".join(str(v) for v in one(bm["circles"], R=2.0)["cuts_levels_1_to_8"]))

# ---------------------------------------------------------------- E7: tetration, exponentials, complex exponents
put("E7.e1.diff", I(E7["against_E1"]["index_differs"]))
put("E7.e1.pixels", I(E7["against_E1"]["pixels"]))
put("E7.mp.same", I(E7["against_mpmath"]["index_equal"]))
put("E7.mp.points", I(E7["against_mpmath"]["points"]))
pr = E7["precision"]
put("E7.prec.strips", I(pr["sheets"][1] - pr["sheets"][0] + 1))
put("E7.prec.pixels", I(pr["pixels"]))
put("E7.prec.flagged", "no" if pr["flagged"] == 0 else I(pr["flagged"]))
put("E7.prec.maxk", S(pr["largest_sheet_index_non_escaping"]["max"], 1))
cap = E7["capture"]
put("E7.capture.all", I(cap["with_level_below_64"]))
put("E7.capture.ok", I(cap["period_is_level_plus_1"]))
br = {r["branch"]: r for r in E7["branches_c_plane"]}
assert br[1]["pairs_that_differ"] == br[-1]["pairs_that_differ"]
put("E7.seam.k1", I(br[1]["pairs_that_differ"]))
put("E7.seam.pairs", I(br[1]["pairs_across_negative_axis"]))
put("E7.seam.k0", "none" if br[0]["pairs_that_differ"] == 0 else I(br[0]["pairs_that_differ"]))
kc = E7["kappa_chart"]
put("E7.kappa.diff", I(kc["matched_bailout_index_differs"]))
put("E7.kappa.pixels", I(kc["pixels"]))
put("E7.kappa.in.diff", I(kc["inside_index_differs"]))
put("E7.kappa.in.pixels", I(kc["inside_pixels"]))
put("E7.kappa.out", P(kc["outside_index_equal"]))
sbs = E7["side_by_side"]["rows"]
put("E7.side.large", P(one(sbs, side_kappa=1.6)["mismatch_calm"], 0))
put("E7.side.small", P(one(sbs, side_kappa=0.0125)["mismatch_calm"], 2))
st = E7["shell_thron"]
put("E7.period1", ", ".join(I(v) for v in st["period_1_pixels_by_strip"]))
put("E7.period1.maxim", F(st["largest_abs_im_gamma_of_a_period_1_pixel"], 3))
assert abs(st["max_im_gamma_of_the_curve"] - 2.1074) < 1e-4
sa = E7["strips_alike"]
put("E7.strips.ac", F(sa["autocorrelation_whole_sheets"][0], 2))
nbr = dict(zip(sa["neighbours"], sa["index_mismatch_k_k1"]))
put("E7.strips.diff0", P(nbr[0], 0))
put("E7.strips.diff39", P(nbr[39], 1))
for tag, key in (("cx03", "2+0.3i"), ("cx1", "2+i")):
    cx = E7["complex"][key]
    put("E7.%s.principal" % tag, I(cx["cut_edges"]["principal"]))
    put("E7.%s.stuck" % tag, P(cx["lift_classes_body_radial_stuck_other"][2]))
    put("E7.%s.esc.principal" % tag, P(cx["escaping_share"]["principal"]))
    put("E7.%s.esc.lift" % tag, P(cx["escaping_share"]["lift"]))
    put("E7.%s.esc.c" % tag, P(cx["escaping_share"]["c_anchored"]))
cx = E7["complex"]["2+0.3i"]
put("E7.cx03.runaway", I(cx["angle_ran_away_pixels"]))
put("E7.cx03.atc", "all" if cx["of_which_at_c"] == cx["angle_ran_away_pixels"] else I(cx["of_which_at_c"]))
bp = one(cx["sheets"]["band_prediction"], re_lambda_below=-2.0)
put("E7.cx03.band.wrong", I(bp["wrong"]))
put("E7.cx03.band.pixels", I(bp["pixels"]))
spiral_dev = max(abs(v - s_["predicted"]) for s_ in E7["seam_spirals"] for v in s_["slopes"])
put("E7.spiral.dev", F(spiral_dev, 3))
put("E7.spiral.cases", I(sum(1 for s_ in E7["seam_spirals"] if s_["p"]["im"] != 0)))

# ---------------------------------------------------------------- E8: hashes, circle maps, twists
put("E8.id.samples", I(E8["sin_hash_identity"]["samples"]))
put("E8.id.err", S(E8["sin_hash_identity"]["largest_circular_difference"], 1))
ds = E8["distribution"]
put("E8.dist.n", "\\ensuremath{10^{9}}" if abs(ds["n"] - 1e9) < 1e6 else I(ds["n"]))
put("E8.dist.err", S(max(abs(complex(r["measured"]["re"], r["measured"]["im"]) - r["bessel"]) for r in ds["characteristic_function"]), 1))
put("E8.dist.spike", P(one(ds["spikes"], bin_width=0.0001)["excess_below_fract_K"], 1))
put("E8.spec.power", P(E8["spectrum_long"]["sin-hash"]["power_near_lines"], 2))
put("E8.spec.lines", I(E8["spectrum_long"]["lines"]))
put("E8.f32.share", P(E8["float32"][0]["share_of_inputs"], 0))
cd = E8["circle_discrepancy"]
put("E8.circ.d0", F(one(cd["rows"], K=0)["D3000"], 5))
put("E8.circ.d01", F(one(cd["rows"], K=0.1)["D3000"], 4))
put("E8.circ.dhash", F(cd["hash_end_mean_40"], 4))
put("E8.circ.drandom", F(cd["random_mean"], 4))
assert abs(cd["first_order_law"] - 0.116) < 1e-3
flagged = sum(r["flagged"] for r in E8["circle_complex"]["rows"])
put("E8.cc.flagged", "no" if flagged == 0 else I(flagged))
cc5 = E8["circle_components_K05"]
put("E8.cc.centres", I(cc5["centres"]))
put("E8.cc.cusp", I(cc5["with_a_cusp"]))
put("E8.cc.ratio1", F(E8["circle_copy_K2"]["ratio_3_6_12"], 3))
put("E8.cc.ratio2", F(E8["circle_copy_K2"]["ratio_6_12_24"], 3))
hi = E8["hidden_integer"]
put("E8.bits.ok", I(hi["bit_recurrence_holds"]))
put("E8.bits.levels", I(hi["bit_recurrence_levels"]))
put("E8.fringe.diff", I(hi["fringe"]["different_sequences_of_40"]))
put("E8.kbits", I(hi["bits_of_k_at_level_4000"]))
mb = E8["M_all_boundary"]
put("E8.Mall.min", F(min(mb["radius"]), 3))
put("E8.Mall.max", F(max(mb["radius"]), 3))
bs = E8["branch_sets"]
put("E8.Msome.radius", F(bs["M_some_largest_radius"], 2))
put("E8.sets.width", F(bs["window"]["width"], 1))
put("E8.sets.Mall", P(bs["M_all_share"]))
put("E8.sets.Msome", P(bs["M_some_share"]))
assert all(r["M_all_inside"] == r["M_all"] and r["inside_M_some"] == r["pixels"] for r in bs["rules"])
fr = E8["frontier"]
assert fr["depths"] == [200, 1000, 2000]
for tag, sym in (("lift", "lift"), ("walk", "walk")):
    row = one(fr["rows"], symbols=sym)
    for d, v in zip(fr["depths"], row["escaping"]):
        put("E8.fr.%s.%d" % (tag, d), P(v, 2))
put("E8.fr.ceiling", P(fr["ceiling"]))
over = [r["lift_innermost_escape"][-1] - r["M_all_radius"] for r in E8["rays"]]
put("E8.fr.gap.lo", F(min(over), 3))
put("E8.fr.gap.hi", F(max(over), 3))
wh = {r["px"]: r for r in E8["white"]}
for px in (600, 1200, 2400):
    put("E8.fr.corr.%d" % px, F(wh[px]["lift_correlation"], 2))
put("E8.fr.corr.walk", F(wh[600]["walk_correlation"], 3))
put("E8.fr.dim", F(E8["white_dimension"], 1))
PA = {r["profile"]: r for r in E8["profiles"]["scene_A"]}
put("E8.prof.lift", I(PA["lift (T = 0)"]["cut_edges"]))
put("E8.prof.hashrot", I(PA["sheet hash as a rotation (T = h(k))"]["cut_edges"]))
put("E8.prof.noise", I(PA["value noise (T = noise(k + t + 1/2))"]["cut_edges"]))
put("E8.prof.sine1", I(PA["sine twist, K = 1"]["cut_edges"]))
put("E8.prof.principal.diff", I(E9["fields"]["principal_differs"]), "E9")
put("E8.prof.pixels", I(E3["c2_integer_p"][0]["pixels"]), "E3")
fd = E8["fade"]
put("E8.fade.err", S(max(abs(complex(b["measured"]["re"], b["measured"]["im"]) - complex(b["predicted"]["re"], b["predicted"]["im"]))
                         for b in fd["beltrami"]), 0))
put("E8.fade.jump.noise", S(fd["jump_of_w2_across_the_sheet_edge"]["value_noise"], 0))
put("E8.fade.jump.hash", F(fd["jump_of_w2_across_the_sheet_edge"]["sheet_hash"], 3))
j05, j025 = one(E8["julia"]["rows"], c=0.05), one(E8["julia"]["rows"], c=0.025)
put("E8.julia.err", F(j05["first_order_error"], 4))
put("E8.julia.coef", F(j05["first_order_error"] / 0.05 ** 2, 2))
put("E8.julia.ratio", F(j05["first_order_error"] / j025["first_order_error"], 1))
put("E8.julia.polar", F(E8["julia"]["polar_reading_error_c_0.05"], 4))
put("E8.julia.cover", F(E8["julia_cover"]["error_over_c2"], 2))

# ---------------------------------------------------------------- E9: colourings, distance estimate, sampling, dither
PIC_A, PIC_W = E9["scene_A"]["cut_edges"], E9["window"]["cut_edges"]
for tag, col in (("count", "count"), ("relief", "relief"), ("evenstripes", "stripes, even"), ("evensheet", "sheet, even"),
                 ("trap", "trap"), ("oddstripes", "stripes, odd"), ("sheet", "sheet")):
    put("E9.A.%s.principal" % tag, I(PIC_A["%s | principal" % col]["cut_edges"]))
put("E9.mirror.err", S(min(r["residual"] for r in E9["scene_A"]["mirror_identity"]), 0))
de = E9["de"]["lift"]
put("E9.de.upper", "all" if de["E4 window"]["set_or_seam"]["upper"] == 1.0 else P(de["E4 window"]["set_or_seam"]["upper"], 1))
put("E9.de.w.seam", I(de["E4 window"]["classes"]["trapped"]["seam_edges"]))
put("E9.de.w.edges", I(de["E4 window"]["classes"]["trapped"]["edges"]))
put("E9.de.coast.seam", I(de["coast window"]["classes"]["trapped"]["seam_edges"]))
put("E9.de.coast.edges", I(de["coast window"]["classes"]["trapped"]["edges"]))
rows_s = E9["sampling"]["scene"]["rows"]
put("E9.samp.grid", F(rows_s["grid | 16"]["rmse"], 4))
put("E9.samp.r2", F(rows_s["r2, hashed shift | 16"]["rmse"], 4))
put("E9.samp.white", F(rows_s["white | 16"]["rmse"], 4))
put("E9.samp.lattice", F(rows_s["lattice | 13"]["rmse"], 4))
ramp = E9["dither"]["ramp"]
for tag in ("none", "white", "r2", "blue"):
    put("E9.dith.%s" % tag, F(ramp[tag]["blur"][1], 3))
ri = E9["roberts_int"]
put("E9.rob.A32", "\\texttt{%s}" % ri["A32_hex"].upper().replace("0X", "0x"))
dr6 = one(ri["drift"], N=1000000)
put("E9.rob.u64", S(dr6["uint64"], 0))
put("E9.rob.f64", S(dr6["float64"], 0))
put("E9.rob.f32", F(dr6["float32"], 3))

# ---------------------------------------------------------------- F1, F2
ls = F1["listing"]
put("F1.list.points", I(sum(r["points"] for r in ls)))
put("F1.list.same", I(sum(r["same_escape_index"] for r in ls)))
put("F1.list.kpoints", I(sum(r["points"] for r in ls if "same_sheet_index" in r)))
put("F1.list.ksame", I(sum(r["same_sheet_index"] for r in ls if "same_sheet_index" in r)))
put("F1.list.digits", I(max(r.get("digits_of_k", 0) for r in ls)))
scl = F2["facts"]["scales"]["cut_slope"]
put("F2.slope3", FM(scl["3"]["fitted"], 2))
put("F2.slope4", FM(scl["4"]["fitted"], 2))
assert abs(scl["3"]["predicted"] + 4 / 3) < 1e-9 and abs(scl["4"]["predicted"] + 5.5) < 1e-9
cc = one(F2["count_check"], p="2+i")
put("F2.step.before", F(cc["kernel"], 3))
put("F2.step.after", F(cc["principal_count"], 5))

# ---------------------------------------------------------------- lists and remaining values
def L(values):
    """A list of integers as 'a, b, c'."""
    return ", ".join(I(v) for v in values)


chg = E2["orders"]["phi"]["change_after_k_turns"]
close = sorted(range(1, len(chg) + 1), key=lambda k: chg[k - 1])[:4]
put("E2.phi.closest", "$%d$, $%d$, $%d$ and $%d$" % tuple(close))
CIR = {(c["p"], c["r"]): c for c in E2["circles"]}
put("E2.circ.52.far.turns", L(CIR[("5/2", 10.0)]["turns"][1:]))
put("E2.circ.52.far.wind", L(CIR[("5/2", 10.0)]["winding"][1:]))
put("E2.circ.52.near.turns", I(max(CIR[("5/2", 0.2)]["turns"][1:])))
assert len(set(CIR[("5/2", 0.2)]["turns"][1:])) == 1 and len(set(CIR[("7/3", 0.2)]["turns"][1:])) == 1
put("E2.circ.73.far.turns", L(CIR[("7/3", 10.0)]["turns"][1:]))
put("E2.circ.73.far.wind", L(CIR[("7/3", 10.0)]["winding"][1:]))
put("E2.circ.73.near.turns", I(max(CIR[("7/3", 0.2)]["turns"][1:])))
soc = {r["r"]: r for r in E2["seams_on_circles"]}
put("E2.soc.principal", "$%d$, $%d$ and $%d$" % (soc[2.0]["principal"], soc[3.0]["principal"], soc[10.0]["principal"]))
assert soc[2.0]["lift"] == soc[3.0]["lift"] == soc[10.0]["lift"] == 0
put("E3.band.phi.edge", F(E3["band"]["phi_trapped_im_gamma_range_at_left_edge"][1], 4))
put("E3.band.phi.pred", F(E3["band"]["phi_band_edge"], 4))
acr = [r for r in E6["autocorrelation"] if r["rule"] == "lift" and r["p"] in ("5/2", "3/2", "7/3")]
put("E6.acr.cases", I(len(acr)))
put("E6.acr.ok", I(sum(1 for r in acr if abs(r["first_lag"] - r["predicted"]) < 1e-9)))
mr = E8["circle_copy_K2"]["mandelbrot_ratios"]
put("E8.cc.mandel1", F(mr[0], 3))
put("E8.cc.mandel2", F(mr[1], 3))

# ---------------------------------------------------------------- MANUAL: stated in the notebook's prose, not held by a results file
# jupyter-notebook/entries/E2.py, "Results 7": the sheet of w_3 in the four sectors around the centre 2 pi i / 3.
put("E2.sectors", "$k=2$, $3$ and $1$", "jupyter-notebook/entries/E2.py")
# jupyter-notebook/entries/E1.py, "Results 3": direction of the level-2 locus at |c| = 1e4 for p = 5/2.
put("E1.far.dir1e4", "\\ensuremath{72.00^{\\circ}}", "jupyter-notebook/entries/E1.py")
# jupyter-notebook/entries/E2.py, "Results 7": the jump law was checked on 200 rings.
put("E2.moved.rings", "200", "jupyter-notebook/entries/E2.py")
# jupyter-notebook/results/E4.json, scoreboard: the lift's seam edges by side codes on scene W.
put("E4.seam.lift.codes", I(SB["pointwise lift (E3)"]["seam_edges_by_side_codes_40_levels"]), "E4")

# ================================================================ tables
def write(rel, text):
    path = OUT / rel
    path.write_text(text)
    return path


# ---- scene W: every rule (jupyter-notebook/results/F1.json, table_B) ------------------------------
LABEL = {
    "principal": "principal", "c-anchored": "$c$-anchored", "lift (z-anchored)": "lift",
    "rays from infinity (rows)": "rays from infinity (rows)", "columns from below": "columns from below",
    "rows, one evaluation (naive)": "rows, one evaluation per pixel",
    "inside-out, breadth first": "inside-out, breadth first",
    "inside-out, distance estimate first": "inside-out, distance estimate first",
    "flood in the order of the lift's count": "flood, order of the lift's count",
    "flood in the order of the lift's distance estimate": "flood, order of the lift's distance estimate",
    "fast marching, key = own count": "fast marching, own count",
    "fast marching, key = own distance estimate": "fast marching, own distance estimate",
    "hybrid, budget 1": "rows with a step budget of 1", "hybrid, budget 256": "rows with a step budget of 256",
    "z form, exterior reference": "$z$-form, exterior reference",
    "z form, reference further in": "$z$-form, reference further in",
    "z form, trapped reference": "$z$-form, trapped reference",
    "z form, reference in the principal body": "$z$-form, reference in the principal body",
    "z form from $c = 0.3$": "$z$-form from $c=0.3$ (the principal rule)",
    "log form, exterior reference": "log-form, exterior reference",
    "log form, reference further in": "log-form, reference further in",
    "log form, trapped reference": "log-form, trapped reference",
    "log form, reference in the principal body": "log-form, reference in the principal body",
    "log form from $c = 0.3$": "log-form from $c=0.3$ (the lift)",
    "index rule: hash of the sheet": "index rule: hash of the sheet",
    "twist: hash of the sheet": "twist: hash of the sheet",
    "twist: value noise": "twist: value noise",
    "twist: sine, $K = 1$": "twist: sine, $K=1$",
    "twist: sine, $K = 4$": "twist: sine, $K=4$",
}
KIND = {"pointwise": "Pointwise rules", "propagated": "Propagated over the grid", "reference": "Anchored to a reference orbit",
        "profile": "Index rules and twists"}
lines = ["\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
         "Rule & Cut edges & Seam edges in use & Escaping & Evaluations\\\\"]
last = None
for r in F1["table_B"]:
    if r["rule"] not in LABEL:                       # the three static pictures: no eligible edges, no score
        continue
    if r["kind"] != last:
        lines.append("\\midrule")
        lines.append("\\multicolumn{5}{@{}l}{\\emph{%s}}\\\\" % KIND[r["kind"]])
        last = r["kind"]
    seam = I(r["seam_edges_in_use"]) if r["seam_edges_in_use"] is not None else "--"
    ev = "1" if r["evaluations"] == 1 else F(r["evaluations"], 1)
    lines.append("%s & %s & %s & %s & %s\\\\" % (LABEL[r["rule"]], I(r["cut_edges"]), seam,
                                                P(r["escaping"], 2 if r["escaping"] > 0.999 else 1), ev))
lines += ["\\bottomrule", "\\end{tabular}"]
write("tables/window.tex", "\n".join(lines) + "\n")

# ---- cut edges by colouring and rule (jupyter-notebook/results/E9.json) ----------------------------
COLS = (("count", "escape count"), ("relief", "relief of the potential"), ("stripes, even", "stripes, even"),
        ("sheet, even", "sheet index, even"), ("trap", "bounded trap"), None,
        ("stripes, odd", "stripes, odd"), ("sheet", "sheet index, signed"))
RA = ("lift", "principal", "c")
RW = ("lift", "principal", "c-anchored", "rays", "z form")


def cell(src, col, rule):
    k = "%s | %s" % (col, rule)
    return I(src[k]["cut_edges"]) if k in src else "--"


lines = ["\\begin{tabular}{@{}lrrrcrrrrr@{}}", "\\toprule",
         " & \\multicolumn{3}{c}{Scene A} & & \\multicolumn{5}{c}{Scene W}\\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(l){6-10}",
         "Colouring & lift & principal & $c$-anch. & & lift & principal & $c$-anch. & rays & $z$-form\\\\", "\\midrule"]
for c in COLS:
    if c is None:
        lines.append("\\addlinespace")
        continue
    lines.append("%s & %s & & %s\\\\" % (c[1], " & ".join(cell(PIC_A, c[0], r) for r in RA), " & ".join(cell(PIC_W, c[0], r) for r in RW)))
lines += ["\\bottomrule", "\\end{tabular}"]
write("tables/parity.tex", "\n".join(lines) + "\n")

# ---- the sine hash against its Bessel laws (jupyter-notebook/results/E8.json) ---------------------
ech = {r["lag"]: r for r in E8["echoes"]["rows"]}
lines = ["\\begin{tabular}{@{}rrrrr@{}}", "\\toprule",
         " & \\multicolumn{2}{c}{mean of $\\ee^{2\\pi\\ii(h_{n+\\ell}-h_n)}$} & \\multicolumn{2}{c}{mean of $\\ee^{2\\pi\\ii(h_{n+\\ell}+h_n)}$}\\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(l){4-5}",
         "Lag $\\ell$ & measured & $J_0(4\\pi K\\abs{\\sin\\frac\\ell2})$ & measured & $J_0(4\\pi K\\abs{\\cos\\frac\\ell2})$\\\\", "\\midrule"]
for lag in (1, 2, 22, 355, 710, 104348, 208696):
    r = ech[lag]
    lines.append("%s & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%+.4f$\\\\" % (I(lag), r["difference"]["re"], r["difference_bessel"], r["sum"]["re"], r["sum_bessel"]))
lines += ["\\bottomrule", "\\end{tabular}"]
write("tables/echoes.tex", "\n".join(lines) + "\n")

# ================================================================ chart data
# ---- monodromy: change of z_3 after k turns, and turns until z_n returns against |c| ---------------
o = E2["orders"]
rows = ["k v52 v73 vphi"]
for k in range(1, 35):
    def v(key):
        a = o[key]["dz3_over_z2p"]
        return "%.6f" % a[k - 1] if k <= len(a) else "nan"
    rows.append("%d %s %s %s" % (k, v("5/2"), v("7/3"), v("phi")))
write("data/monodromy_turns.dat", "\n".join(rows) + "\n")
stc = E2["staircases"]["5/2"]
radii, turns = stc["radii"], stc["turns"]
r_end = 4.0
rows = ["r z3 z4 z5 z6"]
for i, r in enumerate(radii):
    rows.append("%.6f %d %d %d %d" % (r, turns[i][2], turns[i][3], turns[i][4], turns[i][5]))
rows.append("%.6f %d %d %d %d" % (r_end, turns[-1][2], turns[-1][3], turns[-1][4], turns[-1][5]))
write("data/monodromy_stairs.dat", "\n".join(rows) + "\n")

# ---- the horizon: levels after leaving the band; blind depth of double precision --------------------
PVAL = {"2": 2.0, "2.5": 2.5, "3": 3.0, "3.7": 3.7, "phi": PHI, "plastic": 1.3247179572447460, "7/3": 7.0 / 3.0}
rows = ["p lo med hi"]
for hz in (hz52, hzphi):
    lo, med, hi_ = hz["horizon_minus_winding_min_median_max"]
    rows.append("%.6f %d %.1f %d" % (PVAL[hz["p"]], lo, med, hi_))
write("data/horizon_after_band.dat", "\n".join(rows) + "\n")
rows = ["p depth"]
for k, v_ in sorted(E3["float64_safe_depth"].items(), key=lambda kv: PVAL[kv[0]]):
    rows.append("%.6f %d" % (PVAL[k], v_))
write("data/horizon_safe_depth.dat", "\n".join(rows) + "\n")

# ---- seams against tears: one point per rule on scene W ----------------------------------------------
STYLE = {"pointwise": ("cblue", "*"), "propagated": ("corange", "square*"), "reference": ("caqua", "triangle*")}
plots = ["% Written by scripts/gen_numbers.py from jupyter-notebook/results/F1.json (figure_points). Do not edit."]
for kind in ("propagated", "reference", "pointwise"):
    colour, mark = STYLE[kind]
    for full in (True, False):
        pts = [r for r in F1["figure_points"] if r["kind"] == kind and (r["escaping"] > 0.8) == full]
        if not pts:
            continue
        opts = "only marks, mark=%s, mark size=2.6pt, draw=%s, fill=%s, line width=0.9pt" % (mark, colour, colour if full else "white")
        plots.append("\\addplot[%s] coordinates {%s};" % (opts, " ".join("(%d,%d)" % (r["seam_edges_in_use"], r["cut_edges"]) for r in pts)))
FP = {r["rule"]: r for r in F1["figure_points"]}
for rule, label, anchor in (("principal", "principal", "west"), ("c-anchored", "$c$-anchored", "west"), ("lift (z-anchored)", "lift", "south"),
                            ("rays from infinity (rows)", "rays from infinity", "west"),
                            ("fast marching, key = own distance estimate", "fast marching", "north west"),
                            ("inside-out, breadth first", "inside-out", "south east"),
                            ("z form, reference in the principal body", "$z$-form, bounded reference", "east")):
    r = FP[rule]
    plots.append("\\node[anchor=%s, font=\\scriptsize, inner sep=4pt] at (axis cs:%d,%d) {%s};" % (anchor, r["seam_edges_in_use"], r["cut_edges"], label))
write("chart_seams_cuts.tex", "\n".join(plots) + "\n")

# ---- the Julia set of z^2 + c over the external angle, against the first-order formula -------------
# Computed here (not read from results): backward iteration along the external angle, in double precision.
import cmath as _cm


def julia_point(theta_turns, c, depth=48):
    """The point of the Julia set of z^2 + c with the external angle theta (in turns), by pulling back
    exp(2 pi i 2^n theta) along the preimages that stay next to the angle."""
    ang = [2.0 * math.pi * ((theta_turns * 2 ** n) % 1.0) for n in range(depth + 1)]
    z = _cm.exp(1j * ang[-1])
    for n in range(depth - 1, -1, -1):
        r = _cm.sqrt(z - c)
        z = r if (r * _cm.exp(-1j * ang[n])).real > 0 else -r
    return z


cJ = 0.05
rows = ["theta exact first"]
for i in range(0, 1025):
    t = i / 1024.0
    exact = abs(julia_point(t, cJ)) - 1.0
    first = -cJ * sum(2.0 ** (-n) * math.cos(2.0 * math.pi * ((t * 2 ** n) % 1.0)) for n in range(1, 40))
    rows.append("%.6f %.6f %.6f" % (t, exact, first))
write("data/julia_first_order.dat", "\n".join(rows) + "\n")

# ================================================================ numbers.tex
out = ["% Written by scripts/gen_numbers.py from ../jupyter-notebook/results/*.json. Do not edit."]
for key in sorted(NUM):
    out.append("\\resdef{%s}{%s}%% %s" % (key, NUM[key], SRC[key]))
write("numbers.tex", "\n".join(out) + "\n")

# Every key that the text asks for must be defined (LaTeX would stop on it; this says so earlier).
used = set()
for tex in sorted((HERE / "sections").glob("*.tex")) + sorted((HERE / "tikz").glob("*.tex")):
    used |= set(re.findall(r"\\res\{([^}]*)\}", tex.read_text()))
missing = sorted(used - set(NUM))
unused = sorted(set(NUM) - used)
print("gen_numbers.py: %d numbers, 3 tables, %d data files, 1 chart; used in the text: %d; defined and unused: %d"
      % (len(NUM), len(list((OUT / "data").glob("*.dat"))), len(used), len(unused)))
if missing:
    print("gen_numbers.py: the text uses keys that are not defined:\n  " + "\n  ".join(missing), file=sys.stderr)
    sys.exit(1)
