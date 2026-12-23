# %% [markdown]
# # Part 3. Final suggested solution
#
# Part 2 ran nine experiments. This part draws them together: the answer to the question of the chat, how each claim of Part 1 fared, every approach side by side, the algorithm that is suggested, its parameters, and what stays open.
#
# Nothing is measured here that Part 2 did not measure. The tables below are built by code from the results files that the sessions wrote; where a table wants a number that no session produced, the cell shows a dash and section 3.6 lists it. Two small computations are added, and both are checks of a statement, not evidence: a plain-Python listing of the algorithm run against the compiled kernels (3.4), and six small pictures made from the final parameter sets (3.5).
#
# ## 3.1 The answer
#
# The chat (screenshot 0.1) asks whether a fractal of a function with branch cuts can be drawn "branch consistent": every pixel on the same branch as its neighbours. The answer has three layers.
#
# **1. For tetration and the exponential, the fractals the chat was looking at, there is nothing to fix.** Written for $w = \log z$, the map $z \mapsto c^z$ is $w \mapsto \gamma\,e^{w}$ with $\gamma = \log c$: an entire function with no logarithm in it. The sheet index of $z_n$ can be read off and is never used again. So no branch is chosen after the first step, float64 is enough, and no pixel is at odds with its neighbour. The cut on the negative real axis of the c-plane picture is the edge of the chart $c = e^{\gamma}$, and the other branches of $c^z$ are the other strips of $\gamma$ (E7, claim C7).
#
# **2. For $z \mapsto z^p + c$ with a non-integer $p$, no branch-consistent picture exists.** The zeros of $z_n(c)$ are branch points: one turn around one of them changes $z_{n+1}$ by $(e^{2\pi i p} - 1)\,z_n^p$ (E2). Every choice of branch therefore has seams. That holds for every pointwise rule (E1, E3), for every order in which a branch is propagated from pixel to pixel (E4), for every reference orbit of a perturbation scheme (E5) and for every twist profile (E8). A seam can be moved, and moving it changes the picture, because beyond the first seam the branch points themselves depend on the branch. All rules agree far out and deep inside: beyond $\lvert c\rvert = 2^{1/(p-1)}$ every branch escapes, and on the set $M_{\text{all}}$ none does (E8). What can be chosen is where the seams go, which set is drawn in between, and whether the colouring shows the seams.
#
# **3. What is suggested.** Iterate on the cover and keep the sheet index as an exact integer; choose the branch by a pointwise rule; colour with fields that are continuous wherever the orbit is; and choose the parity of the colouring on purpose.
#
# - The default rule is the **lift**: each power is taken on the sheet the orbit is on. It is the analytic continuation from infinity up to its first seam, has no seam at all beyond $\lvert c\rvert = 2^{1/(p-1)}$, and has the fewest seams of the pointwise rules inside. It is the pointwise rule with by far the fewest cuts under a colouring that is odd in the angle or lives on the cover. Its price: its seams tear the escape count, and its non-escaping set is not the classic one.
# - The **principal rule with a colouring that is even in the angle** is the choice when the classic set is wanted. Its cuts are mirrors, $z^- = \overline{z^+} + 2i\operatorname{Im}c$, and an even colouring does not see a mirror.
# - The **c-anchored rule** is one picture in $\lambda = c^{\,p-1}$, without sheets. It looks clean under the escape count and under a bounded trap, and under nothing else.
# - A **reference form** (the z form from a bounded reference) selects the branch of the body in a zoom. Branches propagated over the grid are available and none of them is a default. A twist profile is not a parameter.
# - The picture is drawn by `sl.render(params)`: a rank-1 lattice of samples, the mean in linear light, an R2 dither, PNG (E9).
#
# Sections 3.2 and 3.3 give the evidence, 3.4 the algorithm, 3.5 its parameters, 3.6 the limits. The first cell lists the results files that everything below is read from.

# %%
# Part 3 measures nothing new: every number in its tables is read from the results files that the sessions wrote.
from fractions import Fraction

IDS = ("S0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9")
RES = {k: sl.load_result(k) for k in IDS}
S0, E1, E2, E3, E4, E5, E6, E7, E8, E9 = (RES[k] for k in IDS)
F1 = {"session": "F1", "date": "2026-12-23"}
GAPS = []                                   # cells of a table for which no results file holds a number
TWO_PI = 2.0 * math.pi


def n0(x):
    """An integer with thousands separators."""
    return "{:,}".format(int(round(x)))


def pc(x, d=1):
    """A share as a percentage."""
    return "%.*f %%" % (d, 100.0 * x)


def sci(x):
    """A small number as mantissa and power of ten."""
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    return "$%.1f\\times10^{%d}$" % (x / 10.0 ** e, e)


def one(rows, **want):
    """The one dict of a list whose items match."""
    hit = [r for r in rows if all(r.get(k) == v for k, v in want.items())]
    assert len(hit) == 1, (want, len(hit))
    return hit[0]


def gap(table, row, column):
    """A cell without a number on disk: shown as a dash and listed in section 3.6."""
    GAPS.append({"table": table, "row": row.replace(" ²", "").replace(" ³", "").replace("$", ""), "column": column})
    return "—"


def table(header, rows):
    """Show a markdown table; returns its text."""
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    text = "\n".join(lines)
    display(Markdown(text))
    return text


_ = table(["Results file", "Written", "Blocks", "What it holds"],
          [["`results/%s.json`" % k, RES[k].get("date", ""), len(RES[k]), what] for k, what in (
              ("S0", "first evidence for C2, tooling check"),
              ("E1", "principal-rule baselines of scenes A to D, validation of the cut metric, far field"),
              ("E2", "centres, monodromy, loops, circles"),
              ("E3", "backends, horizon, the two lifts, seam reach, classes"),
              ("E4", "fourteen ways to propagate a branch: scoreboard, cost, missing data"),
              ("E5", "reference forms: identities, validity, ten scored pictures, rebasing"),
              ("E6", "sheets as twists, periods, Roberts identities, best returns, Pisot"),
              ("E7", "tetration on the cover, charts, strips, complex exponents"),
              ("E8", "sin-hash, circle map, hidden integer, M_all and M_some, twist profiles, Julia formula"),
              ("E9", "fields, colourings by parity, distance estimate, sampling, dither, integer add, pipeline"))])
print("%d results files, %d blocks of numbers; Part 3 adds none" % (len(RES), sum(len(v) for v in RES.values())))

# %% [markdown]
# ## 3.2 Claims scoreboard
#
# The nine claims of section 1.4 were written before any code existed. The table gives each one its verdict, the numbers behind the verdict as they stand in the results files, and the way the claim has to be read now. The wording of a claim is in section 1.4; the argument is in the entry named in the last column.

# %%
# Claims scoreboard. The verdicts are those of the entries; the numbers are read from disk.
SCORE = []


def claim(cid, tested, verdict, evidence, reading):
    SCORE.append({"claim": cid, "tested_in": tested, "verdict": verdict, "evidence": evidence, "how_to_read_it_now": reading})


# C1
cf_err = max(abs(complex(r["measured"]["re"], r["measured"]["im"]) - r["bessel"]) for r in E8["distribution"]["characteristic_function"])
e710, e355 = one(E8["echoes"]["rows"], lag=710), one(E8["echoes"]["rows"], lag=355)
claim("C1", "E8", "confirmed in every clause",
      "identity to %s on %s samples; on %s integers the characteristic function is $J_0(2\\pi jK)$ to %s; echoes %+.4f at the lag 710 and %+.4f at 355 (Bessel values %+.4f, %+.4f); "
      "%s spectral lines hold %s of the power; in float32 the hash is a multiple of 1/256 on %s of the inputs. Circle map: star discrepancy of 3,000 points %.5f at $K = 0$ (Roberts) "
      "and %.4f at the hash end (random numbers %.4f). Value noise: $w_2$ jumps by %s across a sheet edge, the plain hash by %.3f"
      % (sci(E8["sin_hash_identity"]["largest_circular_difference"]), n0(E8["sin_hash_identity"]["samples"]), n0(E8["distribution"]["n"]), sci(cf_err),
         e710["difference"]["re"], e355["sum"]["re"], e710["difference_bessel"], e355["sum_bessel"], n0(E8["spectrum_long"]["lines"]),
         pc(E8["spectrum_long"]["sin-hash"]["power_near_lines"], 2), pc(E8["float32"][0]["share_of_inputs"]), E8["circle_discrepancy"]["rows"][0]["D3000"],
         E8["circle_discrepancy"]["hash_end_mean_40"], E8["circle_discrepancy"]["random_mean"], sci(E8["fade"]["jump_of_w2_across_the_sheet_edge"]["value_noise"]),
         E8["fade"]["jump_of_w2_across_the_sheet_edge"]["sheet_hash"]),
      "Because the sin-hash is the phase of a smooth function it is not a hash: a Bessel distribution, echoes at the numerators of the convergents of $\\pi$, a line spectrum. "
      "As a twist its two versions cannot be told apart.")

# C2
x2, x3 = one(E3["c2_integer_p"], p=2, backend="exact"), one(E3["c2_integer_p"], p=3, backend="exact")
f2, f3 = one(E3["c2_integer_p"], p=2, backend="float"), one(E3["c2_integer_p"], p=3, backend="float")
s2, s3 = S0["c2_first_evidence"][0], S0["c2_first_evidence"][1]
claim("C2", "S0, E3", "confirmed",
      "S0, inside the safe depth: %s of %s random points ($p = 2$, %d levels) and %s of %s ($p = 3$, %d levels). E3, exact sheet index, 200 levels: %s of %s pixels for $p = 2$ and %s of %s for $p = 3$, "
      "the same escape index on the sheets $-2$ to 4: %s. Float64 lets %s and %s interior pixels escape, %s and %s of them flagged. $\\operatorname{Re}B$ equals the potential to %s"
      % (n0(s2["same_escape_index"]), n0(s2["points"]), s2["depth"], n0(s3["same_escape_index"]), n0(s3["points"]), s3["depth"], n0(x2["same_escape_index"]), n0(x2["pixels"]),
         n0(x3["same_escape_index"]), n0(x3["pixels"]), "yes" if x2["sheets_minus2_to_4_same_escape_index"] and x3["sheets_minus2_to_4_same_escape_index"] else "NO",
         n0(f2["false_escapes"]), n0(f3["false_escapes"]), n0(f2["false_escapes_flagged"]), n0(f3["false_escapes_flagged"]), sci(E3["boettcher_p2"]["re_b_minus_potential_max"])),
      "$B$ is the Böttcher coordinate where the lift has no seam; across a seam of level $m$ its imaginary part is off by exactly $2\\pi/2^{m-1}$. Float64 is not the lift beyond the horizon.")

# C3
on_pred = sum(E1["scenes"][s]["on_predicted_crossing"] for s in "ABC")
all_cut = sum(E1["scenes"][s]["cut_edges"] for s in "ABC")
ctrl = sum(c["roughness_rule"] for c in E1["validation"]["controls"])
reach = max(r["max_abs_c"] for r in E3["seam_reach"]["by_level"])
ray = E3["rays"][0]
cen = sum(r["centres"] for r in E3["ring_census"])
MET = {(r["scene"], r["rule"]): r for r in E3["metric"]["rows"]}
claim("C3", "E1, E3, E9", "confirmed with three corrections",
      "Principal rule: %s of %s cut edges of scenes A to C lie on a predicted locus $z_n \\in \\mathbb{R}^-$, and %d on %d integer-$p$ fields. Lift: no seam beyond $\\lvert c\\rvert = %.4f$ "
      "(bound $2^{1/(p-1)} = %.4f$); equal to the continuation from infinity to %s on %d of %d rays up to the first seam (%s of the escaping pixels of scene A); one seam of its own level into %d of %d centres, "
      "2 or 3 of the next level out of %d. Cut edges A / B / C: principal %s / %s / %s, lift %s / %s / %s. The principal cut is a mirror, $z^- = \\overline{z^+} + 2i\\operatorname{Im}c$, to %s"
      % (n0(on_pred), n0(all_cut), ctrl, len(E1["validation"]["controls"]), reach, E3["seam_reach"]["bound_abs_c"], sci(ray["max_relative_difference_before_departure"]),
         ray["rays"] - ray["rays_given_up_before_departure"], ray["rays"], pc(ray["share_of_escaping_pixels_before_departure"]), sum(r["one_own_level_seam"] for r in E3["ring_census"]), cen,
         sum(r["two_or_three_next_level"] for r in E3["ring_census"]), n0(MET[("A", "principal")]["cut_edges"]), n0(MET[("B", "principal")]["cut_edges"]), n0(MET[("C", "principal")]["cut_edges"]),
         n0(MET[("A", "z-lift exact")]["cut_edges"]), n0(MET[("B", "z-lift exact")]["cut_edges"]), n0(MET[("C", "z-lift exact")]["cut_edges"]),
         sci(max(r["residual"] for r in E9["scene_A"]["mirror_identity"]))),
      "(1) \"Short arcs\": the seams of the lift form trees that join the centres to each other and to $c = 0$, all inside $\\lvert c\\rvert = 2^{1/(p-1)}$. "
      "(2) \"Run to infinity\": in the orbit, as a reflection; in a picture only under a colouring that is odd in the angle. "
      "(3) \"The true analytic continuation\": shown up to the first seam on each ray, not beyond.")

# C4
turn = [l for l in E2["loops_one_turn"] if l["p"] == 2.5 and "dz_next_error" in l]
none = [l for l in E2["loops_one_turn"] if "dz_next_error" not in l]
own = sum(r["own_cut_leaves"] for r in E2["centres_scene_A"])
cA = sum(r["centres"] for r in E2["centres_scene_A"])
marched = [r for r in E4["scoreboard"] if r["evaluations_per_pixel"] > 1.5]            # every propagated variant
trees = [r for r in marched if not r["variant"].startswith(("2n", "4"))]                 # the eight sub-stepped orders
forms = E5["test_window"]["rows"]
acc = E2["accumulation"]["A"]
com = E2["rules_in_common"][-1]
claim("C4", "E2, E4, E5", "confirmed; \"accumulate on the boundary\" supported, not established",
      "One turn around a centre of level $m$ changes $z_{m+1}$ by $(e^{2\\pi ip} - 1)\\,z_m^p$ to %s (%d loops); %d loops around no centre return with a largest change of %s; the order is %d turns for 5/2, %d for 7/3, "
      "and none in %d turns for $\\varphi$. A cut of its own level leaves each of %d of %d principal-rule centres. Propagated over the grid, a branch has %s to %s seam edges on the test window (%d orders of visit), "
      "anchored to a reference %s to %s (%d pictures); along rays from infinity %d slits start and %d end. The median distance from the boundary to the nearest centre falls from %.3f (level %d) to %.3f (level %d)"
      % (sci(max(l["dz_next_error"] for l in turn)), len(turn), len(none), sci(max(max(l["relative_change"]) for l in none)), E2["orders"]["5/2"]["returns_at"][0], E2["orders"]["7/3"]["returns_at"][0],
         E2["orders"]["phi"]["turns"], own, cA, n0(min(r["seam_edges"] for r in trees)), n0(max(r["seam_edges"] for r in trees)), len(trees),
         n0(min(r["seam_edges"] for r in forms)), n0(max(r["seam_edges"] for r in forms)), len(forms), E4["rows"]["slits"]["slits_that_start"], E4["rows"]["slits"]["slits_that_end"],
         acc[0]["median"], acc[0]["level"], acc[-1]["median"], acc[-1]["level"]),
      "Which points are centres depends on the branch rule beyond level 2 (level %d: %d under the principal rule, %d under the lift, %d in common), so moving a cut changes the picture and not only the place of the seam. "
      "Density at the boundary is measured to level 7 only." % (com["level"], com["principal"], com["lift"], com["common"]))

# C5
circ = [r for r in E3["band"]["p_2.5_circles"] if r["r"] < E3["band"]["c_star_2.5"]]
hz = E3["horizon"][0]
bc = E3["b_by_class"][-1]
zc = E6["z_convergence"]
pis = {p: [r["periodic_winding"] for r in zc if r["p"] == p and r["sheet"] >= 1] for p in ("phi", "plastic", "5/2", "3/2", "7/3", "sqrt3")}
cx = E7["complex"]["2+0.3i"]
claim("C5", "E3 (E4, E6, E7)", "confirmed for the pointwise lift, with three readings",
      "On %d circles inside $c^*$: %s of %s samples inside the band are trapped and %s of %s outside it wind. Of %s steps outside the band %d shrink the angle (median growth %.1f $= p$). "
      "At %d levels $\\lvert B\\rvert \\le$ %s on the trapped set and $\\lvert\\operatorname{Re}B\\rvert \\le$ %s on the winding set"
      % (len(circ), n0(sum(r["inside_trapped"] for r in circ)), n0(sum(r["inside_band"] for r in circ)), n0(sum(r["outside_winding"] for r in circ)), n0(sum(r["outside_band"] for r in circ)),
         n0(hz["steps_outside_band"]), hz["steps_outside_band_that_shrink"], hz["growth_ratio_median"], bc["levels"], sci(bc["trapped_abs_b_max"]), sci(bc["winding_abs_re_b_max"])),
      "(1) A continued branch holds bounded orbits outside the band (%s pixels of the inside-out branch, E4). (2) For a Pisot exponent the angle runs away and $z_n$ still converges: on %s to %s of the winding pixels of $\\varphi$ "
      "and %s to %s for the plastic number on the sheets 1 to 20, on %s for 5/2, 3/2, 7/3 and $\\sqrt3$ (E6). (3) For a complex exponent a runaway angle ends in escape or at the fixed point $z = c$: %s of %s pixels (E7)."
      % (n0(E4["inside_out"]["rows"][0]["bounded_pixels_whose_angle_leaves_the_band"]), pc(min(pis["phi"]), 0), pc(max(pis["phi"]), 0), pc(min(pis["plastic"]), 0), pc(max(pis["plastic"]), 0),
         pc(max(max(pis[p]) for p in ("5/2", "3/2", "7/3", "sqrt3")), 0), n0(cx["of_which_at_c"]), n0(cx["angle_ran_away_pixels"])))

# C6
ident = [s for e in E6["identity"] for s in e["sheets"]]
per = [r for r in E6["sheet_periods"] if "level" in r]
acr = [r for r in E6["autocorrelation"] if r["rule"] == "lift" and r["p"] in ("5/2", "3/2", "7/3")]
fit = {p: E6["best_returns"][p][-1]["fit_depth_against_log_p_k"][0] for p in ("phi", "sqrt3", "plastic")}
claim("C6", "E6", "confirmed with two corrections and one addition",
      "$z_2 = e^{2\\pi ipk}c^p + c$ to %s. Sheet $k$ is the principal sheet with $c$ turned by $\\operatorname{fract}(p^nk)$ at level $n$: %d pixel differs in %d comparisons of %s. "
      "Period of $z_n$ equal to $b^{n-1}$ sheets in %d of %d cases; the picture of $\\lvert z_n\\rvert$ repeats after $b^{n-1}/(a-b)$ sheets in %d of %d. Roberts: R1 to %s, R2 through $M = [[0, 1], [1, -1]]$ to %s. "
      "Depth to which a best-return sheet matches sheet 0, slope against $\\log_p k$: %.2f ($\\varphi$), %.2f ($\\sqrt3$), %.2f (plastic)"
      % (sci(max(e["z2_identity_max_relative_error"] for e in E6["identity"])), sum(s["n_differs"] for s in ident), len(ident), n0(E6["identity"][0]["pixels"]),
         sum(1 for r in per if r["measured"] == r["predicted"] and r["mismatch_at_the_period"] == 0), len(per), sum(1 for r in acr if abs(r["first_lag"] - r["predicted"]) < 1e-9), len(acr),
         sci(E6["twists"]["r1_max_error"]), sci(E6["twists"]["r2_max_error"]), fit["phi"], fit["sqrt3"], fit["plastic"]),
      "Corrections: the period $b^{n-1}$ is that of $z_n$, an escape picture repeats $a - b$ times as often; sheet $F_m$ matches sheet 0 to a depth of about $2m$, not $m$. "
      "Addition: the Pisot property, not the low discrepancy, is what a picture shows ($\\sqrt3$ has the discrepancy without it). The lift multiplies the angle by $p$ without a wrap; the β-map is the principal rule's angle far out.")

# C7
kc = E7["kappa_chart"]
br = one(E7["branches_c_plane"], branch=1)
claim("C7", "E7", "confirmed in every clause; the last one supported",
      "The lifted kernel against E1's principal-branch tetration: %d of %s pixels differ. The chart $\\kappa$: %d of %s against $e^v + \\kappa$ with the matched bailout; `tetration_escape(exp(exp κ))` differs on %d of %s pixels inside "
      "$\\lvert\\operatorname{Im}e^\\kappa\\rvert < \\pi$ and agrees on %s outside. Period-1 pixels on the strips $-2$ to 2: %s; across $c \\in \\mathbb{R}^-$ the class of branch 1 differs on %d of %d pixel pairs, of branch 0 on %d. "
      "Precision: %d of %s pixels flagged on the strips %d to %d"
      % (E7["against_E1"]["index_differs"], n0(E7["against_E1"]["pixels"]), kc["matched_bailout_index_differs"], n0(kc["pixels"]), kc["inside_index_differs"], n0(kc["inside_pixels"]), pc(kc["outside_index_equal"]),
         ", ".join(n0(v) for v in E7["shell_thron"]["period_1_pixels_by_strip"]), br["pairs_that_differ"], br["pairs_across_negative_axis"], one(E7["branches_c_plane"], branch=0)["pairs_that_differ"],
         E7["precision"]["flagged"], n0(E7["precision"]["pixels"]), E7["precision"]["sheets"][0], E7["precision"]["sheets"][1]),
      "\"Identical\" means up to the rounding of $\\exp(\\log c)$ and, for $\\kappa$, with the bailout $\\operatorname{Re}v > 46 + \\operatorname{Re}\\kappa$. "
      "\"Why the pictures of the chat look alike\" rests on matched windows; the posted pictures are cut off in the screenshot and were not compared.")

# C8
wh = E8["white"]
hi = E8["hidden_integer"]
bel = max(abs(complex(b["measured"]["re"], b["measured"]["im"]) - complex(b["predicted"]["re"], b["predicted"]["im"])) for b in E8["fade"]["beltrami"])
PA = {r["profile"]: r for r in E8["profiles"]["scene_A"]}
claim("C8", "E3, E8", "confirmed with one correction; the sentence on hash noise refuted",
      "Winding region of scene A: neighbour coherence of the angle %.3f at %d levels (E3). Its frontier: neighbour correlation of the escaped mask %.2f / %.2f / %.2f at %d / %s / %s px, against %.3f for a walk drawn by a pixel hash. "
      "Hidden integer for 5/2: $\\operatorname{bit}_0(k_{n+1}) = \\operatorname{bit}_1(k_n) \\oplus \\operatorname{bit}_0(m_n)$ on %s of %s levels; %d different symbol sequences on 40 fringe pixels. "
      "One kernel draws every rule (%d and %d cut edges on scene A for the lift and the principal rule); the Beltrami coefficient of the fade matches its formula to %s"
      % (E3["winding_region"]["neighbour_statistics_scene_A"][-1]["neighbour_coherence_of_angle"], E3["winding_region"]["neighbour_statistics_scene_A"][-1]["levels"],
         wh[0]["lift_correlation"], wh[1]["lift_correlation"], wh[2]["lift_correlation"], wh[0]["px"], n0(wh[1]["px"]), n0(wh[2]["px"]), wh[0]["walk_correlation"],
         n0(hi["bit_recurrence_holds"]), n0(hi["bit_recurrence_levels"]), hi["fringe"]["different_sequences_of_40"], PA["lift (T = 0)"]["cut_edges"], PA["principal (j = 0)"]["cut_edges"], sci(bel)),
      "\"Phases like $\\operatorname{fract}(p^nx)$\" has three cases: a rational exponent reads one base-$b$ digit of the sheet index per level (a hash along $n$, shared by patches across the picture); "
      "$\\sqrt3$ and $\\varphi$ have a closed symbol map, chaotic and contracting. The frontier is a resolved fractal, not noise. Twist profiles unify the rules in one kernel and repair nothing.")

# C9
j05, j025 = one(E8["julia"]["rows"], c=0.05), one(E8["julia"]["rows"], c=0.025)
claim("C9", "E8", "confirmed, with $\\theta$ the external angle",
      "First-order error %.5f $= %.3f\\,c^2$ at $c = 0.05$ and %.2f times smaller at half of it; with the second term $%.2f\\,c^3$. Read over the polar angle: %.5f. For 5/2 on the cover, lacunarity $p$: $%.2f\\,c^2$"
      % (j05["first_order_error"], j05["first_order_error"] / 0.05 ** 2, j05["first_order_error"] / j025["first_order_error"], j05["second_order_error"] / 0.05 ** 3,
         E8["julia"]["polar_reading_error_c_0.05"], E8["julia_cover"]["error_over_c2"]),
      "$\\theta$ is the external angle, not the polar one. The octaves come from the dynamics: gain $1/p$, lacunarity $p$, and no hash.")

_ = table(["Claim", "Verdict", "Numbers on disk", "How to read the claim now", "Entry"],
          [[s["claim"], "**%s**" % s["verdict"], s["evidence"], s["how_to_read_it_now"], s["tested_in"]] for s in SCORE])
F1["scoreboard"] = SCORE

# %% [markdown]
# No claim fell as a whole.
#
# - **Refuted:** one sentence. The winding region is not hash noise (C8).
# - **Supported, not established:** two clauses. That the centres accumulate on the boundary (C4), and that the likeness of the two pictures in the chat is the likeness of two charts of one family (C7).
# - **Holding in a corrected reading:** C3, C5 and C6.
#
# Beyond the claims, the entries refuted a number of this project's own expectations; each entry lists its own under "Refuted and abandoned". Four of them changed the solution: that the lift repairs the principal picture (E3: it draws another set, and on scene A its cut edges are five times as many); that the cost of continuation explodes near the boundary (E4); that every angle colouring exposes the cuts (E9: only an odd one does); and that R2 jitter is the best sampler (E9).
#
# **The statements of the chat.** The same exercise for what was said in the three screenshots.

# %%
# The statements of the chat, one by one.
CHAT = []
PIC_A, PIC_W = E9["scene_A"]["cut_edges"], E9["window"]["cut_edges"]
md = E4["naive"]["missing_data"]
io = [r for r in E4["scoreboard"] if r["variant"].startswith("1 inside-out")]
zf, lf = E5["one_reference"]["forms"]
vr = E5["validity_radius"]
ramp = E9["dither"]["ramp"]
rows_s = E9["sampling"]["scene"]["rows"]
dr6 = one(E9["roberts_int"]["drift"], N=1000000)
CHAT.append(["Rychveldir", "force each pixel onto the same branch as its neighbours, starting from a reference orbit and propagating outward",
             "possible along any one path, impossible over a region",
             "%d orders of propagation, %s to %s seam edges, none without; the picture depends on the order (escaping share %s to %s)"
             % (len(trees), n0(min(r["seam_edges"] for r in trees)), n0(max(r["seam_edges"] for r in trees)), pc(min(r["escaped_share"] for r in trees)), pc(max(r["escaped_share"] for r in trees), 2)), "E4"])
CHAT.append(["Rychveldir", "in dense regions even that might not be feasible", "not the obstacle at 28 levels",
             "%.1f to %.1f orbit evaluations per pixel resolve every edge; %s of the edges take one step; the largest number of steps on one edge is %s"
             % (min(r["evaluations_per_pixel"] for r in trees), max(r["evaluations_per_pixel"] for r in trees),
                pc(E4["cost"]["share_of_edges_with_one_step"]), n0(E4["cost"]["largest_number_of_steps_on_an_edge"])), "E4"])
CHAT.append(["Rychveldir", "data is missing when the iteration count jumps", "true, and small",
             "the count jumps up on %s of %s edges; the z-anchored formula is the right substitute on %s of them"
             % (n0(md["count_jumps_up"]), n0(md["tree_edges"]), n0(md["count_jumps_up"] - md["z_anchored_default_is_wrong"])), "E4"])
CHAT.append(["Rychveldir", "compute a distance estimate first and start inside", "the worst order",
             "inside-out: %s and %s seam edges (the lift: %s), %s escaping against %s; and the body of the lifted set ends at seams, where the distance estimate does not vanish (%d of %d and %s of %s edges)"
             % (n0(io[0]["seam_edges"]), n0(io[1]["seam_edges"]), n0(E4["rows"]["lift_seams"]["seam_edges"]), pc(io[0]["escaped_share"]), pc(E4["inside_out"]["lift_escaped_share"]),
                E9["de"]["lift"]["E4 window"]["classes"]["trapped"]["seam_edges"], E9["de"]["lift"]["E4 window"]["classes"]["trapped"]["edges"],
                n0(E9["de"]["lift"]["coast window"]["classes"]["trapped"]["seam_edges"]), n0(E9["de"]["lift"]["coast window"]["classes"]["trapped"]["edges"])), "E4, E9"])
CHAT.append(["claude", "cuts end at critical points whose preimages are probably dense in the boundary", "branch points: yes; dense: supported",
             "see C4: monodromy to %s; nearest-centre distance down to %.3f at level 7" % (sci(max(l["dz_next_error"] for l in turn)), acc[-1]["median"]), "E2"])
CHAT.append(["claude", "naive perturbation would give continuity for free", "next to the reference only",
             "a form is the continuation along the segment from its reference where that segment crosses none of its seams: %s (z form) and %s (log form) of the test window; "
             "radius %.2f of $\\pi/\\max\\lvert dw_n/d\\gamma\\rvert$ and %.2f of the distance to the nearest centre"
             % (pc(zf["segment_crosses_no_seam_share"]), pc(lf["segment_crosses_no_seam_share"]), vr["z_form"]["measured_over_pi_over_max_dw_quartiles"][1], vr["log_form"]["measured_over_nearest_centre_quartiles"][1]), "E5"])
CHAT.append(["Calibas", "the tetration and the exponential fractal look alike", "they are one family in two charts", "see C7", "E7"])
CHAT.append(["Calibas", "smoothed escape time for the exponential, orbit traps for the tetration", "both carry over to the cover",
             "the smooth count is the potential (to %s); a bounded trap shows %d, %d and %d cut edges on scene A under the three pointwise rules, and in the deep zooms of the integer control it draws %s edges of its own"
             % (sci(E9["fields"]["potential_identity"]), PIC_A["trap | lift"]["cut_edges"], PIC_A["trap | principal"]["cut_edges"], PIC_A["trap | c"]["cut_edges"], n0(E9["controls"]["false_cut_edges"]["trap"])), "E9"])
CHAT.append(["lycium", "`sin(nonsense)` is not a hash", "right, and measurably", "see C1", "E8"])
CHAT.append(["lycium", "Perlin noise is interpolated hash functions", "a hash of the sheet index, blended inside the sheet",
             "the blend removes the jump (%s against %.3f) and costs conformality (Beltrami coefficient to %s)"
             % (sci(E8["fade"]["jump_of_w2_across_the_sheet_edge"]["value_noise"]), E8["fade"]["jump_of_w2_across_the_sheet_edge"]["sheet_hash"], sci(bel)), "E8"])
CHAT.append(["TEttinger", "another noise uses many sine waves and no hashes", "the Böttcher series is one", "see C9", "E8"])
CHAT.append(["#maths, 24 Nov", "the Roberts sequence is hard to beat", "as a dither yes, as 16 samples in a pixel no",
             "dither after a blur of 2 px: R2 %.4f LSB, white %.4f, none %.3f; scene A at 16 samples: grid %.5f, R2 with a hashed shift %.5f, white %.5f; a lattice of 13 points %.5f"
             % (ramp["r2"]["blur"][1], ramp["white"]["blur"][1], ramp["none"]["blur"][1], rows_s["grid | 16"]["rmse"], rows_s["r2, hashed shift | 16"]["rmse"], rows_s["white | 16"]["rmse"], rows_s["lattice | 13"]["rmse"]), "E9"])
CHAT.append(["#maths, 24 Nov", "floating point against fixed-point \"integer add\"", "integer add is exact; it is another rotation",
             "error at $n = 10^6$: float64 %s, 64-bit integers %s, 32-bit %s, float32 %.3f; `A32 = %s`"
             % (sci(dr6["float64"]), sci(dr6["uint64"]), sci(dr6["uint32"]), dr6["float32"], E9["roberts_int"]["A32_hex"]), "E9"])
CHAT.append(["#maths, 24 Nov", "transmuting white noise into red or blue noise; rejection sampling in 16 dimensions; the 4-D Roberts sequence", "not tested",
             gap("chat", "white into blue noise, 16 dimensions, 4-D Roberts", "any measurement") + " (a void-and-cluster mask was built for the dither test; this project has no integrand of four dimensions)", "E9"])
_ = table(["Who", "Statement", "Verdict", "Numbers on disk", "Entry"], CHAT)
F1["chat"] = [dict(zip(("who", "statement", "verdict", "evidence", "entry"), r)) for r in CHAT]

# %% [markdown]
# ## 3.3 Every approach compared
#
# Four families of rules were tried on $z^p + c$.
#
# - **Pointwise rules** (E1, E3). The branch of each power is a formula of the pixel's own orbit: the principal rule, the z-anchored lift, the c-anchored lift.
# - **Branches propagated over the grid** (E4). A branch is continued from pixel to pixel along a spanning tree: rays from infinity, columns, inside-out, floods, fast marching; with a sub-stepped step, a one-evaluation ("naive") step or a hybrid of the two.
# - **Reference forms** (E5). Perturbation from one reference orbit, as the z form ($w_n$ nearest the reference's) or the log form ($L_n = w_{n+1} - p\,w_n$ nearest the reference's).
# - **Profiles** (E8). An index rule, or a twist added to the phase of the power.
#
# Two numbers score a picture and they must be read together.
#
# - **Cut edges** count where the picture is torn: pairs of neighbouring pixels across which the smooth escape count $\mu$ jumps by more than 0.25, in a region that the picture resolves, with the jump still there at twice the resolution (E1).
# - **Seam edges** count where the branch changes sheet, whether the picture shows it or not. "In use" means that the seam's level is below the escape level of one of its two pixels (E4).
#
# The **escaping share** says which set a rule draws. Under "picture cut edges" the same metric is applied to a rendered picture under several colourings (E9). A dash is a number that no session measured; "none defined" stands where a twist has no itinerary to count seams from.

# %%
# Table A: scene A (z^2.5 + c, c-plane of width 4, 600 px, 200 levels).


def pic(src, colouring, rule, tab, row):
    key = "%s | %s" % (colouring, rule)
    return n0(src[key]["cut_edges"]) if key in src else gap(tab, row, "picture, " + colouring)


E4A = {r["variant"]: r for r in E4["scene_A"]["rows"]}
E5A = {r["variant"]: r for r in E5["scenes"]["A"]["rows"]}
ROWS_A = []


def row_a(name, kind, cut, seam_use, seam_codes, esc, evals, e9=None, note=""):
    tab = "A"
    ROWS_A.append({"rule": name, "kind": kind, "cut_edges": cut, "seam_edges_in_use": seam_use, "seam_edges_side_codes": seam_codes, "escaping": esc, "evaluations": evals, "note": note,
                   "cells": [name + note, kind, n0(cut), n0(seam_use) if seam_use is not None else gap(tab, name, "seam edges in use"),
                             n0(seam_codes) if seam_codes is not None else gap(tab, name, "seam edges by side codes"), pc(esc), ("%.1f" % evals) if evals != 1 else "1",
                             " / ".join(pic(PIC_A, col, e9, tab, name) for col in ("count", "stripes, even", "stripes, odd", "sheet")) if e9 else gap(tab, name, "picture cut edges by colouring")]})


pA, lA, cA_ = MET[("A", "principal")], MET[("A", "z-lift exact")], MET[("A", "c-anchored")]
row_a("principal", "pointwise", pA["cut_edges"], E5A["c = 0.3: z form"]["seam_edges"], pA["seam_edges_exterior"], pA["escaped_share"], 1, "principal", " ¹")
row_a("lift (z-anchored)", "pointwise", lA["cut_edges"], E4A["pointwise lift (E3)"]["seam_edges"], lA["seam_edges_exterior"], lA["escaped_share"], 1, "lift")
row_a("c-anchored", "pointwise", cA_["cut_edges"], None, cA_["seam_edges_exterior"], cA_["escaped_share"], 1, "c")
for var, name in (("3a flood, order = the lift's count", "flood in the order of the lift's count"), ("3b fast marching, key = own count", "fast marching, key = own count")):
    r = E4A[var]
    row_a(name, "propagated", r["cut_edges"], r["seam_edges"], None, r["escaped_share"], r["evaluations_per_pixel"])
for var, name in (("c = 0.3i: z form", "z form from $c = 0.3i$ (bounded)"), ("c = 1.9 + 1.9i: z form", "z form from $c = 1.9 + 1.9i$ (escapes)"),
                  ("c = 0.3i: log form", "log form from $c = 0.3i$"), ("c = 1.9 + 1.9i: log form", "log form from $c = 1.9 + 1.9i$")):
    r = E5A[var]
    row_a(name, "reference", r["cut_edges"], r["seam_edges"], None, r["escaped_share"], 1)
TW_NAMES = (("sheet hash as a branch (j = hash(k) mod 2)", "index rule: hash of the sheet"), ("sheet hash as a rotation (T = h(k))", "twist: hash of the sheet"),
            ("value noise (T = noise(k + t + 1/2))", "twist: value noise"), ("sine twist, K = 1", "twist: sine, $K = 1$"), ("sine twist, K = 4", "twist: sine, $K = 4$"),
            ("walk (j = hash(pixel, level) mod 2)", "index rule: hash of pixel and level ²"), ("sine twist, K = 2 pi K_h", "twist: sine, $K = 274{,}943$ ²"),
            ("uniform phases (hash of pixel, level)", "twist: uniform phases ²"))
for var, name in TW_NAMES:
    r = PA[var]
    ROWS_A.append({"rule": name, "kind": "profile", "cut_edges": r["cut_edges"], "seam_edges_in_use": None, "seam_edges_side_codes": None, "escaping": r["escaped_share"], "evaluations": 1,
                   "eligible_edges": r["eligible_edges"],
                   "cells": [name, "profile", n0(r["cut_edges"]), "none defined" if name.startswith("twist") else gap("A", name, "seam edges in use"), gap("A", name, "seam edges by side codes"),
                             pc(r["escaped_share"]), "1", gap("A", name, "picture cut edges by colouring")]})
print("Table A. Scene A. Picture cut edges: count / even stripes / odd stripes / sheet colouring (E9).")
_ = table(["Rule", "Kind", "Cut edges of $\\mu$", "Seam edges in use", "Seam edges, side codes to level 40", "Escaping", "Evaluations per pixel", "Picture cut edges"], [r["cells"] for r in ROWS_A])
print("¹ seam edges in use counted on the z form from c = 0.3, which is the principal rule (same escape index on %s of the pixels)." % pc(E5A["c = 0.3: z form"]["same_escape_index_as_principal"], 2))
print("² static: only %s, %s and %s edges are eligible, so 0 cut edges is not a score." % tuple(n0(PA[v]["eligible_edges"]) for v in (TW_NAMES[5][0], TW_NAMES[6][0], TW_NAMES[7][0])))
print("What the count shows of the seams (E3; resolved seam edges between escaping pixels, side codes): "
      + "; ".join("%s %s of %s, median jump of mu %.4f" % (name, n0(r["seam_edges_seen"]), n0(r["seam_edges_eligible"]), r["seam_median_jump"])
                  for name, r in (("principal", pA), ("lift", lA), ("c-anchored", cA_))) + ".")
print("Of the lift's %d cut edges under odd stripes, %d lie on the negative real axis (the level-1 seam of gamma = Log c)."
      % (PIC_A["stripes, odd | lift"]["cut_edges"], PIC_A["stripes, odd | lift"]["on_axis"]))
F1["table_A"] = [{k: v for k, v in r.items() if k != "cells"} for r in ROWS_A]

# %%
# Table B: the test window of E4 (one seam tree of the lift, 600 x 785 px, 200 levels): every rule that was scored there.
PW = {r["profile"]: r for r in E8["profiles"]["E4_window"]}
SB = {r["variant"]: r for r in E4["scoreboard"]}
ROWS_B = []


def row_b(name, kind, cut, seam, esc, evals, e9=None, note="", seam_text=None):
    ROWS_B.append({"rule": name, "kind": kind, "cut_edges": cut, "seam_edges_in_use": seam, "escaping": esc, "evaluations": evals, "note": note,
                   "cells": [name + note, kind, n0(cut), seam_text if seam_text else n0(seam), pc(esc, 2 if esc > 0.999 else 1), ("%.1f" % evals) if evals != 1 else "1",
                             " / ".join(pic(PIC_W, col, e9, "B", name) for col in ("count", "stripes, even", "stripes, odd", "sheet", "trap")) if e9 else gap("B", name, "picture cut edges by colouring")]})


r = SB["principal branch (E1)"]
row_b("principal", "pointwise", r["cut_edges"], PW["principal (j = 0)"]["seam_edges"], r["escaped_share"], 1, "principal")
r = SB["c-anchored (E3)"]
row_b("c-anchored", "pointwise", r["cut_edges"], r["seam_edges"], r["escaped_share"], 1, "c-anchored", " ³")
r = SB["pointwise lift (E3)"]
row_b("lift (z-anchored)", "pointwise", r["cut_edges"], r["seam_edges"], r["escaped_share"], 1, "lift")
B_NAMES = (("2 rows from infinity", "rays from infinity (rows)", "rays"), ("2' columns, from below", "columns from below", None), ("2n naive, neighbour known to |z| = 1e20", "rows, one evaluation (naive)", None),
           ("1 inside-out, breadth first", "inside-out, breadth first", None), ("1 inside-out, distance estimate first", "inside-out, distance estimate first", None),
           ("3a flood, order = the lift's count", "flood in the order of the lift's count", None), ("3a flood, order = the lift's distance estimate", "flood in the order of the lift's distance estimate", None),
           ("3b fast marching, key = own count", "fast marching, key = own count", None), ("3b fast marching, key = own distance estimate", "fast marching, key = own distance estimate", None),
           ("4 hybrid, budget 1", "hybrid, budget 1", None), ("4 hybrid, budget 256", "hybrid, budget 256", None))
for var, name, e9 in B_NAMES:
    r = SB[var]
    row_b(name, "propagated", r["cut_edges"], r["seam_edges"], r["escaped_share"], r["evaluations_per_pixel"], e9)
F_NAMES = (("exterior: z form", "z form, exterior reference", None, ""), ("further in: z form", "z form, reference further in", None, ""), ("trapped: z form", "z form, trapped reference", "z form", ""),
           ("principal body: z form", "z form, reference in the principal body", None, ""), ("positive real, c = 0.3: z form", "z form from $c = 0.3$", None, " (= principal)"),
           ("exterior: log form", "log form, exterior reference", None, ""), ("further in: log form", "log form, reference further in", None, ""), ("trapped: log form", "log form, trapped reference", None, ""),
           ("principal body: log form", "log form, reference in the principal body", None, ""), ("positive real, c = 0.3: log form", "log form from $c = 0.3$", None, " (= lift)"))
FW = {r["variant"]: r for r in E5["test_window"]["rows"]}
for var, name, e9, note in F_NAMES:
    r = FW[var]
    row_b(name, "reference", r["cut_edges"], r["seam_edges"], r["escaped_share"], 1, e9, note)
for var, name in TW_NAMES:
    r = PW[var]
    row_b(name, "profile", r["cut_edges"], r["seam_edges"], r["escaped_share"], 1,
          seam_text=(n0(r["seam_edges"]) if r["seam_edges"] is not None else "none defined"))
print("Table B. The test window. Picture cut edges: count / even stripes / odd stripes / sheet colouring / trap (E9; five rules).")
_ = table(["Rule", "Kind", "Cut edges of $\\mu$", "Seam edges in use", "Escaping", "Evaluations per pixel", "Picture cut edges"], [r["cells"] for r in ROWS_B])
print("³ side codes up to level 40, a lower bound: counted by continuation the principal rule has %s where side codes gave %s." % (n0(PW["principal (j = 0)"]["seam_edges"]), n0(SB["principal branch (E1)"]["seam_edges"])))
print("² static: %s, %s and %s eligible edges." % tuple(n0(PW[v]["eligible_edges"]) for v in (TW_NAMES[5][0], TW_NAMES[6][0], TW_NAMES[7][0])))
F1["table_B"] = [{k: v for k, v in r.items() if k != "cells"} for r in ROWS_B]

# %%
# Table C: the other scenes and the complex exponents. Table D: cost and precision.
E5B = {r["variant"]: r for r in E5["scenes"]["B"]["rows"]}
rows_c = []
for scene, what in (("B", "B: zoom beside the upper antenna, 300 levels"), ("C", "C: $z^\\varphi + c$, four sheets unrolled")):
    for rule, name in (("principal", "principal"), ("z-lift exact", "lift, exact index"), ("c-anchored", "c-anchored")):
        r = MET[(scene, rule)]
        rows_c.append([what, name, n0(r["cut_edges"]), pc(r["escaped_share"]), n0(r["seam_edges_exterior"]) if "seam_edges_exterior" in r else gap("C", "%s %s" % (scene, name), "seam edges")])
    if scene == "B":
        for var, name in (("deepest pixel, c = -0.3996+0.8504i: z form", "z form from the deepest non-escaping pixel"), ("window centre, c = -0.15+1.10i: z form", "z form from the window centre (escapes)")):
            r = E5B[var]
            rows_c.append([what, name, n0(r["cut_edges"]), pc(r["escaped_share"]), n0(r["seam_edges"]) + " in use"])
    else:
        r = MET[("C", "z-lift float64, unmasked")]
        rows_c.append([what, "lift in float64, no mask (%s pixels beyond the horizon)" % n0(r["unresolved_pixels"]), n0(r["cut_edges"]), pc(r["escaped_share"]), gap("C", "C lift float64", "seam edges")])
for key, what in (("2+0.3i", "$p = 2 + 0.3i$, c-plane of width 4"), ("2+i", "$p = 2 + i$, c-plane of width 4")):
    r = E7["complex"][key]
    rows_c.append([what, "principal", n0(r["cut_edges"]["principal"]), pc(r["escaping_share"]["principal"]), gap("C", key + " principal", "seam edges")])
    rows_c.append([what, "c-anchored", n0(r["cut_edges"]["c_anchored"]), pc(r["escaping_share"]["c_anchored"]), gap("C", key + " c-anchored", "seam edges")])
    rows_c.append([what, "lift (count from $\\lvert w\\rvert$; with the kernel's count %s)" % n0(r["cut_edges"]["lift_kernel_mu"]), n0(r["cut_edges"]["lift_mu_modulus"]),
                   pc(r["escaping_share"]["lift"]) + ", stuck at $z = c$: " + pc(r["lift_classes_body_radial_stuck_other"][2]), gap("C", key + " lift", "seam edges")])
print("Table C. Scenes B and C, and two complex exponents.")
_ = table(["Scene", "Rule", "Cut edges of $\\mu$", "Escaping", "Seam edges (side codes, exterior)"], rows_c)

T3, T5, T7, T9 = E3["seconds_1200px_200_levels"], E5["checks"]["seconds_1200px_200_levels"], E7["seconds_1200px_200_levels"], E9["fields"]["seconds_1200"]
seg = E5["one_reference"]["segment"]
rows_d = [["principal rule, float64", "%.2f" % T3["principal"], "1", "none: its angle stays in $(-\\pi, \\pi]$"],
          ["lift, float64", "%.2f" % T3["z-lift float64"], "1", "wrong %d (5/2) and %d ($\\varphi$) levels after the orbit leaves the band; every wrong pixel flagged (%d and %d flagged, %d wrong and unflagged)"
           % (E3["horizon"][0]["horizon_minus_winding_min_median_max"][1], E3["horizon"][1]["horizon_minus_winding_min_median_max"][1], E3["horizon"][0]["flagged"], E3["horizon"][1]["flagged"],
              E3["horizon"][0]["wrong_and_unflagged"] + E3["horizon"][1]["wrong_and_unflagged"])],
          ["lift, exact index (5/2)", "%.2f" % T3["z-lift exact (5/2)"], "1", "none; the limbs grow with the depth"],
          ["lift, fixed point ($\\varphi$)", "%.2f" % T3["z-lift fixed (phi)"], "1", "none"],
          ["c-anchored, float64", "%.2f" % T3["c-anchored"], "1", "none: its angle stays within $\\pi$ of $\\operatorname{Im}\\gamma$"],
          ["`sl.lift_fields` (all rules, derivative, colour fields)", "%.2f" % T9["lift_fields"], "1", "none (exact or fixed index)"],
          ["z form of a reference, float64 differences", "%.2f" % T5["z form, float64 deltas"], "1 and a reference orbit (%.2f s)" % T5["one reference orbit, mpmath, 200 levels"], "none"],
          ["log form of a reference, exact index", "%.2f" % T5["log form, exact sheet index"], "1 and a reference orbit", "none"],
          ["tetration on the cover (`sl.exp_escape`)", "%.2f" % T7["exp_escape"], "1", "none: %d of %s pixels flagged" % (E7["precision"]["flagged"], n0(E7["precision"]["pixels"]))],
          ["a branch propagated over the grid", gap("D", "propagated branch", "seconds for 1200² px") + " (sequential: %.1f to %.1f s for 600 × 785 px, 28 levels)"
           % (min(r["seconds"] for r in trees), max(r["seconds"] for r in trees)), "%.1f to %.1f" % (min(r["evaluations_per_pixel"] for r in trees), max(r["evaluations_per_pixel"] for r in trees)),
           "decides %d to %d levels on a winding orbit, then the pointwise rule" % (min(r["least_trusted_levels"] for r in trees), max(r["least_trusted_levels"] for r in trees))],
          ["continuation along the segment from a reference", gap("D", "segment continuation", "seconds for 1200² px") + " (%.0f s for %d × %d px)" % (seg["seconds"], seg["grid"][1], seg["grid"][0]),
           "%s (median %d, largest %s)" % (n0(seg["evaluations_per_pixel"]), seg["evaluations_median"], n0(seg["evaluations_max"])), "%d of %s segments unresolved" % (seg["unresolved_pixels"], n0(seg["grid"][0] * seg["grid"][1]))]]
print("Table D. Cost (seconds for 1200 x 1200 px at 200 levels, twelve threads) and precision.")
_ = table(["Method", "Seconds", "Orbit evaluations per pixel", "Float64 horizon"], rows_d)
sd = E3["float64_safe_depth"]
print("Blind float64 depth of the lift on the principal sheet: " + ", ".join("%s: %d" % (k, sd[k]) for k in ("2", "7/3", "2.5", "3", "3.7", "phi", "plastic")) + " levels.")
print("The pipeline: %.1f million samples per second (1920 x 1200 px with 8 samples in %.1f s)." % (E9["pipeline"]["full_size"]["million_samples_per_second"], E9["pipeline"]["full_size"]["seconds"]))
bs = E8["branch_sets"]
print("Where the rules can differ at all (5/2): M_all, on which no branch sequence escapes, has its boundary at radius %.3f to %.3f; M_some, on which some sequence stays, reaches %.2f; the lift has no seam beyond %.4f."
      % (E8["M_all_boundary"]["min"], E8["M_all_boundary"]["max"], bs["M_some_largest_radius"], E3["seam_reach"]["bound_abs_c"]))
print("   non-escaping share of a window of width %.1f: " % bs["window"]["width"] + ", ".join("%s %s" % (r["rule"], pc(r["non_escaping"])) for r in bs["rules"])
      + "; M_all %s, M_some %s; each rule contains M_all (%s) and lies in M_some (%s)."
      % (pc(bs["M_all_share"]), pc(bs["M_some_share"]), ", ".join("%d of %d" % (r["M_all_inside"], r["M_all"]) for r in bs["rules"]), ", ".join("%d of %d" % (r["inside_M_some"], r["pixels"]) for r in bs["rules"])))
F1["table_C"], F1["table_D"] = rows_c, rows_d

# %%
# Two figures from the numbers of tables A and B.
INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"
FAMILY = {"pointwise": ("#257de0", "o", "a pointwise rule"), "propagated": ("#f47230", "s", "propagated over the grid (E4)"), "reference": ("#00b894", "^", "anchored to a reference orbit (E5)")}
pts = [r for r in ROWS_B if r["kind"] in FAMILY and not r["note"].startswith(" (=")]
pts.append({"rule": "index rule: hash of the sheet", "kind": "pointwise", "cut_edges": PW[TW_NAMES[0][0]]["cut_edges"], "seam_edges_in_use": PW[TW_NAMES[0][0]]["seam_edges"],
            "escaping": PW[TW_NAMES[0][0]]["escaped_share"]})
pts = [r for r in pts if not (r["kind"] == "profile")]
fig, ax = plt.subplots(figsize=(9.8, 5.4), facecolor=SURFACE)
ax.set_facecolor(SURFACE)
for z_, kind in enumerate(("propagated", "reference", "pointwise")):                     # the pointwise rules on top
    col, mark, label = FAMILY[kind]
    for full in (True, False):
        sel = [r for r in pts if r["kind"] == kind and (r["escaping"] > 0.8) == full]
        ax.plot([r["seam_edges_in_use"] for r in sel], [r["cut_edges"] for r in sel], linestyle="none", marker=mark, markersize=9.5 if full else 8.0,
                markerfacecolor=col if full else SURFACE, markeredgecolor=SURFACE if full else col, markeredgewidth=1.4 if full else 2.0, zorder=3 + z_)
LABELS = {"principal": (10, 0, "left", "principal"), "c-anchored": (10, 0, "left", "c-anchored"), "lift (z-anchored)": (0, 13, "center", "lift"),
          "rays from infinity (rows)": (10, 0, "left", "rays from infinity"), "fast marching, key = own distance estimate": (-4, -16, "left", "fast marching"),
          "inside-out, breadth first": (-10, 9, "right", "inside-out"), "z form, reference in the principal body": (-11, -3, "right", "z form, bounded reference")}
for r in pts:
    if r["rule"] in LABELS:
        dx, dy, ha, text = LABELS[r["rule"]]
        ax.annotate(text, (r["seam_edges_in_use"], r["cut_edges"]), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", fontsize=9, color=INK, zorder=7)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(5000, 420000); ax.set_ylim(60, 16000)
ax.set_xticks([10000, 30000, 100000, 300000]); ax.set_xticklabels(["10,000", "30,000", "100,000", "300,000"])
ax.set_yticks([100, 300, 1000, 3000, 10000]); ax.set_yticklabels(["100", "300", "1,000", "3,000", "10,000"])
ax.minorticks_off()
ax.grid(True, color=GRID, linewidth=0.8, zorder=0)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color("#c4c4c4")
ax.tick_params(colors=INK2, length=0, labelsize=9)
ax.set_xlabel("seam edges in use (where the branch changes sheet)", color=INK2, fontsize=9.5)
ax.set_ylabel("cut edges (where the escape count is torn)", color=INK2, fontsize=9.5)
ax.set_title("Seams against tears: %d ways of choosing the branch" % len(pts), loc="left", color=INK, fontsize=12, fontweight="bold", pad=24)
ax.text(0.0, 1.035, "the test window of $z^{2.5} + c$, 600 × 785 px, 200 levels; one point per rule", transform=ax.transAxes, color=INK2, fontsize=9.5)
handles = [plt.Line2D([], [], linestyle="none", marker=m, markersize=9, markerfacecolor=c, markeredgecolor=SURFACE, markeredgewidth=1.4, label=l) for c, m, l in FAMILY.values()]
handles += [plt.Line2D([], [], linestyle="none", marker="o", markersize=9, markerfacecolor=INK2, markeredgecolor=SURFACE, markeredgewidth=1.4, label="filled: more than 80 % of the window escapes"),
            plt.Line2D([], [], linestyle="none", marker="o", markersize=7.5, markerfacecolor=SURFACE, markeredgecolor=INK2, markeredgewidth=2.0, label="hollow: less than 80 % escapes")]
leg = ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.03, 0.5), frameon=False, fontsize=9, labelcolor=INK, handletextpad=0.4, borderaxespad=0.0)
fig.tight_layout()
sl.save_fig(fig, "F1_seams_against_cuts")
display(fig)
plt.close(fig)
F1["figure_points"] = [{k: r[k] for k in ("rule", "kind", "cut_edges", "seam_edges_in_use", "escaping")} for r in pts]

from matplotlib.colors import LinearSegmentedColormap

RAMP = LinearSegmentedColormap.from_list("blue", ["#f3f8fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
COLOURINGS = (("count", "count"), ("relief", "relief"), ("stripes, even", "stripes, even"), ("sheet, even", "sheet, even"), ("trap", "bounded trap"),
              ("stripes, odd", "stripes, odd"), ("sheet", "sheet"))
PANELS = (("scene A", PIC_A, (("lift", "lift"), ("principal", "principal"), ("c", "c-anchored"))),
          ("the test window", PIC_W, (("lift", "lift"), ("principal", "principal"), ("c-anchored", "c-anchored"), ("rays", "rays from\ninfinity"), ("z form", "z form,\nbounded ref."))))
fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3), facecolor=SURFACE, gridspec_kw={"width_ratios": [3, 5], "wspace": 0.08})
top = math.log10(1 + 13000)
for ax, (title, src, rules) in zip(axes, PANELS):
    ax.set_facecolor(SURFACE)
    for iy, (ckey, cname) in enumerate(COLOURINGS):
        y = len(COLOURINGS) - 1 - iy - (0.0 if iy < 5 else 0.35)            # a gap between the even and the odd group
        for ix, (rkey, rname) in enumerate(rules):
            key = "%s | %s" % (ckey, rkey)
            if key in src:
                v = src[key]["cut_edges"]
                f = math.log10(1 + v) / top
                ax.add_patch(plt.Rectangle((ix + 0.04, y + 0.06), 0.92, 0.88, facecolor=RAMP(f), edgecolor="none"))
                ax.text(ix + 0.5, y + 0.5, n0(v), ha="center", va="center", fontsize=9.5, color="#ffffff" if f > 0.55 else INK)
            else:
                ax.text(ix + 0.5, y + 0.5, "—", ha="center", va="center", fontsize=9.5, color=INK2)
    ax.set_xlim(0, len(rules)); ax.set_ylim(-0.4, len(COLOURINGS))
    ax.set_xticks([i + 0.5 for i in range(len(rules))]); ax.set_xticklabels([r[1] for r in rules], fontsize=9, color=INK)
    ax.xaxis.tick_top(); ax.tick_params(length=0, pad=4)
    ax.set_yticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.text(0.0, len(COLOURINGS) + 1.25, title, fontsize=10, color=INK2)
for iy, (ckey, cname) in enumerate(COLOURINGS):
    y = len(COLOURINGS) - 1 - iy - (0.0 if iy < 5 else 0.35)
    axes[0].text(-0.12, y + 0.5, cname, ha="right", va="center", fontsize=9.5, color=INK)
axes[0].text(-2.3, 4.5, "even in\nthe angle", ha="left", va="center", fontsize=9, color=INK2)
axes[0].text(-2.3, 0.65, "odd, or on\nthe cover", ha="left", va="center", fontsize=9, color=INK2)
fig.suptitle("Which rule a colouring tears: cut edges of the picture", x=0.02, y=1.12, ha="left", fontsize=12, fontweight="bold", color=INK)
cax = fig.add_axes([0.93, 0.2, 0.012, 0.5])
grad = np.linspace(0.0, 1.0, 256)[:, None]
cax.imshow(grad, aspect="auto", cmap=RAMP, origin="lower", extent=(0, 1, 0, top))
cax.set_xticks([]); cax.yaxis.tick_right()
cax.set_yticks([math.log10(1 + v) for v in (0, 10, 100, 1000, 10000)]); cax.set_yticklabels(["0", "10", "100", "1,000", "10,000"], fontsize=8.5, color=INK2)
cax.tick_params(length=0)
for side in ("top", "right", "left", "bottom"):
    cax.spines[side].set_visible(False)
cax.set_title("cut edges", fontsize=8.5, color=INK2, loc="left", pad=6)
sl.save_fig(fig, "F1_parity")
display(fig)
plt.close(fig)

# %% [markdown]
# Reading the tables and the two figures.
#
# - **No rule is free of seams, and none is low on both counts.** On the test window the seam edges in use run from 7,710 (fast marching) to 150,214 (rays from infinity), and the cut edges of $\mu$ from 87 (c-anchored) to 10,401 (hybrid). The first figure has no point in its lower left corner. The rule nearest to that corner, fast marching by its own distance estimate (7,710 and 925), gets there by putting each pixel on the branch on which it escapes soonest: 99.97 % of the window escapes and the decorations are gone (E4).
# - **The two counts rank the pointwise rules in opposite order.** Scene A, for c-anchored / principal / lift: cut edges 17 / 159 / 813, seam edges by side codes 101,801 / 56,363 / 6,277. The lift has few seams and nearly each one tears the count (807 of 928 resolved seam edges, median jump 1.87). The other two rules have many seams and the count hides nearly all of them (159 of 34,570 and 17 of 79,684, median jump below 0.01).
# - **Which seams show is a matter of the colouring's parity** (second figure). There are three cases.
#   1. A colouring that is even in the angle of $z$ (the count, relief, even stripes, the even sheet colouring, a symmetric bounded trap) hides the cuts of the principal rule, because that cut is a mirror: 168, 168, 6, 0 and 0 cut edges on scene A. The seams of the lift and of a continued branch tear the modulus, and the count and the relief show them (729 and 734 for the lift).
#   2. A colouring that is odd in the angle, or lives on the cover (odd stripes, the sheet colouring), shows every cut of every rule. Under it the lift is the cleanest picture: 102 cut edges on scene A against 8,683 and 7,478, and all 102 lie on the negative real axis.
#   3. The c-anchored rule and the z form are clean under the count (15 and 275) and under a bounded trap, and under nothing else. Stripes and the sheet colouring, even or odd, show their seams (6,638 and 3,723 under even stripes).
#
#   Compare rules within one row of the second figure only: the edges that are eligible differ from colouring to colouring.
# - **The rules draw different sets.** Of the test window 54.5 % escapes under the principal rule, 55.3 % under the c-anchored rule, 98.6 % under the lift, 99.8 % along rays from infinity and 86.2 % from inside out. The rules can differ only where some sequence of branches escapes and some does not: for 5/2 between the boundary of $M_{\text{all}}$, at a radius of 0.328 to 0.388, and $\lvert c\rvert = 1.49$.
# - **A reference form is a pointwise rule with an anchor.** From a real positive reference the z form is the principal rule and the log form is the lift (the two rows marked "="). A bounded reference gives a picture of the principal type with fewer cut edges (173 and 278 against 607; in the zoom of scene B 283 against 1,753). An escaping reference gives a picture of its own, another one for every reference.
# - **Profiles repair nothing.** A twist by a hash, by value noise or by a weak sine leaves the lift's cut edges where they were (3,741, 3,687 and 3,554 against 3,857). A stronger sine has fewer (719) and draws another set (82.3 % escaping). At the strength of the shader hash the picture is static, and its zero is not a score.
# - **Cost does not separate the rules.** Every pointwise rule and every reference form takes one orbit evaluation per pixel and under a second for 1200 × 1200 px at 200 levels. The exact sheet index costs nothing that can be measured: 0.70 s against 0.80 s for the principal rule in float64. A propagated branch takes 5.4 to 8.8 evaluations per pixel and is sequential. Honest continuation along the segment from a reference takes 1,281.
# - **Scenes B and C, complex exponents.** Scene B is empty under the lift (100.0 % escapes): the decorations of that zoom belong to branches of the principal type. Scene C in float64 without the mask has 6,726 cut edges where the exact index has 1,893: beyond the horizon float64 does not blur the picture, it draws another one. For a complex exponent the lift is not a usable picture: 39.1 % and 43.0 % of the window sit at $z = c$ for ever.

# %% [markdown]
# ## 3.4 The algorithm
#
# **State.** A point of the orbit is kept as $w_n = \log z_n = \rho_n + 2\pi i\,(k_n + t_n)$:
#
# - $\rho_n = \ln\lvert z_n\rvert$, a float;
# - $k_n$, the sheet index, an integer of any size;
# - $t_n \in (-\tfrac12, \tfrac12]$, a float.
#
# The unwrapped angle $\Theta_n = 2\pi(k_n + t_n)$ is never formed as one float. It grows like $p^n$, and float64 loses its fractional part 33 levels (for 5/2) after the orbit has left the band $\lvert\Theta\rvert \le \pi/(p-1)$ (E3).
#
# **Parameter.** $\gamma = \log c$ on a sheet $k_0$, with $\operatorname{Log}c = \operatorname{Re}\gamma + 2\pi i\,t_0$. The orbit starts at $w_1 = \gamma$.
#
# **One step** of $z \mapsto z^p + c$ for $p = a/b$, with $\sigma = \pm1$ the sign of $k_n$:
#
# 1. *The power, on the cover.* Divide in integers: $a\,\lvert k_n\rvert = q\,b + r$. The angle of $z_n^p$ in turns is $\sigma\,(q + r/b) + p\,t_n$. Call $\vartheta = \sigma\,r/b + p\,t_n$ the part of it that is not a whole number.
# 2. *The addition.* $X = c/z_n^p = e^{d}$ with $d = (\operatorname{Re}\gamma - p\,\rho_n) + 2\pi i\operatorname{wrap}(t_0 - \vartheta)$. The whole number $q$ has dropped out, which is why it may be as large as it likes. Then $\ell = \operatorname{Log}(1 + X)$, the one principal logarithm of the step (for $\operatorname{Re}d > 36$ take $\ell = d$, for $\operatorname{Re}d < -36$ take $\ell = X$).
# 3. *The new state.* $\rho_{n+1} = p\,\rho_n + \operatorname{Re}\ell$. With $s = \vartheta + \operatorname{Im}\ell/2\pi$ and $m = \operatorname{round}(s)$: $t_{n+1} = s - m$ and $k_{n+1} = \sigma\,q + m$.
# 4. *The rule.* The lift keeps $k_{n+1}$. The principal rule sets $k_{n+1} = 0$. The c-anchored rule sets $k_{n+1} = k_0 + \operatorname{round}(t_0 - t_{n+1})$, the sheet nearest $\gamma$. A stored branch (E4, E5) adds its itinerary, one small integer per level.
#
# For an irrational real $p$, step 1 is a fixed-point product of $k_n$ with a multi-limb constant. For a complex $p$ the power is $u = p\,w_n$ in full, $\operatorname{Re}u = \operatorname{Re}p\,\rho_n - \operatorname{Im}p\,\Theta_n$, so the index enters the modulus as well.
#
# **Escape** when $\rho_n > 46$, which is $\lvert z_n\rvert > 10^{20}$.
#
# **Fields**, all from the same pass:
#
# - the generalised Böttcher coordinate $B = w_n/p^{\,n-1}$. Its real part is the potential, and the smooth count is that potential: $\mu = 1 - \ln(\operatorname{Re}B/46)/\ln p$;
# - the derivative $W'_{n+1} = (p\,W'_n + X_n)/(1 + X_n)$, $W'_1 = 1$, and with it the distance estimate $\operatorname{Re}B/\lvert B'\rvert$ in the $\gamma$-plane;
# - the angle $t$ and the sheet index at the last two levels. A texture $g$ of the angle is drawn as $(1 - \beta)\,g(\Theta_n) + \beta\,g(\Theta_{n-1})$ with $\beta = n - \mu$, which makes it continuous across the edges of the escape bands (E9).
#
# **Tetration and the exponential.** $w_1 = \gamma$ and $w_{n+1} = \gamma\,e^{w_n}$, in float64. The orbit has escaped when $\operatorname{Re}w_n > 46$; it has been captured when $\operatorname{Re}w_n < -46$ (then $z_{n+1} = 1 = z_0$); otherwise a cycle is looked for. The strip of $\gamma$ is the branch. With $\kappa = \log\gamma$ the same picture is the parameter plane of $e^v + \kappa$.
#
# **The circle map** $z \mapsto z + \Omega - (K/2\pi)\sin 2\pi z$ over a complex $\Omega$ is kept for the gallery. Like the exponential it commutes with the shift by one sheet, so the integer part of $\operatorname{Re}z$ is only counted and no index is needed.
#
# The kernels are `sl.lift_fields` (every rule and every field of the power map), `sl.exp_escape` and `sl.circle_escape`. The cell below restates the first two in plain Python, where integers are exact, and runs the restatement against the kernels on random points. It checks that the statement above is the algorithm that produced the results; it is not a new measurement.

# %%
# The algorithm in plain Python: a restatement for a reader who wants to port it, checked against the compiled kernels.
def lift_pixel(gamma, a, b, rule="lift", max_iter=200):
    """z -> z^(a/b) + c on the cover, c = exp(gamma). State: ln|z| = rho, arg z = 2 pi (k + t), k an exact integer.

    gamma: log c on any sheet (Log c for a c-plane picture). rule: the sheet on which each power is taken:
    "lift" (the sheet the orbit is on), "principal" (sheet 0), "c" (the sheet nearest gamma).
    Returns (n, mu, k, t): the escape level (0: not escaped), the smooth count, the last sheet index and angle.
    """
    p = a / b
    x = gamma.imag / TWO_PI
    k0 = math.ceil(x - 0.5)                           # gamma lies on sheet k0 ...
    t0 = x - k0                                       # ... and Log c = gamma.real + 2 pi i t0
    rho, t = gamma.real, t0                           # w_1 = gamma
    k = 0 if rule == "principal" else k0
    for n in range(1, max_iter + 1):
        if rho > 46.0:                                # |z_n| > 1e20
            return n, n - math.log(rho / 46.0) / math.log(p), k, t
        if n == max_iter:
            break
        sgn = -1 if k < 0 else 1
        q, r = divmod(a * abs(k), b)                  # p |k| = q + r / b exactly: the power, on the cover
        f = sgn * (r / b) + p * t                     # the angle of z^p in turns, less an integer
        fr = t0 - f
        d = complex(gamma.real - p * rho, TWO_PI * (fr - math.ceil(fr - 0.5)))      # log X, X = c / z^p
        if d.real > 36.0:                             # |X| huge: Log(1 + X) = Log X
            rho_new, turn = gamma.real, d.imag
        elif d.real < -36.0:                          # |X| tiny: Log(1 + X) = X
            rho_new, turn = p * rho + math.exp(d.real) * math.cos(d.imag), math.exp(d.real) * math.sin(d.imag)
        else:
            ell = cmath.log(1.0 + cmath.exp(d))       # the one principal logarithm of the step
            rho_new, turn = p * rho + ell.real, ell.imag
        s = f + turn / TWO_PI
        m = math.ceil(s - 0.5)
        rho, t = rho_new, s - m                       # w_(n+1) = p w_n + Log(1 + X)
        k = sgn * q + m                               # the lift keeps the index ...
        if rule == "principal":
            k = 0                                     # ... the principal rule throws it away ...
        elif rule == "c":
            k = k0 + math.floor(t0 - t + 0.5)         # ... the c-anchored rule takes the sheet nearest gamma
    return 0, float("nan"), k, t


def tetration_pixel(gamma, max_iter=200):
    """z -> c^z = exp(gamma z), z_0 = 1, on the cover: w_1 = gamma, w_(n+1) = gamma exp(w_n). No logarithm, no index.

    gamma: log c; its strip, (2k - 1) pi < Im gamma <= (2k + 1) pi, is branch k of c^z and the only choice there is.
    """
    g = w = gamma
    for n in range(1, max_iter):
        prev = w.real
        w = g * cmath.exp(w)
        if w.real > 46.0:
            return n + 1, (n + 1) - (math.log(w.real / 46.0) / math.log(w.real / prev) if prev > 0.0 else 0.0)
    return 0, float("nan")


rng = np.random.default_rng(20261223)
check_rows, F1["listing"] = [], []
worst = {}                                            # per kernel: the point with the largest difference
t0_ = time.time()
for a, b in ((5, 2), (7, 3)):
    for rule in ("lift", "principal", "c"):
        for sheet in (0, 3):
            if rule == "principal" and sheet:
                continue
            npts = 4000 if sheet == 0 else 1000
            cs = 2.0 * np.sqrt(rng.random(npts)) * np.exp(TWO_PI * 1j * rng.random(npts))
            gs = np.log(cs) + TWO_PI * 1j * sheet
            res = sl.lift_fields(gs[None, :], a / b, 200, rule=rule, backend="exact", exact_p=Fraction(a, b), q_max=0)
            mine = [lift_pixel(complex(g_), a, b, rule, 200) for g_ in gs]
            n_k, mu_k, klo, t_k = res["n"][0], res["mu"][0], res["klo"][0], res["t"][0]
            same_n = sum(1 for i in range(npts) if mine[i][0] == n_k[i])
            esc = [i for i in range(npts) if mine[i][0] > 0 and mine[i][0] == n_k[i]]
            dmu, at, iw = max((abs(mine[i][1] - mu_k[i]), mine[i][0], i) for i in esc)
            if rule != "lift" and dmu > worst.get("power", (0.0,))[0]:
                worst["power"] = (dmu, "z^(%d/%d) + c, rule %s" % (a, b, rule), complex(gs[iw]), mine[iw][:2], (int(n_k[iw]), float(mu_k[iw])),
                                  lift_pixel(complex(np.nextafter(gs[iw].real, 10.0), gs[iw].imag), a, b, rule, 200)[:2])
            same_k = sum(1 for i in range(npts) if (1 if mine[i][2] >= 0 else -1) * (abs(mine[i][2]) % (1 << 60)) == int(klo[i]))
            digits = max(len(str(abs(mine[i][2]))) for i in range(npts))
            check_rows.append(["$z^{%d/%d} + c$" % (a, b), rule, sheet, n0(npts), n0(same_n), n0(npts - len([i for i in range(npts) if n_k[i] > 0])), "%s (level %d)" % (sci(dmu), at), n0(same_k), digits])
            F1["listing"].append({"p": "%d/%d" % (a, b), "rule": rule, "sheet": sheet, "points": npts, "same_escape_index": same_n, "max_dmu": dmu, "same_sheet_index": same_k, "digits_of_k": digits})
for strip in (0, 1, -2):
    npts = 4000
    cs = (8.0 * rng.random(npts) - 4.0) + 1j * (8.0 * rng.random(npts) - 4.0)
    gs = np.log(cs) + TWO_PI * 1j * strip
    res = sl.exp_escape(gs[None, :], 200, full=False)
    mine = [tetration_pixel(complex(g_), 200) for g_ in gs]
    n_k, mu_k = res["n"][0], res["mu"][0]
    same_n = sum(1 for i in range(npts) if mine[i][0] == n_k[i])
    esc = [i for i in range(npts) if mine[i][0] > 0 and mine[i][0] == n_k[i]]
    dmu, at, iw = max((abs(mine[i][1] - mu_k[i]), mine[i][0], i) for i in esc)
    if dmu > worst.get("tetration", (0.0,))[0]:
        worst["tetration"] = (dmu, "tetration, strip %d" % strip, complex(gs[iw]), mine[iw], (int(n_k[iw]), float(mu_k[iw])),
                              tetration_pixel(complex(np.nextafter(gs[iw].real, 10.0), gs[iw].imag), 200))
    check_rows.append(["tetration $c^z$", "(none)", strip, n0(npts), n0(same_n), n0(npts - len([i for i in range(npts) if n_k[i] > 0])), "%s (level %d)" % (sci(dmu), at), "not fed back", ""])
    F1["listing"].append({"map": "tetration", "strip": strip, "points": npts, "same_escape_index": same_n, "max_dmu": dmu})
print("the listing against sl.lift_fields and sl.exp_escape on random points, 200 levels (%.0f s of plain Python)" % (time.time() - t0_))
tot = sum(r["points"] for r in F1["listing"])
print("%s points; the same escape level on %s; the same sheet index on %s of %s"
      % (n0(tot), n0(sum(r["same_escape_index"] for r in F1["listing"])), n0(sum(r["same_sheet_index"] for r in F1["listing"] if "same_sheet_index" in r)),
         n0(sum(r["points"] for r in F1["listing"] if "same_sheet_index" in r))))
_ = table(["Map", "Rule", "Sheet of $\\gamma$", "Points", "Same escape level", "Not escaped", "Largest $\\lvert\\Delta\\mu\\rvert$ (at escape level)", "Same sheet index (mod $2^{60}$)", "Digits of the largest $k$"], check_rows)
print("The largest differences sit on orbits that escape late, and such an orbit feels the last bit of its input:")
for key in ("power", "tetration"):
    dmu, what, g_, m_, k_, nxt = worst[key]
    print("   %s, gamma = %r: listing (n, mu) = (%d, %.6f), kernel (%d, %.6f); the listing with Re gamma one unit in the last place higher: (%d, %.6f), a move of %s"
          % (what, g_, m_[0], m_[1], k_[0], k_[1], nxt[0], nxt[1], ("%.2f" if abs(nxt[1] - m_[1]) >= 0.01 else "%.3f") % abs(nxt[1] - m_[1])))
F1["listing_worst"] = {key: {"case": w[1], "gamma": w[2], "listing": list(w[3]), "kernel": list(w[4]), "listing_one_ulp_higher": list(w[5])} for key, w in worst.items()}

# %% [markdown]
# The listing and the kernels give the same escape level on 39,999 of 40,000 points, and the same sheet index, to its last 60 bits, on 28,000 of 28,000; the largest index has 80 digits.
#
# - **The lift agrees to rounding** ($\lvert\Delta\mu\rvert$ at most $3.4\times10^{-12}$). The index agrees to the last bit although the angle is multiplied by $p$ at every level, because the index is constant on patches of the parameter plane and changes only across a seam (E3).
# - **The differences are elsewhere and are not a branch effect.** They sit in $\mu$ on orbits of the principal rule, the c-anchored rule and tetration that escape late; the largest ones are at the levels 94 to 143. Such an orbit is sensitive to the last bit of its input: with $\operatorname{Re}\gamma$ one unit in the last place higher, the listing's own $\mu$ moves by 0.48 in the first example and by 0.005 in the second. The listing and the kernel are two programs and do not round every operation alike. This is the ordinary sensitivity of an escape-time picture next to its set.

# %% [markdown]
# ## 3.5 Parameters and `render(params)`
#
# The plan asked for the parameters of the solution: the exponent, the map family, the view, the continuation mode, the twist profile, the sheet offset, the arithmetic backend and the colouring. This is what became of each.
#
# | Parameter | Values | Default | Decided in | In `sl.render(params)` |
# |---|---|---|---|---|
# | Map family | the power map $z^p + c$; tetration $c^z$, which is also $e^v + \kappa$; the circle map (gallery only) | power | E7, E8 | `map`: `power`, `tetration`, `circle` |
# | Exponent $p$ | a real $p > 0$, rational or irrational; a complex $p$ with $\operatorname{Re}p > 0$, for which the principal and the c-anchored rule are the pictures worth drawing | 5/2 | E1, E6, E7 | `p`: a number, `"a/b"`, `"phi"`, `"plastic"`, `"sqrt3"`, `"2+0.3i"` |
# | Continuation mode | pointwise: lift, principal, c-anchored; with a reference: z form, log form; propagated: rays from infinity, inside-out, flood, fast marching | lift | E1, E3, E4, E5 | `rule`: `lift`, `principal`, `c`; `zform` or `logform` with `ref`; a propagated branch through the hook `fields=` (`sl.march_branch` or `sl.march_flood`, then `sl.refine_branch` and `sl.lift_fields(itin=…)`) |
# | Twist profile | none | none | E8 | not a parameter. No profile lowered the cut edges without changing the set, and a continuous twist is either constant or not conformal. `sl.profile_escape` keeps the profiles for study |
# | Sheet offset | the sheet $k$ of $\gamma$. It is the same thing as one rotation of $c$ per level, by $\operatorname{fract}(p^nk)$ | 0 | E6 | in the view: `{kind: c, sheet: k}`, or a view that shows many sheets |
# | View | c-plane; unrolled $\gamma$-plane; sheets side by side; spiral; $\lambda = c^{\,p-1}$ for the c-anchored rule; $\kappa = \log\gamma$ for tetration; $\Omega$ for the circle map | c-plane | E6, E7, E9 | `view.kind`: `c`, `gamma`, `sheets`, `spiral`, `lambda`, `kappa`, `omega` |
# | Arithmetic backend | exact for a rational $\operatorname{Re}p$, fixed point for any other real $p$; float64 for tetration, the circle map and the z form | follows from $p$ | E3 | not a parameter: `sl.exponent(p)` picks it |
# | Colouring | base: count, stripes (even or odd), phase, sheet (signed or even), trap; shade: none, distance estimate, relief | count | E9 | `colour`, a spec of `sl.colour_fields`; `trap`; `interior` |
# | Drawing | a rank-1 lattice of 5, 8, 13, 21 or 34 samples, the mean in linear light, an R2 dither, PNG | fixed defaults, not parameters of the theory | E9 | `samples`, `sampler`, `shift`, `dither` |
#
# **Which rule with which colouring.** The rule of three cases of section 3.3, turned into a table of choices.
#
# | What is wanted | `rule` | Colouring | What the picture shows of the branch |
# |---|---|---|---|
# | The function continued from infinity, with a colouring that uses the angle | `lift` | any base; an even one (`stripes`, or `sheet` with `even: True`) if the negative real axis is not to show | the seam trees inside $\lvert c\rvert = 2^{1/(p-1)}$ and nothing outside; under an odd or cover colouring also the seam of level 1 on the negative real axis |
# | The classic set without visible tears | `principal` | even: `count`, `relief`, even `stripes`, a symmetric bounded `trap` | its cuts only next to the set (scene A: 168 cut edges under the count, 6 under even stripes; 8,683 under odd ones) |
# | One picture without sheets | `c`, view `lambda` | `count`, or a bounded `trap` | nothing under the count (15 cut edges); every seam under any angle colouring |
# | A zoom on the body without the cut that slices it | `zform`, with a bounded `ref` inside the window | `count`, the only one these rules take | another set of decorations: those beyond the old cut are not on this branch |
# | Every sheet at once | `lift`, view `sheets` or `spiral` | `sheet` | each sheet of $z$ at escape in a colour of its own |
# | Tetration, the exponential | none | the period of the cycle inside, the count outside | nothing: after the strip of $\gamma$ there is no branch to choose |
#
# The cell below prints the defaults of `sl.render`, shows which backend an exponent gets, and renders six parameter sets of the solution.

# %%
# The final render(params): its defaults, the backend that an exponent gets, and six parameter sets of the suggested solution.
print("sl.RENDER_DEFAULTS")
for k, v in sl.RENDER_DEFAULTS.items():
    print("   %-10s %r" % (k, v))
print("sl.COLOUR_DEFAULTS")
print("   " + ", ".join("%s=%r" % kv for kv in sl.COLOUR_DEFAULTS.items()))
print("sl.exponent picks the arithmetic:")
for p in (2, 2.5, "7/3", "phi", "plastic", "sqrt3", 3.7, "2+0.3i"):
    val, backend, ex = sl.exponent(p)
    print("   p = %-8r -> %-22s backend %-5s (%s)" % (p, ("%.6f" % val) if not isinstance(val, complex) else ("%.1f%+.1fi" % (val.real, val.imag)), backend,
                                                    "a/b = %s" % ex if isinstance(ex, Fraction) else ("multi-limb constant" if backend == "fixed" else ex)))

refB = E5B["deepest pixel, c = -0.3996+0.8504i: z form"]["reference"]
VIEW = {"kind": "c", "center": [-0.25, 0.0], "width": 3.4}
PRESETS = {
    "lift_even": ({"p": "5/2", "rule": "lift", "view": VIEW, "colour": {"base": "stripes", "depth": 0.7, "shade": "relief", "height": 4.0}},
                  "The default. The lift with an even angle colouring: no seam outside |c| = 1.587, the seam trees inside, and no seam on the negative real axis."),
    "principal_even": ({"p": "5/2", "rule": "principal", "view": VIEW, "colour": {"base": "count", "shade": "relief", "height": 4.0}},
                       "The classic set. The principal rule with an even colouring: its cuts are mirrors and do not show."),
    "c_lambda": ({"p": "5/2", "rule": "c", "view": {"kind": "lambda", "center": [-0.4, 0.0], "width": 5.0}, "colour": {"base": "count"}},
                 "The c-anchored rule in its own parameter lambda = c^(p-1): one sheet, no period; under the count only."),
    "zform_zoom": ({"p": "5/2", "rule": "zform", "ref": {"gamma": [float(refB[0]), float(refB[1])], "orbit": "principal"}, "max_iter": 300,
                    "view": {"kind": "c", "center": [-0.15, 1.10], "width": 0.5}, "colour": {"base": "count"}},
                   "A zoom (scene B) on the branch of a bounded reference inside it: the cut that sliced the decorations is gone, and so are the decorations beyond it."),
    "phi_spiral": ({"p": "phi", "rule": "lift", "view": {"kind": "spiral", "center": [0.0, 0.0], "width": 2.0, "x0": -0.9, "dx": 1.6, "gamma_a": 0.7},
                    "colour": {"base": "sheet", "shade": "relief", "height": 3.0}},
                   "Several sheets at once: the spiral view of z^phi + c with a colouring on the cover; teal: winding orbits whose z converges."),
    "tetration_kappa": ({"map": "tetration", "view": {"kind": "kappa", "re": [-3.0, -3.0 + TWO_PI], "im": [-math.pi, math.pi]}, "max_iter": 600, "tol": 1e-6},
                        "Tetration: every branch of c^z in the chart kappa = log log c. Nothing to continue."),
}
t0_ = time.time()
tiles = []
for name, (prm, note) in PRESETS.items():
    t1 = time.time()
    r = sl.render(dict(prm, name="F1_" + name, size=[480, 480], samples=5), cache=False)
    tiles.append(r["image"])
    print("%-16s %d x %d px, %d samples, %.1f s" % (name, r["image"].shape[1], r["image"].shape[0], r["info"]["samples"], time.time() - t1))
print("six parameter sets in %.0f s; top row: lift_even, principal_even, c_lambda; bottom row: zform_zoom, phi_spiral, tetration_kappa" % (time.time() - t0_))
sl.show_image(np.concatenate([np.concatenate(tiles[3:], axis=1), np.concatenate(tiles[:3], axis=1)], axis=0), "F1_presets")
F1["presets"] = {name: {"params": prm, "note": note} for name, (prm, note) in PRESETS.items()}

# %% [markdown]
# Six parameter sets, each at 480 px with five samples. They are stored with their notes in `results/F1.json` under `presets`.
#
# - **`lift_even`** (top left). The default: the lift of $z^{2.5} + c$ under even stripes with relief. Far out the stripes run unbroken. The body (black: trapped; brown: winding) ends at straight seams, not at a coast.
# - **`principal_even`** (top middle). The classic set under the count with relief. One cut can be seen where it leaves the set to the upper right, and its mirror image to the lower right; further out the count does not show them.
# - **`c_lambda`** (top right). The c-anchored rule in its own parameter $\lambda = c^{1.5}$: a single picture, without sheets and without a period.
# - **`zform_zoom`** (bottom left). Scene B on the branch of a reference deep in the set.
# - **`phi_spiral`** (bottom middle). $z^{\varphi} + c$ in the spiral view under the sheet colouring. Teal: winding orbits whose $z$ converges, the Pisot class of E6.
# - **`tetration_kappa`** (bottom right). Tetration in the chart $\kappa = \log\log c$. Cream: the convergent power tower.

# %% [markdown]
# ## 3.6 Limits and open questions
#
# **What the solution cannot do.**
#
# - **It does not remove the seams.** The centres are branch points. No order of propagation (E4), no reference (E5) and no profile (E8) is free of seams, and the picture depends on the order and on the reference as it depends on the rule. Rebasing a perturbation must be off: it returns the principal rule.
# - **The lift draws another set.** Its non-escaping set is bounded by seams, with a cliff in the potential: every edge between a trapped and an escaping pixel is a seam edge (415 of 415 and 2,546 of 2,546). The distance estimate therefore outlines the decorations and not the body. $d \le 2\,DE$ holds with seams counted as boundary; $d \ge DE/2$ does not hold. Scene B is empty under the lift.
# - **The band of C5 belongs to the pointwise lift.** A continued branch holds bounded orbits outside the band. For a Pisot exponent the angle runs away while $z_n$ converges. For a complex exponent a runaway angle ends in escape or at $z = c$.
# - **The frontier of the winding region moves with the depth.** Its escaping share grows from 42.5 % to 50.1 % to 52.0 % at 200, 1,000 and 2,000 levels, creeping towards $M_{\text{all}}$ like a waiting time. It is a resolved fractal, not noise.
# - **The cuts of the principal rule are hidden, not gone.** An odd colouring shows all of them, out to the escape radius.
# - **A c-plane picture has the seam of level 1.** Under an odd or cover colouring the negative real axis shows under every rule: its two sides are one sheet of $\gamma$ apart.
# - **Complex exponents.** The lift is not a usable picture: 39.1 % and 43.0 % of the window is the class "$z = c$ for ever", an escaping arm reaches $c = 0$, and the sheets run from all escape to all stuck. The c-anchored rule is periodic along $2\pi i/(p-1)$ in the orbit of $z/c$ only, not in the escape index. Seams around a centre are logarithmic spirals. Reference forms and twists take a real exponent.
# - **Sheets.** The full-depth picture of a rational exponent has no period (it is a limit of periodic ones); an irrational one has none from level 3. A sheet other than 0 keeps the principal body only for a Pisot exponent. "The continued function" on the unrolled plane depends on the path: rows from infinity have the period of the lift, columns the period $b$ near zero. The spiral view holds three to four sheets, the frieze any number.
# - **Colourings.** An orbit trap must be bounded and a colouring continuous in the orbit, or the picture has steps of its own. The reference forms take the count colouring only. The phase colouring is too fine to be scored.
# - **Precision and cost.** The sheet index grows by $\log_2 p$ bits per level (5,286 bits at level 4,000 for 5/2), so the exact kernels slow down on pixels that never escape. Continuation over a grid decides its sheets in float64, which is good for 24 to 26 levels on a winding orbit. The literal $\delta$ recursion of perturbation is unusable with the escape radius $e^{46}$, and float64 differences from an exact reference carry the lift past the horizon only on the reference's own patch.
#
# **What the measurements cannot say.**
#
# - **The cut metric is a lower bound.** It does not count cuts where the picture is unresolved or whose jump is below 0.25, and through $\mu$ it sees the modulus only. It ranks the rules by what the count shows; the seam edges rank them the other way. Scores under different colourings cannot be compared.
# - **Missing numbers.** The dashes of section 3.3 are listed by the cell below. The main ones: seam edges by continuation for the c-anchored rule; picture scores under the angle colourings for every propagated branch and reference form but two; seam edges of scene C and of the complex exponents; the time of a propagated branch at 1200 px.
# - **Supported, not established.** That the centres accumulate on the boundary (measured to level 7). That the lift is the analytic continuation beyond the first seam of a ray (it rests on the lift being analytic off its seams). That the two pictures of the chat are the two charts of E7 (the posted pictures were not compared).
# - **Not tested.** The noise methods of screenshot 0.2 other than the Roberts sequence: white noise turned into blue noise, rejection sampling in 16 dimensions, the 4-D sequence.
#
# **Open questions**, from the "not done" lists of the entries.
#
# 1. Does the frontier of the lift's winding region converge to the boundary of $M_{\text{all}}$? At 2,000 levels it is still 0.024 to 0.037 outside it (E8).
# 2. Is there a continuation step with an exact sheet index, and what does continuation cost beyond 28 levels on winding orbits? (E4)
# 3. $M_{\text{all}}$ and $M_{\text{some}}$ for exponents other than 5/2: do they have a description that needs no tree of branches? (E8)
# 4. Are the centres dense in the boundary? (E2)
# 5. $z \mapsto z^z + c$; Julia sets of the exponential family; `sin` and `cos` fractals beyond the circle map (E7, E8).
# 6. Twists for a complex exponent, and a reference-anchored rule that works for one (E5, E7).
# 7. A propagated branch at gallery size; stripe-average colouring; error diffusion; a reconstruction filter wider than a pixel (E9).
# 8. The one column without a period in the column march of E6, at $\operatorname{Re}\gamma = -0.39$.

# %%
# What a table needed and no results file holds; two open questions in numbers.
by_col = {}
for g_ in GAPS:
    by_col.setdefault((g_["table"], g_["column"]), []).append(g_["row"])
_ = table(["Table", "Not on disk", "Rows"], [["chat" if t == "chat" else "Table " + t, col, "%d: %s" % (len(rows), "; ".join(rows[:4]) + (" …" if len(rows) > 4 else ""))] for (t, col), rows in by_col.items()])
fr = one(E8["frontier"]["rows"], symbols="lift")
over = [r["lift_innermost_escape"][-1] - r["M_all_radius"] for r in E8["rays"]]
print("The frontier of the lift's winding region (window of width %.2f about c = %.2f): escaping share %s at %s levels; the most it can reach is %s."
      % (E8["frontier"]["window"]["width"], E8["frontier"]["window"]["center"]["re"], " / ".join(pc(v) for v in fr["escaping"]), " / ".join(n0(v) for v in E8["frontier"]["depths"]), pc(E8["frontier"]["ceiling"])))
print("   On %d rays its innermost escaping radius at %s levels is %.3f to %.3f above the boundary of M_all." % (len(over), n0(E8["frontier"]["depths"][-1]), min(over), max(over)))
print("Continuation over a grid trusts float64 for %d to %d levels on a winding orbit (E4); the exact kernels carry %s bits of sheet index at level %s for 5/2 (E8)."
      % (min(r["least_trusted_levels"] for r in trees), max(r["least_trusted_levels"] for r in trees), n0(E8["hidden_integer"]["bits_of_k_at_level_4000"]), n0(E8["hidden_integer"]["bit_recurrence_levels"] + 1)))
F1["gaps"] = GAPS

# %% [markdown]
# ## 3.7 The theory in one sentence, as it stands
#
# Part 1 began with this: *a branch cut, a hash and a low-discrepancy sequence are three ways of handling the same integer, the sheet index of a point on the universal cover of the punctured plane; `Arg`, `Log` and `fract` discard that integer, `floor` and the winding number keep it.* Nine experiments later the sentence stands, with three clauses added.
#
# - **Where the integer does harm.** Only where a map feeds it back through a multiplication by a non-integer. $z^p$ does: $p\,k$ has a fractional part, and that fraction is what a branch cut loses. The exponential and the circle map let the integer be read off and never use it, so tetration has no branch problem and no float64 horizon (E7, E8).
# - **Three ways of treating it.** A hash throws the sheet index away. A rotation only counts it. The lift of a rational power feeds it back one digit at a time: for 5/2 each level reads one bit of $k_n$ that no earlier level used (E8). That is why the sin-hash, the phase of a smooth function, is not a hash; why the Roberts sequence is the member $K = 0$ of the circle maps; and why the frontier of the lifted set looks like a halftone and is not noise.
# - **The fractional part put to use.** A sample position inside a pixel and a dither value are the same thing: a number in $[0, 1)$ added before a step function. The integer-add form of the Roberts sequence is the remedy of E3 in its simplest shape, never form the integer part, and its 32-bit constant is the constant of Fibonacci hashing, `0x9E3779B9` (E9).
#
# For the question of the chat this means: branch consistency is the wish to choose the integer in the same way for neighbours. It can be granted along a path and not over a region, because the integer is a winding number around the zeros of $z_n$, and every level has more of them.
#
# ## 3.8 Hand-on to the gallery
#
# The last session (F2) renders five pictures. It starts from the six parameter sets of section 3.5 and from the candidates that the entries recorded. The table sorts the candidates by the kinds of picture the plan asks for.

# %%
# The candidates that the gallery session inherits, sorted by the kinds of picture the plan asks for.
KIND = {"an uncut fractional exponent in the c-plane": ("E9_silk", "E9_trap_rings", "E5_sceneB_body_branch", "E3_lambda_plane", "E4_radial_slits", "E1_sceneB"),
        "an unrolled or spiral view": ("E9_phi_spiral", "E6_spiral_5_2", "E6_spiral_phi", "E6_frieze_phi", "E9_cliffs", "E3_unrolled_lift", "E2_phase_unrolled"),
        "tetration or the exponential": ("E7_tetration_spiral", "E7_exp_atlas", "E7_kappa_chart"),
        "a complex exponent or a twist profile": ("E7_complex_arm", "E8_walk_halo", "E5_exterior_anchor"),
        "the noise family": ("E8_circle_necklace", "E8_circle_copy", "E8_tongue"),
        "others": ("E3_seam_tree", "E3_winding_frontier", "E8_frontier_shards", "E4_inside_out", "E4_erased", "E5_sunburst")}
cands = {c["id"]: c for c in sl.load_candidates()}
assert sorted(cands) == sorted(i for ids in KIND.values() for i in ids), sorted(set(cands) ^ set(i for ids in KIND.values() for i in ids))
ready = lambda c: isinstance(c["params"].get("view"), dict)
_ = table(["F2 asks for", "Candidates (bold: its `params` are a complete input of `sl.render`)"],
          [[kind, ", ".join(("**`%s`**" if ready(cands[i]) else "`%s`") % i for i in ids)] for kind, ids in KIND.items()])
print("%d candidates from %d sessions, %d of them complete inputs of sl.render; six parameter sets of this part in results/F1.json (presets)."
      % (len(cands), len(set(c["session"] for c in cands.values())), sum(1 for c in cands.values() if ready(c))))
F1["candidates_by_kind"] = {k: list(v) for k, v in KIND.items()}
F1["solution"] = {"state": "w = rho + 2 pi i (k + t): rho = ln|z| a float, k an exact integer, t a float in (-1/2, 1/2]",
                  "default_rule": "lift", "alternatives": {"principal": "with a colouring that is even in the angle", "c": "under the count or a bounded trap", "zform": "from a bounded reference, for a zoom"},
                  "backend": "sl.exponent: exact (rational Re p) or fixed", "tetration": "w -> gamma exp(w): no rule, no backend; the strip of gamma is the branch",
                  "drawing": E9["defaults"], "not_parameters": ["twist profile", "an order of propagation as a default"]}
sl.save_result("F1", F1)
print("wrote results/F1.json: %d claims, %d statements of the chat, %d + %d rules in tables A and B, %d parameter sets, %d cells without a number"
      % (len(SCORE), len(CHAT), len(ROWS_A), len(ROWS_B), len(PRESETS), len(GAPS)))

# %% [markdown]
# - **Ready and not ready.** The candidates in bold are complete inputs of `sl.render`. The others were recorded before the pipeline existed and need their `params` rewritten in its terms: the E5 candidates are `rule: zform` with their reference, the E6 and E7 ones are the views `sheets`, `spiral` and `kappa`, the circle-map ones are `map: circle`. The propagated branches (`E4_*`, `E5_sunburst`) need the hook `fields=`.
# - **Captions.** A caption must name the rule and the parity of the colouring: the two decide which seams a picture shows.
# - **Rendering.** 3840 × 2400 px with 13 or 21 samples on the lattice, R2 dither, PNG; embedded at half size by a 2 × 2 box in linear light.
#
# This closes Part 3. Part 4 is the gallery.
