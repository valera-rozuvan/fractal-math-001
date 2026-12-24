// Scene A (z^{5/2} + c, c-plane, centre 0, width 4, 200 levels) under the three pointwise rules, at 600 and at
// 1200 pixels, with the two scores of Appendix A. Serves Table 2 and Observations 3.15 (iii), 5.1 (i),
// 5.5 (iii), (v), 6.4, 6.6 (iv), 6.8 and the calibration numbers of Appendix A.
#include "scores.hpp"

#include <algorithm>
#include <complex>

using namespace sd;

namespace {
double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[v.size() / 2];
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("tab:three-rules", "Scene A under the three pointwise rules (Table 2 and the Observations that use it)");
  r.note("pixels across (paper: 600), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window A = scene('A', nx);
  const Exponent e = Exponent::ratio(5, 2);
  const int levels = scene_levels('A');

  const RuleScore P = score(A, power_kernel(e, Rule::Principal, levels), 40);
  const RuleScore L = score(A, power_kernel(e, Rule::Lift, levels), 40);
  const RuleScore C = score(A, power_kernel(e, Rule::CAnchored, levels), 40);

  // ---- Table 2, scene A
  compare_count(r, "principal: cut edges", 159, P.cut.cut_edges, full, 0.10);
  compare_count(r, "lift: cut edges", 813, L.cut.cut_edges, full, 0.10);
  compare_count(r, "c-anchored: cut edges", 17, C.cut.cut_edges, full, 0.25);
  compare_count(r, "principal: seam edges between escaping pixels, up to level 40", 56363, P.seam.seam_edges, full, 0.02);
  compare_count(r, "lift: seam edges", 6277, L.seam.seam_edges, full, 0.02);
  compare_count(r, "principal: seam edges in the resolved part", 34570, P.seam.resolved, full, 0.03);
  compare_count(r, "principal: ... that the count shows as cut edges", 159, P.seam.seen, full, 0.10);
  compare_count(r, "lift: seam edges in the resolved part", 928, L.seam.resolved, full, 0.05);
  compare_count(r, "lift: ... that the count shows", 807, L.seam.seen, full, 0.10);
  // The c-anchored rule. Counted like the other two (a side code while z_n is still iterated) the seam edges are
  // fewer than the paper's. The paper's numbers are met when the level at which a pixel escapes is counted too:
  // there Log(z_n / c) still has a side, but z_n is not raised to the power any more.
  r.note("c-anchored: seam edges, the side of Log(z_n / c) taken while z_n is still iterated / of those resolved", with_commas(C.seam.seam_edges) + " / " + with_commas(C.seam.resolved));
  {
    std::vector<Pixel> with_escape = C.lo;
    for (Pixel& px : with_escape)
      if (px.escaped() && px.level <= 64) {
        if (px.aux[0] > 0) px.plus |= std::uint64_t(1) << (px.level - 1);
        if (px.aux[0] < 0) px.minus |= std::uint64_t(1) << (px.level - 1);
      }
    const SeamScore s2 = seam_edges(with_escape, A.nx, A.ny, 40, &C.cut);
    compare_count(r, "c-anchored: seam edges, the level of escape included", 101801, s2.seam_edges, full, 0.02);
    compare_count(r, "c-anchored: seam edges in the resolved part, the level of escape included", 79684, s2.resolved, full, 0.03);
  }
  compare_count(r, "c-anchored: ... that the count shows", 17, C.seam.seen, full, 0.25);
  compare_share(r, "principal: escaping share", "88.1", P.escaping, full);
  compare_share(r, "lift: escaping share", "95.0", L.escaping, full);
  compare_share(r, "c-anchored: escaping share", "88.0", C.escaping, full);
  r.truth("the two scores rank the rules in opposite order: cut edges c-anchored < principal < lift, seam edges the reverse",
          C.cut.cut_edges < P.cut.cut_edges && P.cut.cut_edges < L.cut.cut_edges && C.seam.seam_edges > P.seam.seam_edges && P.seam.seam_edges > L.seam.seam_edges);

  // ---- Observation 6.4
  r.label("obs:lift-picture");
  compare_share(r, "(i) lift: trapped share of the picture", "3.65", L.trapped, full);
  compare_share(r, "(i) lift: winding share", "1.33", L.winding, full);
  {
    std::vector<double> jumps;  // the jump of mu across the resolved seam edges of the lift
    for (int j = 0; j < A.ny; ++j)
      for (int i = 0; i < A.nx; ++i)
        for (int dir = 0; dir < 2; ++dir) {
          if ((dir == 0 && i + 1 >= A.nx) || (dir == 1 && j + 1 >= A.ny)) continue;
          const std::size_t p = A.at(i, j), q = dir == 0 ? p + 1 : p + static_cast<std::size_t>(A.nx);
          const int lvl = (dir == 0 ? L.seam.level_h : L.seam.level_v)[p];
          if (lvl && L.lo[p].escaped() && L.lo[q].escaped() && L.cut.eligible[p] && L.cut.eligible[q]) jumps.push_back(std::fabs(L.lo[p].mu - L.lo[q].mu));
        }
    if (full) r.digits("(ii) lift: median jump of mu across its resolved seam edges", "1.87", Real(median(jumps)));
    else r.note("(ii) lift: median jump of mu across its resolved seam edges", str(Real(median(jumps)), 4), "1.87");
  }
  r.note("(ii) the principal rule has this many times the seam edges of the lift (paper: nine times)", str(Real(static_cast<double>(P.seam.seam_edges) / static_cast<double>(L.seam.seam_edges)), 3));

  // ---- Observation 3.15 (iii): B = w_n / p^{n-1} at 200 levels on the non-escaping pixels
  r.label("obs:classes (iii)");
  {
    const double scale = dbl(pow(e.p, levels - 1));
    double b_trapped = 0, re_winding = 0;
    std::vector<double> im_winding;
    for (const Pixel& p : L.lo) {
      if (p.escaped()) continue;
      const double re = p.aux[0] / scale, im = p.aux[1];
      if (p.left_band) {
        re_winding = std::max(re_winding, std::fabs(re));
        im_winding.push_back(std::fabs(im));
      } else {
        b_trapped = std::max(b_trapped, std::hypot(re, im));
      }
    }
    r.band("largest |B| on the trapped pixels (paper: 3e-79)", "3e-79", Real(b_trapped), Real("1e-79"), Real("9e-79"), "B taken at level 200; one level more or less is a factor 2.5");
    r.band("largest |Re B| on the winding pixels (paper: 1e-78)", "1e-78", Real(re_winding), Real("3e-79"), Real("3e-78"), "the same");
    if (full) r.digits("median |Im B| on the winding pixels", "3.43", Real(median(im_winding)));
    else r.note("median |Im B| on the winding pixels", str(Real(median(im_winding)), 4), "3.43");
  }

  // ---- Observation 5.1 (i) and 5.5 (iii): the cut edges of the principal rule lie on its seams
  r.label("obs:principal-loci (i)");
  {
    long long on = 0, all = 0;
    const SeamScore any = seam_edges(P.lo, A.nx, A.ny, 64);
    for (std::size_t p = 0; p < P.lo.size(); ++p) {
      if (P.cut.cut_h[p]) { ++all; if (any.level_h[p]) ++on; }
      if (P.cut.cut_v[p]) { ++all; if (any.level_v[p]) ++on; }
    }
    r.note("scene A: cut edges of the principal rule / of which on an edge where some z_n crosses the negative real axis (A, B, C together: 11,451 of 11,464)",
           with_commas(on) + " of " + with_commas(all));
  }
  // ---- Observation 5.5 (v): exterior pixel pairs across the negative real axis
  r.label("obs:mirror (v)");
  {
    long long pairs = 0, cuts = 0;
    for (int i = 0; i < A.nx / 2; ++i) {
      const std::size_t below = A.at(i, A.ny / 2 - 1);
      if (P.lo[below].escaped() && P.lo[below + static_cast<std::size_t>(A.nx)].escaped()) {
        ++pairs;
        if (P.cut.cut_v[below]) ++cuts;
      }
    }
    compare_count(r, "p = 5/2, principal: exterior pixel pairs across the negative real axis", 169, pairs, full, 0.02);
    compare_count(r, "... of which cut edges", 0, cuts, full, 0.0);
  }
  // ---- Appendix A: the share of exterior edges that is not eligible (paper: between 7 % and 15 % on scenes A to C)
  r.label("app:metrics");
  for (const RuleScore* s : {&P, &L, &C}) {
    const double share = 1.0 - static_cast<double>(s->cut.eligible_edges) / static_cast<double>(s->cut.exterior_edges);
    r.note(std::string("scene A, ") + (s == &P ? "principal" : s == &L ? "lift" : "c-anchored") + ": exterior edges that are not eligible, in percent (paper: 7 to 15 over scenes A to C)", str(Real(100 * share), 3));
  }
  return r.done();
}
