// Scene B (z^{5/2} + c, c-plane, centre -0.15 + 1.10 i, width 0.5, 300 levels): Table 2, column B, and
// Observation 6.4 (i): the lift lets all of it escape.
#include "scores.hpp"

using namespace sd;

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("tab:three-rules (B)", "Scene B under the three pointwise rules");
  r.note("pixels across (paper: 600), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window B = scene('B', nx);
  const Exponent e = Exponent::ratio(5, 2);
  const int levels = scene_levels('B');

  const RuleScore P = score(B, power_kernel(e, Rule::Principal, levels), 40);
  const RuleScore L = score(B, power_kernel(e, Rule::Lift, levels), 40);
  const RuleScore C = score(B, power_kernel(e, Rule::CAnchored, levels), 40);
  compare_count(r, "principal: cut edges", 1753, P.cut.cut_edges, full, 0.10);
  compare_count(r, "lift: cut edges", 307, L.cut.cut_edges, full, 0.10);
  compare_count(r, "c-anchored: cut edges", 200, C.cut.cut_edges, full, 0.10);
  r.label("obs:lift-picture");
  r.truth("(i) scene B escapes entirely under the lift", L.escaping == 1.0, str(Real(100 * L.escaping), 6) + " %");
  r.label("obs:reference (iii)");
  compare_share(r, "scene B: escaping share under the principal rule", "96.8", P.escaping, full);
  r.label("obs:principal-loci (i)");
  {
    long long on = 0, all = 0;
    const SeamScore any = seam_edges(P.lo, B.nx, B.ny, 64);
    for (std::size_t p = 0; p < P.lo.size(); ++p) {
      if (P.cut.cut_h[p]) { ++all; if (any.level_h[p]) ++on; }
      if (P.cut.cut_v[p]) { ++all; if (any.level_v[p]) ++on; }
    }
    r.note("scene B: cut edges of the principal rule / of which on an edge where some z_n crosses the negative real axis", with_commas(on) + " of " + with_commas(all));
  }
  r.label("app:metrics");
  r.note("scene B, principal: exterior edges that are not eligible, in percent (paper: 7 to 15 over scenes A to C)",
         str(Real(100 * (1.0 - static_cast<double>(P.cut.eligible_edges) / static_cast<double>(P.cut.exterior_edges))), 3));
  return r.done();
}
