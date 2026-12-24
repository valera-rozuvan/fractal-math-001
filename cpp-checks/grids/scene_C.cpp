// Scene C (z^phi + c, unrolled, Re gamma in [-2.5, 1.5], Im gamma in [-pi, 7 pi], 200 levels): Table 2,
// column C, and Observation 3.15 (i): where the trapped strip ends.
//
// At the paper's size this scene has 2.26 million pixels, 9 million at double resolution, and three rules:
// hours at 256 bits. The default is 150 pixels across; --width 600 runs the paper's size.
#include "scores.hpp"

using namespace sd;

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv, 150);
  const bool full = nx == 600;
  Report r("tab:three-rules (C)", "Scene C under the three pointwise rules");
  r.note("pixels across (paper: 600; default here 150), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Exponent e = Exponent::golden(900);
  const int levels = scene_levels('C');

  // Observation 3.15 (i): on the paper's own grid the trapped strip ends within a pixel of pi phi.
  // Looked up: it is read off column 5 of the 600-pixel grid, at Re gamma = -2.463.
  r.label("obs:classes (i)");
  {
    const Window C600 = scene('C', 600);
    const PixelKernel lift = power_kernel(e, Rule::Lift, levels);
    Real top = 0;
    for (int j = 0; j < C600.ny; ++j) {
      const Cx g = C600.gamma(5, j);
      if (g.im < Real("4.9") || g.im > Real("5.3")) continue;
      const Pixel px = lift(g);
      if (!px.escaped() && !px.left_band) top = rmax(top, g.im);
    }
    r.digits("p = phi: the trapped strip of scene C ends at Im gamma =", "5.0815", top);
    r.below("... within one pixel of theta_phi = pi phi = 5.0832", bmp::abs(top - PI() * PHI()), C600.dy);
  }

  r.label("tab:three-rules (C)");
  const Window C = scene('C', nx);
  const RuleScore P = score(C, power_kernel(e, Rule::Principal, levels), 40);
  const RuleScore L = score(C, power_kernel(e, Rule::Lift, levels), 40);
  const RuleScore A = score(C, power_kernel(e, Rule::CAnchored, levels), 40);
  compare_count(r, "principal: cut edges", 9552, P.cut.cut_edges, full, 0.10);
  compare_count(r, "lift: cut edges", 1893, L.cut.cut_edges, full, 0.10);
  compare_count(r, "c-anchored: cut edges", 1480, A.cut.cut_edges, full, 0.10);
  if (P.cut.cut_edges < 20) r.note("the picture is too small for the ranking of Table 2 to show", "");
  else r.truth("the ranking of Table 2 for scene C: c-anchored < lift < principal", A.cut.cut_edges < L.cut.cut_edges && L.cut.cut_edges < P.cut.cut_edges,
          with_commas(A.cut.cut_edges) + " < " + with_commas(L.cut.cut_edges) + " < " + with_commas(P.cut.cut_edges));
  r.note("escaping share: principal / lift / c-anchored, in percent", str(Real(100 * P.escaping), 4) + " / " + str(Real(100 * L.escaping), 4) + " / " + str(Real(100 * A.escaping), 4));
  r.note("lift: trapped / winding share, in percent", str(Real(100 * L.trapped), 4) + " / " + str(Real(100 * L.winding), 4));
  r.label("app:metrics");
  r.note("scene C, principal: exterior edges that are not eligible, in percent (paper: 7 to 15 over scenes A to C)",
         str(Real(100 * (1.0 - static_cast<double>(P.cut.eligible_edges) / static_cast<double>(P.cut.exterior_edges))), 3));
  return r.done();
}
