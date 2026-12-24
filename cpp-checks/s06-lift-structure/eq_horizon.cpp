// Section 6.3: the precision horizon (6.1), measured against 256 bits (Observation 6.6 (i), (ii)), and the
// blind depth of double precision (Fig. 6).
//
// Looked up in the notebook: the grids of (i) (48 x 48 points of the scene-A window, 80 levels; 32 x 50
// points of Re gamma in [-2.5, 1.5], Im gamma in [-pi, 3 pi], 140 levels), the horizon as the first level at
// which the unwrapped angle is off by more than 1e-3, and the tolerance e^28 of the blind depth.
#include "grid.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <algorithm>
#include <cmath>
#include <complex>

using namespace sd;
using cd = std::complex<double>;

namespace {
const double kTwoPi = 6.283185307179586476925286766559;
// the lift in double precision, the step of Section 3.1
std::vector<cd> lift_double(cd gamma, double p, int levels) {
  std::vector<cd> w = {gamma};
  for (int n = 1; n < levels; ++n) {
    const cd u = p * w.back(), d = gamma - u;
    cd ell;
    if (d.real() > 36.0) {
      ell = cd(d.real(), d.imag() - kTwoPi * std::ceil(d.imag() / kTwoPi - 0.5));
    } else {
      const cd x = std::exp(d);
      ell = cd(0.5 * std::log1p(2.0 * x.real() + std::norm(x)), std::atan2(x.imag(), 1.0 + x.real()));
    }
    w.push_back(u + ell);
  }
  return w;
}
struct Horizon { long points = 0, hits = 0, hits_not_winding = 0; std::vector<int> after_band; };
Horizon measure(const std::vector<Cx>& grid, double p_double, int levels) {
  const Real p(p_double);  // the reference uses the same binary number as the double kernel
  const Real band = band_angle(p);
  std::vector<int> horizon(grid.size(), 0), left(grid.size(), 0);
  par_for(grid.size(), [&](std::size_t i) {
    const std::vector<cd> wf = lift_double(cd(dbl(grid[i].re), dbl(grid[i].im)), p_double, levels);
    // the reference starts from the same double-precision parameter
    const Cx g(Real(dbl(grid[i].re)), Real(dbl(grid[i].im)));
    Cx w = g;
    for (int n = 1; n <= levels; ++n) {
      if (!left[i] && bmp::abs(w.im) > band) left[i] = n;
      const double v = wf[static_cast<std::size_t>(n - 1)].imag();
      if (!horizon[i] && (!std::isfinite(v) || bmp::abs(Real(v) - w.im) > Real("1e-3"))) horizon[i] = n;
      if (w.re > RHO_ESC) break;  // the reference orbit stops at escape
      w = lift_F(w, g, p);
    }
  });
  Horizon h;
  h.points = static_cast<long>(grid.size());
  for (std::size_t i = 0; i < grid.size(); ++i)
    if (horizon[i]) {
      ++h.hits;
      if (!left[i]) ++h.hits_not_winding;
      else h.after_band.push_back(horizon[i] - left[i]);
    }
  std::sort(h.after_band.begin(), h.after_band.end());
  return h;
}
}  // namespace

int main() {
  Report r("eq:horizon", "Section 6.3: the precision horizon, and Observation 6.6 (i), (ii)");
  const Real p52 = Real(5) / 2;

  // (6.1): ln(tau 2^M) / ln p levels. For double precision and tau = 1e-3 the paper writes 30 / ln p.
  const Real numerator = log(Real("1e-3") * pow2(53));
  r.note("ln(tau 2^M) for M = 53, tau = 1e-3 (the paper rounds it to 30)", str(numerator, 6), "30");
  r.digits("30 / ln p for p = 5/2", "32.7", 30 / log(p52));
  r.digits("30 / ln p for p = phi", "62.3", 30 / log(PHI()));
  r.note("the same with the unrounded numerator: 5/2 and phi", str(numerator / log(p52), 4) + " and " + str(numerator / log(PHI()), 4));
  r.note("the index grows by log2 p bits per level: 5/2 and phi", str(log(p52) / LN2(), 5) + " and " + str(log(PHI()) / LN2(), 5));

  // the blind depth of Fig. 6: the last level with |p Theta_n| <= e^28 for any start |Theta_1| <= pi
  r.label("fig:horizon");
  struct Blind { const char* name; Real p; int paper; };
  for (const Blind& b : {Blind{"plastic", PLASTIC(), 90}, Blind{"phi", PHI(), 53}, Blind{"2", Real(2), 37}, Blind{"7/3", Real(7) / 3, 31},
                         Blind{"5/2", p52, 28}, Blind{"3", Real(3), 24}, Blind{"3.7", Real("3.7"), 20}}) {
    // |Theta_n| <= p^{n-1} (pi + theta_p): the worst case of Theta_{n+1} = p Theta_n + pi
    int n = 1;
    while (b.p * pow(b.p, n) * (PI() + band_angle(b.p)) <= exp(Real(28))) ++n;  // level n + 1 still safe?
    r.count(std::string("blind depth of double precision, p = ") + b.name, b.paper, n);
  }
  r.digits("28 / ln p for p = 5/2 (the dashed curve)", "30.6", 28 / log(p52));

  // ---- Observation 6.6 (i): double precision against 256 bits
  r.label("obs:horizon (i)");
  {
    std::vector<Cx> grid;
    const Window w = Window::c_plane(Cx(0, 0), Real(4), 48);
    for (int j = 0; j < 48; ++j)
      for (int i = 0; i < 48; ++i) grid.push_back(w.gamma(i, j));
    const Horizon h = measure(grid, 2.5, 80);
    r.count("p = 5/2: grid points", 2304, h.points);
    r.count("p = 5/2: points whose angle is off by more than 1e-3 within 80 levels", 40, h.hits);
    r.count("... of which had not left the band (every one is a winding orbit)", 0, h.hits_not_winding);
    r.digits("p = 5/2: levels between leaving the band and the loss, median", "33", Real(h.after_band[h.after_band.size() / 2]));
    r.note("p = 5/2: smallest and largest (Fig. 6: 31 and 34)", std::to_string(h.after_band.front()) + " and " + std::to_string(h.after_band.back()), "31 and 34");
  }
  {
    std::vector<Cx> grid;
    const Window w = Window::unrolled_plane(Real("-2.5"), Real("1.5"), -PI(), 3 * PI(), 32, 50);
    for (int j = 0; j < 50; ++j)
      for (int i = 0; i < 32; ++i) grid.push_back(w.gamma(i, j));
    const Horizon h = measure(grid, dbl(PHI()), 140);
    r.count("p = phi: grid points", 1600, h.points);
    r.count("p = phi: points whose angle is off by more than 1e-3 within 140 levels", 309, h.hits);
    r.count("... of which had not left the band", 0, h.hits_not_winding);
    r.digits("p = phi: levels between leaving the band and the loss, median", "60", Real(h.after_band[h.after_band.size() / 2]));
    r.note("p = phi: smallest and largest (Fig. 6: 56 and 64)", std::to_string(h.after_band.front()) + " and " + std::to_string(h.after_band.back()), "56 and 64");
  }

  // ---- (ii): the exact index against the plain 256-bit lift, far beyond the double-precision horizon
  r.label("obs:horizon (ii)");
  {
    Rng rng(66);
    struct Case { const char* name; Exponent e; int depth; };
    long same = 0, total = 0;
    for (const Case& cs : {Case{"5/2", Exponent::ratio(5, 2), 70}, Case{"7/3", Exponent::ratio(7, 3), 70}, Case{"phi", Exponent::golden(700), 120}})
      for (int i = 0; i < 300; ++i) {
        const Cx gamma(rng.uniform(Real("-1.5"), Real("0.3")), rng.uniform(-PI(), 3 * PI()));
        Alg1 o(gamma, cs.e, Rule::Lift);
        const Outcome out = run(o, cs.depth);
        int level = 0;  // the same from Definition 3.1 as it stands
        Cx w = gamma;
        for (int n = 1; n <= cs.depth && !level; ++n) {
          if (w.re > RHO_ESC) level = n;
          else w = lift_F(w, gamma, cs.e.p);
        }
        ++total;
        if (level == out.level) ++same;
      }
    r.count("points compared (5/2 and 7/3 at 70 levels, phi at 120; paper: 1,800 with six backends)", 900, total);
    r.count("... with the same escape level under Algorithm 1 (exact index) and Definition 3.1 at 256 bits", 900, same);
  }
  return r.done();
}
