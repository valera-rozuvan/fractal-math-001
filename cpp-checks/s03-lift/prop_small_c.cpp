// Proposition 3.14 (small parameters) and Observation 3.15 (i), first half: the band at small |c|.
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <atomic>

using namespace sd;

int main() {
  Report r("prop:small-c", "Proposition 3.14 and Observation 3.15 (i)");
  Rng rng(314);

  struct Case { const char* name; Exponent e; };
  const std::vector<Case> cases = {{"5/2", Exponent::ratio(5, 2)}, {"7/3", Exponent::ratio(7, 3)}, {"3/2", Exponent::ratio(3, 2)},
                                   {"phi", Exponent::golden(900)}, {"plastic", Exponent::plastic(900)}};
  bool winding_ok = true, trapped_ok = true, x_ok = true, eta_ok = true;
  long n_wind = 0, n_trap = 0;
  for (const Case& cs : cases) {
    const Real p = cs.e.p, theta_p = band_angle(p), cst = cstar(p);
    for (int i = 0; i < 120; ++i) {
      // |c| <= c* and |Im gamma| > theta_p: winding
      Real im = rng.uniform(theta_p * Real("1.001"), theta_p + 20);
      if (i % 2) im = -im;
      Cx gamma(log(cst * rng.uniform(Real("0.01"), 1)), im);
      Alg1 o(gamma, cs.e, Rule::Lift);
      Outcome out = run(o, 300);
      winding_ok = winding_ok && out.winding();
      ++n_wind;
      if (p > 2) {  // then |X_n| > 1 throughout, and the orbit never meets X_n = -1
        const std::vector<Cx> w = lift_orbit(gamma, p, 40);
        for (const Cx& wn : w) x_ok = x_ok && (gamma.re - p * wn.re) > 0;
      }
      // |Im gamma| < theta_p and r so small that arcsin|1/X_n| <= eta with |Theta_1| + p eta/(p-1) < theta_p
      const Real th1 = rng.uniform(-theta_p * Real("0.95"), theta_p * Real("0.95"));
      const Real eta = (theta_p - bmp::abs(th1)) * (p - 1) / p * Real("0.9");
      // (p r/(p-1))^p / r <= sin(eta)  <=>  r <= (sin(eta) ((p-1)/p)^p)^{1/(p-1)}
      Real rad = pow(sin(rmin(eta, PI() / 2)) * pow((p - 1) / p, p), 1 / (p - 1));
      rad = rmin(rad, cst) * rng.uniform(Real("0.3"), 1);
      gamma = Cx(log(rad), th1);
      const std::vector<Cx> w = lift_orbit(gamma, p, 300);
      for (const Cx& wn : w) {
        trapped_ok = trapped_ok && bmp::abs(wn.im) < theta_p && wn.re < 0;
        eta_ok = eta_ok && bmp::abs(wn.im - th1) <= eta;
      }
      ++n_trap;
    }
  }
  r.note("exponents 5/2, 7/3, 3/2, phi, plastic; parameters above the band / inside it", std::to_string(n_wind) + " / " + std::to_string(n_trap));
  r.truth("|c| <= c*, |Im gamma| > theta_p: the lifted orbit is winding (300 levels, exact index)", winding_ok);
  r.truth("p > 2: |X_n| > 1 at every level, so the orbit is defined for all n", x_ok);
  r.truth("|Im gamma| < theta_p, r small as in the proof: the orbit is trapped", trapped_ok);
  r.truth("... and its angle stays within eta of Im gamma (the induction of the proof)", eta_ok);

  // Observation 3.15 (i): p = 5/2, four circles inside |c| = c*, 3600 samples each.
  // Looked up in the notebook: the radii 0.05, 0.15, 0.25, 0.32 and the depth of 400 levels.
  r.label("obs:classes (i)");
  const Exponent e52 = Exponent::ratio(5, 2);
  const std::vector<Real> radii = {Real("0.05"), Real("0.15"), Real("0.25"), Real("0.32")};
  const int per_circle = 3600;
  std::atomic<long> in_total{0}, in_trapped{0}, out_total{0}, out_winding{0};
  par_for(radii.size() * per_circle, [&](std::size_t idx) {
    const Real rad = radii[idx / per_circle];
    const Real theta = -PI() + TWO_PI() * (Real(static_cast<int>(idx % per_circle)) + Real(0.5)) / per_circle;
    Alg1 o(Cx(log(rad), theta), e52, Rule::Lift);
    const Outcome out = run(o, 400);
    if (bmp::abs(theta) < band_angle(e52.p)) {
      ++in_total;
      if (out.trapped()) ++in_trapped;
    } else {
      ++out_total;
      if (out.winding()) ++out_winding;
    }
  });
  r.count("samples with |arg c| < 120 degrees", 9600, in_total);
  r.count("... of which trapped", 9600, in_trapped);
  r.count("the other samples", 4800, out_total);
  r.count("... of which winding", 4800, out_winding);
  return r.done();
}
