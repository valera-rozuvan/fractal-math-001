// Proposition 3.3 (integer exponents): the classical orbit on every branch, and the Boettcher coordinate.
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:integer", "Proposition 3.3: integer exponents");
  Rng rng(33);

  // (a) every branched orbit projects to the classical orbit z_1 = c, z_{n+1} = z_n^d + c
  Real worst = 0;
  for (int d = 2; d <= 3; ++d)
    for (int i = 0; i < 200; ++i) {
      const Cx gamma(rng.uniform(-2, Real("0.5")), rng.uniform(-9, 9));
      std::vector<int> sheets(7);
      for (int& s : sheets) s = static_cast<int>(rng.integer(-3, 3));
      const std::vector<Cx> w = branched_orbit(gamma, Real(d), sheets);
      const Cx c = exp(gamma);
      Cx z = c;
      for (std::size_t n = 0; n < w.size(); ++n) {
        worst = rmax(worst, rel_err(exp(w[n]), z));
        z = (d == 2 ? z * z : z * z * z) + c;
      }
    }
  r.identity("(a) e^{w_n} is the classical z_n on random branches, d = 2, 3, 8 levels", worst, 40);

  // (b) B(gamma) on Re gamma > ln 2 / (d - 1)
  bool x_half = true;
  Real worst_series = 0, worst_green = 0, worst_cr = 0, worst_far = 0;
  for (int d = 2; d <= 3; ++d) {
    const Real p(d);
    auto B_of = [&](const Cx& gamma) {
      Cx w = gamma;
      Real scale = 1;
      for (int n = 1; n < 400 && w.re < 100000; ++n) {
        w = lift_F(w, gamma, p);
        scale *= p;
      }
      return w / scale;
    };
    for (int i = 0; i < 80; ++i) {
      const Cx gamma(LN2() / (d - 1) + rng.uniform(Real("0.001"), 3), rng.uniform(-9, 9));
      const std::vector<Cx> w = lift_orbit(gamma, p, 12);
      Cx series = gamma;
      for (int n = 1; n <= 11; ++n) {
        const Cx dd = gamma - p * w[static_cast<std::size_t>(n - 1)];
        x_half = x_half && exp(dd.re) <= Real(0.5);
        series += log1p_exp(dd) / pow(p, n);
      }
      const Cx B = B_of(gamma);
      worst_series = rmax(worst_series, abs(series - B) - 2 * exp(gamma.re - p * w[11].re) / pow(p, 11));
      // Re B is the Green function: lim d^{-(n-1)} ln|z_n| along the classical orbit, moduli only
      const Cx c = exp(gamma);
      Cx z = c;
      Real green = 0, scale = 1;
      for (int n = 1; n < 400; ++n) {
        green = log(norm(z)) / 2 / scale;
        if (green * scale > 100000) break;
        z = (d == 2 ? z * z : z * z * z) + c;
        scale *= p;
      }
      worst_green = rmax(worst_green, bmp::abs(B.re - green));
      const Real h = pow2(-70);
      const Cx dx = (B_of(gamma + Cx(h, 0)) - B_of(gamma - Cx(h, 0))) / (2 * h);
      const Cx dy = (B_of(gamma + Cx(0, h)) - B_of(gamma - Cx(0, h))) / (2 * h);
      worst_cr = rmax(worst_cr, abs(dx + I() * dy));
    }
    for (const Real& far : {Real(10), Real(30)}) {  // B - gamma -> 0: its terms are below |c|^{1-d}
      const Cx gamma(far, Real("0.9"));
      worst_far = rmax(worst_far, abs(B_of(gamma) - gamma) / exp((1 - d) * far));
    }
  }
  r.truth("(b) |X_n| <= 1/2 on the half plane Re gamma > ln 2 / (d - 1)", x_half);
  r.below("(b) lim w_n / d^{n-1} = gamma + sum d^{-n} Log(1 + X_n), beyond the tail bound", worst_series, pow2(-(BITS - 40)));
  r.identity("(b) Re B = the Green function lim d^{-(n-1)} ln|z_n| of the classical orbit", worst_green, 40);
  r.below("(b) B is holomorphic: Cauchy-Riemann by central differences, step 2^-70", worst_cr, pow2(-100));
  r.below("(b) |B(gamma) - gamma| / |c|^{1-d} at Re gamma = 10, 30 (B - gamma -> 0)", worst_far, Real(2));
  return r.done();
}
