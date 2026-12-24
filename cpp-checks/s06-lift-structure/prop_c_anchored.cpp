// Proposition 6.7 and Observation 6.8: the c-anchored rule is the principal rule of zeta -> lambda zeta^p + 1.
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <atomic>
#include <mutex>

using namespace sd;

int main() {
  Report r("prop:c-anchored", "Proposition 6.7 and Observation 6.8: the c-anchored rule");
  Rng rng(67);

  Real worst_zeta = 0, worst_period = 0, worst_mandel = 0, worst_reflect = 0;
  bool angle_ok = true;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Cx gamma(rng.uniform(-2, Real("0.4")), rng.uniform(-20, 20));
      const std::vector<Cx> w = c_anchored_orbit(gamma, e.p, 10);  // equation (6.4)
      const Cx lambda = exp((e.p - 1) * gamma);
      Cx zeta(1, 0);
      for (std::size_t n = 0; n < w.size(); ++n) {
        if (w[n].re - gamma.re > 200) break;
        worst_zeta = rmax(worst_zeta, rel_err(exp(w[n] - gamma), zeta));  // zeta_n = z_n / c
        angle_ok = angle_ok && bmp::abs(w[n].im - gamma.im) <= PI() * (1 + pow2(-(BITS - 20)));
        zeta = lambda * Pow(zeta, e.p) + Cx(1, 0);
      }
      // periodic in gamma with the period 2 pi i/(p-1): the orbit moves up by exactly the period
      const Cx shift(0, TWO_PI() / (e.p - 1));
      const std::vector<Cx> w2 = c_anchored_orbit(gamma + shift, e.p, 10);
      for (std::size_t n = 0; n < w.size(); ++n) {
        if (w[n].re - gamma.re > 200) break;
        worst_period = rmax(worst_period, abs(w2[n] - w[n] - shift) / (1 + abs(w[n])));
      }
      // across a seam (zeta_n = -s) the two values of zeta_{n+1} - 1 are mirror images in the line of direction lambda
      const Real s = rng.uniform(Real("0.1"), 3);
      const Cx up = lambda * pow(s, e.p) * cis(PI() * e.p), down = lambda * pow(s, e.p) * cis(-PI() * e.p);
      worst_reflect = rmax(worst_reflect, rel_err(down, (lambda / conj(lambda)) * conj(up)));
    }
  for (int i = 0; i < 100; ++i) {  // p = 2: z = lambda zeta turns the family into z^2 + lambda
    const Cx lambda(rng.uniform(-2, 1), rng.uniform(-1, 1));
    Cx zeta(1, 0), z = lambda;
    for (int n = 0; n < 8 && abs(z) < 1000; ++n) {
      worst_mandel = rmax(worst_mandel, rel_err(lambda * zeta, z));
      zeta = lambda * zeta * zeta + Cx(1, 0);
      z = z * z + lambda;
    }
  }
  r.identity("zeta_n = z_n / c satisfies zeta_{n+1} = lambda Pow(zeta_n, p) + 1, lambda = e^{(p-1) gamma}", worst_zeta, 40);
  r.identity("the rule is periodic in gamma with the period 2 pi i/(p-1)", worst_period, 40);
  r.truth("|Theta_n - Im gamma| <= pi at every level: no winding orbit, no precision horizon", angle_ok);
  r.identity("p = 2: it is the Mandelbrot set with lambda = c (z = lambda zeta)", worst_mandel, 40);
  r.identity("across a seam the two values of zeta_{n+1} - 1 are reflections in the line of direction lambda", worst_reflect, 40);

  // ---- Observation 6.8: random parameters on five sheets; the shift by 2 pi i/(p-1) changes nothing
  r.label("obs:c-anchored");
  struct Case { const char* name; Exponent e; };
  const std::vector<Case> cases = {{"5/2", Exponent::ratio(5, 2)}, {"phi", Exponent::golden(700)}, {"7/3", Exponent::ratio(7, 3)}};
  std::vector<Cx> gammas;
  for (int i = 0; i < 4000; ++i) gammas.push_back(Cx(rng.uniform(-2, Real("0.6")), rng.uniform(-5 * PI(), 5 * PI())));
  std::atomic<long> level_changed{0}, compared{0};
  Real worst_mu = 0;
  std::mutex mtx;
  par_for(gammas.size(), [&](std::size_t i) {
    const Case& cs = cases[i % cases.size()];
    Alg1 a(gammas[i], cs.e, Rule::CAnchored), b(gammas[i] + Cx(0, TWO_PI() / (cs.e.p - 1)), cs.e, Rule::CAnchored);
    const Outcome oa = run(a, 200), ob = run(b, 200);
    ++compared;
    if (oa.level != ob.level) ++level_changed;
    else if (oa.level) {
      std::lock_guard<std::mutex> lock(mtx);
      worst_mu = rmax(worst_mu, bmp::abs(oa.mu - ob.mu));
    }
  });
  r.count("random parameters on five sheets, p = 5/2, phi, 7/3 in turn", 4000, compared);
  r.count("... whose escape level changes under the shift of gamma by 2 pi i/(p-1)", 0, level_changed);
  r.below("... largest change of mu (paper: 7e-9 in double precision)", worst_mu, pow2(-(BITS - 80)), "7e-9");
  return r.done();
}
