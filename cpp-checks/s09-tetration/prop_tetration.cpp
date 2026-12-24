// Proposition 9.1 (tetration on the cover), 9.3 (the exponential family), 9.5 (the convergent tower).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:tetration", "Propositions 9.1, 9.3 and 9.5: tetration and the exponential family");
  Rng rng(91);

  // 9.1: w_1 = gamma, w_{n+1} = gamma e^{w_n} satisfies e^{w_n} = z_n for z_0 = 1, z_{n+1} = e^{gamma z_n}
  Real worst = 0, worst_b = 0, worst_c = 0, worst_cr = 0, worst_kappa = 0, worst_factor = 0;
  bool escape_same = true;
  auto orbit = [](const Cx& gamma, int levels) {
    std::vector<Cx> w = {gamma};
    for (int n = 1; n < levels && bmp::abs(w.back().re) < 300; ++n) w.push_back(gamma * exp(w.back()));
    return w;
  };
  for (int i = 0; i < 300; ++i) {
    const Cx gamma(rng.uniform(-2, 2), rng.uniform(-9, 9));
    const std::vector<Cx> w = orbit(gamma, 8);
    Cx z(1, 0);
    for (std::size_t n = 0; n < w.size(); ++n) {
      z = exp(gamma * z);  // z_{n+1}
      worst = rmax(worst, rel_err(exp(w[n]), z));
      if (n > 0) worst_c = rmax(worst_c, bmp::abs(abs(w[n]) - abs(gamma) * abs(exp(w[n - 1]))) / (1 + abs(w[n])));  // (c)
    }
    // (b) gamma + 2 pi i k: z_1 = c is unchanged and z_2 is multiplied by e^{2 pi i k c}
    const int k = static_cast<int>(rng.integer(-4, 4));
    const Cx g2 = gamma + Cx(0, TWO_PI() * k), c = exp(gamma);
    worst_b = rmax(worst_b, rel_err(exp(g2), c));
    worst_b = rmax(worst_b, rel_err(exp(g2 * c), exp(gamma * c) * exp(Cx(0, TWO_PI() * k) * c)));
    // (a) the lifted orbit is holomorphic in gamma: Cauchy-Riemann for w_4 by central differences
    if (w.size() >= 4 && abs(w[3]) < 50) {
      const Real h = pow2(-70);
      const Cx dx = (orbit(gamma + Cx(h, 0), 4)[3] - orbit(gamma - Cx(h, 0), 4)[3]) / (2 * h);
      const Cx dy = (orbit(gamma + Cx(0, h), 4)[3] - orbit(gamma - Cx(0, h), 4)[3]) / (2 * h);
      worst_cr = rmax(worst_cr, abs(dx + I() * dy) / (1 + abs(dx)));
    }
    // 9.3: with kappa a logarithm of gamma and E(v) = e^v + kappa:  w_n = E^n(kappa) - kappa
    const Cx kappa = Log(gamma) + Cx(0, TWO_PI() * rng.integer(-2, 2));
    Cx v = kappa;
    for (std::size_t n = 0; n < w.size(); ++n) {
      v = exp(v) + kappa;  // E^{n+1}(kappa)
      worst_kappa = rmax(worst_kappa, abs(v - kappa - w[n]) / (1 + abs(w[n])));
      escape_same = escape_same && ((w[n].re > RHO_ESC) == (v.re > RHO_ESC + kappa.re) || bmp::abs(w[n].re - RHO_ESC) < Real("1e-30"));
    }
    // the chart kappa -> c = exp(exp kappa) has the local factor dc/dkappa = c gamma
    const Real h = pow2(-70);
    const Cx dc = (exp(exp(kappa + Cx(h, 0))) - exp(exp(kappa - Cx(h, 0)))) / (2 * h);
    worst_factor = rmax(worst_factor, rel_err(dc, c * gamma));
  }
  r.identity("e^{w_n} = z_n along 300 orbits (levels while |Re w| < 300)", worst, 60);
  r.below("(a) w_4 is holomorphic in gamma: Cauchy-Riemann by central differences (relative)", worst_cr, pow2(-90));
  r.identity("(b) gamma + 2 pi i k leaves z_1 = c and multiplies z_2 by e^{2 pi i k c}", worst_b, 60);
  r.identity("(c) |w_{n+1}| = |gamma| |z_n|", worst_c, 60);
  r.label("prop:kappa");
  r.identity("w_n = E^n(kappa) - kappa for E(v) = e^v + kappa, any logarithm kappa of gamma", worst_kappa, 60);
  r.truth("Re w_n > rho_esc exactly when Re E^n(kappa) > rho_esc + Re kappa", escape_same);
  r.below("dc/dkappa = c gamma for c = exp(exp kappa), by a central difference (relative)", worst_factor, pow2(-90));

  // ---- 9.5: z -> e^{gamma z} has an attracting fixed point iff gamma = t e^{-t}, |t| < 1; t is its multiplier
  r.label("prop:shell-thron");
  Real worst_fixed = 0, worst_mult = 0, worst_conv = 0;
  bool below_e = true;
  for (int i = 0; i < 300; ++i) {
    const Cx t = rng.uniform(0, Real("0.9")) * cis(rng.uniform(0, TWO_PI()));
    const Cx gamma = t * exp(-t), zs = exp(t);
    worst_fixed = rmax(worst_fixed, rel_err(exp(gamma * zs), zs));  // the fixed point e^t
    worst_mult = rmax(worst_mult, abs(gamma * zs - t));              // its multiplier gamma z* = t
    below_e = below_e && abs(gamma) < exp(Real(1)) && bmp::abs(gamma.im) <= abs(gamma);
    Cx w = gamma;  // the tower converges there: w_n -> t
    for (int n = 0; n < 4000 && abs(w - t) > pow2(-200); ++n) w = gamma * exp(w);
    worst_conv = rmax(worst_conv, abs(w - t));
  }
  r.identity("gamma = t e^{-t}: e^t is a fixed point of z -> e^{gamma z}", worst_fixed, 40);
  r.identity("... with the multiplier gamma z* = t", worst_mult, 40);
  r.below("... and for |t| <= 0.9 the lifted orbit converges to it: |w_n - t|", worst_conv, pow2(-190));
  r.truth("|Im gamma| <= |gamma| < e on the region", below_e);
  r.truth("e < pi, so the region lies inside the principal strip", exp(Real(1)) < PI(), str(exp(Real(1)), 8) + " < " + str(PI(), 8));
  // the exact bound: the maximum over theta of Im(t e^{-t}) at t = e^{i theta}, which is e^{-cos theta} sin(theta - sin theta)
  {
    auto f = [](const Real& th) { return exp(-cos(th)) * sin(th - sin(th)); };
    Real lo = 0, hi = PI();  // golden section, then Newton on the derivative by differences
    const Real g = (sqrt(Real(5)) - 1) / 2;
    for (int it = 0; it < 400; ++it) {
      const Real a = hi - g * (hi - lo), b = lo + g * (hi - lo);
      if (f(a) < f(b)) lo = a;
      else hi = b;
    }
    const Real th = (lo + hi) / 2, best = f(th);
    Real scan = 0;  // and a plain scan of the whole circle, to be sure of the global maximum
    for (int s = 0; s < 20000; ++s) scan = rmax(scan, f(TWO_PI() * s / 20000));
    r.digits("max |Im gamma| over the region", "2.1074", best);
    r.truth("... is the global maximum on the circle (scan of 20000 angles)", scan <= best);
    r.identity("... and agrees with Im(t e^{-t}) at that t", (cis(th) * exp(-cis(th))).im - best, 16);
    r.note("max |Im gamma|, 60 digits, at theta =", str(best, 60) + " at " + str(th, 10));
  }
  return r.done();
}
