// Proposition 3.2: the lift is a branched orbit; it is the continuation along a segment; where it jumps.
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:lift-basic", "Proposition 3.2 and the implementation step of Section 3.1");
  Rng rng(32);
  const std::vector<Cx> exponents = {Cx(Real(5) / 2), Cx(PHI()), Cx(Real(7) / 3), Cx(2, Real("0.3"))};

  // (a) e^{F_c(w)} = e^{pw} + c, with F written exactly as in (3.1)
  Real worst = 0, worst_orbit = 0;
  for (const Cx& p : exponents)
    for (int i = 0; i < 300; ++i) {
      const Cx gamma(rng.uniform(-2, 2), rng.uniform(-9, 9)), w(rng.uniform(-2, 2), rng.uniform(-9, 9));
      const Cx c = exp(gamma);
      const Cx X = c * exp(-(p * w));
      const Cx F = p * w + Log(Cx(1, 0) + X);
      worst = rmax(worst, rel_err(exp(F), exp(p * w) + c));
      // along a lifted orbit: z_{n+1} = z_n^p + c with the power e^{p w_n}
      const std::vector<Cx> orbit = lift_orbit(gamma, p, 7);
      for (std::size_t n = 0; n + 1 < orbit.size(); ++n)
        if (orbit[n].re < 300 && orbit[n + 1].re < 300)
          worst_orbit = rmax(worst_orbit, abs(exp(orbit[n + 1]) - exp(p * orbit[n]) - c) / rmax(abs(exp(orbit[n + 1])), Real(1)));
    }
  r.identity("(a) e^{F(w)} = e^{pw} + c, F as written, 4 exponents x 300 points", worst, 40);
  r.identity("(a) along lifted orbits: z_{n+1} = e^{p w_n} + c, 7 levels", worst_orbit, 40);

  // (b) F(w) is the logarithm of e^{pw} + c continued from pw along the segment t -> e^{pw} + t c
  Real worst_b = 0;
  bool anchored = true;
  for (int i = 0; i < 200; ++i) {
    const Real p = Real(5) / 2;
    const Cx gamma(rng.uniform(-1, 1), rng.uniform(-9, 9)), w(rng.uniform(-1, 1), rng.uniform(-9, 9));
    const Cx X = lift_X(w, gamma, p);
    if (X.re < 0 && bmp::abs(X.im) < Real("0.05") * bmp::abs(X.re)) continue;  // stay clear of the cut itself
    const Cx a = exp(p * w), c = exp(gamma);
    Real theta = (p * w).im;  // the argument is followed in 4000 small steps
    Cx prev = a;
    for (int s = 1; s <= 4000; ++s) {
      const Cx cur = a + c * (Real(s) / 4000);
      theta += Arg(cur / prev);
      prev = cur;
    }
    const Cx F = lift_F(w, gamma, p);
    worst_b = rmax(worst_b, bmp::abs(theta - F.im));
    const Real diff = F.im - (p * w).im;
    anchored = anchored && diff > -PI() && diff <= PI();
  }
  r.identity("(b) Im F = the argument continued along the segment, 200 points", worst_b, 40);
  r.truth("(b) Im(F(w) - p w) lies in (-pi, pi]: the lift is anchored to the power", anchored);

  // (c) across X in (-inf, -1) F jumps by 2 pi i; X = -1 is the zero of e^{pw} + c
  Real worst_c = 0, worst_zero = 0;
  for (int i = 0; i < 100; ++i) {
    const Real p = Real(5) / 2, s = rng.uniform(Real("1.2"), 6);
    const Cx gamma(rng.uniform(-1, 1), rng.uniform(-3, 3));
    // choose w with X(w) = -s e^{i eps}:  gamma - p w = ln s + i (pi + eps)
    const Real eps = pow2(-200);
    const Cx w_plus = (gamma - Cx(log(s), PI() + eps)) / p, w_minus = (gamma - Cx(log(s), PI() - eps)) / p;
    const Cx jump = lift_F(w_minus, gamma, p) - lift_F(w_plus, gamma, p);
    worst_c = rmax(worst_c, abs(jump - Cx(0, TWO_PI())));
    const Cx w0 = (gamma - Cx(0, PI())) / p;  // X = -1
    worst_zero = rmax(worst_zero, abs(exp(p * w0) + exp(gamma)) / abs(exp(gamma)));
  }
  r.identity("(c) the jump of F across X in (-inf, -1) is 2 pi i", worst_c, 60);
  r.identity("(c) X = -1 is the zero of e^{pw} + c", worst_zero, 40);

  // the implementation step: errors of the two shortcuts, "below e^-36"
  r.label("sec:lift (step)");
  const Real bound = exp(Real(-36));
  Real err_hi = 0, err_lo = 0;
  for (int i = 0; i <= 720; ++i) {
    const Real phase = -PI() + TWO_PI() * i / 720;
    const Cx dh(Real("36.001"), phase), dl(Real("-36.001"), phase);
    err_hi = rmax(err_hi, abs(Log(Cx(1, 0) + exp(dh)) - Cx(dh.re, wrap(dh.im))));
    err_lo = rmax(err_lo, abs(Log(Cx(1, 0) + exp(dl)) - exp(dl)));
  }
  r.below("Re d > 36: |Log(1+X) - (Re d + i wrap Im d)| at Re d = 36.001", err_hi, bound, "< e^-36 = 2.3e-16");
  r.below("Re d < -36: |Log(1+X) - e^d| at Re d = -36.001", err_lo, bound, "< e^-36 = 2.3e-16");
  return r.done();
}
