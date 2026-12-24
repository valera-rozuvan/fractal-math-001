// Section 5.3: complex exponents under the principal rule, and the part of Observation 5.6 that the paper
// defines (the slopes of the spirals far out, the step of the count at a band edge).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// principal rule, complex p: escape level and both forms of the count
struct Esc { int n = 0; Real mu_lnp, mu_ratio; };
Esc escape(const Cx& gamma, const Cx& p) {
  Cx w(gamma.re, wrap(gamma.im)), prev = w;
  Esc e;
  for (int n = 1; n <= 400; ++n) {
    if (w.re > RHO_ESC) {
      e.n = n;
      e.mu_lnp = Real(n) - log(w.re / RHO_ESC) / log(abs(p));           // the count (2.4) with ln|p|
      e.mu_ratio = Real(n) - log(w.re / RHO_ESC) / log(w.re / prev.re);  // the ratio form
      return e;
    }
    prev = w;
    const Cx pw = p * w;
    const Cx u = pw + log1p_exp(gamma - pw);
    w = Cx(u.re, wrap(u.im));
  }
  return e;
}
}  // namespace

int main() {
  Report r("sec:complex-principal", "Section 5.3 and Observation 5.6: complex exponents, principal rule");
  Rng rng(53);
  const Cx p03(2, Real("0.3")), p1(2, 1);

  Real worst_mod = 0, worst_conj = 0, worst_factor = 0;
  for (const Cx& p : {p03, p1})
    for (int i = 0; i < 200; ++i) {
      const Cx w(rng.uniform(-2, 2), rng.uniform(-20, 20));
      worst_mod = rmax(worst_mod, bmp::abs(log(abs(exp(p * w))) - (p.re * w.re - p.im * w.im)));
      const Cx z(rng.uniform(-3, 3), rng.uniform(-3, 3));
      worst_conj = rmax(worst_conj, rel_err(Pow(conj(z), p), conj(Pow(z, conj(p)))));
      // across the cut the modulus of the principal power jumps by the factor e^{2 pi p_2}
      const Real s = rng.uniform(Real("0.1"), 4), eps = pow2(-200);
      const Real ratio = abs(Pow(Cx(-s, -eps), p)) / abs(Pow(Cx(-s, eps), p));
      worst_factor = rmax(worst_factor, bmp::abs(ratio / exp(TWO_PI() * p.im) - 1));
    }
  r.identity("|e^{pw}| = e^{p_1 rho - p_2 Theta}", worst_mod, 40);
  r.identity("Pow(conj z, p) = conj Pow(z, conj p): the mirror of Proposition 5.2 fails for complex p", worst_conj, 40);
  r.below("across the cut |Pow(z, p)| jumps by the factor e^{2 pi p_2} (relative)", worst_factor, pow2(-180));
  r.digits("that factor for p = 2 + 0.3 i", "6.6", exp(TWO_PI() * Real("0.3")));
  r.digits("that factor for p = 2 + i", "535", exp(TWO_PI()));

  // (5.3): a seam of level m follows Im(q Log c) = pi mod 2 pi with q = p^{m-1}: slope -Im q / Re q
  const Cx q3 = p1 * p1, q4 = q3 * p1;
  r.identity("p = 2 + i: slope of the spirals of level 3 is -Im p^2 / Re p^2 = -4/3", -q3.im / q3.re + Real(4) / 3, 8);
  r.identity("p = 2 + i: slope of the spirals of level 4 is -Im p^3 / Re p^3 = -11/2", -q4.im / q4.re + Real(11) / 2, 8);
  // measured far out, where the power is the larger term (the correction is of the size e^pi / |c|)
  r.label("obs:complex-principal");
  for (int m = 3; m <= 4; ++m) {
    auto angle_on_seam = [&](const Real& lnr, const Real& guess) {
      // theta with z_m on the negative real axis: Im Log z_m changes sign from +pi to -pi there
      auto side = [&](const Real& th) { return principal_orbit_w(Cx(lnr, th), p1, m).back().im; };
      Real lo = guess - Real("0.02"), hi = guess + Real("0.02");
      Real best_lo = lo, best_hi = hi;
      bool found = false;
      for (int s = 0; s < 400 && !found; ++s) {  // bracket the jump nearest the guess
        const Real a = lo + (hi - lo) * s / 400, b = lo + (hi - lo) * (s + 1) / 400;
        if (bmp::abs(side(a) - side(b)) > PI()) { best_lo = a; best_hi = b; found = true; }
      }
      for (int it = 0; it < 200; ++it) {
        const Real mid = (best_lo + best_hi) / 2;
        if (bmp::abs(side(best_lo) - side(mid)) > PI()) best_hi = mid;
        else best_lo = mid;
      }
      return (best_lo + best_hi) / 2;
    };
    const Cx q = m == 3 ? q3 : q4;
    const Real slope = -q.im / q.re, l0 = 40, l1 = Real("40.2");
    // a solution of Im(q (l0 + i theta)) = pi: theta = (pi - Im q l0) / Re q, then brought into (-pi, pi]
    const Real t0 = wrap((PI() - q.im * l0) / q.re);
    const Real a0 = angle_on_seam(l0, t0), a1 = angle_on_seam(l1, wrap(a0 + slope * (l1 - l0)));
    const Real measured = wrap(a1 - a0) / (l1 - l0);
    r.below("p = 2 + i, level " + std::to_string(m) + ": slope of a seam between |c| = e^40 and e^40.2, minus " + str(slope, 5), bmp::abs(measured - slope), Real("1e-10"),
            m == 3 ? "fit near the set: -1.46" : "fit near the set: -5.58");
  }

  // the step of the count at the edge of an escape band, on the circle |c| = 10, p = 2 + i
  {
    const int samples = 40000;
    Real step_lnp = 0, step_ratio = 0;
    int edges = 0;
    Esc prev = escape(Cx(log(Real(10)), -PI() + TWO_PI() * Real(0.5) / samples), p1);
    for (int s = 1; s < samples; ++s) {
      const Esc cur = escape(Cx(log(Real(10)), -PI() + TWO_PI() * (s + Real(0.5)) / samples), p1);
      if (cur.n && prev.n && cur.n != prev.n && bmp::abs(cur.mu_ratio - prev.mu_ratio) < Real("0.05")) {  // a band edge, not a seam
        step_lnp = rmax(step_lnp, bmp::abs(cur.mu_lnp - prev.mu_lnp));
        step_ratio = rmax(step_ratio, bmp::abs(cur.mu_ratio - prev.mu_ratio));
        ++edges;
      }
      prev = cur;
    }
    r.note("band edges met on |c| = 10 (40000 samples)", std::to_string(edges));
    r.band("step of the count at a band edge with ln|p| (paper: 0.133)", "0.133", step_lnp, Real("0.11"), Real("0.16"), "largest step on the circle |c| = 10, my sampling");
    r.band("... with the ratio form ln(rho_n/rho_{n-1}) (paper: 0.00005)", "0.00005", step_ratio, Real(0), Real("0.001"), "the same; the value is set by the sample spacing");
    r.digits("the step predicted for growth exactly 2 per level: 1 - ln 2 / ln|p|", "0.139", 1 - LN2() / log(abs(p1)));
  }
  return r.done();
}
