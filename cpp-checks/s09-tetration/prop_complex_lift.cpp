// Proposition 9.7 (complex exponents under the lift) and Observation 9.8 (iv).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// the angle phi(r) at which a seam of level 3 of the lift crosses the circle of radius r about the centre of
// level 2: Log(1 + X_2) jumps there. Found by a scan near a guess, then bisection.
bool seam3_angle(const Cx& p, const Cx& centre, const Real& rad, const Real& guess, Real& angle) {
  auto side = [&](const Real& phi) {
    const Cx g = centre + rad * cis(phi);
    const std::vector<Cx> w = lift_orbit(g, p, 2);
    return log1p_exp(g - p * w[1]).im;  // Im Log(1 + X_2)
  };
  Real lo = 0, hi = 0;
  bool found = false;
  for (int s = 0; s < 400 && !found; ++s) {  // outward from the guess, both ways
    for (int sign = -1; sign <= 1 && !found; sign += 2) {
      const Real a = guess + sign * Real(s) * Real("0.004"), b = a + Real("0.004");
      if (bmp::abs(side(a) - side(b)) > PI()) { lo = a; hi = b; found = true; }
    }
  }
  if (!found) return false;
  for (int it = 0; it < 220; ++it) {
    const Real mid = (lo + hi) / 2;
    if (bmp::abs(side(lo) - side(mid)) > PI()) hi = mid;
    else lo = mid;
  }
  angle = (lo + hi) / 2;
  return true;
}
}  // namespace

int main() {
  Report r("prop:complex-lift", "Proposition 9.7 and Observation 9.8 (iv): complex exponents under the lift");
  Rng rng(97);
  const Cx p03(2, Real("0.3")), p1(2, 1);

  // (b) with Lambda = (p - 1) gamma: centres of level 2 at Lambda = (2j+1) pi i, seams of level 2 on Im Lambda = (2j+1) pi, Re Lambda < 0
  Real worst_zero = 0, worst_seam = 0;
  bool off_line = true;
  for (const Cx& p : {p03, p1, Cx(Real("2.5"), Real("0.5"))}) {
    const Cx pm1 = p - Cx(1, 0);
    for (int j = -3; j <= 3; ++j) {
      const Cx g = Cx(0, (2 * j + 1) * PI()) / pm1;
      worst_zero = rmax(worst_zero, abs(exp(p * g) + exp(g)) / abs(exp(g)));
      if (j != 0) off_line = off_line && bmp::abs(g.re) > Real("1e-3");  // they no longer lie on one vertical line
      for (int i = 0; i < 20; ++i) {
        // a point with Lambda = -x + i ((2j+1) pi +- eps): X_1 = e^{-Lambda} is in (-inf, -1), and w_2 jumps by 2 pi i
        const Real x = rng.uniform(Real("0.05"), 3), eps = pow2(-200);
        const Cx ga = Cx(-x, (2 * j + 1) * PI() + eps) / pm1, gb = Cx(-x, (2 * j + 1) * PI() - eps) / pm1;
        const Cx jump = lift_orbit(ga, p, 2)[1] - lift_orbit(gb, p, 2)[1];
        worst_seam = rmax(worst_seam, bmp::abs(abs(jump) - TWO_PI()));
      }
    }
  }
  r.identity("(b) z_2 = 0 at Lambda = (p-1) gamma = (2j+1) pi i, for p = 2+0.3i, 2+i, 2.5+0.5i", worst_zero, 40);
  r.truth("... and these centres no longer lie on a vertical line of the gamma-plane", off_line);
  r.below("(b) across Im Lambda = (2j+1) pi, Re Lambda < 0, w_2 jumps by 2 pi i", worst_seam, pow2(-180));

  // (a) if p_2 Theta - p_1 rho -> +inf then z_n -> c and Theta_{n+1} = p_1 Theta_n + p_2 rho_n + O(1); if -> -inf the orbit escapes
  {
    int stuck = 0, escaped = 0, came_back = 0;
    bool to_c = true, angle_rule = true, esc_ok = true;
    for (const Cx& p : {p03, p1})
      for (int i = 0; i < 200; ++i) {
        const Cx gamma(rng.uniform(-3, Real("0.5")), rng.uniform(-PI(), PI()));
        const std::vector<Cx> w = lift_orbit(gamma, p, 120);  // no stop at escape
        const Cx last = w.back();
        if (p.im * last.im - p.re * last.re > 1000) {  // the first case
          ++stuck;
          to_c = to_c && abs(exp(last - gamma) - Cx(1, 0)) < Real("1e-30");  // z_n / c -> 1
          for (std::size_t n = 100; n + 1 < w.size(); ++n)
            angle_rule = angle_rule && bmp::abs(w[n + 1].im - p.re * w[n].im - p.im * w[n].re) <= PI() * (1 + pow2(-20));
        }
        // the second case at one level: once p_1 rho_n - p_2 Theta_n exceeds rho_esc + ln 2 + max(0, ln|c|),
        // |z_{n+1}| >= |e^{p w_n}| - |c| is beyond the escape radius
        bool was_out = false, back = false;
        for (std::size_t n = 0; n + 1 < w.size(); ++n) {
          if (p.re * w[n].re - p.im * w[n].im > RHO_ESC + 1 + rmax(gamma.re, Real(0))) {
            if (!was_out) ++escaped;
            was_out = true;
            esc_ok = esc_ok && w[n + 1].re > RHO_ESC;
          }
          if (was_out && w[n + 1].re < 0) back = true;
        }
        if (back) ++came_back;
      }
    r.note("(a) 400 orbits, 120 levels: with p_2 Theta - p_1 rho above 1000 at the end / below -(rho_esc + 1 + ln+|c|) at some level", std::to_string(stuck) + " / " + std::to_string(escaped));
    r.truth("(a) p_2 Theta - p_1 rho -> +inf: z_n -> c, and |Theta_{n+1} - p_1 Theta_n - p_2 rho_n| <= pi", to_c && angle_rule && stuck > 20);
    r.truth("(a) p_2 Theta_n - p_1 rho_n below -(rho_esc + 1 + ln+|c|): the orbit is past the escape radius at level n + 1", esc_ok && escaped > 20);
    // Not in the paper: iterated past its escape such an orbit does not stay out. Far out w_{n+1} = p w_n, which
    // turns w by arg p per level, so Re w changes sign again: "p_2 Theta - p_1 rho -> -inf" holds at a level, never in the limit.
    r.note("... of those, orbits whose rho is negative again at a later level (w turns by arg p per level)", std::to_string(came_back) + " of " + std::to_string(escaped));
  }

  // the tilted band: for Re Lambda << 0 the orbit is trapped for |Im Lambda| < pi, sticks to c above and escapes below.
  // For p_1 = 2, Im Lambda = arg c + p_2 ln|c|: a share p_2 |ln r| / 2 pi of the circle |c| = r escapes.
  {
    const Real rad("0.05");
    int esc = 0;
    const int samples = 2000;
    for (int s = 0; s < samples; ++s) {
      const Cx gamma(log(rad), -PI() + TWO_PI() * (s + Real(0.5)) / samples);
      Cx w = gamma;
      for (int n = 1; n <= 120 && w.re <= RHO_ESC; ++n) w = lift_F(w, gamma, p03);
      if (w.re > RHO_ESC) ++esc;
    }
    const Real predicted = p03.im * bmp::abs(log(rad)) / TWO_PI();
    r.below("p = 2+0.3i, |c| = 0.05: the escaping share of the circle against p_2 |ln r| / 2 pi = " + str(predicted, 4), bmp::abs(Real(esc) / samples - predicted), Real("0.01"));
    int all = 0;
    const Real tiny = exp(-TWO_PI() / p1.im) * Real("0.8");  // inside r < e^{-2 pi / p_2}, for p = 2 + i
    for (int s = 0; s < 200; ++s) {
      const Cx gamma(log(tiny), -PI() + TWO_PI() * (s + Real(0.5)) / 200);
      Cx w = gamma;
      for (int n = 1; n <= 120 && w.re <= RHO_ESC; ++n) w = lift_F(w, gamma, p1);
      if (w.re > RHO_ESC) ++all;
    }
    r.count("p = 2+i, |c| = 0.8 e^{-2 pi}: samples of the circle that escape, of 200 (the whole circle)", 200, all);
  }

  // (c) and Observation 9.8 (iv): the seams of level 3 near the centre of level 2 are logarithmic spirals
  // p_1 phi + p_2 ln r = const; the slope d phi / d ln r is fitted over ten e-folds of the radius
  r.label("obs:complex-lift (iv)");
  Real worst_slope = 0;
  int fitted = 0;
  for (const Cx& p : {p03, p1, Cx(Real("2.5"), Real("0.5")), Cx(3, Real("0.2")), Cx(Real("2.5"), 0)}) {
    const Cx centre = Cx(0, PI()) / (p - Cx(1, 0));
    const Real predicted = -p.im / p.re;
    std::vector<Real> lnr, phi;
    Real guess = 0;
    bool ok = true;
    for (int k = 0; k <= 10 && ok; ++k) {
      const Real l = -Real(14) + k;  // radii e^-14 .. e^-4
      Real a;
      ok = seam3_angle(p, centre, exp(l), k == 0 ? Real(0) : Real(guess + predicted), a);
      if (ok) {
        // keep the angle continuous along the spiral
        if (!phi.empty()) a = phi.back() + predicted + wrap(a - phi.back() - predicted);
        lnr.push_back(l);
        phi.push_back(a);
        guess = a;
      }
    }
    if (!ok || lnr.size() < 11) continue;
    // least squares slope
    Real mx = 0, my = 0, sxx = 0, sxy = 0;
    for (std::size_t i = 0; i < lnr.size(); ++i) { mx += lnr[i]; my += phi[i]; }
    mx /= Real(static_cast<double>(lnr.size()));
    my /= Real(static_cast<double>(lnr.size()));
    for (std::size_t i = 0; i < lnr.size(); ++i) { sxx += (lnr[i] - mx) * (lnr[i] - mx); sxy += (lnr[i] - mx) * (phi[i] - my); }
    worst_slope = rmax(worst_slope, bmp::abs(sxy / sxx - predicted));
    ++fitted;
  }
  r.count("exponents fitted: four complex ones and p = 5/2 (slope 0)", 5, fitted);
  r.band("largest deviation of the fitted slope from -p_2/p_1 (paper: 0.002)", "0.002", worst_slope, Real(0), Real("0.002"), "radii e^-14 .. e^-4; my two extra exponents 2.5+0.5i and 3+0.2i");
  return r.done();
}
