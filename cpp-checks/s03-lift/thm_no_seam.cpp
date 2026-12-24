// Theorem 3.16 (continuation from infinity), the derivative (3.6) and Proposition 3.18 (distance estimate).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// B = lim w_n / p^{n-1} of the lift, and B' = lim W_n / p^{n-1}, for an escaping parameter
void boettcher(const Cx& gamma, const Real& p, Cx& B, Cx& dB) {
  Cx w = gamma, W(1, 0);
  Real scale = 1;  // p^{n-1}
  for (int n = 1; n < 400 && w.re < 100000; ++n) {
    const Cx d = gamma - p * w;
    const Cx u = x_over_1px(d);
    W = p * W * (Cx(1, 0) - u) + u;
    w = p * w + log1p_exp(d);
    scale *= p;
  }
  B = w / scale;
  dB = W / scale;
}
}  // namespace

int main() {
  Report r("thm:no-seam", "Theorem 3.16, equation (3.6), Proposition 3.18");
  Rng rng(316);

  bool x_ok = true, re_ok = true, bound_ok = true;
  Real worst_series = 0, worst_cr = 0, worst_asym = 0;
  for (const NamedExponent& e : paper_exponents()) {
    const Real p = e.p, lnR = log(rout(p));
    for (int i = 0; i < 60; ++i) {
      const Cx gamma(lnR + rng.uniform(Real("0.001"), 3), rng.uniform(-30, 30));
      const Real rad = exp(gamma.re);
      const std::vector<Cx> w = lift_orbit(gamma, p, 14);
      Cx series = gamma;
      for (int n = 1; n <= 13; ++n) {
        const Cx d = gamma - p * w[static_cast<std::size_t>(n - 1)];
        x_ok = x_ok && exp(d.re) <= pow(rad, 1 - p) * (1 + pow2(-(BITS - 40))) && exp(d.re) < Real(0.5);
        series += log1p_exp(d) / pow(p, n);
      }
      Cx B, dB;
      boettcher(gamma, p, B, dB);
      // the series to 13 terms, against the limit: the tail is below 2 |X_14| p^{-13} / (p - 1)
      const Real tail = 2 * exp(gamma.re - p * w[13].re) / pow(p, 13);
      worst_series = rmax(worst_series, abs(series - B) - tail);
      re_ok = re_ok && B.re > 0;
      bound_ok = bound_ok && abs(B - gamma) <= 2 * pow(rad, 1 - p) / (p - 1);
      // holomorphic: dB/d(Re gamma) = -i dB/d(Im gamma), by central differences with the step 2^-70
      const Real h = pow2(-70);
      Cx Bp, Bm, Bu, Bd, dummy;
      boettcher(gamma + Cx(h, 0), p, Bp, dummy);
      boettcher(gamma - Cx(h, 0), p, Bm, dummy);
      boettcher(gamma + Cx(0, h), p, Bu, dummy);
      boettcher(gamma - Cx(0, h), p, Bd, dummy);
      const Cx dx = (Bp - Bm) / (2 * h), dy = (Bu - Bd) / (2 * h);
      worst_cr = rmax(worst_cr, abs(dx + I() * dy));
    }
    // normalisation at infinity: w_n - p^{n-1} gamma -> 0 as Re gamma -> +infinity
    for (const Real& far : {Real(20), Real(40)}) {
      const Cx gamma(far, Real("1.7"));
      const std::vector<Cx> w = lift_orbit(gamma, p, 5);
      for (int n = 1; n <= 5; ++n)
        worst_asym = rmax(worst_asym, abs(w[static_cast<std::size_t>(n - 1)] - pow(p, n - 1) * gamma) / (pow(p, n) * exp((1 - p) * far)));
    }
  }
  r.truth("|c| > R_p: |X_n| <= |c|^{1-p} < 1/2 at 13 levels (so no X_n is in (-inf, -1])", x_ok);
  r.below("B = gamma + sum p^{-n} Log(1 + X_n): 13 terms against the limit, beyond the tail bound", worst_series, pow2(-(BITS - 40)));
  r.truth("Re B > 0", re_ok);
  r.truth("|B(gamma) - gamma| <= 2 |c|^{1-p} / (p - 1)", bound_ok);
  r.below("B is holomorphic: Cauchy-Riemann by central differences, step 2^-70", worst_cr, pow2(-100));
  r.below("|w_n - p^{n-1} gamma| / (p^n |c|^{1-p}) at Re gamma = 20, 40 (it tends to 0 with |c|^{1-p})", worst_asym, Real(1));

  // ---- (3.6): W_{n+1} = (p W_n + X_n) / (1 + X_n), against a central difference of the orbit itself
  r.label("eq:derivative");
  Real worst_w = 0, worst_db = 0;
  for (const Real& p : {Real(5) / 2, PHI(), Real(7) / 3}) {
    for (int i = 0; i < 60; ++i) {
      const Cx gamma(rng.uniform(-1, 2), rng.uniform(-9, 9));
      const Real h = pow2(-70);
      const std::vector<Cx> w = lift_orbit(gamma, p, 7), wp = lift_orbit(gamma + Cx(h, 0), p, 7), wm = lift_orbit(gamma - Cx(h, 0), p, 7);
      const std::vector<Cx> W = lift_W(w, gamma, p);
      bool smooth = true;  // skip a point whose three orbits are not on one side of every seam
      for (std::size_t n = 0; n < 7; ++n) smooth = smooth && abs(wp[n] - wm[n]) < Real("1e-6") * (1 + abs(W[n]));
      if (!smooth) continue;
      for (std::size_t n = 0; n < 7; ++n) worst_w = rmax(worst_w, abs((wp[n] - wm[n]) / (2 * h) - W[n]) / (1 + abs(W[n])));
    }
    for (int i = 0; i < 20; ++i) {  // B' = lim W_n / p^{n-1}, against a difference quotient of B
      const Cx gamma(log(rout(p)) + rng.uniform(Real("0.01"), 2), rng.uniform(-9, 9));
      const Real h = pow2(-70);
      Cx B, dB, Bp, Bm, dummy;
      boettcher(gamma, p, B, dB);
      boettcher(gamma + Cx(h, 0), p, Bp, dummy);
      boettcher(gamma - Cx(h, 0), p, Bm, dummy);
      worst_db = rmax(worst_db, abs((Bp - Bm) / (2 * h) - dB));
    }
  }
  r.below("W_n of (3.6) against a central difference of w_n, levels 1 to 7 (relative)", worst_w, pow2(-100));
  r.below("B' = lim W_n / p^{n-1} against a central difference of B", worst_db, pow2(-100));

  // ---- 3.18 on the one region where its hypothesis is proved: the half plane H_p
  r.label("prop:de");
  bool de_ok = true, sp_ok = true;
  Real tightest = 1000;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Real lnR = log(rout(e.p));
      const Cx gamma(lnR + rng.uniform(Real("0.001"), 4), rng.uniform(-30, 30));
      Cx B, dB;
      boettcher(gamma, e.p, B, dB);
      const Real d = gamma.re - lnR;  // the disc of this radius about gamma lies in H_p: no seam, all escape
      const Real de = B.re / abs(dB);
      de_ok = de_ok && d <= 2 * de;
      sp_ok = sp_ok && abs(dB) <= 2 * B.re / d;
      tightest = rmin(tightest, 2 * de / d);
    }
  r.truth("d <= 2 DE(gamma) with d = Re gamma - ln R_p, 600 parameters of H_p", de_ok);
  r.truth("Schwarz-Pick: |B'| <= 2 Re B / d", sp_ok);
  r.note("smallest 2 DE / d met", str(tightest, 6));
  return r.done();
}
