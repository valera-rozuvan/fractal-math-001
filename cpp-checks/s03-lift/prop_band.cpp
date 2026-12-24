// Proposition 3.11 (the band), Proposition 3.12 (potential and winding rate), Theorem 3.13 (three classes).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:band", "Propositions 3.11, 3.12 and Theorem 3.13");
  Rng rng(311);

  // ---- 3.11: outside the band the excess of the angle grows at least by the factor p, and the sign is kept.
  // Exact sheet index, 300 levels: the angle in turns is k + t, the band is |k + t| <= 1/(2(p-1)).
  bool grows = true, sign_kept = true, never_back = true;
  long steps_outside = 0, shrinks = 0;
  std::vector<Real> ratios52;
  struct Case { const char* name; Exponent e; };
  const std::vector<Case> cases = {{"5/2", Exponent::ratio(5, 2)}, {"7/3", Exponent::ratio(7, 3)}, {"3/2", Exponent::ratio(3, 2)},
                                   {"phi", Exponent::golden(900)}, {"sqrt3", Exponent::sqrt_of(3, 900)}, {"plastic", Exponent::plastic(900)}};
  for (const Case& cs : cases) {
    const Real p = cs.e.p, half = 1 / (2 * (p - 1));
    for (int i = 0; i < 60; ++i) {
      const Cx gamma(rng.uniform(-3, Real("0.3")), rng.uniform(-12, 12));
      Alg1 o(gamma, cs.e, Rule::Lift);
      bool out = false;
      Real excess = 0, angle = 0;
      for (int n = 1; n <= 300 && !o.escaped(); ++n) {
        const Real turns = o.turns();
        const Real ex = bmp::abs(turns) - half;
        if (out) {
          ++steps_outside;
          // |Theta_n| - theta_p >= p (|Theta_{n-1}| - theta_p), up to the rounding of two 256-bit numbers
          grows = grows && ex >= p * excess * (1 - pow2(-(BITS - 30)));
          sign_kept = sign_kept && (turns > 0) == (angle > 0);
          never_back = never_back && ex > 0;
          if (bmp::abs(turns) < bmp::abs(angle)) ++shrinks;
          if (cs.e.rational && cs.e.a == 5) ratios52.push_back(bmp::abs(turns) / bmp::abs(angle));
        }
        if (ex > 0) out = true;
        excess = ex;
        angle = turns;
        o.step();
      }
    }
  }
  r.note("steps taken outside the band (6 exponents, 60 orbits each, 300 levels, exact index)", with_commas(steps_outside));
  r.truth("|Theta_{n+1}| - theta_p >= p (|Theta_n| - theta_p) at every such step", grows);
  r.truth("the angle keeps its sign; an orbit that has left the band never returns", sign_kept && never_back);
  r.label("obs:classes (ii)");
  r.count("times the angle shrinks in a step outside the band (paper: 0 in 60,579 steps)", 0, shrinks);
  std::sort(ratios52.begin(), ratios52.end());
  r.digits("p = 5/2: median of |Theta_{n+1}| / |Theta_n| outside the band", "2.500000", ratios52[ratios52.size() / 2]);

  // ---- 3.12: A = lim Theta_n / p^{n-1}, G = lim max(rho_n, 0) / p^{n-1}
  r.label("prop:B");
  bool a_bound = true, a_nonzero = true, g_pos = true;
  Real worst_mu = 0, worst_b = 0;
  for (const Real& p : {Real(5) / 2, PHI(), Real(7) / 3}) {
    const Real theta_p = band_angle(p);
    for (int i = 0; i < 200; ++i) {
      const Cx gamma(rng.uniform(-2, 1), rng.uniform(-9, 9));
      const int deep = 90;  // p^90 < 2^120: the plain lift is exact enough at 256 bits
      const std::vector<Cx> w = lift_orbit(gamma, p, deep);
      // (a) |A - Theta_N / p^{N-1}| <= theta_p p^{1-N}, with A taken at the deepest level available
      int last = deep;
      for (int n = 1; n <= deep; ++n)
        if (w[static_cast<std::size_t>(n - 1)].re > 100000) { last = n; break; }
      const Real A = w[static_cast<std::size_t>(last - 1)].im / pow(p, last - 1);
      const Real A_err = theta_p * pow(p, 1 - last);
      bool left = false;
      for (int n = 1; n <= last; ++n) {
        const Real th = w[static_cast<std::size_t>(n - 1)].im;
        a_bound = a_bound && bmp::abs(A - th / pow(p, n - 1)) <= theta_p * pow(p, 1 - n) + A_err;
        left = left || bmp::abs(th) > theta_p;
      }
      a_nonzero = a_nonzero && (left == (bmp::abs(A) > A_err));  // A != 0 exactly when the orbit leaves the band
      // (b), (c): for an orbit that escapes, w_n / p^{n-1} -> B = G + iA and mu = 1 - ln(G/rho_esc)/ln p
      int n_esc = 0;
      for (int n = 1; n <= last; ++n)
        if (w[static_cast<std::size_t>(n - 1)].re > RHO_ESC) { n_esc = n; break; }
      if (n_esc && last < deep) {
        const Real G = w[static_cast<std::size_t>(last - 1)].re / pow(p, last - 1);
        g_pos = g_pos && G > 0;
        const Real rho = w[static_cast<std::size_t>(n_esc - 1)].re;
        const Real mu = Real(n_esc) - log(rho / RHO_ESC) / log(p);
        worst_mu = rmax(worst_mu, bmp::abs(mu - (1 - log(G / RHO_ESC) / log(p))) / exp(-(p - 1) * RHO_ESC));

        // B from the series gamma + sum p^{-n} Log(1 + X_n)
        Cx B = gamma;
        for (int n = 1; n < last; ++n) B += log1p_exp(gamma - p * w[static_cast<std::size_t>(n - 1)]) / pow(p, n);
        worst_b = rmax(worst_b, abs(B - Cx(G, A)));
      }
    }
  }
  r.truth("(a) |A - Theta_N/p^{N-1}| <= theta_p p^{1-N} for all N, 600 orbits", a_bound);
  r.truth("(a) A != 0 exactly when the orbit leaves the band", a_nonzero);
  r.truth("(b) G > 0 on every escaping orbit", g_pos);
  r.identity("(b) w_n/p^{n-1} -> B = gamma + sum p^{-n} Log(1 + X_n) = G + iA", worst_b, 40);
  r.below("(c) |mu - (1 - ln(G/rho_esc)/ln p)| in units of e^{-(p-1) rho_esc}, largest", worst_mu, Real(1));

  // ---- 3.13: every orbit is in exactly one class
  r.label("thm:classes");
  long n_escape = 0, n_winding = 0, n_trapped = 0;
  bool bounded_ok = true, trapped_ok = true, winding_rate = true;
  for (const Case& cs : cases) {
    const Real p = cs.e.p, half = 1 / (2 * (p - 1));
    for (int i = 0; i < 150; ++i) {
      const Cx gamma(rng.uniform(-3, 1), rng.uniform(-12, 12));
      const Real lnmax = log(rmax(exp(gamma.re), rout(p)));
      Alg1 o(gamma, cs.e, Rule::Lift);
      bool left = false, above = false;
      Real prev = 0;
      int n = 1;
      for (; n <= 300 && !o.escaped(); ++n) {
        if (o.rho > lnmax) above = true;  // Lemma 3.5(c): such an orbit must escape
        const Real turns = bmp::abs(o.turns());
        // Theta_{n+1} = p Theta_n + alpha_n with |alpha_n| <= pi: in turns, |ratio - p| <= 1/(2 |turns_n|)
        if (left && prev > 0) winding_rate = winding_rate && bmp::abs(turns / prev - p) <= Real(0.5) / prev + pow2(-(BITS - 12));  // k + t is rounded to a Real here
        if (turns > half) left = true;
        else trapped_ok = trapped_ok && !left;
        prev = turns;
        o.step();
      }
      if (o.escaped()) ++n_escape;
      else {
        bounded_ok = bounded_ok && !above;
        if (left) ++n_winding;
        else ++n_trapped;
      }
    }
  }
  r.note("900 orbits at 300 levels: radial escape / winding / trapped",
         std::to_string(n_escape) + " / " + std::to_string(n_winding) + " / " + std::to_string(n_trapped));
  r.truth("an orbit that has not escaped never exceeded max(|c|, R_p) in modulus", bounded_ok);
  r.truth("outside the band: |Theta_{n+1}/Theta_n - p| <= pi/|Theta_n|, so |Theta_n| ~ |A| p^{n-1}", winding_rate);
  r.truth("trapped: |Theta_n| <= theta_p at every level", trapped_ok);
  return r.done();
}
