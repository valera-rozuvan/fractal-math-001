// Theorem 8.1 (sheet shift), Corollary 8.2 (periods), Observation 8.3 (i), (ii).
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <atomic>
#include <numeric>

using namespace sd;

int main() {
  Report r("thm:sheet-shift", "Theorem 8.1, Corollary 8.2, Observation 8.3: a sheet is a sequence of twists");
  Rng rng(81);

  // 8.1 on complex numbers: the lifted orbit of gamma + 2 pi i s is 2 pi i p^{n-1} s + v_n, v_n the twisted orbit
  Real worst = 0, worst_mod = 0, worst_z2 = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Cx gamma(rng.uniform(-2, 1), rng.uniform(-PI(), PI()));
      const Real s = i % 2 ? Real(rng.integer(-6, 6)) : rng.uniform(-6, 6);  // whole sheets and fractions of one
      const std::vector<Cx> w = lift_orbit(gamma + Cx(0, TWO_PI() * s), e.p, 9);
      Cx v = gamma;
      for (int n = 1; n <= 9; ++n) {
        if (w[static_cast<std::size_t>(n - 1)].re > 200) break;
        worst = rmax(worst, abs(w[static_cast<std::size_t>(n - 1)] - Cx(0, TWO_PI() * pow(e.p, n - 1) * s) - v) / (1 + abs(v)));
        worst_mod = rmax(worst_mod, bmp::abs(w[static_cast<std::size_t>(n - 1)].re - v.re));
        const Real tau = fract((pow(e.p, n) - 1) * s);
        v = e.p * v + log1p_exp(gamma - Cx(0, TWO_PI() * tau) - e.p * v);  // (8.1)
      }
      // on sheet k: z_2 = e^{2 pi i p k} c^p + c
      if (i % 2) {
        const Cx c = exp(gamma);
        worst_z2 = rmax(worst_z2, rel_err(exp(w[1]), cis(TWO_PI() * e.p * s) * Pow(c, e.p) + c));
      }
    }
  r.identity("w_n(gamma + 2 pi i s) = 2 pi i p^{n-1} s + v_n with tau_n = fract((p^n - 1) s), 6 exponents x 100, 9 levels", worst, 60);
  r.identity("in particular |z_n| = |e^{v_n}|", worst_mod, 60);
  r.label("obs:periods (i)");
  r.identity("z_2 = e^{2 pi i p k} c^p + c on sheet k (paper: to 4e-13)", worst_z2, 60);

  // the kernel with the twists of sheet k, run on sheet 0, against the kernel on sheet k: escape levels at 200 levels
  struct Case { const char* name; Exponent e; };
  const std::vector<Case> cases = {{"5/2", Exponent::ratio(5, 2)}, {"3/2", Exponent::ratio(3, 2)}, {"7/3", Exponent::ratio(7, 3)},
                                   {"phi", Exponent::golden(900)}, {"plastic", Exponent::plastic(900)}, {"sqrt3", Exponent::sqrt_of(3, 900)}};
  const std::vector<long long> sheets = {1, 2, 5, -3, 34, 1000};
  const int per_case = 300, levels = 200;
  std::vector<Cx> pts;
  for (int i = 0; i < per_case; ++i) pts.push_back(Cx(rng.uniform(Real("-1.5"), Real("0.8")), rng.uniform(-PI(), PI())));
  std::atomic<long> differ{0}, compared{0};
  par_for(cases.size() * sheets.size() * pts.size(), [&](std::size_t idx) {
    const Case& cs = cases[idx / (sheets.size() * pts.size())];
    const Int k = sheets[(idx / pts.size()) % sheets.size()];
    const Cx& g = pts[idx % pts.size()];
    Alg1 on_sheet(g.re, k, g.im / TWO_PI(), cs.e, Rule::Lift);
    const int a = run(on_sheet, levels).level;
    Alg1 twisted(g, cs.e, Rule::Lift);  // sheet 0, with the parameter turned by tau_n at level n
    int b = 0;
    while (twisted.n <= levels) {
      if (twisted.escaped()) { b = twisted.n; break; }
      twisted.step_twisted(sheet_twist(cs.e, k, twisted.n));
    }
    ++compared;
    if (a != b) ++differ;
  });
  // two fractional shifts, rational exponents
  for (const Case& cs : {cases[0], cases[1], cases[2]})
    for (auto uv : {std::pair<long long, long long>{2, 3}, {37, 100}})
      for (const Cx& g : pts) {
        Alg1 shifted(Cx(g.re, g.im + TWO_PI() * Real(uv.first) / Real(uv.second)), cs.e, Rule::Lift);
        const int a = run(shifted, levels).level;
        Alg1 twisted(g, cs.e, Rule::Lift);
        int b = 0;
        while (twisted.n <= levels) {
          if (twisted.escaped()) { b = twisted.n; break; }
          twisted.step_twisted(shift_twist(cs.e, uv.first, uv.second, twisted.n));
        }
        ++compared;
        if (a != b) ++differ;
      }
  r.note("comparisons: 6 exponents x sheets 1, 2, 5, -3, 34, 1000, and shifts 2/3, 0.37 for the rational ones, 300 points each", with_commas(compared));
  r.truth_band("points whose escape level differs between the twisted kernel on sheet 0 and the kernel on sheet k", differ == 0, std::to_string(differ), "1 of 48 x 40,960", "300 random points per case instead of 40,960 pixels");

  // ---- Corollary 8.2
  r.label("cor:periods");
  bool a_ok = true;
  for (int d = 2; d <= 5; ++d)
    for (int n = 1; n <= 12; ++n) a_ok = a_ok && shift_twist(Exponent::ratio(d, 1), 1, d - 1, n) == 0;
  r.truth("(a) integer p: every twist of the shift s = 1/(p-1) vanishes (p = 2..5, 12 levels)", a_ok);

  bool b_period = true, b_smaller = true, b_valuation = true, b_sn = true, b_no_smaller = true;
  Real worst_sn = 0;
  for (auto ab : {std::pair<int, int>{5, 2}, {3, 2}, {7, 3}}) {
    const Exponent e = Exponent::ratio(ab.first, ab.second);
    const int a = ab.first, b = ab.second;
    for (int n = 2; n <= 6; ++n) {
      long long bn1 = 1;
      for (int j = 1; j < n; ++j) bn1 *= b;  // b^{n-1}
      // z_n(gamma + 2 pi i k) = z_n(gamma) whenever b^{n-1} | k: all twists tau_1 .. tau_{n-1} vanish, and only then
      for (long long k = 1; k <= bn1; ++k) {
        bool vanish = true;
        for (int j = 1; j < n; ++j) vanish = vanish && sheet_twist(e, Int(k), j) == 0;
        if (k == bn1) b_period = b_period && vanish;
        else b_smaller = b_smaller && !vanish;
      }
      // sheets k, k' agree up to level 1 + v_b(k - k'): tau_j(k) = tau_j(k') exactly for j <= v_b(k - k')
      for (int t = 0; t < 40; ++t) {
        const long long k1 = rng.integer(-500, 500), k2 = rng.integer(-500, 500);
        if (k1 == k2) continue;
        int vb = 0;
        for (long long dkk = k1 - k2; dkk % b == 0; dkk /= b) ++vb;
        for (int j = 1; j <= vb + 1; ++j) {
          const bool same = sheet_twist(e, Int(k1), j) == sheet_twist(e, Int(k2), j);
          b_valuation = b_valuation && (same == (j <= vb));
        }
      }
      // the moduli: s_n = b^{n-1}/(a-b) satisfies (p^j - 1) s in Z for j < n, and no smaller positive shift does
      for (int j = 1; j < n; ++j) b_sn = b_sn && shift_twist(e, bn1, a - b, j) == 0;
      for (long long v = 1; v <= 60; ++v)
        for (long long u = 1; u * (a - b) < bn1 * v; ++u) {  // u/v < s_n
          if (std::gcd(u, v) != 1) continue;
          bool all = true;
          for (int j = 1; j < n && all; ++j) all = shift_twist(e, u, v, j) == 0;
          b_no_smaller = b_no_smaller && !all;
        }
      // and in the orbit itself: the moduli |z_1| .. |z_n| at gamma and at gamma + 2 pi i s_n
      const Cx gamma(rng.uniform(-1, Real("0.5")), rng.uniform(-3, 3));
      const std::vector<Cx> w0 = lift_orbit(gamma, e.p, n), w1 = lift_orbit(gamma + Cx(0, TWO_PI() * Real(bn1) / (a - b)), e.p, n);
      for (int j = 0; j < n; ++j) worst_sn = rmax(worst_sn, bmp::abs(w0[static_cast<std::size_t>(j)].re - w1[static_cast<std::size_t>(j)].re));
    }
  }
  r.truth("(b) p = 5/2, 3/2, 7/3, levels 2..6: the twists tau_1..tau_{n-1} of sheet k vanish for k = b^{n-1}", b_period);
  r.truth("(b) ... and for no smaller k >= 1: the period of z_n is exactly b^{n-1} sheets", b_smaller);
  r.truth("(b) sheets k and k' have the same twists exactly up to level v_b(k - k')", b_valuation);
  r.truth("(b) s_n = b^{n-1}/(a-b): (p^j - 1) s_n is an integer for j < n", b_sn);
  r.truth("(b) no smaller positive shift u/v with v <= 60 has that property", b_no_smaller);
  r.identity("(b) the moduli |z_1| .. |z_n| are the same at gamma and at gamma + 2 pi i s_n", worst_sn, 60);
  r.identity("(b) for 5/2 the shifts s_2 .. s_5 are 2/3, 4/3, 8/3, 16/3 sheets: s_5 - 16/3", Real(16) / 3 - Real(16) / (5 - 2), 4);
  r.identity("(c) irrational p: (p^2 - 1)/(p - 1) = p + 1, irrational, for phi", (PHI() * PHI() - 1) / (PHI() - 1) - (PHI() + 1), 16);

  // ---- Observation 8.3 (ii) in the orbit: z_n of the lift has the period b^{n-1} sheets and no smaller one
  r.label("obs:periods (ii)");
  int cases_ok = 0, cases_all = 0;
  for (auto ab : {std::pair<int, int>{5, 2}, {3, 2}, {7, 3}}) {
    const Exponent e = Exponent::ratio(ab.first, ab.second);
    for (int n = 2; n <= (ab.second == 3 ? 5 : 6); ++n) {
      long long bn1 = 1;
      for (int j = 1; j < n; ++j) bn1 *= ab.second;
      bool ok = true;
      for (int t = 0; t < 12 && ok; ++t) {
        const Cx gamma(rng.uniform(-1, Real("0.5")), rng.uniform(-3, 3));
        const Cx z0 = exp(lift_orbit(gamma, e.p, n).back());
        for (long long k = 1; k <= bn1 && ok; ++k) {
          const Cx zk = exp(lift_orbit(gamma + Cx(0, TWO_PI() * k), e.p, n).back());
          const bool same = rel_err(zk, z0) < pow2(-(BITS - 80));
          ok = same == (k == bn1);  // equal at the period, different at every smaller shift
        }
      }
      ++cases_all;
      if (ok) ++cases_ok;
    }
  }
  r.count("cases (5/2 and 3/2 at the levels 2..6, 7/3 at 2..5)", 14, cases_all);
  r.count("... in which z_n has the period b^{n-1} sheets and differs at every smaller whole shift", 14, cases_ok);
  return r.done();
}
