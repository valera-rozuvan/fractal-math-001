// Algorithm 1 against the definitions of the three rules, and Observation 11.1 (the procedure, checked).
//
// common/orbit.cpp holds Algorithm 1 line by line (class Alg1). Here it is compared with the rules written
// directly on complex numbers: Definition 3.1, Section 2.2 and equation (6.4).
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <atomic>
#include <mutex>

using namespace sd;

namespace {
std::vector<Cx> direct(const Cx& gamma, const Real& p, Rule rule, int n) {
  if (rule == Rule::Lift) return lift_orbit(gamma, p, n);
  if (rule == Rule::CAnchored) return c_anchored_orbit(gamma, p, n);
  return principal_orbit_w(gamma, p, n);
}
}  // namespace

int main() {
  Report r("alg:lift", "Algorithm 1 against the definitions, and Observation 11.1");
  Rng rng(111);
  struct Case { const char* name; Exponent e; };
  const std::vector<Case> cases = {{"5/2", Exponent::ratio(5, 2)}, {"7/3", Exponent::ratio(7, 3)}, {"3/2", Exponent::ratio(3, 2)},
                                   {"phi", Exponent::golden(900)}, {"sqrt3", Exponent::sqrt_of(3, 900)}};
  const Rule rules[3] = {Rule::Lift, Rule::Principal, Rule::CAnchored};
  const char* rule_name[3] = {"lift", "principal rule", "c-anchored rule"};

  // the state (rho, k, t) is w_n of the rule, level by level
  for (int ri = 0; ri < 3; ++ri) {
    Real worst = 0;
    bool index_ok = true, t_ok = true;
    for (const Case& cs : cases)
      for (int i = 0; i < 60; ++i) {
        const Cx gamma(rng.uniform(-2, Real("0.6")), rng.uniform(-16, 16));
        const std::vector<Cx> w = direct(gamma, cs.e.p, rules[ri], 40);
        Alg1 o(gamma, cs.e, rules[ri]);
        for (int n = 1; n <= 40 && w[static_cast<std::size_t>(n - 1)].re < 300; ++n) {
          const Cx wd = w[static_cast<std::size_t>(n - 1)];
          // the principal rule starts from Log c: the direct orbit has dropped the sheet of gamma, Algorithm 1 sets k = 0
          worst = rmax(worst, abs(o.w() - wd) / (1 + abs(wd)));
          index_ok = index_ok && Real(o.k) == round_hd(wd.im / TWO_PI() - (o.t - (wd.im / TWO_PI() - round_hd(wd.im / TWO_PI()))));
          t_ok = t_ok && o.t > Real(-0.5) && o.t <= Real(0.5);
          o.step();
        }
      }
    r.identity(std::string(rule_name[ri]) + ": rho + 2 pi i (k + t) of Algorithm 1 = w_n of the definition, 300 orbits x 40 levels", worst, 100);
    r.truth(std::string(rule_name[ri]) + ": k is the sheet index of w_n and t lies in (-1/2, 1/2]", index_ok && t_ok);
  }

  // line 7: the integer q of line 5 drops out of d = log X_n. Checked where p |k| is large: gamma far up the cover.
  {
    Real worst = 0;
    for (const Case& cs : cases)
      for (int i = 0; i < 40; ++i) {
        const Int k0 = (Int(1) << 90) + rng.integer(0, 1000000);
        const Real t0 = rng.uniform(Real("-0.49"), Real("0.49")), re = rng.uniform(-2, Real("0.5"));
        Alg1 o(re, k0, t0, cs.e, Rule::Lift);
        o.step();
        // X_1 = e^{(1-p) gamma} with gamma = re + 2 pi i (k0 + t0): its phase needs fract(p k0), not p k0
        Int q;
        Real f;
        cs.e.split(k0, q, f);
        const Real phase = TWO_PI() * (t0 - f - cs.e.p * t0);  // of X_1, up to whole turns
        worst = rmax(worst, abs(exp(o.d) - exp(Cx((1 - cs.e.p) * re, phase))) / abs(exp(o.d)));
      }
    r.identity("line 7: d = log X_n uses only the remainder r of line 5 (sheets near 2^90)", worst, 40);
  }

  // escape level and smooth count, and the claim beta = n - mu in [0, 1) of Section 11.1
  {
    bool beta_ok = true;
    long compared = 0, same = 0;
    Real worst_mu = 0;
    for (const Case& cs : cases)
      for (int i = 0; i < 200; ++i) {
        const Cx gamma(rng.uniform(-1, Real("1.5")), rng.uniform(-PI(), PI()));
        for (int ri = 0; ri < 3; ++ri) {
          Alg1 o(gamma, cs.e, rules[ri]);
          const Outcome out = run(o, 60);
          const std::vector<Cx> w = direct(gamma, cs.e.p, rules[ri], 61);
          int level = 0;
          for (int n = 1; n <= 60 && !level; ++n)
            if (w[static_cast<std::size_t>(n - 1)].re > RHO_ESC) level = n;
          ++compared;
          if (level == out.level) ++same;
          if (level && level == out.level) {
            const Real mu = Real(level) - log(w[static_cast<std::size_t>(level - 1)].re / RHO_ESC) / log(cs.e.p);
            worst_mu = rmax(worst_mu, bmp::abs(mu - out.mu));
            const Real beta = Real(level) - out.mu;
            if (level > 1) beta_ok = beta_ok && beta >= 0 && beta < 1;
          }
        }
      }
    r.count("orbits compared at 60 levels (5 exponents, 3 rules, 200 parameters)", 3000, compared);
    r.count("... with the escape level of the definition", 3000, same);
    // rounding grows with the orbit: after n levels it is of the size 2^-256 p^n, and escape comes within 60 levels
    r.below("... and its smooth count (2.4)", worst_mu, pow2(-150));
    r.label("sec:algorithm");
    r.truth("beta = n - mu lies in [0, 1) for an orbit that escapes at a level n > 1", beta_ok);
  }

  // ---- Observation 11.1: random parameters at 200 levels. Algorithm 1 against the definitions is possible
  // at 256 bits as long as the plain lift still holds the phase of a winding orbit: 150 levels for p = 5/2.
  r.label("obs:listing");
  {
    std::vector<Cx> pts;
    for (int i = 0; i < 2000; ++i) pts.push_back(Cx(rng.uniform(-2, Real("0.8")), rng.uniform(-3 * PI(), 3 * PI())));
    const Exponent e = Exponent::ratio(5, 2);
    std::atomic<long> same{0}, index_same{0}, index_all{0};
    Int largest = 0;
    std::mutex mtx;
    par_for(pts.size() * 3, [&](std::size_t idx) {
      const Rule rule = rules[idx % 3];
      const Cx& g = pts[idx / 3];
      Alg1 o(g, e, rule);
      const Outcome out = run(o, 150);
      const std::vector<Cx> w = direct(g, e.p, rule, 151);
      int level = 0;
      for (int n = 1; n <= 150 && !level; ++n)
        if (w[static_cast<std::size_t>(n - 1)].re > RHO_ESC) level = n;
      if (level == out.level) ++same;
      if (!out.level) {  // not escaped: the sheet index at the last level, modulo 2^60
        Alg1 again(g, e, rule);
        for (int n = 1; n < 150; ++n) again.step();
        const Int k_direct = to_int(round_hd(w[149].im / TWO_PI() - (again.t - (w[149].im / TWO_PI() - round_hd(w[149].im / TWO_PI())))));
        const Int mask = (Int(1) << 60) - 1;
        ++index_all;
        if ((again.k & mask) == (k_direct & mask)) ++index_same;
      }
      // the same orbit to level 200, for the size of the index
      Alg1 deep(g, e, rule);
      for (int n = 1; n < 200 && !deep.escaped(); ++n) deep.step();
      if (!deep.escaped()) {
        std::lock_guard<std::mutex> lock(mtx);
        const Int a = deep.k < 0 ? Int(-deep.k) : deep.k;
        if (a > largest) largest = a;
      }
    });
    r.truth_band("escape level of Algorithm 1 = that of the definition, three rules, 150 levels", same == 6000, std::to_string(same) + " of 6,000", "39,999 of 40,000",
                 "2,000 random parameters per rule, against the definitions at 256 bits");
    r.truth_band("sheet index at the last level, modulo 2^60", index_same == index_all, std::to_string(index_same) + " of " + std::to_string(index_all), "28,000 of 28,000", "the same");
    r.count("decimal digits of the largest index at level 200", 80, static_cast<long long>(largest.str().size()));
  }
  return r.done();
}
