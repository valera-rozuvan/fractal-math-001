// Proposition 8.4 (Roberts sequences), 8.5 (Pisot decay), 8.8 (Fibonacci sheets), Observation 8.7 (i), (iii).
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <algorithm>

using namespace sd;

namespace {
// the star discrepancy of points in [0, 1), exact
Real star_discrepancy(std::vector<Real> x) {
  std::sort(x.begin(), x.end());
  const Real n(static_cast<double>(x.size()));
  Real d = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    d = rmax(d, Real(static_cast<double>(i + 1)) / n - x[i]);
    d = rmax(d, x[i] - Real(static_cast<double>(i)) / n);
  }
  return d;
}
// circular distance of two numbers modulo 1
Real circ(const Real& a, const Real& b) { return dist_int(a - b); }
}  // namespace

int main() {
  Report r("prop:roberts", "Propositions 8.4, 8.5, 8.8 and Observation 8.7 (i), (iii)");
  const Real phi = PHI(), rho = PLASTIC();
  const Exponent gold = Exponent::golden(900), plast = Exponent::plastic(900), root3 = Exponent::sqrt_of(3, 900);

  // integers of phi^n = F_n phi + F_{n-1} and rho^n = A_n rho^2 + B_n rho + C_n
  std::vector<Int> F = {0, 1};
  for (int n = 2; n <= 200; ++n) F.push_back(F[static_cast<std::size_t>(n - 1)] + F[static_cast<std::size_t>(n - 2)]);
  std::vector<Int> A = {0}, B = {0}, C = {1};  // rho^0 = 1
  for (int n = 1; n <= 200; ++n) {             // times rho: A rho^3 + B rho^2 + C rho, rho^3 = rho + 1
    const Int a = A.back(), b = B.back(), c = C.back();
    A.push_back(b);
    B.push_back(a + c);
    C.push_back(a);
  }
  Real worst_id = 0;
  for (int n = 1; n <= 60; ++n) {
    worst_id = rmax(worst_id, bmp::abs(pow(phi, n) - Real(F[static_cast<std::size_t>(n)]) * phi - Real(F[static_cast<std::size_t>(n - 1)])) / pow(phi, n));
    worst_id = rmax(worst_id, bmp::abs(pow(rho, n) - Real(A[static_cast<std::size_t>(n)]) * rho * rho - Real(B[static_cast<std::size_t>(n)]) * rho - Real(C[static_cast<std::size_t>(n)])) / pow(rho, n));
  }
  r.identity("phi^n = F_n phi + F_{n-1} and rho^n = A_n rho^2 + B_n rho + C_n, n <= 60 (relative)", worst_id, 40);
  r.identity("1/phi = phi - 1, 1/rho = rho^2 - 1, 1/rho^2 = rho - rho^2 + 1", bmp::abs(1 / phi - phi + 1) + bmp::abs(1 / rho - rho * rho + 1) + bmp::abs(1 / (rho * rho) - rho + rho * rho - 1), 16);

  // (a), (b): the twists of sheet k are functions of the Roberts point, for 3000 sheets and 40 levels
  Real worst_a = 0, worst_b = 0, worst_r1 = 0, worst_r2 = 0;
  std::vector<Real> first_phi, first_sqrt3;
  for (int k = 1; k <= 3000; ++k) {
    const Real x = sheet_twist(gold, Int(k), 1);                                      // tau_1 = fract(k phi)
    const Real x1 = sheet_twist(plast, Int(k), 1), x2 = sheet_twist(plast, Int(k), 2);  // tau_1, tau_2 of the plastic number
    first_phi.push_back(x);
    first_sqrt3.push_back(sheet_twist(root3, Int(k), 1));
    for (int n = 1; n <= 40; n += 3) {
      worst_a = rmax(worst_a, circ(sheet_twist(gold, Int(k), n), fract(Real(F[static_cast<std::size_t>(n)]) * x)));
      worst_b = rmax(worst_b, circ(sheet_twist(plast, Int(k), n), fract(Real(A[static_cast<std::size_t>(n)]) * x2 + Real(B[static_cast<std::size_t>(n)]) * x1)));
    }
    worst_r1 = rmax(worst_r1, circ(fract(Real(0.5) + Real(k) / phi), fract(Real(0.5) + x)));
    // R_2(k) = fract(1/2 + M (tau_1, tau_2)), M = [[0, 1], [1, -1]]
    worst_r2 = rmax(worst_r2, circ(fract(Real(0.5) + Real(k) / rho), fract(Real(0.5) + x2)));
    worst_r2 = rmax(worst_r2, circ(fract(Real(0.5) + Real(k) / (rho * rho)), fract(Real(0.5) + x1 - x2)));
  }
  r.identity("(a) p = phi: tau_n = fract(F_n tau_1) on 3000 sheets, levels up to 40", worst_a, 100);
  r.identity("(b) p = rho: tau_n = fract(A_n tau_2 + B_n tau_1) on 3000 sheets, levels up to 40", worst_b, 100);
  r.label("obs:pisot (i)");
  r.below("R_1(k) = fract(1/2 + tau_1(k)), 3000 sheets (paper: to 3e-13)", worst_r1, pow2(-(BITS - 60)), "3e-13");
  r.below("R_2(k) = fract(1/2 + M (tau_1, tau_2)(k)), 3000 sheets (paper: to 3e-13)", worst_r2, pow2(-(BITS - 60)), "3e-13");
  r.digits("star discrepancy of the first twists of 3000 sheets, p = phi", "0.0007", star_discrepancy(first_phi));
  r.digits("... p = sqrt 3", "0.0009", star_discrepancy(first_sqrt3));
  {
    Rng rng(87);
    std::vector<Real> pts;
    for (int i = 0; i < 3000; ++i) pts.push_back(rng.uniform());
    r.band("... 3000 random points (paper: 0.0154 with its own random numbers)", "0.0154", star_discrepancy(pts), Real("0.007"), Real("0.035"), "my random numbers");
  }

  // ---- 8.5 (a): ||phi^n k|| <= |k| phi^{-n} and ||rho^n k|| <= 2 |k| rho^{-n/2}
  r.label("prop:pisot");
  bool gold_ok = true, plastic_ok = true;
  Real tight_gold = 0, tight_plastic = 0;
  for (int k = -40; k <= 40; ++k) {
    if (k == 0) continue;
    for (int n = 1; n <= 160; ++n) {
      const Real tg = sheet_twist(gold, Int(k), n), tp = sheet_twist(plast, Int(k), n);
      const Real ng = rmin(tg, 1 - tg), np = rmin(tp, 1 - tp);
      const Real bg = bmp::abs(Real(k)) * pow(phi, -n), bp = 2 * bmp::abs(Real(k)) * pow(rho, -Real(n) / 2);
      gold_ok = gold_ok && ng <= bg * (1 + pow2(-100));
      plastic_ok = plastic_ok && np <= bp * (1 + pow2(-100));
      if (bg < Real(0.5)) tight_gold = rmax(tight_gold, ng / bg);
      if (bp < Real(0.5)) tight_plastic = rmax(tight_plastic, np / bp);
    }
  }
  r.truth("(a) ||phi^n k|| <= |k| phi^{-n} for |k| <= 40, n <= 160", gold_ok, "largest ratio " + str(tight_gold, 6));
  r.truth("(a) ||rho^n k|| <= 2 |k| rho^{-n/2} for |k| <= 40, n <= 160", plastic_ok, "largest ratio " + str(tight_plastic, 6));
  // not Pisot: the twists of a rational exponent never die out, and for sqrt 3 every second one is zero
  bool rational_alive = true, sqrt3_even_zero = true;
  Real sqrt3_min = 1;
  for (int k = 1; k <= 7; ++k)
    for (int n = 4; n <= 160; ++n) {
      rational_alive = rational_alive && sheet_twist(Exponent::ratio(5, 2), Int(k), n) != 0;
      const Real t = sheet_twist(root3, Int(k), n);
      if (n % 2 == 0) sqrt3_even_zero = sqrt3_even_zero && rmin(t, 1 - t) < pow2(-200);
      else if (n > 100) sqrt3_min = rmin(sqrt3_min, rmin(t, 1 - t));
    }
  r.truth("p = 5/2: the twists fract(p^n k), k = 1..7, are never zero from level 4 on", rational_alive);
  r.truth("p = sqrt 3: every second twist is zero", sqrt3_even_zero);
  r.note("p = sqrt 3: the smallest ||p^n k|| at the odd levels 101..159, k = 1..7 (no decay)", str(sqrt3_min, 4));

  // ---- 8.8: sheet F_m is sheet 0 moved by s sheets and twisted by a bounded amount
  r.label("prop:fibonacci");
  Real worst_x = 0, worst_split = 0;
  bool bounded = true;
  const Real psi = -1 / phi, root5 = sqrt(Real(5));
  for (int m = 3; m <= 60; ++m) {
    const Real k(F[static_cast<std::size_t>(m)]);
    const Real x = k * phi - Real(F[static_cast<std::size_t>(m + 1)]);
    worst_x = rmax(worst_x, bmp::abs(x + pow(psi, m)) / pow(phi, -m));
    const Real s = x / root5;
    for (int n = 1; n <= 60; ++n) {
      const Real lhs = Real(F[static_cast<std::size_t>(n)]) * x, rhs = (pow(phi, n) - 1) * s + s * (1 - pow(psi, n));
      worst_split = rmax(worst_split, bmp::abs(lhs - rhs) / (pow(phi, n) * bmp::abs(s)));
      bounded = bounded && bmp::abs(s * (1 - pow(psi, n))) <= phi * bmp::abs(s) * (1 + pow2(-100));
    }
    worst_x = rmax(worst_x, bmp::abs(bmp::abs(s) - pow(phi, -m) / root5) / pow(phi, -m));
  }
  r.below("x = F_m phi - F_{m+1} = -psi^m and |s| = phi^{-m}/sqrt 5, m = 3..60 (relative)", worst_x, pow2(-(BITS - 100)));
  r.below("F_n x = (phi^n - 1) s + s (1 - psi^n), n <= 60 (relative)", worst_split, pow2(-(BITS - 100)));
  r.truth("the remaining twist s (1 - psi^n) is bounded by phi |s| at every level", bounded);

  // ---- Observation 8.7 (iii): where the positive real axis of sheet k starts to escape.
  // Looked up: 2001 points of Re gamma across the window of the exponent; the first that escapes in 200 levels.
  r.label("obs:pisot (iii)");
  struct Axis { const char* name; Exponent e; const char* lo; const char* hi; };
  const std::vector<Axis> axes = {{"phi", gold, "-2.5", "1.5"}, {"5/2", Exponent::ratio(5, 2), "-1.4", "0.8"}, {"3/2", Exponent::ratio(3, 2), "-2.2", "1.8"},
                                  {"7/3", Exponent::ratio(7, 3), "-1.5", "0.9"}, {"sqrt3", root3, "-2.4", "1.4"}};
  for (const Axis& ax : axes) {
    std::vector<Real> first(8, Real(0));
    par_for(8, [&](std::size_t k) {
      const Real lo(ax.lo), hi(ax.hi);
      for (int j = 0; j <= 2000; ++j) {
        const Real x = lo + (hi - lo) * j / 2000;
        Alg1 o(x, Int(static_cast<int>(k)), Real(0), ax.e, Rule::Lift);  // gamma = x + 2 pi i k
        if (run(o, 200).level > 0) {
          first[k] = exp(x);
          break;
        }
      }
    });
    std::string all;
    int like_sheet0 = 0;
    for (int k = 0; k < 8; ++k) {
      all += (k ? ", " : "") + str(first[static_cast<std::size_t>(k)], 4);
      if (bmp::abs(first[static_cast<std::size_t>(k)] - first[0]) < Real("5e-5")) ++like_sheet0;
    }
    if (std::string(ax.name) == "phi") {
      r.digits("p = phi: first escaping parameter on the positive real axis of sheet 0", "0.1759", first[0]);
      r.count("p = phi: sheets 0..7 with that threshold", 8, like_sheet0);
      r.digits("c*(phi), for comparison", "0.1753", cstar(phi));
    } else {
      r.count(std::string("p = ") + ax.name + ": sheets 0..7 with the threshold of sheet 0 (only sheet 0)", 1, like_sheet0);
    }
    r.note(std::string("p = ") + ax.name + ": thresholds on the sheets 0..7", all);
  }
  return r.done();
}
