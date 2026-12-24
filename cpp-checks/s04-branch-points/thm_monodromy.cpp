// Theorem 4.2 (monodromy of a centre) and Observation 4.5 (i)-(iii): a branched orbit is continued along
// closed loops, keeping every L_n continuous, and what it has gained after the loop is measured.
#include "continuation.hpp"
#include "newton.hpp"
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// one or more turns around `centre` on a circle of the given radius, as a polygon; returns the steps taken
long loop(const Continuation& k, Branch& b, const Cx& centre, const Real& radius, int turns, int sides = 48) {
  long steps = 0;
  const Cx start = b.gamma;
  for (int s = 1; s <= sides * turns; ++s) {
    const Cx next = s == sides * turns ? start : Cx(centre + radius * cis(TWO_PI() * s / sides));
    steps += k.move(b, next);
  }
  return steps;
}
// a centre of level m of the lift near the seam tree of scene W, by Newton iteration from a small grid
bool find_lift_centre(const Real& p, int m, Cx& centre) {
  for (int a = 0; a < 14; ++a)
    for (int b = 0; b < 14; ++b) {
      Cx g(Real("-0.75") + Real("1.3") * (a + Real(0.5)) / 14, Real("1.35") + Real("1.7") * (b + Real(0.5)) / 14);
      Real res;
      if (!newton_centre_lift(g, p, m, &res) || res > pow2(-(BITS - 40))) continue;
      if (g.re < Real("-0.75") || g.re > Real("0.55") || g.im < Real("1.35") || g.im > Real("3.05")) continue;
      const std::vector<Cx> w = lift_orbit(g + Cx(pow2(-100), 0), p, m - 1);
      bool lower_zero = false;
      for (const Cx& wn : w) lower_zero = lower_zero || wn.re < -50;  // a zero of a lower level is not a centre of level m
      if (lower_zero) continue;
      centre = g;
      return true;
    }
  return false;
}
}  // namespace

int main() {
  Report r("thm:monodromy", "Theorem 4.2 and Observation 4.5 (i)-(iii): monodromy, measured");
  const Real p52 = Real(5) / 2;

  // ---- one turn around centres of the levels 2, 3 and 5 of p = 5/2
  Real worst_lower = 0, worst_wm = 0, worst_dz = 0;
  int loops_done = 0;
  for (int m : {2, 3, 5}) {
    Cx centre(0, 2 * PI() / 3);
    if (m > 2 && !find_lift_centre(p52, m, centre)) {
      r.truth("a centre of level " + std::to_string(m) + " of the lift was found by Newton iteration", false);
      continue;
    }
    const Continuation k(p52, m + 2);
    const Real radius = pow2(-20);
    Branch b = k.lift(centre + Cx(radius, 0));
    const Branch start = b;
    const long steps = loop(k, b, centre, radius, 1);
    for (int j = 1; j < m; ++j) worst_lower = rmax(worst_lower, abs(b.w[static_cast<std::size_t>(j - 1)] - start.w[static_cast<std::size_t>(j - 1)]));
    const Cx dwm = b.w[static_cast<std::size_t>(m - 1)] - start.w[static_cast<std::size_t>(m - 1)];
    worst_wm = rmax(worst_wm, abs(dwm - Cx(0, TWO_PI())));
    const Cx zmp = exp(p52 * start.w[static_cast<std::size_t>(m - 1)]);  // z_m^p at the start of the loop
    const Cx dz = exp(b.w[static_cast<std::size_t>(m)]) - exp(start.w[static_cast<std::size_t>(m)]);
    worst_dz = rmax(worst_dz, abs(dz - (exp(Cx(0, TWO_PI() * p52)) - Cx(1, 0)) * zmp) / abs(zmp));
    r.note("level " + std::to_string(m) + ": centre gamma* = " + str(centre, 14) + ", radius 2^-20", std::to_string(steps) + " steps");
    ++loops_done;
  }
  r.count("loops around centres of the levels 2, 3, 5", 3, loops_done);
  r.identity("the levels below m return unchanged: Delta w_j = 0 for j < m", worst_lower, 60);
  r.identity("w_m gains 2 pi i: the zero is simple, nu = 1", worst_wm, 60);
  r.below("Delta z_{m+1} = (e^{2 pi i p} - 1) z_m^p, error in units of |z_m|^p (paper: 2e-13)", worst_dz, pow2(-(BITS - 80)), "2e-13");

  // ---- loops that enclose no centre
  Real worst_none = 0;
  int none_done = 0;
  for (const Cx& centre : {Cx(Real("0.9"), Real("0.4")), Cx(Real("-1.2"), Real("1.0"))}) {
    const Continuation k(p52, 7);
    Branch b = k.lift(centre + Cx(Real("0.02"), 0));
    const Branch start = b;
    loop(k, b, centre, Real("0.02"), 1);
    for (std::size_t n = 0; n < 7; ++n) worst_none = rmax(worst_none, abs(b.w[n] - start.w[n]));
    ++none_done;
  }
  r.count("loops that enclose no centre", 2, none_done);
  r.identity("... every w_n, hence every z_n, returns (paper: exactly zero)", worst_none, 60);

  // ---- k turns around a centre of level 2: the change of z_3 is (e^{2 pi i p k} - 1) z_2^p
  r.label("obs:monodromy (ii)");
  struct Case { const char* name; Real p; int turns; };
  Real worst_k = 0;
  std::vector<Real> phi_change;
  for (const Case& cs : {Case{"5/2", p52, 6}, Case{"7/3", Real(7) / 3, 6}, Case{"phi", PHI(), 34}}) {
    const Cx centre(0, PI() / (cs.p - 1));
    const Continuation k(cs.p, 3);
    const Real radius = pow2(-20);
    Branch b = k.lift(centre + Cx(radius, 0));
    const Branch start = b;
    const Cx z2p = exp(cs.p * start.w[1]);
    int order = 0;
    for (int turn = 1; turn <= cs.turns; ++turn) {
      loop(k, b, centre, radius, 1);
      const Real change = abs(exp(b.w[2]) - exp(start.w[2])) / abs(z2p);
      worst_k = rmax(worst_k, bmp::abs(change - abs(exp(Cx(0, TWO_PI() * cs.p * turn)) - Cx(1, 0))));
      if (!order && change < pow2(-(BITS - 80))) order = turn;
      if (cs.p == PHI()) phi_change.push_back(change);
      if (turn == 1 && cs.p == p52) r.digits("p = 5/2: |Delta z_3| / |z_2|^p after 1 turn (Fig. 3, left)", "2.000000", change);
      if (turn == 1 && cs.p == Real(7) / 3) r.digits("p = 7/3: after 1 turn", "1.732051", change);
      if (turn == 1 && cs.p == PHI()) r.digits("p = phi: after 1 turn", "1.864065", change);
      if (turn == 4 && cs.p == PHI()) r.digits("p = phi: after 4 turns", "1.992342", change);
      if (turn == 34 && cs.p == PHI()) r.digits("p = phi: after 34 turns", "0.082636", change);
    }
    if (cs.p == p52) r.count("p = 5/2: the orbit returns after this many turns", 2, order);
    if (cs.p == Real(7) / 3) r.count("p = 7/3: the orbit returns after this many turns", 3, order);
    if (cs.p == PHI()) r.count("p = phi: returned within 34 turns? (0 = no)", 0, order);
  }
  r.identity("after k turns the change of z_3 is |e^{2 pi i p k} - 1| |z_2|^p (all turns, 3 exponents)", worst_k, 80);
  // the four closest returns of phi within 34 turns
  std::vector<int> idx(phi_change.size());
  for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = static_cast<int>(i) + 1;
  std::sort(idx.begin(), idx.end(), [&](int a, int b) { return phi_change[static_cast<std::size_t>(a - 1)] < phi_change[static_cast<std::size_t>(b - 1)]; });
  r.truth("p = phi comes closest at 34, 21, 13 and 8 turns, in this order (Fibonacci numbers)",
          idx[0] == 34 && idx[1] == 21 && idx[2] == 13 && idx[3] == 8,
          std::to_string(idx[0]) + ", " + std::to_string(idx[1]) + ", " + std::to_string(idx[2]) + ", " + std::to_string(idx[3]), "34, 21, 13 and 8");

  // ---- integer exponents: the same loop gives Delta w_m = 2 pi i and returns every z_n
  r.label("obs:monodromy (iii)");
  Real worst_int_w = 0, worst_int_z = 0;
  for (int d = 2; d <= 3; ++d) {
    const Real p(d);
    const Cx centre(0, PI() / (p - 1));
    const Continuation k(p, 6);
    const Real radius = pow2(-20);
    Branch b = k.lift(centre + Cx(radius, 0));
    const Branch start = b;
    loop(k, b, centre, radius, 1);
    worst_int_w = rmax(worst_int_w, abs(b.w[1] - start.w[1] - Cx(0, TWO_PI())));
    for (std::size_t n = 0; n < 6; ++n) worst_int_z = rmax(worst_int_z, abs(exp(b.w[n]) - exp(start.w[n])) / rmax(abs(exp(start.w[n])), Real(1)));
  }
  r.identity("p = 2, 3: Delta w_2 = 2 pi i around the centre of level 2", worst_int_w, 60);
  r.identity("p = 2, 3: every z_n returns", worst_int_z, 60);
  return r.done();
}
