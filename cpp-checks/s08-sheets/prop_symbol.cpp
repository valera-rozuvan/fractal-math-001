// Proposition 8.10 (the symbol), Observation 8.11 (the hidden integer), Proposition 8.6 (Pisot and winding
// orbits, in an example), and the spiral chart (8.4).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:symbol", "Proposition 8.10, Observation 8.11, Proposition 8.6, equation (8.4)");
  Rng rng(810);

  // (8.3): k_{n+1} = floor(p k_n) + m_n for k_n >= 0, m_n = round(fract(p k_n) + p t_n + alpha_n / 2 pi),
  // and the power is e^{p w_n} = e^{2 pi i fract(p k_n)} Pow(z_n, p)
  bool recursion = true;
  Real worst_m = 0, worst_power = 0;
  for (const Exponent& e : {Exponent::ratio(5, 2), Exponent::ratio(7, 3), Exponent::golden(900), Exponent::sqrt_of(3, 900)})
    for (int i = 0; i < 20; ++i) {
      Alg1 o(Cx(rng.uniform(-2, Real("-1.3")), rng.uniform(Real("6.4"), 12)), e, Rule::Lift);  // winding, k > 0
      for (int n = 1; n <= 120; ++n) {
        const Int k = o.k;
        const Real t = o.t, rho = o.rho;
        Int q;
        Real f;
        e.split(k, q, f);
        o.step();
        recursion = recursion && o.k == q + o.m && k >= 0;
        worst_m = rmax(worst_m, bmp::abs(Real(o.m) - round_hd(f + e.p * t + o.ell.im / TWO_PI())));
        if (n <= 12) {  // while k is small enough to form w_n as one number
          const Cx w(rho, TWO_PI() * (Real(k) + t)), z = exp(Cx(rho, TWO_PI() * t));
          worst_power = rmax(worst_power, rel_err(exp(e.p * w), cis(TWO_PI() * f) * Pow(z, e.p)));
        }
      }
    }
  r.truth("k_{n+1} = floor(p k_n) + m_n on winding orbits (5/2, 7/3, phi, sqrt 3; 80 orbits, 120 levels)", recursion);
  r.identity("m_n = round(fract(p k_n) + p t_n + alpha_n / 2 pi)", worst_m, 8);
  r.identity("e^{p w_n} = e^{2 pi i fract(p k_n)} Pow(z_n, p): the lift is the principal map after one rotation", worst_power, 80);

  // (a) p = 5/2: the symbol is the parity of k_n, and bit_0(k_{n+1}) = bit_1(k_n) xor bit_0(m_n).
  // Looked up: the orbit of Observation 8.11 starts at gamma = ln 0.3 + 3 i and runs 4000 levels.
  r.label("obs:hidden");
  {
    const Exponent e = Exponent::ratio(5, 2);
    Alg1 o(Cx(log(Real("0.3")), Real(3)), e, Rule::Lift);
    long holds = 0, levels = 0;
    bool parity = true;
    for (int n = 1; n < 4000; ++n) {
      const Int k = o.k;
      o.step();
      ++levels;
      const int bit0_next = static_cast<int>(o.k & 1), bit1 = static_cast<int>((k >> 1) & 1), bit0_m = static_cast<int>(o.m & 1);
      if (bit0_next == (bit1 ^ bit0_m)) ++holds;
      parity = parity && (o.symbol == 0) == ((k & 1) == 0) && (o.symbol == 0 || o.symbol == Real(0.5));
    }
    r.count("levels of an orbit followed with an exact index", 3999, levels);
    r.count("... on which bit_0(k_{n+1}) = bit_1(k_n) xor bit_0(m_n)", 3999, holds);
    r.truth("the symbol fract(p k_n) is 0 or 1/2 according to the parity of k_n", parity);
    r.label("obs:horizon (v)");
    r.count("bits of the index of p = 5/2 at level 4000", 5286, static_cast<long long>(msb(o.k < 0 ? Int(-o.k) : o.k)) + 1);
    r.note("4000 log2(5/2), for comparison", str(4000 * log(Real(5) / 2) / LN2(), 6));
  }

  // (b), (c): closed recursions of the symbol s_n = fract(p k_n)
  r.label("prop:symbol");
  Real worst_b = 0, worst_c = 0;
  for (int which = 0; which < 2; ++which) {
    const Exponent e = which == 0 ? Exponent::sqrt_of(3, 1200) : Exponent::golden(1200);
    for (int i = 0; i < 20; ++i) {
      Alg1 o2(Cx(rng.uniform(-2, Real("-1.3")), rng.uniform(Real("12"), 20)), e, Rule::Lift);  // winding, k > 0
      o2.step();
      Real s = o2.symbol;  // s_1
      Int m = o2.m;        // m_1
      for (int n = 2; n <= 200; ++n) {
        o2.step();
        const Real predicted = which == 0 ? fract(e.p * (Real(m) - s)) : fract(e.p * Real(m) - s / e.p);
        const Real err = dist_int(o2.symbol - predicted);
        if (which == 0) worst_b = rmax(worst_b, err);
        else worst_c = rmax(worst_c, err);
        s = o2.symbol;
        m = o2.m;
      }
    }
  }
  r.below("(b) p = sqrt 3: s_{n+1} = fract(sqrt 3 (m_n - s_n)), 20 orbits x 200 levels", worst_b, pow2(-150));
  r.below("(c) p = phi: s_{n+1} = fract(phi m_n - s_n / phi)", worst_c, pow2(-150));

  // ---- Proposition 8.6 in an example: a winding orbit of phi whose z_n converges
  r.label("prop:pisot-winding");
  {
    const Exponent e = Exponent::golden(1200);
    const Real p = e.p;
    // sheet 1, inside the body: c = 0.1 e^{0.2 i} on the sheet above the principal one
    const Cx gamma(log(Real("0.1")), Real("0.2") + TWO_PI());
    Alg1 o(gamma, e, Rule::Lift);
    std::vector<Int> K;
    std::vector<Real> theta, rho;
    for (int n = 1; n <= 300; ++n) {
      K.push_back(o.k);
      theta.push_back(TWO_PI() * o.t);
      rho.push_back(o.rho);
      o.step();
    }
    const bool winding = msb(K.back() < 0 ? Int(-K.back()) : Int(K.back() + 1)) > 100;
    const Cx z_star = exp(Cx(rho[299], theta[299])), z_before = exp(Cx(rho[298], theta[298]));
    r.truth("p = phi, c = 0.1 e^{0.2 i} on sheet 1: the orbit winds (its index has over 100 bits at level 300)", winding);
    r.below("... while z_n converges: |z_300 - z_299|", abs(z_star - z_before), pow2(-150));
    // kappa = lim (K_{n+1} - p K_n) = (alpha* + p theta* - theta*) / 2 pi, with X* = c / (z* - c)
    const Cx c = exp(gamma), X = c / (z_star - c);
    const Real alpha = Arg(Cx(1, 0) + X), kappa = (alpha + p * theta[299] - theta[299]) / TWO_PI();
    Int q;
    Real f;
    e.split(K[250], q, f);
    const Real diff = Real(Int(K[251] - q)) - f;  // K_{n+1} - p K_n, formed exactly
    r.below("K_{n+1} - p K_n -> kappa = (alpha* + p theta* - theta*) / 2 pi: the difference at n = 251", bmp::abs(diff - kappa), pow2(-100));
    // hence K_{n+1} - K_n = lambda (p - 1) p^n + o(1): the integers K_{n+1} - K_n are nearly on a geometric sequence
    const Real ratio = Real(Int(K[260] - K[259])) / Real(Int(K[259] - K[258]));
    r.below("so (K_{n+1} - K_n) / (K_n - K_{n-1}) -> p: the difference at n = 260", bmp::abs(ratio - p), pow2(-100));
    r.truth("the hypotheses hold: z* is not 0 or c, and z*/(z* - c) is off the cut", abs(z_star) > Real("0.01") && abs(z_star - c) > Real("0.001") && bmp::abs(alpha) < PI() - Real("0.01"));
  }
  // the elementary case: b K_{n+1} - a K_n = m for all n keeps K_n + m/(a-b) in (1/(a-b)) Z while multiplying it by a/b
  {
    bool forced = true;
    for (auto ab : {std::pair<int, int>{5, 2}, {7, 3}, {3, 2}})
      for (int m = -6; m <= 6; ++m)
        for (int k0 = -30; k0 <= 30; ++k0) {
          // follow K_{n+1} = (a K_n + m) / b while it stays an integer; it can do so for ever only if K_n = -m/(a-b)
          long long K = k0;
          int steps = 0;
          while (steps < 60 && (ab.first * K + m) % ab.second == 0) {
            K = (ab.first * K + m) / ab.second;
            ++steps;
          }
          const bool fixed = k0 * (ab.first - ab.second) == -m;
          forced = forced && ((steps == 60) == fixed);
        }
    r.truth("rational p: an integer sequence with b K_{n+1} - a K_n = m lasts only if K_n = -m/(a-b) is constant", forced);
  }

  // ---- (8.4): the spiral chart is continuous across the cut of Log zeta
  r.label("eq:spiral");
  {
    const Cx gamma_a(Real("0.3"), Real("0.4"));
    const Real x0("-1.9"), dx("2.4");
    auto chart = [&](const Cx& zeta, Real& n) {
      const Cx g = gamma_a + Cx(1, -dx / TWO_PI()) * Log(zeta);
      n = floor((g.re - x0) / dx);
      return g - n * Cx(dx, TWO_PI());
    };
    Real worst_cut = 0, worst_turn = 0, worst_power = 0;
    bool n_steps = true, strip = true;
    for (int i = 0; i < 200; ++i) {
      const Real s = exp(rng.uniform(-3, 3)), eps = pow2(-200);
      Real n_up, n_down, n0;
      const Cx up = chart(Cx(-s, eps), n_up), down = chart(Cx(-s, -eps), n_down);
      // on the spiral Re g = x0 + dx Z itself the two sides fall into different strips; stay off it
      if (bmp::abs(n_up - n_down) == 1) worst_cut = rmax(worst_cut, abs(up - down));
      n_steps = n_steps && bmp::abs(n_up - n_down) <= 1;
      const Cx zeta(rng.uniform(-3, 3), rng.uniform(-3, 3));
      const Cx g = chart(zeta, n0);
      strip = strip && g.re >= x0 && g.re < x0 + dx;
      // the chart is the complex power zeta = (c / c_a)^{1/kappa}, kappa = 1 - i dx / 2 pi (on the turn n = 0)
      if (n0 == 0) worst_power = rmax(worst_power, rel_err(exp((g - gamma_a) / Cx(1, -dx / TWO_PI())), zeta));
      // one sheet up at the same Re gamma is the point Log zeta - dx / kappa
      Real n1;
      const Cx moved = chart(exp(Log(zeta) - Cx(dx, 0) / Cx(1, -dx / TWO_PI())), n1);
      if (bmp::abs(Arg(zeta)) < 1) worst_turn = rmax(worst_turn, abs(moved - g - Cx(0, TWO_PI())));
    }
    r.below("gamma is continuous across the cut of Log zeta, where n changes by one", worst_cut, pow2(-180));
    r.truth("n changes by at most one there, and Re gamma stays in [x_0, x_0 + dx)", n_steps && strip);
    r.identity("on the turn n = 0 the chart is zeta = (c / c_a)^{1/kappa}, kappa = 1 - i dx / 2 pi", worst_power, 40);
    r.identity("the point Log zeta - dx/kappa lies one sheet up: gamma + 2 pi i", worst_turn, 40);
    // the edge spiral Re g = const is r = C e^{-dx theta / 2 pi}: one turn inward is e^{dx} times smaller
    r.identity("the edge spiral shrinks by e^{dx} per turn: Re(kappa Log zeta) is unchanged by (r, theta) -> (r e^{-dx}, theta + 2 pi)",
               (Cx(1, -dx / TWO_PI()) * Cx(-dx, TWO_PI())).re, 16);
  }
  return r.done();
}
