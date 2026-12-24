// Proposition 3.8 (symmetries) and Proposition 3.9 (irrational exponents).
#include "orbit.hpp"
#include "report.hpp"

#include <numeric>

using namespace sd;

int main() {
  Report r("prop:symmetry", "Propositions 3.8 and 3.9");
  Rng rng(38);

  // 3.8: (w_n + 2 pi i m/(p-1)) is a branched orbit of c e^{2 pi i m/(p-1)}, with the same moduli
  Real worst = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Cx gamma(rng.uniform(-2, 1), rng.uniform(-9, 9));
      std::vector<int> sheets(6);
      for (int& s : sheets) s = static_cast<int>(rng.integer(-2, 2));
      const std::vector<Cx> w = branched_orbit(gamma, e.p, sheets);  // any branched orbit will do
      const int m = static_cast<int>(rng.integer(-4, 4));
      const Cx shift(0, TWO_PI() * m / (e.p - 1));
      const Cx c2 = exp(gamma + shift);
      for (std::size_t n = 0; n + 1 < w.size(); ++n) {
        if (w[n + 1].re > 300) break;
        worst = rmax(worst, abs(exp(w[n + 1] + shift) - exp(e.p * (w[n] + shift)) - c2) / rmax(abs(exp(w[n + 1])), Real(1)));
      }
    }
  r.identity("e^{w'_{n+1}} = e^{p w'_n} + c' for the shifted orbit, 6 exponents x 100", worst, 40);
  // for p = a/b the rotations 2 pi m b/(a-b) are all multiples of 2 pi/(a-b), since gcd(b, a-b) = 1
  bool group = true;
  for (auto ab : {std::pair<int, int>{5, 2}, {7, 3}, {3, 2}, {11, 4}, {9, 5}}) {
    const int a = ab.first, b = ab.second, n = a - b;
    std::vector<char> hit(static_cast<std::size_t>(n), 0);
    for (int m = 0; m < n; ++m) hit[static_cast<std::size_t>((m * b) % n)] = 1;
    group = group && std::gcd(b, n) == 1 && std::accumulate(hit.begin(), hit.end(), 0) == n;
  }
  r.truth("p = a/b: the rotations form the group of order a - b (5/2, 7/3, 3/2, 11/4, 9/5)", group);

  // 3.9: irrational p. The values e^{p w} over the logarithms w of z are dense on a circle, so a branch can
  // be steered: outward if r > c*, and inside the disc of radius r if r < R_p.
  r.label("prop:irrational-sets");
  for (const NamedExponent& e : {NamedExponent{"phi", PHI()}, NamedExponent{"sqrt3", sqrt(Real(3))}, NamedExponent{"plastic", PLASTIC()}}) {
    const Real p = e.p;
    // the sheet j in [-J, J] that brings the phase of e^{p (w + 2 pi i j)} nearest to a target
    auto steer = [&](const Cx& w, const Real& target) {
      int best = 0;
      Real best_d = 10;
      for (int j = -600; j <= 600; ++j) {
        const Real d = bmp::abs(wrap(p * (w.im + TWO_PI() * j) - target));
        if (d < best_d) { best_d = d; best = j; }
      }
      return Cx(w.re, w.im + TWO_PI() * best);
    };
    // outward: align the power with c
    Real rad = Real("1.05") * cstar(p);
    Cx gamma(log(rad), Real(2));
    Cx w = gamma;
    int level = 1;
    for (; level < 4000 && exp(w.re) <= rmax(rad, rout(p)) + 1; ++level) {
      w = steer(w, gamma.im);
      w = Log(exp(p * w) + exp(gamma));
    }
    r.truth(std::string("p = ") + e.name + ", |c| = 1.05 c*: a steered branch leaves max(r, R_p) + 1", exp(w.re) > rmax(rad, rout(p)) + 1, "at level " + std::to_string(level));
    // inward: oppose the power to c
    rad = Real("0.97") * rout(p);
    gamma = Cx(log(rad), Real("0.7"));
    w = gamma;
    bool inside = true;
    for (level = 1; level < 300; ++level) {
      w = steer(w, gamma.im + PI());
      w = Log(exp(p * w) + exp(gamma));
      inside = inside && exp(w.re) < rad;
    }
    r.truth(std::string("p = ") + e.name + ", |c| = 0.97 R_p: a steered branch stays in |z| < r for 300 levels", inside);
  }
  return r.done();
}
