// Proposition 10.7 (a fractal coast to first order) and Observation 10.8.
//
// The invariant curve w(Theta) = i Theta + eta_c(Theta) is found by pulling back along the forward orbit of
// the angle: with a_j = eta(p^j Theta),  a_j = (1/p) Log(e^{a_{j+1}} - c e^{-i p^{j+1} Theta}),  from a_J = 0.
// The angles p^j Theta are kept exact (Theta = 2 pi m / M, rational arithmetic), so the depth J is not limited.
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

using namespace sd;

namespace {
struct Curve {
  long long a, b;  // p = a / b
  Real p;
  Curve(long long a_, long long b_) : a(a_), b(b_), p(Real(a_) / Real(b_)) {}
  // e^{-i p^j Theta} for Theta = 2 pi m / M, exactly reduced
  Cx phase(long long m, long long M, int j) const {
    Int num = m, den = M;
    for (int k = 0; k < j; ++k) {
      num *= a;
      den *= b;
    }
    Int rem = num % den;
    if (rem < 0) rem += den;
    return cis(-TWO_PI() * Real(rem) / Real(den));
  }
  // eta_c at the angles p^j Theta, j = 0 .. levels - 1
  std::vector<Cx> eta(const Cx& c, long long m, long long M, int levels, int depth) const {
    std::vector<Cx> out(static_cast<std::size_t>(levels));
    Cx a_next(0, 0);
    for (int j = depth - 1; j >= 0; --j) {
      a_next = Log(exp(a_next) - c * phase(m, M, j + 1)) / p;
      if (j < levels) out[static_cast<std::size_t>(j)] = a_next;
    }
    return out;
  }
  // the first-order term a(Theta) = -sum_{n>=1} p^{-n} e^{-i p^n Theta}
  Cx first(long long m, long long M, int j, int terms) const {
    Cx s(0, 0);
    Real scale = 1;
    for (int n = 1; n <= terms; ++n) {
      scale /= p;
      s -= scale * phase(m, M, j + n);
    }
    return s;
  }
  int depth() const { return static_cast<int>(dbl(Real(BITS + 30) * LN2() / log(p))) + 2; }  // p^-depth is below working precision
};
}  // namespace

int main() {
  Report r("prop:julia", "Proposition 10.7 and Observation 10.8: the first-order coast");
  Rng rng(107);

  for (auto ab : {std::pair<long long, long long>{2, 1}, {5, 2}, {7, 3}, {3, 2}}) {
    const Curve cv(ab.first, ab.second);
    const std::string name = "p = " + std::to_string(ab.first) + (ab.second > 1 ? "/" + std::to_string(ab.second) : "");
    const Real bound = (cv.p - 1) * exp(-cv.p) / (2 * cv.p);
    Real worst_inv = 0, worst_unique = 0, sup = 0, worst_power = 0, ratio1 = 0, ratio2 = 0, worst_real = 0, worst_lin = 0;
    for (int i = 0; i < 24; ++i) {
      const long long M = 1009, m = rng.integer(-3000, 3000);  // Theta = 2 pi m / 1009, also beyond one turn
      const Cx c = bound * Real("0.9") * cis(rng.uniform(0, TWO_PI()));
      const std::vector<Cx> eta = cv.eta(c, m, M, 3, cv.depth());
      // F_c carries w(Theta) to w(p Theta): i p Theta + eta(p Theta) = p w + Log(1 + c e^{-p w})
      const Cx lhs = cv.p * eta[0] + Log(Cx(1, 0) + c * cv.phase(m, M, 1) * exp(-(cv.p * eta[0])));
      worst_inv = rmax(worst_inv, abs(lhs - eta[1]));
      // hence z(p Theta) = z(Theta)^p + c with the power taken on the curve
      worst_power = rmax(worst_power, abs(exp(eta[1]) - exp(cv.p * eta[0]) - c * cv.phase(m, M, 1)));
      // the bounded solution is unique: a pull-back from 40 levels further out gives the same function
      worst_unique = rmax(worst_unique, abs(cv.eta(c, m, M, 1, cv.depth() + 40)[0] - eta[0]));
      for (const Cx& e : eta) sup = rmax(sup, abs(e));
      // eta_c = c a + O(c^2), uniformly: the remainder over |c|^2 at two small sizes of c
      for (int s = 0; s < 2; ++s) {
        const Cx small = (s == 0 ? Real("1e-6") : Real("1e-9")) * cis(Real("0.7"));
        const Cx rem = cv.eta(small, m, M, 1, cv.depth())[0] - small * cv.first(m, M, 0, cv.depth());
        (s == 0 ? ratio1 : ratio2) = rmax(s == 0 ? ratio1 : ratio2, abs(rem) / norm(small));
      }
      // real c: ln|z(Theta)| = -c sum p^{-n} cos(p^n Theta) + O(c^2)
      const Real cr("1e-8");
      const Real lnz = cv.eta(Cx(cr, 0), m, M, 1, cv.depth())[0].re;
      worst_real = rmax(worst_real, bmp::abs(lnz - cr * cv.first(m, M, 0, cv.depth()).re) / (cr * cr));
      // the linearised equation a(p Theta) = p a(Theta) + e^{-i p Theta}
      worst_lin = rmax(worst_lin, abs(cv.first(m, M, 1, cv.depth()) - cv.p * cv.first(m, M, 0, cv.depth() + 1) - cv.phase(m, M, 1)));
    }
    r.identity(name + ", |c| = 0.9 of the bound " + str(bound, 4) + ": F_c(w(Theta)) = w(p Theta), 24 angles", worst_inv, 40);
    r.identity(name + ": z(p Theta) = z(Theta)^p + c on the curve", worst_power, 40);
    r.identity(name + ": the same function from 40 levels further out (the bounded solution is unique)", worst_unique, 40);
    r.below(name + ": sup |eta_c| on the sampled angles", sup, Real(1));
    r.below(name + ": |eta_c - c a| / |c|^2 at |c| = 1e-6 and 1e-9: " + str(ratio1, 5) + " and " + str(ratio2, 5) + "; they agree to", bmp::abs(ratio1 - ratio2), Real("1e-4"));
    r.below(name + ": real c: |ln|z| + c sum p^{-n} cos(p^n Theta)| / c^2", worst_real, Real(2));
    r.identity(name + ": a(p Theta) = p a(Theta) + e^{-i p Theta}", worst_lin, 40);
  }

  // ---- Observation 10.8: z^2 + c, with Theta the external angle, on 1024 angles
  r.label("obs:julia");
  const Curve sq(2, 1);
  auto sup_error = [&](const Curve& cv, const Real& c, long long M, long long turns, std::vector<Cx>* zs = nullptr) {
    std::vector<Real> err(static_cast<std::size_t>(M * turns));
    std::vector<Cx> pts(err.size());
    par_for(err.size(), [&](std::size_t k) {
      const long long m = static_cast<long long>(k);
      const Cx eta = cv.eta(Cx(c, 0), m, M, 1, cv.depth())[0];
      // z(Theta) e^{-i Theta} = e^{eta} against 1 + c a(Theta)
      err[k] = abs(exp(eta) - Cx(1, 0) - c * cv.first(m, M, 0, cv.depth()));
      pts[k] = exp(eta) * cis(TWO_PI() * Real(static_cast<double>(m)) / Real(static_cast<double>(M)));
    });
    Real s = 0;
    for (const Real& e : err) s = rmax(s, e);
    if (zs) *zs = pts;
    return s;
  };
  std::vector<Cx> julia;
  const Real e1 = sup_error(sq, Real("0.05"), 1024, 1, &julia), e2 = sup_error(sq, Real("0.025"), 1024, 1);
  r.digits("z^2 + c, c = 0.05: largest |z(Theta) e^{-i Theta} - 1 - c a(Theta)| over 1024 external angles", "0.0028", e1);
  r.digits("... in units of c^2", "1.11", e1 / (Real("0.05") * Real("0.05")));
  r.digits("... divided by the same at c = 0.025", "4.2", e1 / e2);
  // the same read over the polar angle of the point instead of the external angle
  {
    Real worst = 0;
    for (const Cx& z : julia) {
      const Real polar = Arg(z);
      Real first = 0, scale = 1;
      for (int n = 1; n <= 60; ++n) {
        scale /= 2;
        first -= Real("0.05") * scale * cos(pow2(n) * polar);
      }
      worst = rmax(worst, bmp::abs(abs(z) - 1 - first));
    }
    r.band("read over the polar angle of the point: largest ||z| - 1 - first order| (paper: 0.0052)", "0.0052", worst, Real("0.0040"), Real("0.0065"), "my reading of 'the error'");
  }
  // Fig. 8: the Julia set of z^2 + 0.05 at the external angle 0 is the fixed point (1 + sqrt(1 - 4c)) / 2
  r.digits("Fig. 8, external angle 0: |z| - 1", "-0.052786", abs(julia[0]) - 1);
  r.identity("... which is the repelling fixed point (1 + sqrt(1 - 4c)) / 2", abs(julia[0] - Cx((1 + sqrt(Real("0.8"))) / 2, 0)), 40);
  r.digits("Fig. 8, external angle 1/1024: |z| - 1", "-0.051826", abs(julia[1]) - 1);
  // z^{5/2} + c on the cover: the curve is not periodic, so several turns of Theta are sampled.
  // Looked up: c = 0.05, 1024 angles per turn over 8 turns, and the error is that of ln|z|.
  {
    const Curve cv(5, 2);
    const Real c("0.05");
    const long long M = 1024, turns = 8;
    std::vector<Real> err(static_cast<std::size_t>(M * turns));
    par_for(err.size(), [&](std::size_t k) {
      const long long m = static_cast<long long>(k);
      err[k] = bmp::abs(cv.eta(Cx(c, 0), m, M, 1, cv.depth())[0].re - c * cv.first(m, M, 0, cv.depth()).re);
    });
    Real e = 0;
    for (const Real& v : err) e = rmax(e, v);
    r.digits("z^{5/2} + 0.05 on the cover, 8 turns of Theta: largest |ln|z| + c sum p^{-n} cos(p^n Theta)| in units of c^2", "0.85", e / (c * c));
    r.note("... c = 0.05 is above the bound (p-1) e^{-p} / 2p of the proposition, which is", str((cv.p - 1) * exp(-cv.p) / (2 * cv.p), 4));
  }
  return r.done();
}
