// Lemma 3.5 (two radii) on branched orbits with a random sheet at every level, and Corollary 3.7.
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// moduli ln|z_n| of a random branched orbit, stopped once the orbit is far out
std::vector<Real> random_branch_rho(Rng& rng, const Cx& gamma, const Real& p, int levels) {
  std::vector<Real> rho;
  Cx w = gamma;
  rho.push_back(w.re);
  for (int n = 1; n < levels && w.re < 400; ++n) {
    const Cx pw = p * w;
    const Cx u = pw + log1p_exp(gamma - pw);
    w = Cx(u.re, wrap(u.im) + TWO_PI() * rng.integer(-3, 3));
    rho.push_back(w.re);
  }
  return rho;
}
}  // namespace

int main() {
  Report r("lem:radii", "Lemma 3.5 and Corollary 3.7, on random branches");
  Rng rng(35);
  const std::vector<Real> exponents = {Real("1.3"), PHI(), Real(5) / 2, Real("3.7")};
  const Real slack = 1 + pow2(-(BITS - 40));

  bool basic = true, a_ok = true, b_ok = true, b_grow = true, c_ok = true, fixed_ok = true;
  long orbits = 0;
  for (const Real& p : exponents) {
    const Real cs = cstar(p), R = rout(p), x0 = pow(p, -1 / (p - 1));
    for (int i = 0; i < 250; ++i) {
      // (a) r <= c*: every branch stays below the smallest fixed point x* <= x_0 of x^p + r
      Real rad = cs * rng.uniform(Real("0.02"), 1);
      Cx gamma(log(rad), rng.uniform(-PI(), PI()));
      Real xs = 0;
      for (int k = 0; k < 300; ++k) xs = pow(xs, p) + rad;                                   // rises towards x*
      for (int k = 0; k < 60; ++k) xs -= (pow(xs, p) + rad - xs) / (p * pow(xs, p - 1) - 1);  // Newton
      fixed_ok = fixed_ok && xs <= x0 * slack && xs <= p * rad / (p - 1) * slack;
      for (const Real& rho : random_branch_rho(rng, gamma, p, 80)) a_ok = a_ok && exp(rho) <= xs * slack;

      // (b) r >= R_p: |z_n| >= r and |X_n| <= r^{1-p} <= 1/2; for r > R_p geometric growth
      rad = R * rng.uniform(1, 3);
      gamma = Cx(log(rad), rng.uniform(-PI(), PI()));
      std::vector<Real> rho = random_branch_rho(rng, gamma, p, 40);
      for (std::size_t n = 0; n < rho.size(); ++n) {
        b_ok = b_ok && rho[n] >= log(rad) - pow2(-(BITS - 40));
        const Real X = exp(log(rad) - p * rho[n]);
        b_ok = b_ok && X <= pow(rad, 1 - p) * slack && X <= Real(0.5) * slack;
        if (n > 0) b_grow = b_grow && exp(rho[n] - rho[n - 1]) >= (pow(rad, p - 1) - 1) / slack;
      }

      // (c) once |z_N| > max(r, R_p) the moduli increase and |X_n| < 1/2; and the two-sided bound on |z_{n+1}|
      rad = rng.uniform(Real("0.05"), R * Real("1.5"));
      gamma = Cx(log(rad), rng.uniform(-PI(), PI()));
      rho = random_branch_rho(rng, gamma, p, 60);
      bool out = false;
      for (std::size_t n = 0; n < rho.size(); ++n) {
        if (n > 0) {
          const Real zp = exp(p * rho[n - 1]), z = exp(rho[n]);
          basic = basic && z <= (zp + rad) * slack && z >= bmp::abs(zp - rad) / slack - pow2(-(BITS - 40));
          if (out) c_ok = c_ok && rho[n] > rho[n - 1];
        }
        if (exp(rho[n]) > rmax(rad, R)) out = true;
        if (out) c_ok = c_ok && exp(log(rad) - p * rho[n]) < Real(0.5);
      }
      ++orbits;
    }
  }
  r.note("exponents 1.3, phi, 5/2, 3.7; branched orbits per case", std::to_string(orbits));
  r.truth("| |z_n|^p - r | <= |z_{n+1}| <= |z_n|^p + r on every branch", basic);
  r.truth("(a) x* <= p^{-1/(p-1)} and x* <= p r/(p-1)", fixed_ok);
  r.truth("(a) r <= c*: |z_n| <= x* at every level of every branch", a_ok);
  r.truth("(b) r >= R_p: |z_n| >= r and |X_n| <= r^{1-p} <= 1/2", b_ok);
  r.truth("(b) r > R_p: |z_{n+1}| >= (r^{p-1} - 1) |z_n|", b_grow);
  r.truth("(c) after |z_N| > max(r, R_p): moduli increase, |X_n| < 1/2", c_ok);

  // Corollary 3.7: on the positive real axis the principal orbit is unbounded exactly for c > c*
  r.label("cor:sandwich");
  for (const Real& p : {Real(5) / 2, PHI()}) {
    const Real cs = cstar(p), x0 = pow(p, -1 / (p - 1));
    const std::string name = p == PHI() ? "phi" : "5/2";
    for (int side = -1; side <= 1; ++side) {
      const Real c = cs * (1 + side * Real("1e-8"));
      Real x = c;
      bool increasing = true;
      int n = 1;
      for (; n < (side > 0 ? 300000 : 60000) && x < 1000; ++n) {
        const Real nx = pow(x, p) + c;
        increasing = increasing && nx > x;
        if (nx == x) break;  // has reached its fixed point to working precision
        x = nx;
      }
      if (side > 0) r.truth("p = " + name + ", c = c* (1 + 1e-8): the real orbit is increasing and unbounded", increasing && x >= 1000, "passes 1000 at level " + std::to_string(n));
      else r.truth("p = " + name + (side ? ", c = c* (1 - 1e-8)" : ", c = c*") + ": the real orbit stays below p^{-1/(p-1)}", x <= x0, "x = " + str(x, 12));
    }
  }
  return r.done();
}
