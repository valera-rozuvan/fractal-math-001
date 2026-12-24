#include "continuation.hpp"

#include "orbit.hpp"

#include <stdexcept>

namespace sd {

Continuation::Continuation(const Real& p_, int levels, const Real& tol_) : p(p_), N(levels), tol(tol_) {}

Branch Continuation::lift(const Cx& gamma) const { return with_itinerary(gamma, std::vector<int>()); }

Branch Continuation::with_itinerary(const Cx& gamma, const std::vector<int>& j) const {
  Branch b;
  b.gamma = gamma;
  b.w.push_back(gamma);
  for (int n = 1; n < N; ++n) {
    Cx L = log1p_exp(gamma - p * b.w.back());
    if (static_cast<std::size_t>(n - 1) < j.size()) L.im += TWO_PI() * j[static_cast<std::size_t>(n - 1)];
    b.L.push_back(L);
    b.w.push_back(p * b.w.back() + L);
  }
  return b;
}

Branch Continuation::nearest(const Branch& from, const Cx& gamma1) const {
  Branch b;
  b.gamma = gamma1;
  b.w.push_back(from.w[0] + (gamma1 - from.gamma));  // w_1 = gamma, on its own sheet
  for (int n = 1; n < N; ++n) {
    Cx L = log1p_exp(gamma1 - p * b.w.back());
    const Cx& L0 = from.L[static_cast<std::size_t>(n - 1)];
    L.im += TWO_PI() * round_hd((L0.im - L.im) / TWO_PI());
    b.L.push_back(L);
    b.w.push_back(p * b.w.back() + L);
  }
  return b;
}

std::vector<Cx> Continuation::W(const Branch& b) const {
  std::vector<Cx> out;
  out.push_back(Cx(1, 0));
  for (int n = 1; n < N; ++n) {
    const Cx u = x_over_1px(b.gamma - p * b.w[static_cast<std::size_t>(n - 1)]);
    out.push_back(p * out.back() * (Cx(1, 0) - u) + u);
  }
  return out;
}

std::vector<Cx> Continuation::dL(const Branch& b) const {
  // L_n = log(1 + X_n), X_n = e^{gamma - p w_n}:   dL_n = X_n (1 - p W_n) / (1 + X_n)
  std::vector<Cx> out;
  Cx Wn(1, 0);
  for (int n = 1; n < N; ++n) {
    const Cx u = x_over_1px(b.gamma - p * b.w[static_cast<std::size_t>(n - 1)]);
    out.push_back(u * (Cx(1, 0) - p * Wn));
    Wn = p * Wn * (Cx(1, 0) - u) + u;
  }
  return out;
}

Real Continuation::max_dL(const Branch& b) const {
  Real m = 0;
  for (const Cx& v : dL(b)) m = rmax(m, abs(v));
  return m;
}

Cx Continuation::z(const Branch& b, int n) const { return exp(b.w[static_cast<std::size_t>(n - 1)]); }

long Continuation::move(Branch& b, const Cx& target) const {
  long steps = 0;
  const Real floor_h = pow2(-(BITS - 40));
  for (;;) {
    const Cx rest = target - b.gamma;
    const Real len = abs(rest);
    if (len == 0) break;
    const Real slope0 = max_dL(b);
    Real frac = 1;  // the share of the rest that is tried
    if (slope0 * len > tol) frac = tol / (slope0 * len);
    for (;;) {
      const Cx g1 = frac == 1 ? target : Cx(b.gamma + rest * frac);
      Branch trial = nearest(b, g1);
      const Real h = len * frac;
      bool ok = h * max_dL(trial) <= 2 * tol;
      if (ok) {
        for (std::size_t n = 0; n < trial.L.size() && ok; ++n) ok = abs(trial.L[n] - b.L[n]) <= 2 * tol;
      }
      if (ok) {
        b = trial;
        ++steps;
        break;
      }
      frac /= 2;
      if (h < floor_h) throw std::runtime_error("continuation: the path runs into a centre");
    }
  }
  return steps;
}

}  // namespace sd
