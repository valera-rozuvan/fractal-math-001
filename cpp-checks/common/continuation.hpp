// Continuation of a branched orbit along a path of parameters (Section 7.1).
//
// Every branched orbit satisfies w_{n+1} = p w_n + L_n with L_n a logarithm of 1 + X_n. A step from
// gamma to gamma' keeps every L_n continuous: L_n' is the logarithm of 1 + X_n' nearest L_n. A step h
// is accepted when h |dL_n/dgamma| is below the tolerance for all n, at both ends of the step.
#pragma once

#include "mp.hpp"

#include <vector>

namespace sd {

struct Branch {
  Cx gamma;
  std::vector<Cx> w;  // w[n-1] = w_n,                 n = 1 .. N
  std::vector<Cx> L;  // L[n-1] = w_{n+1} - p w_n,     n = 1 .. N-1
};

class Continuation {
 public:
  Continuation(const Real& p, int levels, const Real& tol = Real(0.125));

  Branch lift(const Cx& gamma) const;                                         // the itinerary of zeros
  Branch with_itinerary(const Cx& gamma, const std::vector<int>& j) const;   // L_n = Log(1 + X_n) + 2 pi i j_n
  // continues b along the straight segment to target; returns the number of accepted steps
  long move(Branch& b, const Cx& target) const;
  // the branch nearest `from` at gamma1 (one step, no control); used by move and by naive propagation
  Branch nearest(const Branch& from, const Cx& gamma1) const;
  Real max_dL(const Branch& b) const;                // max over n of |dL_n/dgamma|
  std::vector<Cx> dL(const Branch& b) const;         // dL_n/dgamma, n = 1 .. N-1
  std::vector<Cx> W(const Branch& b) const;          // dw_n/dgamma, n = 1 .. N
  Cx z(const Branch& b, int n) const;                // e^{w_n}

  Real p;
  int N;
  Real tol;
};

}  // namespace sd
