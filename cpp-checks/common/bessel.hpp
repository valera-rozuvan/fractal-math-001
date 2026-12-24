// Bessel functions of the first kind at working precision, by three independent routes:
//   Hankel's asymptotic expansion (large x), the backward recurrence (any x), and the trapezoid sum
//   of J_0(x) = (1/2 pi) int_0^{2 pi} cos(x sin t) dt, which is exact for more nodes than x.
#pragma once

#include "mp.hpp"

#include <vector>

namespace sd {

Real bessel_j0_hankel(const Real& x);                         // x >= 200
std::vector<Real> bessel_j_recurrence(const Real& x, int mmax);  // J_0(x) .. J_mmax(x)
Real bessel_j0_quadrature(const Real& x);                     // multithreaded
Real bessel_j0(const Real& x);                                // Hankel for x >= 200, recurrence below

}  // namespace sd

namespace sd {

// The mean over n = 1 .. N of exp(i a sin(n + theta0)), exactly, by the Jacobi-Anger expansion:
//   sum_m J_m(a) e^{i m theta0} D_N(m),   D_N(m) = (1/N) sum_{n=1}^N e^{i m n}  (a geometric sum).
// With N = 0 the mean over an equidistributed argument is returned, which is J_0(a).
Cx mean_exp_sine_on_integers(const Real& a, const Real& theta0, long long N);

}  // namespace sd
