#include "bessel.hpp"

#include "parallel.hpp"

#include <cmath>
#include <stdexcept>

namespace sd {

Real bessel_j0_hankel(const Real& x) {
  if (x < 200) throw std::runtime_error("bessel_j0_hankel: x too small for working precision");
  // a_k = (-1)^k ((2k-1)!!)^2 / (k! 8^k);  P = sum (-1)^k a_{2k} x^{-2k},  Q = sum (-1)^k a_{2k+1} x^{-2k-1}
  const Real stop = pow2(-(BITS + 16));
  Real P = 0, Q = 0, term = 1;  // term = a_k / x^k
  for (int k = 0; k < 4000; ++k) {
    const int sign = (k / 2) % 2 == 0 ? 1 : -1;
    if (k % 2 == 0) P += sign * term;
    else Q += sign * term;
    const Real next = term * (-Real((2 * k + 1)) * (2 * k + 1)) / (8 * Real(k + 1) * x);
    if (bmp::abs(next) < stop) break;
    if (bmp::abs(next) > bmp::abs(term)) throw std::runtime_error("bessel_j0_hankel: expansion diverges first");
    term = next;
  }
  const Real chi = x - PI() / 4;
  const Cx u = cis(chi);
  return sqrt(2 / (PI() * x)) * (P * u.re - Q * u.im);
}

std::vector<Real> bessel_j_recurrence(const Real& x, int mmax) {
  std::vector<Real> J(static_cast<std::size_t>(mmax) + 1, Real(0));
  if (x == 0) {
    J[0] = 1;
    return J;
  }
  // start so far beyond the turning point that J_M(x) is below working precision
  const double xd = dbl(bmp::abs(x)), need = (BITS + 48) * 0.6931471805599453;
  double M = (xd > mmax ? xd : mmax) + 8;
  for (;;) {
    const double alpha = std::acosh(M / xd);
    if (M * (alpha - std::tanh(alpha)) > need) break;
    M *= 1.02;
    M += 4;
  }
  const int start = static_cast<int>(M) + 2;
  Real jp = 0, jc = pow2(-BITS), sum = 0;  // j_{k+1}, j_k
  for (int k = start; k >= 1; --k) {
    const Real jm = (2 * Real(k) / x) * jc - jp;  // j_{k-1}
    if (k <= mmax) J[static_cast<std::size_t>(k)] = jc;
    if (k % 2 == 0) sum += 2 * jc;
    jp = jc;
    jc = jm;
  }
  J[0] = jc;
  sum += jc;  // J_0 + 2 sum_{k>=1} J_{2k} = 1
  for (Real& v : J) v /= sum;
  return J;
}

Real bessel_j0_quadrature(const Real& x) {
  // The trapezoid sum with N nodes equals J_0(x) + 2 sum_{j>=1} J_{jN}(x); N well above x makes the rest vanish.
  const double xd = dbl(bmp::abs(x)), need = (BITS + 48) * 0.6931471805599453;
  double N = xd + 16;
  for (;;) {
    const double alpha = std::acosh(N / (xd > 1e-9 ? xd : 1e-9));
    if (N * (alpha - std::tanh(alpha)) > need) break;
    N *= 1.02;
    N += 4;
  }
  const std::size_t n = (static_cast<std::size_t>(N) / 4 + 1) * 4;  // a multiple of 4: use the symmetry of sin
  // cos(x sin t) over a full period: four equal quarters, so sum over the first quarter with weights
  const std::size_t q = n / 4;
  std::vector<Real> part(q + 1);
  par_for(q + 1, [&](std::size_t k) { part[k] = cos(x * sin(TWO_PI() * Real(k) / Real(n))); });
  Real s = 0;
  for (std::size_t k = 1; k < q; ++k) s += part[k];
  s = 4 * s + 2 * part[0] + 2 * part[q];
  return s / Real(n);
}

Real bessel_j0(const Real& x) {
  const Real ax = bmp::abs(x);
  if (ax >= 200) return bessel_j0_hankel(ax);
  return bessel_j_recurrence(ax, 0)[0];
}

}  // namespace sd

namespace sd {

Cx mean_exp_sine_on_integers(const Real& a_signed, const Real& theta0_in, long long N) {
  // -sin(x) = sin(x + pi): a negative amplitude is a shift of the phase
  const Real a = bmp::abs(a_signed), theta0 = a_signed < 0 ? Real(theta0_in + PI()) : theta0_in;
  if (N == 0) return Cx(bessel_j0(a), 0);
  // J_m(a) is below working precision beyond this order
  const double ad = dbl(a), need = (BITS + 16) * 0.6931471805599453;
  double M = ad + 8;
  for (;;) {
    const double alpha = std::acosh(M / (ad > 1e-9 ? ad : 1e-9));
    if (M * (alpha - std::tanh(alpha)) > need) break;
    M *= 1.01;
    M += 4;
  }
  const int mmax = static_cast<int>(M) + 1;
  const std::vector<Real> J = bessel_j_recurrence(a, mmax);
  const Cx e1 = cis(Real(1)), eN = cis(Real(static_cast<double>(N))), et = cis(theta0);  // N is far below 2^53
  Cx u(1, 0), v(1, 0), t(1, 0);  // e^{i m}, e^{i m N}, e^{i m theta0}
  Cx sum(J[0], 0);
  const Real n(static_cast<double>(N));
  for (int m = 1; m <= mmax; ++m) {
    u = u * e1;
    v = v * eN;
    t = t * et;
    const Cx D = u * (v - Cx(1, 0)) / ((u - Cx(1, 0)) * n);  // D_N(m); D_N(-m) is its conjugate
    const Real Jm = J[static_cast<std::size_t>(m)], sign = m % 2 ? Real(-1) : Real(1);  // J_{-m} = (-1)^m J_m
    sum += Jm * (t * D) + sign * Jm * (conj(t) * conj(D));
  }
  return sum;
}

}  // namespace sd
