// Section 10.6 and Observation 11.2 (iii): the sequence R_1 by integer addition.
//
// Looked up in the notebook: point n is (2^{B-1} + n A) mod 2^B with A = round(2^B / phi); the floating-point
// versions are fract(1/2 + n alpha) formed in that precision.
#include "orbit.hpp"
#include "report.hpp"

#include <cmath>
#include <cstdint>
#include <set>
#include <string>

using namespace sd;

int main() {
  Report r("obs:sampling (iii)", "R_1 by integer addition: x <- x + A mod 2^B");
  const Real alpha = 1 / PHI();

  // A = the integer nearest 2^B / phi
  const Int a32 = to_int(round_hd(alpha * pow2(32))), a64 = to_int(round_hd(alpha * pow2(64)));
  r.label("sec:noise (10.6)");
  r.truth("B = 32: A = 0x9E3779B9, the constant of Fibonacci hashing", a32 == Int("0x9E3779B9"), "0x9E3779B9 = " + a32.str(), "0x9E3779B9");
  r.note("B = 64: A =", a64.str());

  // against the exact sequence fract(1/2 + n / phi) at n = 10^6
  r.label("obs:sampling (iii)");
  const long long n = 1000000;
  const Real exact = fract(Real(0.5) + Real(static_cast<double>(n)) * alpha);
  const std::uint64_t A = a64.convert_to<std::uint64_t>();
  const std::uint64_t x64 = (std::uint64_t(1) << 63) + static_cast<std::uint64_t>(n) * A;  // wraps modulo 2^64
  const Real from64 = Real(static_cast<std::uint64_t>(x64)) / pow2(64);
  r.digits("64-bit integer form at n = 10^6: distance from the exact sequence", "3e-15", dist_int(from64 - exact));
  r.identity("... which is n |A / 2^64 - 1/phi| exactly: the integer form has no rounding", dist_int(from64 - exact) - Real(static_cast<double>(n)) * bmp::abs(Real(a64) / pow2(64) - alpha), 60);
  const double f64 = std::fmod(0.5 + static_cast<double>(n) * dbl(alpha), 1.0);
  r.band("double precision at n = 10^6 (paper: 1e-10)", "1e-10", dist_int(Real(f64) - exact), Real("3e-11"), Real("3e-10"), "fract(1/2 + n alpha) in double");
  const float f32 = std::fmod(0.5f + static_cast<float>(n) * static_cast<float>(dbl(alpha)), 1.0f);
  r.band("single precision at n = 10^6 (paper: 0.047)", "0.047", dist_int(Real(static_cast<double>(f32)) - exact), Real("0.01"), Real("0.2"), "fract(1/2 + n alpha) in float");
  // Observation 11.2 (i) says that the first 16 points of R_2 "occupy fewer than six distinct columns".
  // Looked up: that is an effective number of columns (5.6) derived from an error. The plain count:
  r.label("obs:sampling (i)");
  {
    std::set<int> columns;
    for (int k = 1; k <= 16; ++k) columns.insert(static_cast<int>(dbl(floor(16 * fract(Real(0.5) + Real(k) / PLASTIC())))));
    r.note("first 16 points of R_2: columns they occupy, of 16 equal columns (the paper's \"fewer than six\" is an effective number)", std::to_string(columns.size()), "< 6");
  }
  return r.done();
}
