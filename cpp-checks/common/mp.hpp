// The numbers of the checks, and the functions of Section 2 of the paper with its conventions.
//
//   Real   a binary floating-point number with a mantissa of CPPCHECKS_BITS bits (256 by default)
//   Int    an integer of any length (sheet indices are kept exact)
//   Cx     a complex number of two Reals; Log and Arg are the principal ones, Arg in (-pi, pi]
#pragma once

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#ifndef CPPCHECKS_BITS
#define CPPCHECKS_BITS 256
#endif

namespace sd {

namespace bmp = boost::multiprecision;
using Real = bmp::number<bmp::cpp_bin_float<CPPCHECKS_BITS, bmp::digit_base_2>, bmp::et_off>;
using Int = bmp::cpp_int;

constexpr int BITS = CPPCHECKS_BITS;

// ---------------------------------------------------------------- constants (computed once, at full precision)
const Real& PI();
const Real& TWO_PI();
const Real& LN2();
const Real& PHI();      // the golden ratio (1 + sqrt 5)/2
const Real& PLASTIC();  // the plastic number, the real root of x^3 = x + 1
Real pow2(int e);       // 2^e exactly

// ---------------------------------------------------------------- Section 2: fract, round, wrap
Real fract(const Real& x);     // x - floor(x)
Real round_hd(const Real& x);  // the paper's round(x) = ceil(x - 1/2): halves go down, x - round(x) in (-1/2, 1/2]
Real wrap(const Real& theta);  // theta - 2 pi round(theta / 2 pi), in (-pi, pi]
Real dist_int(const Real& x);  // ||x||, the distance to the nearest integer
Int to_int(const Real& x);     // for an integer-valued Real

// atan2 with the value +pi on the negative real axis (Arg in (-pi, pi]). One sin and one cos at full
// precision around a double-precision first guess; selftest compares it with Boost's own atan2.
Real arg2(const Real& y, const Real& x);

// ---------------------------------------------------------------- complex numbers
struct Cx {
  Real re, im;
  Cx() : re(0), im(0) {}
  Cx(const Real& r) : re(r), im(0) {}  // NOLINT: a real number is a complex number
  Cx(const Real& r, const Real& i) : re(r), im(i) {}
};

inline Cx operator+(const Cx& a, const Cx& b) { return Cx(a.re + b.re, a.im + b.im); }
inline Cx operator-(const Cx& a, const Cx& b) { return Cx(a.re - b.re, a.im - b.im); }
inline Cx operator-(const Cx& a) { return Cx(-a.re, -a.im); }
inline Cx operator*(const Cx& a, const Cx& b) { return Cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
inline Cx operator*(const Cx& a, const Real& s) { return Cx(a.re * s, a.im * s); }
inline Cx operator*(const Real& s, const Cx& a) { return Cx(a.re * s, a.im * s); }
inline Cx operator/(const Cx& a, const Real& s) { return Cx(a.re / s, a.im / s); }
Cx operator/(const Cx& a, const Cx& b);
inline Cx operator+(const Cx& a, const Real& s) { return Cx(a.re + s, a.im); }
inline Cx operator+(const Real& s, const Cx& a) { return Cx(a.re + s, a.im); }
inline Cx operator-(const Cx& a, const Real& s) { return Cx(a.re - s, a.im); }
inline Cx operator-(const Real& s, const Cx& a) { return Cx(s - a.re, -a.im); }
inline Cx& operator+=(Cx& a, const Cx& b) { a.re += b.re; a.im += b.im; return a; }
inline Cx& operator-=(Cx& a, const Cx& b) { a.re -= b.re; a.im -= b.im; return a; }

inline Cx I() { return Cx(0, 1); }
inline Cx conj(const Cx& z) { return Cx(z.re, -z.im); }
inline Real norm(const Cx& z) { return z.re * z.re + z.im * z.im; }
Real abs(const Cx& z);
Cx cis(const Real& theta);           // e^{i theta}
Cx exp(const Cx& z);
Real Arg(const Cx& z);               // the principal argument, in (-pi, pi]
Cx Log(const Cx& z);                 // the principal logarithm ln|z| + i Arg z
Cx Pow(const Cx& z, const Real& p);  // the principal power exp(p Log z)
Cx Pow(const Cx& z, const Cx& p);
Cx sin(const Cx& z);
Cx cos(const Cx& z);
Cx sqrt(const Cx& z);                // principal square root

// ---------------------------------------------------------------- small helpers
Real rmax(const Real& a, const Real& b);
Real rmin(const Real& a, const Real& b);
double dbl(const Real& x);
// -log2 of the relative difference: how many bits two numbers share (BITS if they are equal)
Real bits_shared(const Real& a, const Real& b);
Real rel_err(const Cx& a, const Cx& b);          // |a - b| / max(|a|, |b|, 1)
std::string str(const Real& x, int digits = 12);  // shortest fixed or scientific form with that many digits
std::string str(const Cx& z, int digits = 12);
std::string str(const Int& k);

// A reproducible source of test points: the Mersenne twister with a fixed seed, read as raw 64-bit
// words (std distributions differ between standard libraries; raw words do not).
class Rng {
 public:
  explicit Rng(std::uint64_t seed) : gen_(seed) {}
  Real uniform();                                 // in [0, 1), all mantissa bits random
  Real uniform(const Real& lo, const Real& hi);
  std::int64_t integer(std::int64_t lo, std::int64_t hi);  // inclusive
 private:
  std::mt19937_64 gen_;
};

}  // namespace sd
