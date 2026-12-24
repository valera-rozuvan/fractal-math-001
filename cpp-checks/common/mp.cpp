#include "mp.hpp"

#include <cmath>

namespace sd {

// ---------------------------------------------------------------- constants
const Real& PI() {
  static const Real v = 4 * atan(Real(1));
  return v;
}
const Real& TWO_PI() {
  static const Real v = 2 * PI();
  return v;
}
const Real& LN2() {
  static const Real v = log(Real(2));
  return v;
}
const Real& PHI() {
  static const Real v = (1 + sqrt(Real(5))) / 2;
  return v;
}
const Real& PLASTIC() {
  static const Real v = [] {
    Real x("1.3247179572447460");
    for (int i = 0; i < 12; ++i) x -= (x * x * x - x - 1) / (3 * x * x - 1);  // Newton, quadratic
    return x;
  }();
  return v;
}
Real pow2(int e) { return ldexp(Real(1), e); }

// ---------------------------------------------------------------- fract, round, wrap
Real fract(const Real& x) { return x - floor(x); }
Real round_hd(const Real& x) { return ceil(x - Real(0.5)); }
Real wrap(const Real& theta) { return theta - TWO_PI() * round_hd(theta / TWO_PI()); }
Real dist_int(const Real& x) {
  Real f = fract(x);
  return f > Real(0.5) ? Real(1 - f) : f;
}
Int to_int(const Real& x) { return floor(x + Real(0.5)).convert_to<Int>(); }

Real arg2(const Real& y, const Real& x) {
  if (y == 0) return x < 0 ? PI() : Real(0);
  if (x == 0) return y > 0 ? Real(PI() / 2) : Real(-PI() / 2);
  int ex = 0, ey = 0;
  frexp(x, &ex);
  frexp(y, &ey);
  const int e = ex > ey ? ex : ey;
  const double xd = ldexp(x, -e).convert_to<double>();
  const double yd = ldexp(y, -e).convert_to<double>();
  const Real t0(std::atan2(yd, xd));  // within about 1e-16 of the answer
  const Real s = sin(t0), c = cos(t0);
  // (x + i y) e^{-i t0} = den + i num has a tiny argument; its arctangent is a three-term series
  const Real u = (y * c - x * s) / (x * c + y * s);
  const Real u2 = u * u;
  Real r = t0 + u * (1 - u2 / 3 + u2 * u2 / 5 - u2 * u2 * u2 / 7);
  if (r > PI()) r -= TWO_PI();
  if (r <= -PI()) r += TWO_PI();
  return r;
}

// ---------------------------------------------------------------- complex numbers
Cx operator/(const Cx& a, const Cx& b) {
  const Real n = norm(b);
  return Cx((a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n);
}
Real abs(const Cx& z) {
  if (z.im == 0) return bmp::abs(z.re);
  if (z.re == 0) return bmp::abs(z.im);
  return sqrt(norm(z));
}
Cx cis(const Real& theta) {
  // reduce first: the library is not asked to reduce a huge angle
  const Real t = bmp::abs(theta) > 4 ? wrap(theta) : theta;
  return Cx(cos(t), sin(t));
}
Cx exp(const Cx& z) {
  const Real e = exp(z.re);
  if (z.im == 0) return Cx(e, 0);
  const Cx u = cis(z.im);
  return Cx(e * u.re, e * u.im);
}
Real Arg(const Cx& z) { return arg2(z.im, z.re); }
Cx Log(const Cx& z) { return Cx(log(norm(z)) / 2, Arg(z)); }
Cx Pow(const Cx& z, const Real& p) { return exp(p * Log(z)); }
Cx Pow(const Cx& z, const Cx& p) { return exp(p * Log(z)); }
Cx sin(const Cx& z) {
  const Real e = exp(z.im), ei = 1 / e;
  return Cx(sin(z.re) * (e + ei) / 2, cos(z.re) * (e - ei) / 2);
}
Cx cos(const Cx& z) {
  const Real e = exp(z.im), ei = 1 / e;
  return Cx(cos(z.re) * (e + ei) / 2, -sin(z.re) * (e - ei) / 2);
}
Cx sqrt(const Cx& z) {
  const Real r = abs(z);
  if (r == 0) return Cx(0, 0);
  const Real a = sqrt((r + bmp::abs(z.re)) / 2);
  const Real b = z.im / (2 * a);
  if (z.re >= 0) return Cx(a, b);
  return z.im >= 0 ? Cx(bmp::abs(b), a) : Cx(bmp::abs(b), -a);
}

// ---------------------------------------------------------------- helpers
Real rmax(const Real& a, const Real& b) { return a < b ? b : a; }
Real rmin(const Real& a, const Real& b) { return a < b ? a : b; }
double dbl(const Real& x) { return x.convert_to<double>(); }

Real bits_shared(const Real& a, const Real& b) {
  if (a == b) return Real(BITS);
  const Real scale = rmax(bmp::abs(a), bmp::abs(b));
  const Real v = -log(bmp::abs(a - b) / scale) / LN2();
  return v > BITS ? Real(BITS) : v;
}
Real rel_err(const Cx& a, const Cx& b) {
  const Real scale = rmax(rmax(abs(a), abs(b)), Real(1));
  return abs(a - b) / scale;
}

std::string str(const Real& x, int digits) { return x.str(digits, std::ios_base::fmtflags(0)); }
std::string str(const Cx& z, int digits) {
  return str(z.re, digits) + (z.im < 0 ? " - " : " + ") + str(Real(bmp::abs(z.im)), digits) + " i";
}
std::string str(const Int& k) { return k.str(); }

// ---------------------------------------------------------------- random test points
Real Rng::uniform() {
  Real v = 0;
  const int words = (BITS + 63) / 64;
  for (int i = 0; i < words; ++i) v = (v + Real(static_cast<std::uint64_t>(gen_()))) / pow2(64);
  return v < 1 ? v : Real(0);
}
Real Rng::uniform(const Real& lo, const Real& hi) { return lo + (hi - lo) * uniform(); }
std::int64_t Rng::integer(std::int64_t lo, std::int64_t hi) {
  const std::uint64_t span = static_cast<std::uint64_t>(hi - lo) + 1;
  return lo + static_cast<std::int64_t>(gen_() % span);
}

}  // namespace sd
