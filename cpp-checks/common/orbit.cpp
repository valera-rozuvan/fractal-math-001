#include "orbit.hpp"

namespace sd {

namespace {
const Real& shortcut_T() {  // e^{-T} is below one unit of the last place of a number of size one
  static const Real v = Real(BITS + 8) * LN2();
  return v;
}
}  // namespace

Cx log1p_exp(const Cx& d) {
  if (d.re > shortcut_T()) return Cx(d.re, wrap(d.im));  // Log(1 + X) = Log X, to working precision
  if (d.re < -shortcut_T()) return exp(d);               // Log(1 + X) = X, to working precision
  return Log(Cx(1, 0) + exp(d));
}

// X / (1 + X) for X = e^d, safe at both ends
Cx x_over_1px(const Cx& d) {
  if (d.re > shortcut_T()) return Cx(1, 0);
  if (d.re < -shortcut_T()) return exp(d);
  const Cx X = exp(d);
  return X / (Cx(1, 0) + X);
}

// ---------------------------------------------------------------- the lift
Cx lift_X(const Cx& w, const Cx& gamma, const Cx& p) { return exp(gamma - p * w); }
Cx lift_F(const Cx& w, const Cx& gamma, const Cx& p) {
  const Cx pw = p * w;
  return pw + log1p_exp(gamma - pw);
}
std::vector<Cx> lift_orbit(const Cx& gamma, const Cx& p, int n) {
  std::vector<Cx> w;
  w.reserve(static_cast<std::size_t>(n));
  w.push_back(gamma);
  for (int j = 1; j < n; ++j) w.push_back(lift_F(w.back(), gamma, p));
  return w;
}
std::vector<Cx> lift_W(const std::vector<Cx>& w, const Cx& gamma, const Cx& p) {
  std::vector<Cx> W;
  W.reserve(w.size());
  W.push_back(Cx(1, 0));
  for (std::size_t j = 0; j + 1 < w.size(); ++j) {
    const Cx u = x_over_1px(gamma - p * w[j]);       // X_n / (1 + X_n)
    W.push_back(p * W.back() * (Cx(1, 0) - u) + u);  // (p W_n + X_n) / (1 + X_n)
  }
  return W;
}

// ---------------------------------------------------------------- principal and c-anchored
std::vector<Cx> principal_orbit_z(const Cx& c, const Cx& p, int n) {
  std::vector<Cx> z;
  z.reserve(static_cast<std::size_t>(n));
  z.push_back(c);
  for (int j = 1; j < n; ++j) z.push_back(Pow(z.back(), p) + c);
  return z;
}
std::vector<Cx> principal_orbit_w(const Cx& gamma, const Cx& p, int n) {
  std::vector<Cx> w;
  w.reserve(static_cast<std::size_t>(n));
  w.push_back(Cx(gamma.re, wrap(gamma.im)));  // Log c
  for (int j = 1; j < n; ++j) {
    const Cx pw = p * w.back();
    const Cx u = pw + log1p_exp(gamma - pw);  // a logarithm of e^{p w} + c
    w.push_back(Cx(u.re, wrap(u.im)));        // the principal one
  }
  return w;
}
std::vector<Cx> c_anchored_orbit(const Cx& gamma, const Cx& p, int n) {
  std::vector<Cx> w;
  w.reserve(static_cast<std::size_t>(n));
  w.push_back(gamma);
  for (int j = 1; j < n; ++j) w.push_back(gamma + log1p_exp(p * w.back() - gamma));
  return w;
}

// ---------------------------------------------------------------- exponents
Exponent Exponent::ratio(long long a_, long long b_) {
  Exponent e;
  e.rational = true;
  e.a = a_;
  e.b = b_;
  e.p = Real(a_) / Real(b_);
  return e;
}
namespace {
Exponent from_fixed(const Int& P, unsigned F) {
  Exponent e;
  e.P = P;
  e.F = F;
  e.p = ldexp(Real(P), -static_cast<int>(F));
  return e;
}
}  // namespace
Exponent Exponent::golden(unsigned F) {
  const Int one = Int(1) << F;
  return from_fixed((one + bmp::sqrt(Int(5) << (2 * F))) >> 1, F);
}
Exponent Exponent::sqrt_of(unsigned n, unsigned F) { return from_fixed(bmp::sqrt(Int(n) << (2 * F)), F); }
Exponent Exponent::plastic(unsigned F) {
  // the largest P with P^3 <= P 2^{2F} + 2^{3F}
  Int lo = Int(1) << F, hi = Int(1) << (F + 1);
  const Int s2 = Int(1) << (2 * F), s3 = Int(1) << (3 * F);
  while (hi - lo > 1) {
    const Int mid = (lo + hi) >> 1;
    if (mid * mid * mid <= mid * s2 + s3) lo = mid;
    else hi = mid;
  }
  return from_fixed(lo, F);
}
void Exponent::split(const Int& absk, Int& q, Real& f) const {
  if (rational) {
    const Int prod = absk * a;
    q = prod / b;
    f = Real(Int(prod - q * b)) / Real(b);
  } else {
    const Int prod = absk * P;
    q = prod >> F;
    f = ldexp(Real(Int(prod - (q << F))), -static_cast<int>(F));
  }
}

// ---------------------------------------------------------------- Algorithm 1
Alg1::Alg1(const Cx& gamma, const Exponent& e, Rule rule) : e_(e), rule_(rule) {
  const Real turns = gamma.im / TWO_PI();
  const Real k0r = round_hd(turns);  // line 1
  re_gamma_ = gamma.re;
  k0_ = to_int(k0r);
  t0_ = turns - k0r;
  rho = re_gamma_;  // line 2
  k = rule_ == Rule::Principal ? Int(0) : k0_;
  t = t0_;
}
Alg1::Alg1(const Real& re_gamma, const Int& k0, const Real& t0, const Exponent& e, Rule rule)
    : e_(e), rule_(rule), re_gamma_(re_gamma), t0_(t0), k0_(k0) {
  rho = re_gamma_;
  k = rule_ == Rule::Principal ? Int(0) : k0_;
  t = t0_;
}
Real Alg1::mu() const { return Real(n) - log(rho / RHO_ESC) / log(e_.p); }
void Alg1::step() { step_twisted(Real(0)); }
void Alg1::step_twisted(const Real& twist) {
  const int sigma = k > 0 ? 1 : (k < 0 ? -1 : 0);  // line 5
  Int q;
  Real f;
  e_.split(k < 0 ? Int(-k) : k, q, f);
  symbol = sigma * f;
  const Real theta = symbol + e_.p * t;  // line 6: the angle of z^p in turns, less the integer sigma q
  Real x = t0_ - theta - twist;          // line 7
  x -= round_hd(x);
  d = Cx(re_gamma_ - e_.p * rho, TWO_PI() * x);
  ell = log1p_exp(d);                    // line 8
  rho = e_.p * rho + ell.re;             // line 9
  const Real s = theta + ell.im / TWO_PI();
  const Real mr = round_hd(s);
  t = s - mr;
  m = to_int(mr);
  k = sigma * q + m;                     // line 10
  if (rule_ == Rule::Principal) k = 0;   // line 11
  if (rule_ == Rule::CAnchored) k = k0_ - to_int(round_hd(t - t0_));
  ++n;
}
Real Alg1::turns() const { return Real(k) + t; }
Cx Alg1::w() const { return Cx(rho, TWO_PI() * turns()); }
bool Alg1::outside_band() const {
  const Int ak = k < 0 ? Int(-k) : k;
  if (ak > (Int(1) << 40)) return true;
  return bmp::abs(turns()) > 1 / (2 * (e_.p - 1));
}

Outcome run(Alg1& orbit, int N) {
  Outcome o;
  while (orbit.n <= N) {
    if (!o.left_band && orbit.outside_band()) o.left_band = orbit.n;
    if (orbit.escaped()) {
      o.level = orbit.n;
      o.mu = orbit.mu();
      return o;
    }
    orbit.step();
  }
  return o;
}

}  // namespace sd

namespace sd {

std::vector<Cx> branched_orbit(const Cx& gamma, const Cx& p, const std::vector<int>& sheets) {
  std::vector<Cx> w;
  w.push_back(gamma);
  for (int j : sheets) {
    const Cx pw = p * w.back();
    const Cx u = pw + log1p_exp(gamma - pw);  // a logarithm of e^{p w} + c
    w.push_back(Cx(u.re, wrap(u.im) + TWO_PI() * j));
  }
  return w;
}

Real cstar(const Real& p) { return (p - 1) / pow(p, p / (p - 1)); }
Real rout(const Real& p) { return pow(Real(2), 1 / (p - 1)); }
Real band_angle(const Real& p) { return PI() / (p - 1); }

std::vector<NamedExponent> paper_exponents() {
  return {{"5/2", Real(5) / 2}, {"phi", PHI()},          {"7/3", Real(7) / 3},
          {"3/2", Real(3) / 2}, {"plastic", PLASTIC()}, {"sqrt3", sqrt(Real(3))}};
}

}  // namespace sd

namespace sd {

RefOrbit reference_orbit(const Cx& gamma_ref, const Exponent& e, Rule rule, int levels) {
  RefOrbit r;
  const std::size_t n = static_cast<std::size_t>(levels) + 2;
  r.rho.assign(n, Real(0));
  r.t.assign(n, Real(0));
  r.ell_im.assign(n, Real(0));
  r.k.assign(n, Int(0));
  Alg1 o(gamma_ref, e, rule);
  for (int level = 1; level <= levels + 1; ++level) {
    r.rho[static_cast<std::size_t>(level)] = o.rho;
    r.t[static_cast<std::size_t>(level)] = o.t;
    r.k[static_cast<std::size_t>(level)] = o.k;
    const Int k_before = o.k;
    const Real t_before = o.t;
    o.step();
    // L_n^ref = w_{n+1}^ref - p w_n^ref; its imaginary part in turns is (k' + t') - p (k + t). For the
    // lift it is Im ell / 2 pi; for another rule the difference of the sheets is added.
    Int q;
    Real f;
    e.split(k_before < 0 ? Int(-k_before) : k_before, q, f);
    const int sigma = k_before > 0 ? 1 : (k_before < 0 ? -1 : 0);
    const Real turns = Real(Int(o.k - sigma * q)) + o.t - sigma * f - e.p * t_before;
    r.ell_im[static_cast<std::size_t>(level)] = TWO_PI() * turns;
  }
  return r;
}

void step_form(Alg1& o, const RefOrbit& ref, Form form) {
  const std::size_t n = static_cast<std::size_t>(o.n);
  o.step();  // the lift's step: o.ell = Log(1 + X_n), principal
  if (form == Form::Log) {
    o.k += to_int(-round_hd((o.ell.im - ref.ell_im[n]) / TWO_PI()));
  } else {
    o.k = ref.k[n + 1] - to_int(round_hd(o.t - ref.t[n + 1]));
  }
}

Outcome run_form(Alg1& o, const RefOrbit& ref, Form form, int N) {
  Outcome out;
  while (o.n <= N) {
    if (o.escaped()) {
      out.level = o.n;
      out.mu = o.mu();
      return out;
    }
    step_form(o, ref, form);
  }
  return out;
}

}  // namespace sd

namespace sd {

namespace {
Int floor_mod(const Int& x, const Int& m) {  // in [0, m)
  Int r = x % m;
  if (r < 0) r += m;
  return r;
}
}  // namespace

Real sheet_twist(const Exponent& e, const Int& k, int n) {
  if (e.rational) {
    Int an = 1, bn = 1;
    for (int j = 0; j < n; ++j) {
      an *= e.a;
      bn *= e.b;
    }
    return Real(floor_mod(an * k, bn)) / Real(bn);
  }
  // fixed point with F fractional bits: x_j = floor(p^j |k| 2^F) up to a few units of the last place
  Int x = (k < 0 ? Int(-k) : k) << e.F;
  for (int j = 0; j < n; ++j) x = (x * e.P) >> e.F;
  const Int one = Int(1) << e.F;
  const Real f = ldexp(Real(floor_mod(x, one)), -static_cast<int>(e.F));
  if (k >= 0 || f == 0) return f;
  return 1 - f;  // fract(-y) = 1 - fract(y)
}

Real shift_twist(const Exponent& e, long long u, long long v, int n) {
  Int an = 1, bn = 1;
  for (int j = 0; j < n; ++j) {
    an *= e.a;
    bn *= e.b;
  }
  const Int den = bn * v;
  return Real(floor_mod((an - bn) * u, den)) / Real(den);
}

}  // namespace sd
