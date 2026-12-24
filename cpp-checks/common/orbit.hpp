// The iterations of the paper, written from its definitions.
//
//   lift          Definition 3.1:   w_{n+1} = p w_n + Log(1 + c e^{-p w_n}),          w_1 = gamma
//   principal     Section 2.2:      w_{n+1} = Log(e^{p w_n} + c),                     w_1 = Log c
//   c-anchored    equation (6.4):   w_{n+1} = gamma + Log(1 + e^{p w_n - gamma}),     w_1 = gamma
//   Alg1          Algorithm 1:      the same three rules on the state (rho, k, t) with an exact integer k
#pragma once

#include "mp.hpp"

#include <vector>

namespace sd {

constexpr int RHO_ESC = 46;  // an orbit has escaped at level n when rho_n > 46 (Section 2.3)

// Log(1 + e^d), principal, without exponentiating a large number. Beyond |Re d| > (BITS + 8) ln 2 the
// two shortcuts of Section 3.1 are exact to working precision.
Cx log1p_exp(const Cx& d);
Cx x_over_1px(const Cx& d);  // X / (1 + X) for X = e^d, safe at both ends

// ---------------------------------------------------------------- the lift (real or complex p)
Cx lift_X(const Cx& w, const Cx& gamma, const Cx& p);  // X(w) = c e^{-p w}
Cx lift_F(const Cx& w, const Cx& gamma, const Cx& p);  // F_c(w)
std::vector<Cx> lift_orbit(const Cx& gamma, const Cx& p, int n);  // w_1 .. w_n
// W_n = dw_n/dgamma of the lift, equation (3.6), for a given orbit w_1 .. w_n
std::vector<Cx> lift_W(const std::vector<Cx>& w, const Cx& gamma, const Cx& p);

// ---------------------------------------------------------------- the other two pointwise rules
std::vector<Cx> principal_orbit_z(const Cx& c, const Cx& p, int n);      // z_1 = c, z_{n+1} = Pow(z_n, p) + c
std::vector<Cx> principal_orbit_w(const Cx& gamma, const Cx& p, int n);  // the same on the cover, safe for huge |z|
std::vector<Cx> c_anchored_orbit(const Cx& gamma, const Cx& p, int n);

// ---------------------------------------------------------------- a real exponent with exact index arithmetic
// p |k| = q + f with an integer q and 0 <= f < 1. For p = a/b this is the integer division of
// equation (6.3); for an irrational p it is a fixed-point product with p held to F fractional bits.
struct Exponent {
  Real p;
  bool rational = false;
  long long a = 0, b = 1;
  Int P;           // irrational: floor(p 2^F)
  unsigned F = 0;

  static Exponent ratio(long long a, long long b);
  static Exponent golden(unsigned frac_bits);              // (1 + sqrt 5)/2, by an integer square root
  static Exponent sqrt_of(unsigned n, unsigned frac_bits);  // sqrt n
  static Exponent plastic(unsigned frac_bits);              // root of x^3 = x + 1, by integer bisection
  void split(const Int& absk, Int& q, Real& f) const;
};

enum class Rule { Lift, Principal, CAnchored };

// Algorithm 1 of the paper, one orbit, line by line. The state after construction is w_1.
class Alg1 {
 public:
  Alg1(const Cx& gamma, const Exponent& e, Rule rule);
  // gamma = re + 2 pi i (k0 + t0), for sheets too far up to be held in the imaginary part of a Real
  Alg1(const Real& re_gamma, const Int& k0, const Real& t0, const Exponent& e, Rule rule);

  int n = 1;      // the level of the current state
  Real rho;       // w_n = rho + 2 pi i (k + t)
  Int k;
  Real t;

  // of the last step taken, from level n-1 to level n
  Real symbol;    // sigma r / b: the fractional part of p |k_{n-1}| with the sign of k_{n-1}
  Cx d;           // log X_{n-1}, imaginary part wrapped
  Cx ell;         // Log(1 + X_{n-1})
  Int m;          // the integer m of line 9

  bool escaped() const { return rho > RHO_ESC; }
  Real mu() const;                 // the smooth count (2.4) at the current level
  void step();                     // lines 5 to 11
  void step_twisted(const Real& twist_turns);  // the same with X multiplied by e^{-2 pi i twist} (Theorem 8.1)
  Real turns() const;              // k + t, rounded to a Real
  Cx w() const;                    // rho + 2 pi i (k + t), rounded to a Real
  bool outside_band() const;       // |Theta_n| > pi / (p - 1), decided exactly

  const Exponent& exponent() const { return e_; }
  const Real& t0() const { return t0_; }  // gamma = Re gamma + 2 pi i (k0 + t0)
  const Int& k0() const { return k0_; }

 private:
  Exponent e_;
  Rule rule_;
  Real re_gamma_, t0_;
  Int k0_;
};

// What a picture needs from one orbit: the loop of Algorithm 1 (escape is tested at the levels 1 .. N).
struct Outcome {
  int level = 0;       // the level of escape, 0 if the orbit has not escaped
  Real mu;             // the smooth count, if escaped
  int left_band = 0;   // the first level at which |Theta| > pi/(p-1), 0 if never
  bool escaped() const { return level > 0; }
  bool winding() const { return level == 0 && left_band > 0; }
  bool trapped() const { return level == 0 && left_band == 0; }
};
Outcome run(Alg1& orbit, int N);

}  // namespace sd

namespace sd {

// ---------------------------------------------------------------- small tools shared by the checks
// Any branched orbit (Definition 2.1): w_1 = gamma, and w_{n+1} is the principal logarithm of
// e^{p w_n} + c moved up by sheets[n-1] sheets. Every branched orbit arises in this way.
std::vector<Cx> branched_orbit(const Cx& gamma, const Cx& p, const std::vector<int>& sheets);

Real cstar(const Real& p);       // (p - 1) / p^{p/(p-1)}, equation (3.2)
Real rout(const Real& p);        // R_p = 2^{1/(p-1)}
Real band_angle(const Real& p);  // theta_p = pi / (p - 1)

struct NamedExponent {
  const char* name;
  Real p;
};
// the real exponents the paper works with: 5/2, golden, 7/3, 3/2, plastic, sqrt 3
std::vector<NamedExponent> paper_exponents();

}  // namespace sd

namespace sd {

// ---------------------------------------------------------------- reference forms (Section 7.3)
// A reference orbit on the state (rho, k, t), and the two forms of perturbation from it:
//   z-form     w_n is the logarithm of z_n nearest w_n^ref:            Im(w_n - w_n^ref) in (-pi, pi]
//   log-form   L_n is the logarithm of 1 + X_n nearest L_n^ref:        Im(L_n - L_n^ref) in (-pi, pi]
struct RefOrbit {
  std::vector<Real> rho, t, ell_im;  // rho[n], t[n]: w_n^ref;  ell_im[n] = Im L_n^ref  (index 0 unused)
  std::vector<Int> k;
};
enum class Form { Z, Log };
RefOrbit reference_orbit(const Cx& gamma_ref, const Exponent& e, Rule rule, int levels);
// one level of the orbit o (constructed with Rule::Lift at its own gamma) under a form
void step_form(Alg1& o, const RefOrbit& ref, Form form);
Outcome run_form(Alg1& o, const RefOrbit& ref, Form form, int N);

}  // namespace sd

namespace sd {

// ---------------------------------------------------------------- twists of a sheet (Theorem 8.1)
// tau_n = fract(p^n k) for a whole sheet k, exactly: integer arithmetic for p = a/b, fixed point otherwise
// (the exponent must carry enough fractional bits: about 300 + n log2 p + log2 |k|).
Real sheet_twist(const Exponent& e, const Int& k, int n);
// tau_n = fract((p^n - 1) u/v) for a shift by u/v sheets, rational p only
Real shift_twist(const Exponent& e, long long u, long long v, int n);

}  // namespace sd
