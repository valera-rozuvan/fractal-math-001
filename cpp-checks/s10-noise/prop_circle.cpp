// Section 10.2: the circle map (10.2) from the rotation to the hash. Proposition 10.3, Observations 10.4, 10.5.
//
// Looked up in the notebook: the orbit of Observation 10.4 starts at x_0 = 0.123 and its first 2000 points are
// dropped; the hash end is the mean over 40 random (Omega, x_0); the centres of Observation 10.5 are the
// period-3 window near Omega = 0.46, from the critical point x = 1/6.
#include "orbit.hpp"
#include "report.hpp"

#include <algorithm>

using namespace sd;

namespace {
Real star_discrepancy(std::vector<Real> x) {
  std::sort(x.begin(), x.end());
  const Real n(static_cast<double>(x.size()));
  Real d = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    d = rmax(d, Real(static_cast<double>(i + 1)) / n - x[i]);
    d = rmax(d, x[i] - Real(static_cast<double>(i)) / n);
  }
  return d;
}
// 3000 points of the orbit of x -> x + Omega - (K / 2 pi) sin(2 pi x) modulo 1, after 2000 steps
Real orbit_discrepancy(const Real& K, const Real& omega, const Real& x0) {
  Real x = fract(x0);
  std::vector<Real> pts;
  for (int i = 0; i < 5000; ++i) {
    if (i >= 2000) pts.push_back(x);
    x = fract(x + omega - K / TWO_PI() * sin(TWO_PI() * x));
  }
  return star_discrepancy(pts);
}
Cx circle_map(const Cx& z, const Cx& omega, const Real& K) { return z + omega - (K / TWO_PI()) * sin(TWO_PI() * z); }
}  // namespace

int main() {
  Report r("eq:circle", "Section 10.2: the circle map, Proposition 10.3, Observations 10.4 and 10.5");
  Rng rng(102);
  const Real Kh("43758.5453"), omega = 1 / PHI();

  // the hash is the displacement of one step at K = 2 pi K_h from x_n = n / 2 pi; the map commutes with x -> x + 1
  Real worst_hash = 0, worst_commute = 0, worst_rot = 0;
  for (int n = 1; n <= 2000; ++n) {
    const Real x = Real(n) / TWO_PI();
    const Real step = circle_map(Cx(x, 0), Cx(omega, 0), TWO_PI() * Kh).re - x;
    worst_hash = rmax(worst_hash, dist_int(omega - step - fract(Kh * sin(Real(n)))));
    const Cx z(rng.uniform(-3, 3), rng.uniform(-1, 1)), om(rng.uniform(-1, 1), rng.uniform(-1, 1));
    worst_commute = rmax(worst_commute, abs(circle_map(z + Cx(1, 0), om, Real(2)) - circle_map(z, om, Real(2)) - Cx(1, 0)));
    // K = 0: the orbit fract(n Omega) with Omega = 1/phi is the sequence R_1, moved by 1/2
    worst_rot = rmax(worst_rot, dist_int(fract(Real(n) * omega) + Real(0.5) - fract(Real(0.5) + Real(n) / PHI())));
  }
  r.identity("from x_n = n / 2 pi the step at K = 2 pi K_h is Omega - K_h sin n: Omega minus the step is the hash, n <= 2000", worst_hash, 60);
  r.identity("the map commutes with z -> z + 1", worst_commute, 40);
  r.identity("K = 0, Omega = 1/phi: the orbit fract(n Omega) is R_1 up to the shift 1/2", worst_rot, 40);

  // ---- Proposition 10.3: a fixed point with the multiplier mu exists iff Omega = +- sqrt(K^2 - (1 - mu)^2) / 2 pi
  r.label("prop:circle-fixed");
  Real worst_fixed = 0, worst_mult = 0;
  for (int i = 0; i < 300; ++i) {
    const Real K = rng.uniform(Real("0.2"), 3);
    const Cx mu = rng.uniform(0, Real("1.5")) * cis(rng.uniform(0, TWO_PI()));
    const Cx om = sqrt(Cx(K * K, 0) - (Cx(1, 0) - mu) * (Cx(1, 0) - mu)) / TWO_PI() * (i % 2 ? Real(1) : Real(-1));
    // the point with cos 2 pi z = (1 - mu) / K and sin 2 pi z = 2 pi Omega / K:  e^{2 pi i z} = cos + i sin
    const Cx z = Log((Cx(1, 0) - mu) / K + I() * (TWO_PI() * om / K)) / (I() * TWO_PI());
    worst_fixed = rmax(worst_fixed, abs(circle_map(z, om, K) - z));
    worst_mult = rmax(worst_mult, abs(Cx(1, 0) - K * cos(TWO_PI() * z) - mu));  // F'(z) = 1 - K cos 2 pi z
  }
  r.identity("Omega = +- sqrt(K^2 - (1 - mu)^2) / 2 pi: the map has a fixed point, 300 random (K, mu)", worst_fixed, 40);
  r.identity("... whose multiplier 1 - K cos 2 pi z is mu", worst_mult, 40);
  bool tongue = true;
  for (int i = 0; i < 300; ++i) {  // the real map: a fixed point exactly for |Omega| <= K / 2 pi
    const Real K = rng.uniform(Real("0.2"), 3), om = rng.uniform(-1, 1);
    const bool predicted = bmp::abs(om) <= K / TWO_PI();
    bool found = false;
    Real prev = om - K / TWO_PI() * sin(Real(0));
    for (int s = 1; s <= 400; ++s) {  // a sign change of F(x) - x over one period
      const Real cur = om - K / TWO_PI() * sin(TWO_PI() * s / 400);
      if ((prev > 0) != (cur > 0)) found = true;
      prev = cur;
    }
    if (bmp::abs(bmp::abs(om) - K / TWO_PI()) > Real("0.001")) tongue = tongue && (found == predicted);
  }
  r.truth("the real map has a fixed point exactly for |Omega| <= K / 2 pi (the tongue of rotation number 0)", tongue);
  // over complex Omega: an attracting fixed point is where the proposition puts it (it attracts a critical point)
  {
    int agree = 0, tested = 0;
    for (const Real& K : {Real("0.5"), Real(1), Real(2)})
      for (int i = 0; i < 120; ++i) {
        const Cx om(rng.uniform(Real("-0.5"), Real("0.5")), rng.uniform(Real("-0.4"), Real("0.4")));
        // multipliers of the two fixed points: mu = 1 -+ sqrt(K^2 - (2 pi Omega)^2)
        const Cx root = sqrt(Cx(K * K, 0) - (TWO_PI() * om) * (TWO_PI() * om));
        const Real m = rmin(abs(Cx(1, 0) - root), abs(Cx(1, 0) + root));
        if (m > Real("0.98") && m < Real("1.02")) continue;  // the paper excludes 2 % around |mu| = 1
        bool converges = false;
        for (int crit = -1; crit <= 1; crit += 2) {
          // critical points: cos 2 pi z = 1 / K
          Cx z = Log(Cx(1 / K, 0) + I() * sqrt(Cx(1 - 1 / (K * K), 0))) / (I() * TWO_PI()) * Real(crit);
          bool alive = true;
          for (int n = 0; n < 1500 && alive; ++n) {
            z = circle_map(z, om, K);
            alive = bmp::abs(z.im) < 8;
          }
          if (alive && abs(circle_map(z, om, K) - z) < Real("1e-9")) converges = true;
        }
        ++tested;
        if (converges == (m < 1)) ++agree;
      }
    r.label("obs:circle-complex");
    r.truth_band("K = 0.5, 1, 2: a critical orbit settles on a fixed point exactly where the proposition has |mu| < 1", agree == tested,
                 std::to_string(agree) + " of " + std::to_string(tested), "outside 2 % of |mu| = 1", "random complex Omega instead of a picture");
  }

  // ---- Observation 10.4: the star discrepancy of 3000 points of the orbit at Omega = 1/phi
  r.label("obs:circle-real");
  r.digits("K = 0 (the rotation)", "0.00071", orbit_discrepancy(Real(0), omega, Real("0.123")));
  r.digits("K = 0.1", "0.0117", orbit_discrepancy(Real("0.1"), omega, Real("0.123")));
  r.digits("the first-order law (1 + |cos pi Omega|) / (4 pi sin pi Omega), per unit of K", "0.116", (1 + bmp::abs(cos(PI() * omega))) / (4 * PI() * sin(PI() * omega)));
  {
    Real hash_end = 0, random = 0;
    for (int i = 0; i < 40; ++i) hash_end += orbit_discrepancy(TWO_PI() * Kh, rng.uniform(), rng.uniform()) / 40;
    for (int i = 0; i < 100; ++i) {
      std::vector<Real> pts;
      for (int k = 0; k < 3000; ++k) pts.push_back(rng.uniform());
      random += star_discrepancy(pts) / 100;
    }
    r.band("K = 2 pi K_h, the hash end: mean over 40 random (Omega, x_0) (paper: 0.0150)", "0.0150", hash_end, Real("0.0135"), Real("0.0170"), "my random numbers");
    r.band("3000 random points, mean of 100 draws (paper: 0.0153)", "0.0153", random, Real("0.0140"), Real("0.0166"), "my random numbers");
  }

  // ---- Observation 10.5: K = 2, the period-3 window of the real axis; centres of period 3, 6, 12, 24
  r.label("obs:circle-complex");
  {
    const Real K(2), xc = Real(1) / 6;  // the critical point: cos 2 pi x = 1/2
    auto centre = [&](int q, const char* guess) {
      Real om(guess);
      // the turns of the orbit at the guess: the centre has F^q(x_c) = x_c + m with this m
      Real x = xc;
      for (int n = 0; n < q; ++n) x = x + om - K / TWO_PI() * sin(TWO_PI() * x);
      const Real m = round_hd(x - xc);
      for (int it = 0; it < 80; ++it) {
        Real y = xc, dy = 0;
        for (int n = 0; n < q; ++n) {
          dy = (1 - K * cos(TWO_PI() * y)) * dy + 1;
          y = y + om - K / TWO_PI() * sin(TWO_PI() * y);
        }
        const Real step = -(y - xc - m) / dy;
        om += step;
        if (bmp::abs(step) < pow2(-(BITS - 30))) break;
      }
      return om;
    };
    const Real c3 = centre(3, "0.4637"), c6 = centre(6, "0.4614"), c12 = centre(12, "0.46048"), c24 = centre(24, "0.46026");
    r.note("centres of period 3, 6, 12, 24 at Omega =", str(c3, 10) + ", " + str(c6, 10) + ", " + str(c12, 10) + ", " + str(c24, 10));
    r.digits("ratio of the gaps (c3 - c6) / (c6 - c12)", "3.150", (c3 - c6) / (c6 - c12));
    r.digits("ratio of the gaps (c6 - c12) / (c12 - c24)", "4.368", (c6 - c12) / (c12 - c24));
    // the Mandelbrot set: centres of period 1, 2, 4, 8 on the real axis, by Newton iteration
    auto mandel = [&](int q, const char* guess) {
      Real c(guess);
      for (int it = 0; it < 80; ++it) {
        Real z = 0, dz = 0;
        for (int n = 0; n < q; ++n) {
          dz = 2 * z * dz + 1;
          z = z * z + c;
        }
        const Real step = -z / dz;
        c += step;
        if (bmp::abs(step) < pow2(-(BITS - 30))) break;
      }
      return c;
    };
    const Real m1 = 0, m2 = mandel(2, "-1"), m4 = mandel(4, "-1.31"), m8 = mandel(8, "-1.38");
    r.note("Mandelbrot centres of period 4 and 8", str(m4, 14) + ", " + str(m8, 14));
    r.digits("the corresponding ratio of the Mandelbrot set, (c1 - c2) / (c2 - c4)", "3.219", (m1 - m2) / (m2 - m4));
    r.digits("... and (c2 - c4) / (c4 - c8)", "4.388", (m2 - m4) / (m4 - m8));
    r.note("the paper's 4.388 is 0.3107 / 0.0708, the quotient of the gaps rounded to four decimals", str(Real("0.3107") / Real("0.0708"), 5));
  }
  return r.done();
}
