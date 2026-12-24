// Proposition 10.1 (the sine hash is not a hash), Table 5 (echoes), Observation 10.2 (i)-(iii), (v).
//
// Looked up in the notebook: the echo table uses the integers 1 .. 2,000,000; the single-precision share is
// taken on 2,000,000 random arguments in [-1000, 1000].
#include "bessel.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <cmath>

using namespace sd;

int main() {
  Report r("prop:sinhash", "Proposition 10.1, Table 5, Observation 10.2: the sine hash");
  const Real K("43758.5453");
  Rng rng(101);

  // (10.1): fract(K sin x) is the argument of Phi(z) = exp(2 pi i K sin z) on the real axis, in turns
  Real worst = 0;
  for (int i = 0; i < 2000; ++i) {
    const Real x = rng.uniform(-1000, 1000);
    const Real h = fract(K * sin(x));
    const Real arg = fract(Arg(exp(Cx(0, TWO_PI() * K * sin(x)))) / TWO_PI());
    worst = rmax(worst, dist_int(h - arg));
  }
  r.label("obs:sinhash (i)");
  r.below("fract(K sin x) against the argument of Phi, 2000 random arguments, in turns (paper: 8.5e-12)", worst, pow2(-(BITS - 60)), "8.5e-12");
  r.label("sec:noise");
  // the cuts are where Re(K sin z) is an integer: on the real axis, 2 (2 floor(K) + 1) points per period
  r.note("integers met by K sin x over one period (paper: about 4K, 175,000)", with_commas(2 * (2 * 43758 + 1)), "~ 175,000");
  r.digits("710 - 226 pi", "6.0e-5", 710 - 226 * PI());
  r.digits("K_h times that, in turns", "2.6", K * (710 - 226 * PI()));
  r.identity("the largest value of |sin(n + 710) - sin n| is 2 |sin 355|, which is 710 - 226 pi to third order", 2 * bmp::abs(sin(Real(355))) - 2 * sin((710 - 226 * PI()) / 2), 16);
  r.note("sine waves in the expansion (c): 2 floor(2 pi K) + 1 (paper: some 550,000)", with_commas(2 * static_cast<long long>(dbl(floor(TWO_PI() * K))) + 1), "~ 550,000");
  r.count("bits of K sin x before the binary point: ceil(log2 K)", 16, static_cast<long long>(dbl(ceil(log(K) / LN2()))));
  const Real share32 = 1 - 2 * asin(pow2(15) / K) / PI();  // |sin x| >= 2^15 / K
  r.digits("share of the inputs with |sin x| >= 2^15 / K, in percent", "46", share32 * 100);

  // (a) the mean of e^{2 pi i j h(x)} over equidistributed x is J_0(2 pi j K): quadrature against Hankel's expansion
  r.label("prop:sinhash");
  Real worst_a = 0;
  for (int j = 1; j <= 3; ++j) worst_a = rmax(worst_a, bmp::abs(bessel_j0_quadrature(TWO_PI() * j * K) - bessel_j0_hankel(TWO_PI() * j * K)));
  r.identity("(a) mean of e^{2 pi i j h(x)} over a period (exact quadrature) = J_0(2 pi j K), j = 1, 2, 3", worst_a, 24);
  r.note("J_0(2 pi K), 40 digits", str(bessel_j0(TWO_PI() * K), 40));

  // (c) Jacobi-Anger on the integers, term by term, and the route it gives to exact means over 1 .. N
  {
    const Real a = TWO_PI() * K;
    const std::vector<Real> J = bessel_j_recurrence(a, static_cast<int>(dbl(a)) + 3000);
    Real worst_c = 0, tail = 0;
    for (int n = 1; n <= 12; ++n) {
      Cx sum(J[0], 0);
      const Cx e = cis(Real(n));
      Cx u(1, 0);
      for (std::size_t m = 1; m < J.size(); ++m) {
        u = u * e;
        sum += J[m] * (u + (m % 2 ? Real(-1) : Real(1)) * conj(u));  // J_{-m} = (-1)^m J_m
      }
      worst_c = rmax(worst_c, abs(sum - cis(a * sin(Real(n)))));
    }
    for (std::size_t m = static_cast<std::size_t>(dbl(a)) + 400; m < J.size(); ++m) tail += 2 * J[m] * J[m];
    r.identity("(c) e^{2 pi i h(n)} = sum_m J_m(2 pi K) e^{i m n}, n = 1..12, about 556,000 terms", worst_c, 40);
    r.below("(c) the weights J_m^2 beyond |m| = 2 pi K + 400 add up to (negligible)", tail, Real("1e-12"));
    r.label("obs:sinhash (iv)");
    r.count("lines |m| <= floor(2 pi K) + 400 (the paper's predicted lines)", 550687, 2 * (static_cast<long long>(dbl(floor(a))) + 400) + 1);
    // the same expansion gives the mean over n = 1 .. N exactly; checked against a plain sum for N = 3000
    Cx direct(0, 0);
    for (int n = 1; n <= 3000; ++n) direct += cis(a * sin(Real(n) + Real("0.3")));
    r.label("prop:sinhash");
    r.identity("the mean over n = 1..3000 by the expansion against the plain sum", abs(mean_exp_sine_on_integers(a, Real("0.3"), 3000) - direct / 3000), 40);
  }

  // Observation 10.2 (ii): on the integers up to 10^9 the characteristic function equals J_0(2 pi j K), j = 1..8
  r.label("obs:sinhash (ii)");
  {
    std::vector<Real> dev(8);
    par_for(8, [&](std::size_t j) {
      const Real a = TWO_PI() * Real(static_cast<int>(j) + 1) * K;
      dev[j] = abs(mean_exp_sine_on_integers(a, Real(0), 1000000000LL) - Cx(bessel_j0(a), 0));
    });
    Real worst_dev = 0;
    for (const Real& d : dev) worst_dev = rmax(worst_dev, d);
    r.band("largest |mean over n <= 10^9 of e^{2 pi i j h(n)} - J_0(2 pi j K)|, j = 1..8 (paper: 1.5e-6)", "1.5e-6", worst_dev, Real("1.45e-6"), Real("1.6e-6"), "computed exactly by the expansion; the paper summed 10^9 terms in double precision");
  }
  // the spikes of the histogram: the exact share of a period with h in the bin of width 1e-4 below fract(K)
  {
    const Real f = fract(K), width("1e-4");
    const int top = 43759;
    std::vector<Real> part(2 * static_cast<std::size_t>(top) + 1);
    par_for(part.size(), [&](std::size_t i) {
      const Real m = Real(static_cast<int>(i)) - top;
      const Real lo = rmax(rmin((m + f - width) / K, Real(1)), Real(-1)), hi = rmax(rmin((m + f) / K, Real(1)), Real(-1));
      part[i] = (asin(hi) - asin(lo)) / PI();  // each value of sin x in (-1, 1) is taken twice per period
    });
    Real prob = 0;
    for (const Real& v : part) prob += v;
    r.band("excess of values in the bin of width 1e-4 below fract(K), in percent (paper: 21.5 measured on 10^9 integers)", "21.5",
           (prob / width - 1) * 100, Real("21.3"), Real("21.8"), "exact value for an equidistributed argument, not a count on the integers");
  }

  // (b) and Table 5: echoes. Predicted: J_0(4 pi K |sin(l/2)|) and J_0(4 pi K |cos(l/2)|).
  // Measured: the mean over n = 1 .. 2,000,000, here computed exactly by the expansion.
  r.label("tab:echoes");
  struct Row { long long lag; const char* m_diff; const char* p_diff; const char* m_sum; const char* p_sum; };
  const std::vector<Row> rows = {{1, "0.0005", "0.0005", "-0.0007", "-0.0007"},        {2, "0.0013", "0.0011", "-0.0014", "-0.0014"},
                                 {22, "0.0008", "0.0008", "0.0050", "0.0051"},         {355, "0.0010", "0.0011", "0.0992", "0.0992"},
                                 {710, "-0.1954", "-0.1954", "0.0010", "0.0011"},      {104348, "0.0010", "0.0011", "-0.2696", "-0.2696"},
                                 {208696, "0.1661", "0.1661", "0.0011", "0.0011"}};
  std::vector<Real> pd(rows.size()), ps(rows.size()), md(rows.size()), ms(rows.size());
  par_for(rows.size() * 2, [&](std::size_t idx) {
    const Row& row = rows[idx / 2];
    const Real half = Real(static_cast<double>(row.lag)) / 2;
    if (idx % 2 == 0) {  // h(n + l) - h(n): 2 pi K (sin(n + l) - sin n) = 4 pi K sin(l/2) sin(n + l/2 + pi/2)
      const Real a = 2 * TWO_PI() * K * sin(half);
      pd[idx / 2] = bessel_j0(bmp::abs(a));
      md[idx / 2] = mean_exp_sine_on_integers(a, half + PI() / 2, 2000000).re;
    } else {             // h(n + l) + h(n): 4 pi K cos(l/2) sin(n + l/2)
      const Real a = 2 * TWO_PI() * K * cos(half);
      ps[idx / 2] = bessel_j0(bmp::abs(a));
      ms[idx / 2] = mean_exp_sine_on_integers(a, half, 2000000).re;
    }
  });
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const std::string lag = "lag " + with_commas(rows[i].lag);
    r.digits(lag + ": J_0(4 pi K |sin(l/2)|)", rows[i].p_diff, pd[i]);
    r.digits(lag + ": mean of e^{2 pi i (h(n+l) - h(n))} over n <= 2,000,000", rows[i].m_diff, md[i]);
    r.digits(lag + ": J_0(4 pi K |cos(l/2)|)", rows[i].p_sum, ps[i]);
    r.digits(lag + ": mean of e^{2 pi i (h(n+l) + h(n))} over n <= 2,000,000", rows[i].m_sum, ms[i]);
  }
  // (b) itself, for one lag, by quadrature over a period of x
  {
    const Real half = Real(355);  // lag 710
    const int n = 4096;           // far more nodes than the amplitude 16.6 needs
    Cx sum(0, 0);
    for (int k = 0; k < n; ++k) {
      const Real x = TWO_PI() * k / n;
      sum += cis(TWO_PI() * K * (sin(x + 2 * half) - sin(x)));
    }
    r.label("prop:sinhash");
    r.identity("(b) lag 710: the mean over a period of x, by quadrature, is J_0(4 pi K |sin 355|)", abs(sum / n - Cx(bessel_j0(2 * TWO_PI() * K * bmp::abs(sin(half))), 0)), 40);
  }

  // Observation 10.2 (v): in single precision the hash is a multiple of 1/256 on 46 % of the inputs
  r.label("obs:sinhash (v)");
  {
    Rng rng32(1);
    long in_range = 0, in_range_on_step = 0, any_on_step = 0;
    const long samples = 2000000;
    const float kf = 43758.5453f;
    for (long i = 0; i < samples; ++i) {
      const float x = static_cast<float>(dbl(rng32.uniform(-1000, 1000)));
      const float y = kf * std::sin(x);
      const float h = y - std::floor(y);
      const float scaled = h * 256.0f;
      const bool on_step = scaled == std::floor(scaled);
      if (on_step) ++any_on_step;
      if (std::fabs(y) >= 32768.0f) {  // 16 bits before the point leave 8 after it
        ++in_range;
        if (on_step) ++in_range_on_step;
      }
    }
    r.digits("single precision: share of 2,000,000 random inputs with |K sin x| >= 2^15, in percent", "46", Real(static_cast<double>(in_range)) / samples * 100);
    r.truth("... on every one of them the hash is a multiple of 1/256", in_range == in_range_on_step);
    r.note("... inputs whose hash is a multiple of 1/256 at all (half of the next range, a quarter of the one after, ...), in percent", str(Real(static_cast<double>(any_on_step)) / samples * 100, 4));
  }
  return r.done();
}
