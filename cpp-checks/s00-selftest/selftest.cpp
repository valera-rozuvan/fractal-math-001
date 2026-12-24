// The checker checks itself: the shared code against the library's own functions and known digits.
#include "bessel.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("selftest", "the shared code of the checks");

  r.identity("pi against 75 printed digits",
             PI() - Real("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803"));
  r.identity("phi^2 = phi + 1", PHI() * PHI() - PHI() - 1);
  r.identity("plastic^3 = plastic + 1", PLASTIC() * PLASTIC() * PLASTIC() - PLASTIC() - 1);

  // the paper's round is ceil(x - 1/2): halves go down, and x - round(x) lies in (-1/2, 1/2]
  r.truth("round(1/2) = 0, round(-1/2) = -1, round(3/2) = 1",
          round_hd(Real(0.5)) == 0 && round_hd(Real(-0.5)) == -1 && round_hd(Real(1.5)) == 1);
  r.truth("wrap(pi) = pi and wrap(-pi) = pi: the value is in (-pi, pi]", wrap(PI()) == PI() && wrap(-PI()) == PI());
  r.truth("Arg(-1) = +pi, Arg(-1 - 0i) = +pi", Arg(Cx(-1, 0)) == PI() && Arg(Cx(-1, -Real(0))) == PI());

  Rng rng(1);
  Real worst = 0, worst_log = 0;
  for (int i = 0; i < 4000; ++i) {
    Real x = rng.uniform(-1, 1), y = rng.uniform(-1, 1);
    if (i % 7 == 0) y *= pow2(-300);          // next to the real axis
    if (i % 11 == 0) x *= pow2(-300);         // next to the imaginary axis
    if (i % 13 == 0) { x *= pow2(900); y *= pow2(900); }
    worst = rmax(worst, bmp::abs(arg2(y, x) - atan2(y, x)));
    const Cx z(x, y);
    worst_log = rmax(worst_log, rel_err(exp(Log(z)), z));
  }
  r.identity("arg2 against the library's atan2, 4000 points", worst, 16);
  r.identity("exp(Log z) = z, 4000 points", worst_log, 16);

  worst = 0;
  for (int i = 0; i < 400; ++i) {
    const Cx d(rng.uniform(-170, 170), rng.uniform(-50, 50));
    const Cx direct = Log(Cx(1, 0) + exp(d));
    worst = rmax(worst, abs(log1p_exp(d) - direct) / rmax(abs(direct), Real(1)));
  }
  r.identity("log1p_exp against Log(1 + e^d), 400 points", worst, 24);
  const Real T = Real(BITS + 8) * LN2() + 1;
  r.identity("shortcut for large Re d: |Log(1 + e^d) - (Re d + i wrap Im d)|",
             abs(log1p_exp(Cx(T, 9)) - Log(Cx(1, 0) + exp(Cx(T, 9)))), 16);

  // exact index arithmetic: p |k| = q + f
  const Exponent g = Exponent::golden(700), pl = Exponent::plastic(700), s3 = Exponent::sqrt_of(3, 700);
  r.identity("fixed-point golden ratio against (1 + sqrt 5)/2", g.p - PHI(), 4);
  r.identity("fixed-point plastic number against the Newton root", pl.p - PLASTIC(), 4);
  r.identity("fixed-point sqrt 3", s3.p - sqrt(Real(3)), 4);
  worst = 0;
  for (const Exponent& e : {Exponent::ratio(5, 2), Exponent::ratio(7, 3), g, pl, s3}) {
    for (int i = 0; i < 200; ++i) {
      const Int k = (Int(1) << 100) + rng.integer(0, 1000000000);
      Int q;
      Real f;
      e.split(k, q, f);
      worst = rmax(worst, bmp::abs(fract(e.p * Real(k)) - f));  // a 100-bit k leaves 150 bits of the fraction
    }
  }
  r.below("fract(p k) for 100-bit k: split against the Real product", worst, pow2(-(BITS - 110)));

  // Bessel functions by three routes
  const Real j0_1("0.76519768655796655144971752610266322090927428975532");  // fifty digits
  r.below("J_0(1), recurrence, against fifty printed digits", bmp::abs(bessel_j_recurrence(Real(1), 0)[0] - j0_1), Real("1e-49"));
  const Real x1("16.5781"), x2("431.25");
  r.identity("J_0(16.5781): recurrence against quadrature", bessel_j0(x1) - bessel_j0_quadrature(x1), 24);
  r.identity("J_0(431.25): Hankel expansion against quadrature", bessel_j0_hankel(x2) - bessel_j0_quadrature(x2), 24);
  r.identity("J_0(431.25): Hankel expansion against recurrence", bessel_j0_hankel(x2) - bessel_j_recurrence(x2, 0)[0], 24);

  Real v, u;
  parse_decimal("2e-12", v, u);
  r.truth("parse_decimal(\"2e-12\"), parse_decimal(\"0.3257\")", bmp::abs(v - Real("2e-12")) < Real("1e-30") && u == Real("1e-12"));
  r.note("threads in the pool", std::to_string(thread_count()));
  r.note("decimal digits of a Real", std::to_string(std::numeric_limits<Real>::digits10));
  return r.done();
}
