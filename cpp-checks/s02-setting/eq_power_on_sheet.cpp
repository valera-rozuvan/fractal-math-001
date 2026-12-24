// Section 2: the sheet index (2.1), the power on a sheet (2.2), and the constants of Section 2.3.
#include "grid.hpp"
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("eq:sheet-index", "Section 2: the cover, the sheet index and the scenes");
  Rng rng(2);

  // (2.1): Theta / 2 pi = k + t with k = round(Theta / 2 pi) and t in (-1/2, 1/2]
  bool in_range = true;
  for (int i = 0; i < 2000; ++i) {
    const Real turns = rng.uniform(-40, 40);
    const Real t = turns - round_hd(turns);
    in_range = in_range && t > Real(-0.5) && t <= Real(0.5);
  }
  r.truth("t = Theta/2pi - round(Theta/2pi) lies in (-1/2, 1/2], 2000 angles", in_range);
  r.truth("the half-integer goes to t = +1/2", Real(2.5) - round_hd(Real(2.5)) == Real(0.5));

  // (2.2): e^{p w} = Pow(z, p) e^{2 pi i p k}, for real and for complex exponents
  r.label("eq:power-on-sheet");
  const std::vector<Cx> exponents = {Cx(Real(5) / 2), Cx(PHI()), Cx(Real(7) / 3), Cx(2, Real("0.3")), Cx(2, 1)};
  Real worst = 0, worst_int = 0;
  for (const Cx& p : exponents)
    for (int i = 0; i < 300; ++i) {
      const int k = static_cast<int>(rng.integer(-6, 6));
      const Real t = rng.uniform(Real(-0.4999), Real(0.4999));
      const Cx w(rng.uniform(-2, 2), TWO_PI() * (k + t));
      const Cx z = exp(w);
      worst = rmax(worst, rel_err(exp(p * w), Pow(z, p) * exp(TWO_PI() * k * (I() * p))));
    }
  r.identity("e^{pw} = Pow(z,p) e^{2 pi i p k}, 5 exponents x 300 points", worst, 40);
  for (int d = 2; d <= 3; ++d)
    for (int i = 0; i < 300; ++i) {
      const Cx w(rng.uniform(-2, 2), rng.uniform(-40, 40));
      worst_int = rmax(worst_int, rel_err(exp(Real(d) * w), Pow(exp(w), Real(d))));
    }
  r.identity("integer exponent: e^{dw} depends on e^w only (d = 2, 3)", worst_int, 40);

  // Section 2.3
  r.label("sec:setting");
  r.note("e^46, the escape radius (paper: about 10^20)", str(exp(Real(RHO_ESC)), 8), "~ 1e20");
  const Real p_min = 1 + LN2() / RHO_ESC;  // e^46 > R_p  <=>  p > 1 + ln 2 / 46
  r.truth("e^46 exceeds R_p exactly for p > 1 + ln2/46; the paper rounds this up to 1.016",
          p_min < Real("1.016") && p_min > Real("1.015"), str(p_min, 10), "p >= 1.016");
  const Window W = scene('W'), C = scene('C');
  r.count("scene W: 600 pixels across give this many rows", 785, W.ny);
  r.note("scene C: rows at 600 pixels across", std::to_string(C.ny));
  r.digits("scene C: the size of a pixel (used in Observation 3.15)", "0.0067", C.dx);
  r.digits("the golden ratio", "1.618034", PHI());
  r.digits("the plastic number", "1.3247", PLASTIC());
  return r.done();
}
