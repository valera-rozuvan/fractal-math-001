// Equation (3.2): the two radii c*(p) and R_p, and the angles and bounds quoted from them in the text.
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("eq:radii", "Equation (3.2): the two radii, to full precision");
  const Real p52 = Real(5) / 2, phi = PHI();

  r.digits("c*(5/2) = (p-1) / p^{p/(p-1)}", "0.3257", cstar(p52));
  r.digits("R_{5/2} = 2^{1/(p-1)}", "1.5874", rout(p52));
  r.digits("c*(phi)", "0.1753", cstar(phi));
  r.digits("R_phi", "3.0696", rout(phi));
  r.identity("c*(2) = 1/4", cstar(Real(2)) - Real(0.25), 8);
  r.identity("R_2 = 2", rout(Real(2)) - 2, 8);
  r.note("c*(5/2), 70 digits", str(cstar(p52), 70));
  r.note("R_{5/2}, 70 digits", str(rout(p52), 70));
  r.note("c*(phi), 70 digits", str(cstar(phi), 70));
  r.note("R_phi, 70 digits", str(rout(phi), 70));

  // Lemma 3.5(a): x - x^p has its maximum c* at x_0 = p^{-1/(p-1)}
  Real worst = 0, worst_slope = 0;
  for (const NamedExponent& e : paper_exponents()) {
    const Real x0 = pow(e.p, -1 / (e.p - 1));
    worst = rmax(worst, bmp::abs(x0 - pow(x0, e.p) - cstar(e.p)));
    worst_slope = rmax(worst_slope, bmp::abs(1 - e.p * pow(x0, e.p - 1)));  // the derivative vanishes there
  }
  r.identity("x_0 - x_0^p = c* at x_0 = p^{-1/(p-1)}, six exponents", worst, 16);
  r.identity("d/dx (x - x^p) = 0 at x_0", worst_slope, 16);

  // angles and bounds the text derives from p
  const Real deg = 180 / PI();
  r.digits("theta_p = pi/(p-1) for 5/2, in degrees (the sector |arg c| < 120)", "120", band_angle(p52) * deg);
  r.digits("theta_p for phi, in degrees (the paper: +-291)", "291", band_angle(phi) * deg);
  r.digits("theta_phi = pi phi (Observation 3.15)", "5.0832", band_angle(phi));
  r.digits("2^{-p/(p-1)} for 5/2 (Observation 4.8: 2^{-5/3})", "0.315", pow(Real(2), -p52 / (p52 - 1)));
  r.digits("R_{5/2} as quoted in Observation 3.10", "1.587", rout(p52));
  return r.done();
}
