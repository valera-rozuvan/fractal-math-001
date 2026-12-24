// Proposition 4.1: the centres of level 2 are gamma_j = (2j+1) pi i / (p-1), all simple.
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("prop:level2", "Proposition 4.1: centres of level 2");
  Real worst_zero = 0, worst_slope = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int j = -4; j <= 4; ++j) {
      const Cx g(0, (2 * j + 1) * PI() / (e.p - 1));
      const Cx z2 = exp(e.p * g) + exp(g);                 // z_2 = e^{p gamma} + e^{gamma}
      const Cx dz2 = e.p * exp(e.p * g) + exp(g);          // its derivative
      worst_zero = rmax(worst_zero, abs(z2));
      worst_slope = rmax(worst_slope, abs(dz2 - (1 - e.p) * exp(g)));
    }
  r.identity("z_2(gamma_j) = 0, six exponents, j = -4 .. 4", worst_zero, 40);
  r.identity("z_2'(gamma_j) = (1 - p) e^{gamma_j}, which is not 0: the zeros are simple", worst_slope, 40);

  // how many lie on sheet 0, that is -(p-1) < 2j+1 <= p-1, counted from Im gamma_j in (-pi, pi]
  auto on_sheet0 = [](const Real& p) {
    int n = 0;
    for (int j = -20; j <= 20; ++j) {
      const Real im = (2 * j + 1) * PI() / (p - 1);
      if (im > -PI() && im <= PI()) ++n;
    }
    return n;
  };
  r.count("p = 1.3: centres of level 2 on sheet 0 (none for 1 < p < 2)", 0, on_sheet0(Real("1.3")));
  r.count("p = phi: on sheet 0", 0, on_sheet0(PHI()));
  r.count("p = 2: on sheet 0 (the single point c = -1)", 1, on_sheet0(Real(2)));
  r.identity("p = 2: that point is gamma = pi i, c = -1", abs(exp(Cx(0, PI())) + Cx(1, 0)), 8);
  r.count("p = 5/2: on sheet 0 (the pair c = e^{+-2 pi i/3})", 2, on_sheet0(Real(5) / 2));
  r.count("p = 7/3: on sheet 0", 2, on_sheet0(Real(7) / 3));
  r.count("p = 4.5: on sheet 0 ('at least the pair' for p > 2)", 4, on_sheet0(Real("4.5")));
  r.identity("p = 5/2: pi/(p-1) = 2 pi/3", PI() / (Real(5) / 2 - 1) - 2 * PI() / 3, 8);
  r.digits("p = phi: the first centres are at arg c = +- this many degrees", "291", PI() / (PHI() - 1) * 180 / PI());
  return r.done();
}
