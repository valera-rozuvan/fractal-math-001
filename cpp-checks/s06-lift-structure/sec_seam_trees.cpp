// Section 6.1: where a seam of level 3 leaves the trunk. Theorem 6.2 (dichotomy), illustrated on discs.
#include "grid.hpp"
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// samples of a disc: the centre and three rings
std::vector<Cx> disc(const Cx& centre, const Real& radius) {
  std::vector<Cx> pts = {centre};
  for (int ring = 1; ring <= 3; ++ring)
    for (int s = 0; s < 24; ++s) pts.push_back(centre + radius * ring / 3 * cis(TWO_PI() * (s + Real(0.5) * ring) / 24));
  return pts;
}
}  // namespace

int main() {
  Report r("sec:seam-trees", "Section 6.1 (the first branching of a seam tree) and Theorem 6.2");

  // Just below the trunk Im gamma = pi/(p-1), at the distance eta:
  //   arg X_2 = -pi + eta (p-1)(p+1 - pR) + O(eta^2),  R = |X_1| / (|X_1| - 1).
  Real worst_slope = 0, worst_x1 = 0, worst_x2 = 0, worst_flat = 0;
  for (const NamedExponent& e : paper_exponents()) {
    const Real p = e.p;
    auto arg_x2 = [&](const Real& x, const Real& eta) {
      const Cx gamma(x, PI() / (p - 1) - eta);
      const std::vector<Cx> w = lift_orbit(gamma, p, 2);
      return wrap((gamma - p * w[1]).im);  // arg X_2
    };
    for (const Real& x : {Real("-0.2"), Real("-0.9"), Real("-2.5")}) {
      const Real X1 = exp((1 - p) * x), R = X1 / (X1 - 1);
      const Real eta = pow2(-70);
      const Real slope = wrap(arg_x2(x, eta) + PI()) / eta;  // arg X_2 is next to -pi, on either side
      worst_slope = rmax(worst_slope, bmp::abs(slope - (p - 1) * (p + 1 - p * R)));
    }
    // the seam of level 3 leaves the trunk at Re gamma = -ln(p+1)/(p-1): there |X_1| = p+1 and the slope vanishes
    const Real xs = -log(p + 1) / (p - 1);
    worst_x1 = rmax(worst_x1, bmp::abs(exp((1 - p) * xs) - (p + 1)));
    const Real eta = pow2(-70);
    worst_flat = rmax(worst_flat, bmp::abs(wrap(arg_x2(xs, eta) + PI())) / eta);  // O(eta), not O(1)
    const Cx gamma(xs, PI() / (p - 1) - pow2(-200));
    const std::vector<Cx> w = lift_orbit(gamma, p, 2);
    const Cx X2 = exp(gamma - p * w[1]);
    worst_x2 = rmax(worst_x2, abs(X2 + Cx(pow(p + 1, p + 1) / pow(p, p), 0)) / abs(X2));
  }
  r.below("d(arg X_2)/d(eta) at the trunk = (p-1)(p+1 - pR), six exponents, three points each", worst_slope, pow2(-60));
  r.identity("at Re gamma = -ln(p+1)/(p-1): |X_1| = p + 1", worst_x1, 40);
  r.below("... there arg X_2 + pi is O(eta^2): its quotient by eta at eta = 2^-70", worst_flat, pow2(-60));
  r.below("... and X_2 = -(p+1)^{p+1} / p^p (relative, at the distance 2^-200 below the trunk)", worst_x2, pow2(-180));

  // ---- Theorem 6.2: on a connected open set that meets no seam, either every parameter escapes or none,
  // and in the second case the winding rate A is constant. Four discs for p = 5/2.
  r.label("thm:dichotomy");
  const Exponent e52 = Exponent::ratio(5, 2);
  struct Disc { const char* what; Cx centre; Real radius; int expect; };  // expect: 1 all escape, 0 none, -1 mixed
  const std::vector<Disc> discs = {
      {"in H_p, about gamma = 1.2 + 0.4i", Cx(Real("1.2"), Real("0.4")), Real("0.3"), 1},
      {"in the trapped strip, about -3 + 0.5i", Cx(-3, Real("0.5")), Real("0.2"), 0},
      {"above the trunk, about -3 + 2.6i", Cx(-3, Real("2.6")), Real("0.2"), 0},
      {"across the trunk Im gamma = 2 pi/3, about -3 + 2.094i", Cx(-3, 2 * PI() / 3), Real("0.2"), -1}};
  for (const Disc& d : discs) {
    const std::vector<Cx> pts = disc(d.centre, d.radius);
    const PixelKernel kern = power_kernel(e52, Rule::Lift, 200);
    long escaped = 0;
    bool seam = false, same_index = true;
    std::vector<Pixel> px;
    std::vector<Int> index;
    for (const Cx& g : pts) {
      px.push_back(kern(g));
      if (px.back().escaped()) ++escaped;
      Alg1 o(g, e52, Rule::Lift);  // the sheet index at level 200: one integer on a whole seam-free patch
      for (int n = 1; n < 200 && !o.escaped(); ++n) o.step();
      index.push_back(o.k);
    }
    for (std::size_t i = 1; i < px.size(); ++i) {
      seam = seam || ((px[0].plus & px[i].minus) | (px[0].minus & px[i].plus)) != 0;
      same_index = same_index && index[i] == index[0];
    }
    const std::string got = std::to_string(escaped) + " of " + std::to_string(pts.size()) + " escape; seam inside: " + (seam ? "yes" : "no");
    if (d.expect == 1) r.truth(std::string(d.what) + ": no seam, every parameter escapes", !seam && escaped == static_cast<long>(pts.size()), got);
    if (d.expect == 0) r.truth(std::string(d.what) + ": no seam, none escapes, and the sheet index k_200 is one integer (A constant)", !seam && escaped == 0 && same_index, got + "; k_200 has " + std::to_string(msb(index[0] < 0 ? Int(-index[0]) : Int(index[0] + 1)) + 1) + " bits");
    if (d.expect == -1) r.truth(std::string(d.what) + ": a seam crosses the disc, and A is not constant on it", seam && !same_index, got);
  }
  return r.done();
}
