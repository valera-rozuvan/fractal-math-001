// Section 10.4: twist profiles (10.3) and Proposition 10.6 (the price of a continuous twist).
#include "orbit.hpp"
#include "report.hpp"

#include <functional>

using namespace sd;

namespace {
// w_2 for a first power taken with the phase p Theta + 2 pi T(Theta / 2 pi)
Cx w2_of(const Cx& gamma, const Real& p, const std::function<Real(const Real&)>& T) {
  const Cx u = p * gamma + Cx(0, TWO_PI() * T(gamma.im / TWO_PI()));
  return u + log1p_exp(gamma - u);
}
// a hash of an integer in [0, 1): any fixed table will do, the proposition does not care which
Real hash01(long long k) {
  std::uint64_t x = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL;
  x ^= x >> 29;
  x *= 0xBF58476D1CE4E5B9ULL;
  x ^= x >> 32;
  return Real(static_cast<double>(x >> 11)) / pow2(53);
}
Real fade(const Real& t) { return t * t * t * (t * (t * 6 - 15) + 10); }               // Perlin's quintic
Real dfade(const Real& t) { return 30 * t * t * (t - 1) * (t - 1); }
}  // namespace

int main() {
  Report r("prop:beltrami", "Section 10.4 and Proposition 10.6: twists, value noise, the price of continuity");
  Rng rng(106);
  const Real p = Real(5) / 2;

  // (10.3): the profile T = 0 is the lift, T = -p round(x) the principal rule
  Real worst_lift = 0, worst_principal = 0;
  for (int i = 0; i < 200; ++i) {
    const Cx gamma(rng.uniform(-2, 1), rng.uniform(-20, 20));
    worst_lift = rmax(worst_lift, abs(w2_of(gamma, p, [](const Real&) { return Real(0); }) - lift_orbit(gamma, p, 2)[1]));
    const Cx w2 = w2_of(gamma, p, [&](const Real& x) { return -p * round_hd(x); });
    worst_principal = rmax(worst_principal, rel_err(exp(w2), Pow(exp(gamma), p) + exp(gamma)));
  }
  r.identity("the profile T = 0 gives the lift's w_2", worst_lift, 40);
  r.identity("the profile T = -p round(x) gives the principal rule: z_2 = Pow(c, p) + c", worst_principal, 60);

  // 10.6: the Beltrami coefficient of gamma -> w_2 is -T' / (2p + T' + 2X), X = e^{gamma - u}
  struct Profile { const char* name; std::function<Real(const Real&)> T, dT; };
  const std::vector<Profile> profiles = {
      {"a sine twist, T = 0.4 sin 2 pi x", [](const Real& x) { return Real("0.4") * sin(TWO_PI() * x); }, [](const Real& x) { return Real("0.4") * TWO_PI() * cos(TWO_PI() * x); }},
      {"value noise: a hash of the sheet, faded across it",
       [](const Real& x) {  // cells are the sheets: corners at the half-integers, where the sheet index changes
         const Real y = x + Real(0.5), c = floor(y), t = y - c;
         const long long k = static_cast<long long>(dbl(c));
         return hash01(k) + (hash01(k + 1) - hash01(k)) * fade(t);
       },
       [](const Real& x) {
         const Real y = x + Real(0.5), c = floor(y), t = y - c;
         const long long k = static_cast<long long>(dbl(c));
         return (hash01(k + 1) - hash01(k)) * dfade(t);
       }}};
  for (const Profile& pr : profiles) {
    Real worst = 0, worst_du = 0;
    bool conformal_iff = true;
    for (int i = 0; i < 200; ++i) {
      const Cx gamma(rng.uniform(-2, 1), rng.uniform(-20, 20));
      const Real h = pow2(-70);
      const Cx dx = (w2_of(gamma + Cx(h, 0), p, pr.T) - w2_of(gamma - Cx(h, 0), p, pr.T)) / (2 * h);
      const Cx dy = (w2_of(gamma + Cx(0, h), p, pr.T) - w2_of(gamma - Cx(0, h), p, pr.T)) / (2 * h);
      const Cx d = (dx - I() * dy) / Real(2), dbar = (dx + I() * dy) / Real(2);  // d/dgamma and d/dconj(gamma)
      const Real Tp = pr.dT(gamma.im / TWO_PI());
      const Cx u = p * gamma + Cx(0, TWO_PI() * pr.T(gamma.im / TWO_PI())), X = exp(gamma - u);
      const Cx predicted = Cx(-Tp, 0) / (Cx(2 * p + Tp, 0) + Real(2) * X);
      worst = rmax(worst, abs(dbar / d - predicted));
      // the two derivatives of u used in the proof: p + T'/2 and -T'/2
      const Cx ux = (p * Cx(h, 0) + Cx(0, TWO_PI() * (pr.T((gamma.im) / TWO_PI()) - pr.T(gamma.im / TWO_PI())))) / h;  // = p
      const Cx uy = (p * Cx(0, 2 * h) + Cx(0, TWO_PI() * (pr.T((gamma.im + h) / TWO_PI()) - pr.T((gamma.im - h) / TWO_PI())))) / (2 * h);
      worst_du = rmax(worst_du, abs((ux - I() * uy) / Real(2) - Cx(p + Tp / 2, 0)) + abs((ux + I() * uy) / Real(2) - Cx(-Tp / 2, 0)));
      conformal_iff = conformal_iff && ((abs(predicted) < pow2(-200)) == (bmp::abs(Tp) < pow2(-200)));
    }
    r.below(std::string(pr.name) + ": Beltrami coefficient by differences against -T'/(2p + T' + 2X)", worst, pow2(-90));
    r.below("... and du/dgamma = p + T'/2, du/dconj(gamma) = -T'/2", worst_du, pow2(-90));
    r.truth("... the coefficient vanishes exactly where T' = 0", conformal_iff);
  }
  // the fade removes the seam of the hashed profile: w_2 across the edge of a sheet, with and without it
  r.label("obs:profiles");
  {
    const Real eps = pow2(-60);
    Real jump_hash = 0, jump_noise = 0;
    for (int k = -3; k <= 3; ++k) {
      const Real edge = TWO_PI() * (k + Real(0.5));  // Im gamma at the edge between the sheets k and k + 1
      const Cx above(Real("-0.7"), edge + eps), below(Real("-0.7"), edge - eps);
      auto hashed = [](const Real& x) { return hash01(static_cast<long long>(dbl(round_hd(x)))); };
      // compare z_2 = e^{w_2}: the two sides are different logarithms where the profile is a branch
      jump_hash = rmax(jump_hash, abs(exp(w2_of(above, p, hashed)) - exp(w2_of(below, p, hashed))));
      jump_noise = rmax(jump_noise, abs(exp(w2_of(above, p, profiles[1].T)) - exp(w2_of(below, p, profiles[1].T))));
    }
    r.note("jump of z_2 across a sheet edge with the hash of the sheet as the twist (paper: 0.199 for its hash)", str(jump_hash, 4), "0.199");
    r.below("... and with the hash faded across the sheet: continuous (paper: 4e-7 at its step)", jump_noise, pow2(-50), "4e-7");
  }
  return r.done();
}
