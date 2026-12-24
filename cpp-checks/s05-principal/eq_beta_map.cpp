// Section 5.1: far out the angle of the principal orbit follows theta -> wrap(p theta), equation (5.2).
// Observation 5.1 (ii), (iii): seams of the principal rule met on circles, and the direction of the first.
#include "grid.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// The number of solutions of T^{m-1} theta = pi in (-pi, pi], T = wrap(p .), for p = a/b: exact, in units of pi.
// A preimage of v under T is (v + 2j)/p for the integers j that keep it in (-1, 1].
std::vector<long> beta_counts(long a, long b, int m_max) {
  std::vector<long> counts;
  std::vector<std::pair<Int, Int>> level = {{Int(1), Int(1)}};  // theta / pi = num / den
  for (int m = 1; m <= m_max; ++m) {
    counts.push_back(static_cast<long>(level.size()));
    std::vector<std::pair<Int, Int>> next;
    for (const auto& v : level) {
      // x = b (num + 2 j den) / (a den), with -1 < x <= 1
      for (long j = -a; j <= a; ++j) {
        const Int num = b * (v.first + 2 * j * v.second), den = a * v.second;
        if (num > -den && num <= den) next.push_back({num, den});
      }
    }
    level.swap(next);
  }
  return counts;
}

// One turn around |c| = r under a rule: per level, the number of neighbouring samples between which the
// logarithm of that level is the first to change side of its cut (a seam of that level is crossed there).
std::vector<long> seams_on_circle(const Real& rad, Rule rule, int levels, bool with_escape, int samples) {
  std::vector<Pixel> ring(static_cast<std::size_t>(samples) + 1);
  const Exponent e = Exponent::ratio(5, 2);
  par_for(static_cast<std::size_t>(samples), [&](std::size_t s) {
    const Cx gamma(log(rad), -PI() + TWO_PI() * (Real(static_cast<int>(s)) + Real(0.5)) / samples);
    Pixel px;
    Alg1 o(gamma, e, rule);
    for (int n = 1; n <= levels; ++n) {
      if (with_escape && o.escaped()) break;  // z_n is no longer iterated: no seam of this level here
      int code = 0;
      if (rule == Rule::Principal) {
        if (bmp::abs(o.t) > Real(0.25)) code = o.t >= 0 ? 1 : -1;
      } else if (n >= 2 && bmp::abs(o.ell.im) > PI() / 2) {
        code = o.ell.im >= 0 ? 1 : -1;
      }
      if (code > 0) px.plus |= std::uint64_t(1) << (n - 1);
      if (code < 0) px.minus |= std::uint64_t(1) << (n - 1);
      o.step();
    }
    px.level = 1;  // "escaping" for seam_edges, which only counts between such pixels
    ring[s] = px;
  });
  ring[static_cast<std::size_t>(samples)] = ring[0];
  const SeamScore sc = seam_edges(ring, samples + 1, 1, levels);
  std::vector<long> by_level(static_cast<std::size_t>(levels) + 1, 0);
  for (int s = 0; s < samples; ++s) ++by_level[static_cast<std::size_t>(sc.level_h[static_cast<std::size_t>(s)])];
  return by_level;
}
std::string list(const std::vector<long>& v, std::size_t from) {
  std::string s;
  for (std::size_t i = from; i < v.size(); ++i) s += (i > from ? ", " : "") + std::to_string(v[i]);
  return s;
}
long sum_from(const std::vector<long>& v, std::size_t from) {
  long s = 0;
  for (std::size_t i = from; i < v.size(); ++i) s += v[i];
  return s;
}
}  // namespace

int main() {
  Report r("eq:beta-map", "Section 5.1 and Observation 5.1 (ii), (iii): the cuts run to infinity");
  const Real p52 = Real(5) / 2;
  Rng rng(51);

  // (5.2): theta_{n+1} = wrap(p theta_n) + O(|c|^{1-p}); the error is Arg(1 + X_n), at most asin|X_n|
  Real worst = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Real rad = rout(e.p) * rng.uniform(Real("1.05"), 50);
      const std::vector<Cx> w = principal_orbit_w(Cx(log(rad), rng.uniform(-PI(), PI())), e.p, 8);
      for (std::size_t n = 0; n + 1 < w.size(); ++n) {
        const Real err = bmp::abs(wrap(w[n + 1].im - e.p * w[n].im));
        worst = rmax(worst, err / asin(pow(rad, 1 - e.p)));
      }
    }
  r.below("|theta_{n+1} - wrap(p theta_n)| in units of asin(|c|^{1-p}), 6 exponents x 100 orbits", worst, Real(1));

  // the number of solutions of T^{m-1} theta = pi, exactly
  const std::vector<long> beta = beta_counts(5, 2, 8);
  r.label("obs:principal-loci (ii)");
  r.truth("solutions of T^{m-1} theta = pi for p = 5/2, m = 1..8 (exact count)", list(beta, 0) == "1, 2, 6, 14, 36, 88, 222, 552", list(beta, 0), "1, 2, 6, 14, 36, 88, 222, 552");
  r.truth("at level m there are of the order of p^{m-1} of them: the ratio of the last two", bmp::abs(Real(beta[7]) / Real(beta[6]) - p52) < Real("0.05"), str(Real(beta[7]) / Real(beta[6]), 5), "~ 2.5");

  // crossings of the negative real axis by z_m on a circle, the orbit followed without an escape test
  const int samples = 60000;
  const std::vector<long> far = seams_on_circle(Real(100), Rule::Principal, 8, false, samples);
  const std::vector<long> near = seams_on_circle(Real(2), Rule::Principal, 8, false, samples);
  r.truth("|c| = 100: crossings of the negative real axis by z_m, m = 1..8", list(far, 1) == "1, 2, 6, 14, 36, 88, 222, 552", list(far, 1), "1, 2, 6, 14, 36, 88, 222, 552");
  r.truth("|c| = 2: the same", list(near, 1) == "1, 2, 6, 14, 38, 92, 232, 576", list(near, 1), "1, 2, 6, 14, 38, 92, 232, 576");

  // seams of level 2..8 met in one turn, counted while z_m is still iterated (escape at rho > 46)
  long met[3];
  int i = 0;
  for (const Real& rad : {Real(2), Real(3), Real(10)}) met[i++] = sum_from(seams_on_circle(rad, Rule::Principal, 8, true, samples), 2);
  r.count("|c| = 2: seams of the principal rule of level 2..8 met in one turn", 60, met[0]);
  r.count("|c| = 3: the same", 60, met[1]);
  r.count("|c| = 10: the same", 22, met[2]);
  long lift_met = 0;
  for (const Real& rad : {Real(2), Real(3), Real(10)}) lift_met += sum_from(seams_on_circle(rad, Rule::Lift, 8, true, samples), 2);
  r.count("the same three circles under the lift: seams met", 0, lift_met);

  // (iii) the direction of the seam of level 2: z_2 = c^{5/2} + c on the negative real axis
  r.label("obs:principal-loci (iii)");
  auto direction = [&](const Real& rad) {
    Real lo = 60 * PI() / 180, hi = 80 * PI() / 180;  // Im z_2 changes sign in between, with Re z_2 < 0
    auto im_z2 = [&](const Real& th) {
      const Cx c = rad * cis(th);
      return (Pow(c, p52) + c).im;
    };
    for (int it = 0; it < BITS; ++it) {
      const Real mid = (lo + hi) / 2;
      if ((im_z2(lo) > 0) == (im_z2(mid) > 0)) lo = mid;
      else hi = mid;
    }
    return lo * 180 / PI();
  };
  r.digits("direction of the seam of level 2 at |c| = 100, in degrees", "72.02", direction(Real(100)));
  r.digits("... at |c| = 10^4", "72.00", direction(Real(10000)));
  r.identity("the asymptote pi/p is 72 degrees", PI() / p52 * 180 / PI() - 72, 16);
  return r.done();
}
