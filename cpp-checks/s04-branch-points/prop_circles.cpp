// Proposition 4.7 and Observation 4.8: a branched orbit followed along the circle |c| = r, that is along a
// vertical line of the gamma-plane. After how many turns is z_n back, and how often has it wound?
#include "continuation.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <map>
#include <mutex>

using namespace sd;

namespace {
// Continues the lift's branch along Re gamma = ln r for `turns` turns. first_back[n] is the first turn after
// which z_n is back at its starting value (0 if never); wound[n] is the winding number of z_n at that turn.
void follow_circle(const Real& p, int levels, const Real& rad, int turns, std::vector<int>& first_back, std::vector<long long>& wound) {
  const Continuation k(p, levels);
  Branch b = k.lift(Cx(log(rad), Real("0.3")));
  const Branch start = b;
  first_back.assign(static_cast<std::size_t>(levels) + 1, 0);
  wound.assign(static_cast<std::size_t>(levels) + 1, 0);
  for (int turn = 1; turn <= turns; ++turn) {
    for (int s = 1; s <= 16; ++s) k.move(b, Cx(start.gamma.re, start.gamma.im + TWO_PI() * (turn - 1) + TWO_PI() * s / 16));
    for (int n = 2; n <= levels; ++n) {
      if (first_back[static_cast<std::size_t>(n)]) continue;
      const Cx dw = b.w[static_cast<std::size_t>(n - 1)] - start.w[static_cast<std::size_t>(n - 1)];
      // z_n is back when w_n has gained a whole multiple of 2 pi i
      const Real q = dw.im / TWO_PI();
      if (bmp::abs(dw.re) < pow2(-(BITS - 80)) && bmp::abs(q - round_hd(q)) < pow2(-(BITS - 80))) {
        first_back[static_cast<std::size_t>(n)] = turn;
        wound[static_cast<std::size_t>(n)] = static_cast<long long>(dbl(round_hd(q)));
      }
    }
  }
}
std::string list(const std::vector<int>& v, int from, int to) {
  std::string s;
  for (int n = from; n <= to; ++n) s += (n > from ? ", " : "") + std::to_string(v[static_cast<std::size_t>(n)]);
  return s;
}
std::string list(const std::vector<long long>& v, int from, int to) {
  std::string s;
  for (int n = from; n <= to; ++n) s += (n > from ? ", " : "") + with_commas(v[static_cast<std::size_t>(n)]);
  return s;
}
}  // namespace

int main() {
  Report r("prop:circles", "Proposition 4.7 and Observation 4.8: around zero and around infinity");
  Rng rng(47);
  const Real p52 = Real(5) / 2, p73 = Real(7) / 3;

  // (a) r < 2^{-p/(p-1)}: on every branch |z_n - c| < |c| for n >= 2
  bool near_c = true;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 100; ++i) {
      const Real rad = pow(Real(2), -e.p / (e.p - 1)) * rng.uniform(Real("0.01"), Real("0.999"));
      const Cx gamma(log(rad), rng.uniform(-PI(), PI()));
      std::vector<int> sheets(30);
      for (int& s : sheets) s = static_cast<int>(rng.integer(-3, 3));
      const std::vector<Cx> w = branched_orbit(gamma, e.p, sheets);
      const Cx c = exp(gamma);
      for (std::size_t n = 1; n < w.size(); ++n) near_c = near_c && abs(exp(w[n]) - c) < rad;
    }
  r.truth("(a) r < 2^{-p/(p-1)}: |z_n - c| < |c| for n >= 2 on random branches, 6 exponents x 100", near_c);

  std::vector<int> back;
  std::vector<long long> wound;
  // ---- p = 5/2
  r.label("obs:circles");
  follow_circle(p52, 7, Real(10), 64, back, wound);
  r.truth("p = 5/2, |c| = 10: z_n, n = 2..7, is back after 2, 4, 8, 16, 32, 64 turns", list(back, 2, 7) == "2, 4, 8, 16, 32, 64", list(back, 2, 7), "2, 4, 8, 16, 32, 64");
  r.truth("... having wound 5, 25, 125, 625, 3125, 15625 times", list(wound, 2, 7) == "5, 25, 125, 625, 3,125, 15,625", list(wound, 2, 7), "5, 25, 125, 625, 3,125, 15,625");
  follow_circle(p52, 7, Real("0.2"), 8, back, wound);
  r.truth("p = 5/2, |c| = 0.2: back after 2 turns at every level, wound twice (once per turn)", list(back, 2, 7) == "2, 2, 2, 2, 2, 2" && list(wound, 2, 7) == "2, 2, 2, 2, 2, 2", list(back, 2, 7), "2");
  // ---- p = 7/3
  follow_circle(p73, 5, Real(10), 81, back, wound);
  r.truth("p = 7/3, |c| = 10: z_n, n = 2..5, is back after 3, 9, 27, 81 turns", list(back, 2, 5) == "3, 9, 27, 81", list(back, 2, 5), "3, 9, 27, 81");
  r.truth("... having wound 7, 49, 343, 2401 times", list(wound, 2, 5) == "7, 49, 343, 2,401", list(wound, 2, 5), "7, 49, 343, 2,401");
  follow_circle(p73, 5, Real("0.2"), 9, back, wound);
  r.truth("p = 7/3, |c| = 0.2: back after 3 turns at every level", list(back, 2, 5) == "3, 3, 3, 3", list(back, 2, 5), "3");
  // ---- p = phi: no return
  follow_circle(PHI(), 4, Real(10), 144, back, wound);
  const bool far_none = list(back, 2, 4) == "0, 0, 0";
  follow_circle(PHI(), 4, Real("0.2"), 144, back, wound);
  r.truth("p = phi: no z_n (n = 2, 3, 4) is back within 144 turns, on |c| = 10 and on |c| = 0.2", far_none && list(back, 2, 4) == "0, 0, 0", "", "144");

  // (b) by the lift directly, far out: w_n(gamma + 2 pi i k) = w_n(gamma) + 2 pi i p^{n-1} k for k = b^{n-1}
  r.label("prop:circles");
  bool lift_ok = true;
  for (auto ab : {std::pair<int, int>{5, 2}, {7, 3}, {3, 2}}) {
    const Exponent e = Exponent::ratio(ab.first, ab.second);
    const Cx gamma(log(rout(e.p)) + Real("0.4"), Real("0.3"));
    Int bk = 1, ak = 1;
    Alg1 base(gamma, e, Rule::Lift);
    for (int n = 2; n <= 9; ++n) {
      bk *= ab.second;
      ak *= ab.first;
      base.step();
      Alg1 moved(gamma.re, bk, gamma.im / TWO_PI(), e, Rule::Lift);  // the same point b^{n-1} sheets up
      for (int j = 1; j < n; ++j) moved.step();
      lift_ok = lift_ok && moved.k - base.k == ak && bmp::abs(moved.t - base.t) < pow2(-(BITS - 60)) && bmp::abs(moved.rho - base.rho) < pow2(-(BITS - 60)) * (1 + bmp::abs(base.rho));
    }
  }
  r.truth("(b) lift, r > R_p: after b^{n-1} turns w_n has gained exactly 2 pi i a^{n-1}, n = 2..9, for 5/2, 7/3, 3/2", lift_ok);

  // ---- the staircase of Fig. 3 (right): turns until z_n is back, against the radius, p = 5/2.
  // Looked up in the notebook: the chart samples 121 radii 0.2 * 20^(k/120) and starts at arg c = 0.3.
  r.label("obs:circles (stairs)");
  struct Step { int k; const char* paper; };
  const std::vector<Step> steps = {{0, "2, 2, 2, 2"},  {40, "2, 2, 2, 2"},   {60, "2, 2, 2, 2"},   {61, "2, 2, 2, 4"},  {62, "2, 2, 2, 2"},
                                   {64, "2, 2, 2, 2"}, {65, "4, 8, 16, 32"}, {90, "4, 8, 16, 32"}, {120, "4, 8, 16, 32"}};
  std::vector<std::string> got(steps.size());
  std::vector<Real> radius(steps.size());
  par_for(steps.size(), [&](std::size_t i) {
    std::vector<int> fb;
    std::vector<long long> wd;
    radius[i] = Real("0.2") * pow(Real(20), Real(steps[i].k) / 120);
    follow_circle(p52, 6, radius[i], 32, fb, wd);
    got[i] = list(fb, 3, 6);
  });
  for (std::size_t i = 0; i < steps.size(); ++i)
    r.truth("|c| = " + str(radius[i], 6) + ": turns until z_3, z_4, z_5, z_6 are back", got[i] == steps[i].paper, got[i], steps[i].paper);
  // where exactly z_6 needs 4 turns: a scan between the chart's neighbouring radii
  const int scan = 24;
  std::vector<int> z6(static_cast<std::size_t>(scan) + 1);
  par_for(z6.size(), [&](std::size_t i) {
    std::vector<int> fb;
    std::vector<long long> wd;
    follow_circle(p52, 6, Real("0.2") * pow(Real(20), (60 + 2 * Real(static_cast<int>(i)) / scan) / 120), 8, fb, wd);
    z6[i] = fb[6];
  });
  Real lo = 0, hi = 0;
  for (std::size_t i = 0; i < z6.size(); ++i)
    if (z6[i] == 4) {
      const Real rad = Real("0.2") * pow(Real(20), (60 + 2 * Real(static_cast<int>(i)) / scan) / 120);
      if (lo == 0) lo = rad;
      hi = rad;
    }
  r.note("z_6 needs 4 turns for |c| from / to (scan of 25 radii between 0.894 and 0.940)", lo == 0 ? "nowhere" : str(lo, 5) + " .. " + str(hi, 5));
  return r.done();
}
