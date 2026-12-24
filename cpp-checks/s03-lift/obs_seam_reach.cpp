// Observation 3.17: how far out the seams of the lift reach (p = 5/2), and continuation along rays from infinity.
//
// A seam of level n + 1 is an arc X_n in (-inf, -1); it ends at a centre. The outermost centres of the levels
// up to 12 are found by Newton iteration (double precision search, 256-bit confirmation), and circles just
// inside and outside the outermost one are then scanned for seams.
#include "continuation.hpp"
#include "grid.hpp"
#include "newton.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <cmath>
#include <complex>
#include <mutex>
#include <set>

using namespace sd;
using cd = std::complex<double>;

namespace {
bool newton_lift_d(cd& g, double p, int m) {
  for (int it = 0; it < 60; ++it) {
    cd w = g, W = 1.0;
    for (int n = 1; n < m - 1; ++n) {
      const cd d = g - p * w;
      if (std::fabs(d.real()) > 600) return false;
      const cd X = std::exp(d);
      W = (p * W + X) / (1.0 + X);
      w = p * w + std::log(1.0 + X);
    }
    const cd d = g - p * w;
    if (std::fabs(d.real()) > 600) return false;
    const cd X = std::exp(d);
    const cd step = -(1.0 + X) / (p * W + X);
    if (!(std::abs(step) < 0.5)) return false;
    g += step;
    if (std::abs(step) < 1e-13) return true;
  }
  return false;
}
// seams of the lift of level <= max_level met on the circle |c| = rad (one turn on sheet 0)
long seams_on_circle(const Real& rad, int max_level, int samples) {
  const PixelKernel kern = power_kernel(Exponent::ratio(5, 2), Rule::Lift, max_level);
  std::vector<Pixel> ring(static_cast<std::size_t>(samples));
  par_for(ring.size(), [&](std::size_t s) {
    ring[s] = kern(Cx(log(rad), -PI() + TWO_PI() * (Real(static_cast<int>(s)) + Real(0.5)) / samples));
    ring[s].level = 1;
  });
  const SeamScore sc = seam_edges(ring, samples, 1, max_level);
  return static_cast<long>(sc.seam_edges);
}
}  // namespace

int main() {
  Report r("obs:seam-reach", "Observation 3.17: the reach of the seams, and rays from infinity");
  const Real p = Real(5) / 2;

  // centres of the lift of the levels 2..12 with 1.40 <= |c| <= 1.60 on sheet 0
  std::set<std::pair<long long, long long>> found[13];
  std::mutex mtx;
  const int nr = 240, nt = 4000;
  par_for(static_cast<std::size_t>(nt), [&](std::size_t j) {
    std::vector<std::pair<int, std::pair<long long, long long>>> local;
    for (int i = 0; i < nr; ++i)
      for (int m = 2; m <= 12; ++m) {
        cd g(std::log(1.40 + 0.20 * (i + 0.5) / nr), -3.14159265358979 + 6.28318530717959 * (static_cast<double>(j) + 0.5) / nt);
        if (!newton_lift_d(g, 2.5, m)) continue;
        if (g.real() < std::log(1.40) || g.real() > std::log(1.60) || std::fabs(g.imag()) > 3.14159265358979) continue;
        local.push_back({m, {std::llround(g.real() * 1e8), std::llround(g.imag() * 1e8)}});
      }
    std::lock_guard<std::mutex> lock(mtx);
    for (const auto& e : local) found[e.first].insert(e.second);
  });
  Real outermost = 0;
  int level_of = 0;
  long confirmed = 0;
  for (int m = 2; m <= 12; ++m)
    for (const auto& q : found[m]) {
      Cx g(Real(static_cast<double>(q.first)) / 100000000, Real(static_cast<double>(q.second)) / 100000000);
      Real res;
      if (!newton_centre_lift(g, p, m, &res) || res > pow2(-(BITS - 60))) continue;
      ++confirmed;
      if (exp(g.re) > outermost) {
        outermost = exp(g.re);
        level_of = m;
      }
    }
  r.note("centres of the lift of the levels 2..12 with 1.40 <= |c| <= 1.60, confirmed at 256 bits", with_commas(confirmed));
  r.note("the outermost of them: |c| and its level", str(outermost, 10) + ", level " + std::to_string(level_of));
  r.digits("outermost seam of the lift at any level up to 12: |c| of its end", "1.5525", outermost);
  r.digits("the bound R_p of Theorem 3.16", "1.5874", rout(p));
  const long outside = seams_on_circle(outermost + Real("0.002"), 12, 40000), inside = seams_on_circle(outermost - Real("0.002"), 12, 40000);
  r.count("seams of level <= 12 met on the circle 0.002 outside that radius (40,000 samples)", 0, outside);
  r.truth("... and on the circle 0.002 inside it there are some", inside > 0, std::to_string(inside));

  // ---- rays from infinity: 360 horizontal rays from Re gamma = 3 inward, continued, against the pointwise lift
  {
    const int rays = 360, levels = 12, samples = 300;
    std::vector<Real> worst(static_cast<std::size_t>(rays), Real(0));
    std::vector<int> kept(static_cast<std::size_t>(rays), 0), at_seam(static_cast<std::size_t>(rays), 1);
    std::vector<long> esc_before(static_cast<std::size_t>(rays), 0), esc_all(static_cast<std::size_t>(rays), 0);
    par_for(static_cast<std::size_t>(rays), [&](std::size_t j) {
      const Real im = -PI() + TWO_PI() * (Real(static_cast<int>(j)) + Real(0.5)) / rays;
      const Continuation k(p, levels, Real(0.25));
      Branch b = k.lift(Cx(3, im));
      Branch prev_lift = b;
      bool first_seam_met = false;
      kept[j] = 1;
      for (int s = 1; s <= samples; ++s) {
        const Cx g(Real(3) - Real("4.5") * s / samples, im);  // down to Re gamma = -1.5
        try {
          k.move(b, g);
        } catch (const std::exception&) {
          break;  // the ray runs into a centre
        }
        const Branch lift = k.lift(g);
        Real d = 0;
        for (std::size_t n = 0; n < lift.w.size(); ++n) d = rmax(d, abs(lift.w[n] - b.w[n]) / (1 + abs(lift.w[n])));
        Alg1 o(g, Exponent::ratio(5, 2), Rule::Lift);
        const bool escapes = run(o, 200).level > 0;
        esc_all[j] += escapes;
        if (!first_seam_met) {
          if (d > Real("1e-20")) {
            first_seam_met = true;
            // the two can only part at a seam of the lift: there the lift itself jumps between the two samples
            Branch cont = prev_lift;
            k.move(cont, g);
            Real jump = 0;
            for (std::size_t n = 0; n < lift.w.size(); ++n) jump = rmax(jump, abs(lift.w[n] - cont.w[n]));
            at_seam[j] = jump > 1;
          } else {
            worst[j] = rmax(worst[j], d);
            esc_before[j] += escapes;
          }
        }
        prev_lift = lift;
      }
    });
    Real w = 0;
    long k_all = 0, seam_ok = 0, before = 0, all = 0;
    for (int j = 0; j < rays; ++j) {
      w = rmax(w, worst[static_cast<std::size_t>(j)]);
      k_all += kept[static_cast<std::size_t>(j)];
      seam_ok += at_seam[static_cast<std::size_t>(j)];
      before += esc_before[static_cast<std::size_t>(j)];
      all += esc_all[static_cast<std::size_t>(j)];
    }
    r.count("horizontal rays followed inward from Re gamma = 3", 360, k_all);
    r.below("continued branch against the pointwise lift up to the first seam the ray meets, relative (paper: 2e-15)", w, pow2(-(BITS - 80)), "2e-15");
    r.count("rays on which the two part exactly where the lift itself jumps (a seam of the lift)", 360, seam_ok);
    r.band("share of the escaping samples that are reached before the first seam, in percent (paper: 75, of its window)", "75", Real(100.0 * static_cast<double>(before) / static_cast<double>(all)),
           Real(60), Real(90), "samples of the rays down to Re gamma = -1.5 instead of the pixels of a window");
  }
  return r.done();
}
