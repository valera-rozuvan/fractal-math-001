// Observation 3.19: the distance estimate DE = G / |B'| of the lift on scene W, in the gamma-plane.
//
// Looked up in the notebook, because the Observation does not say how it was measured: the picture has 1200
// pixels across; distances come from a distance transform; a pixel takes part if it escapes, lies at least
// 3 pixels from the boundary and at most 150 from the set, and its disc of radius 2 DE is inside the window;
// "the set" includes escaping pixels whose DE is below half a pixel (filaments); seams are found by side
// codes and, in the notebook, also by continuation along every pixel edge.
//
// Here the seams come from side codes of the first 64 levels alone, which miss some (and all seams of deeper
// levels, which matter next to pixels that escape late). Every pixel that then seems to violate
// d <= 2 DE is examined directly: the branch is continued along rays out to the distance 2 DE and compared
// with the pointwise lift, which finds any seam the side codes missed.
#include "continuation.hpp"
#include "scores.hpp"

#include <atomic>

using namespace sd;

namespace {
// DE in the gamma-plane for an escaping parameter: the lift and its derivative (3.6), far beyond escape
double distance_estimate(const Cx& gamma, const Real& p) {
  Cx w = gamma, dw(1, 0);
  for (int n = 1; n < 400 && w.re < 100000; ++n) {
    const Cx d = gamma - p * w, u = x_over_1px(d);
    dw = p * dw * (Cx(1, 0) - u) + u;
    w = p * w + log1p_exp(d);
  }
  return dbl(w.re / abs(dw));  // (w / p^{n-1}) / (W / p^{n-1})
}
struct DeTable {
  long long pixels = 0, upper_bad = 0, lower_bad = 0;
  std::vector<std::size_t> violators;
  std::vector<double> de;  // in pixels
};
// d against DE on a picture: `set` are the non-escaping pixels, `seam` the pixels on a seam edge (may be empty)
DeTable de_table(const Window& w, const std::vector<Pixel>& px, const std::vector<char>& seam, const Real& p, bool use_seams) {
  DeTable t;
  t.de.assign(px.size(), -1.0);
  const double h = dbl(w.dx);
  par_for(px.size(), [&](std::size_t idx) {
    if (!px[idx].escaped() || px[idx].level > 150) return;  // beyond level 150 the plain 256-bit lift is not trusted
    t.de[idx] = distance_estimate(w.gamma(static_cast<int>(idx % static_cast<std::size_t>(w.nx)), static_cast<int>(idx / static_cast<std::size_t>(w.nx))), p) / h;
  });
  std::vector<char> set(px.size()), set_or_seam(px.size());
  for (std::size_t q = 0; q < px.size(); ++q) {
    set[q] = !px[q].escaped() || (t.de[q] >= 0 && t.de[q] < 0.5) || (px[q].escaped() && t.de[q] < 0);
    set_or_seam[q] = set[q] || (use_seams && seam[q]);
  }
  const std::vector<double> d_set = distance_to(set, w.nx, w.ny), d_min = distance_to(set_or_seam, w.nx, w.ny);
  for (int j = 0; j < w.ny; ++j)
    for (int i = 0; i < w.nx; ++i) {
      const std::size_t q = w.at(i, j);
      if (!px[q].escaped() || t.de[q] < 0) continue;
      const double room = std::min(std::min(j, w.ny - 1 - j), std::min(i, w.nx - 1 - i)) + 0.5;
      if (!(d_min[q] >= 3.0 && d_set[q] <= 150.0 && 2.0 * t.de[q] < room)) continue;
      ++t.pixels;
      if (d_min[q] / t.de[q] > 2.0) {
        ++t.upper_bad;
        t.violators.push_back(q);
      }
      if (d_set[q] / t.de[q] < 0.5) ++t.lower_bad;
    }
  return t;
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("obs:de", "Observation 3.19: the distance estimate on scene W");
  r.note("pixels across of the coarse picture (paper: 600; the Observation uses twice that), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window W = scene('W', nx), H = W.refined();
  const Exponent e = Exponent::ratio(5, 2);
  const PixelKernel lift = power_kernel(e, Rule::Lift, 200);

  // ---- Appendix A: seam edges of the lift in use, by side codes up to level 40, on the 600-pixel picture
  r.label("app:metrics");
  {
    const std::vector<Pixel> lo = compute(W, lift);
    const SeamScore s = seam_edges(lo, W.nx, W.ny, 40);
    long long in_use = 0;
    for (int j = 0; j < W.ny; ++j)
      for (int i = 0; i < W.nx; ++i)
        for (int dir = 0; dir < 2; ++dir) {
          if ((dir == 0 && i + 1 >= W.nx) || (dir == 1 && j + 1 >= W.ny)) continue;
          const std::size_t a = W.at(i, j), b = dir == 0 ? a + 1 : a + static_cast<std::size_t>(W.nx);
          const int lvl = (dir == 0 ? s.level_h : s.level_v)[a];
          if (!lvl) continue;
          const int ea = lo[a].escaped() ? lo[a].level : 1000000, eb = lo[b].escaped() ? lo[b].level : 1000000;
          if (lvl < ea || lvl < eb) ++in_use;  // the seam changes something that is computed
        }
    compare_count(r, "lift on scene W: seam edges in use, by side codes up to level 40 (by continuation the paper has 23,448)", 17351, in_use, full, 0.03);
  }

  // ---- the 1200-pixel picture of the lift
  r.label("obs:de");
  const std::vector<Pixel> px = compute(H, lift);
  const SeamScore seams = seam_edges(px, H.nx, H.ny, 64);
  std::vector<char> seam_px(px.size(), 0);
  long long edges = 0, edges_seam = 0;
  for (int j = 0; j < H.ny; ++j)
    for (int i = 0; i < H.nx; ++i)
      for (int dir = 0; dir < 2; ++dir) {
        if ((dir == 0 && i + 1 >= H.nx) || (dir == 1 && j + 1 >= H.ny)) continue;
        const std::size_t a = H.at(i, j), b = dir == 0 ? a + 1 : a + static_cast<std::size_t>(H.nx);
        const bool is_seam = (dir == 0 ? seams.level_h : seams.level_v)[a] != 0;
        if (is_seam) seam_px[a] = seam_px[b] = 1;
        const bool ta = !px[a].escaped() && !px[a].left_band, tb = !px[b].escaped() && !px[b].left_band;
        if ((ta && px[b].escaped()) || (tb && px[a].escaped())) {
          ++edges;
          if (is_seam) ++edges_seam;
        }
      }
  compare_count(r, "edges between a trapped and an escaping pixel", 415, edges, full, 0.02);
  compare_count(r, "... of which seam edges (found by side codes)", 415, edges_seam, full, 0.02);

  // ---- d <= 2 DE, d the distance to the nearest non-escaping pixel or seam
  const DeTable t = de_table(H, px, seam_px, e.p, true);
  r.note("escaping pixels that take part (at least 3 px from the boundary, the disc of radius 2 DE inside the window)", with_commas(t.pixels));
  r.note("... with d > 2 DE when the seams are those found by side codes", with_commas(t.upper_bad));
  // each of them directly: is there a seam, or a parameter that does not escape, within 2 DE?
  {
    // 1: a seam is crossed; 2: a parameter that has not escaped at 200 levels; 3: a centre is met; 0: nothing found
    std::vector<int> found(t.violators.size(), 0);
    std::vector<double> excess(t.violators.size(), 0.0);
    const double h = dbl(H.dx);
    const std::vector<char> none(px.size(), 0);
    par_for(t.violators.size(), [&](std::size_t v) {
      const std::size_t q = t.violators[v];
      const Cx g0 = H.gamma(static_cast<int>(q % static_cast<std::size_t>(H.nx)), static_cast<int>(q / static_cast<std::size_t>(H.nx)));
      const Real radius(2.0 * t.de[q] * h);
      const int levels = std::min(190, px[q].level + 10);  // to the depth of the pixel itself: seams lie at every level below its escape
      const Continuation k(e.p, levels, Real(0.25));
      const int rays = 90, steps = 32;
      for (int ray = 0; ray < rays && !found[v]; ++ray) {
        Branch b = k.lift(g0);
        for (int s = 1; s <= steps && !found[v]; ++s) {
          const Cx g = g0 + (radius * s / steps) * cis(TWO_PI() * ray / rays);
          try {
            k.move(b, g);
          } catch (const std::exception&) {
            found[v] = 3;  // the ray runs into a centre: seams end there
            break;
          }
          const Branch here = k.lift(g);
          bool escapes = false;
          for (int n = 0; n < levels && !found[v]; ++n) {
            if (abs(here.w[static_cast<std::size_t>(n)] - b.w[static_cast<std::size_t>(n)]) > Real("1e-20")) found[v] = 1;  // a seam was crossed
            if (here.w[static_cast<std::size_t>(n)].re > RHO_ESC) { escapes = true; break; }
          }
          if (!found[v] && !escapes) {
            Alg1 o(g, e, Rule::Lift);
            if (!run(o, 200).level) found[v] = 2;
          }
        }
      }
    });
    long long by_seam = 0, by_set = 0, by_centre = 0, left = 0;
    const std::vector<double> d_all = [&] {  // the distances once more, for the rows about what is left
      std::vector<char> set_or_seam(px.size());
      for (std::size_t q = 0; q < px.size(); ++q) set_or_seam[q] = !px[q].escaped() || seam_px[q] || (t.de[q] >= 0 && t.de[q] < 0.5) || (px[q].escaped() && t.de[q] < 0);
      return distance_to(set_or_seam, H.nx, H.ny);
    }();
    double worst_excess = 0;
    for (std::size_t v = 0; v < found.size(); ++v) {
      by_seam += found[v] == 1;
      by_set += found[v] == 2;
      by_centre += found[v] == 3;
      if (!found[v]) {
        ++left;
        const std::size_t q = t.violators[v];
        worst_excess = std::max(worst_excess, d_all[q] - 2.0 * t.de[q]);
        const Cx g0 = H.gamma(static_cast<int>(q % static_cast<std::size_t>(H.nx)), static_cast<int>(q / static_cast<std::size_t>(H.nx)));
        r.note("a pixel with nothing found: gamma, escape level, DE and d in pixels", str(g0, 8) + "; " + std::to_string(px[q].level) + "; " + str(Real(t.de[q]), 5) + "; " + str(Real(d_all[q]), 5));
      }
    }
    (void)excess;
    r.note("of those: a seam the side codes had missed is crossed within 2 DE / a parameter that does not escape / a centre (continuation along 90 rays, to the depth of the pixel)",
           with_commas(by_seam) + " / " + with_commas(by_set) + " / " + with_commas(by_centre));
    // distances are measured between pixel centres, so a boundary point can be up to a pixel nearer than its pixel
    r.truth("d <= 2 DE at every pixel that takes part: none is left over, or only by less than one pixel of the distance", left == 0 || worst_excess < 1.0,
            left == 0 ? std::string("none left over") : with_commas(left) + " left over, d - 2 DE at most " + str(Real(worst_excess), 3) + " px", "all");
  }
  // ---- d >= DE / 2 fails for p = 5/2 when d is the distance to the set alone
  {
    const DeTable s = de_table(H, px, seam_px, e.p, false);
    r.truth("d >= DE / 2, d the distance to the set alone, fails for p = 5/2", s.lower_bad > 0, with_commas(s.lower_bad) + " of " + with_commas(s.pixels) + " pixels have d < DE / 2", "fails");
  }
  // ---- and it holds for p = 2. Looked up: the window Re gamma in [-1.2, 0.8], Im gamma in [1.2, 3.1] (1200 px, 800 levels in the paper)
  {
    const Window M = Window::unrolled_plane(Real("-1.2"), Real("0.8"), Real("1.2"), Real("3.1"), nx);
    const Exponent two = Exponent::ratio(2, 1);
    const std::vector<Pixel> p2 = compute(M, power_kernel(two, Rule::Lift, 400));
    const DeTable s = de_table(M, p2, std::vector<char>(p2.size(), 0), two.p, false);
    const double share = 100.0 * static_cast<double>(s.pixels - s.lower_bad) / static_cast<double>(s.pixels);
    r.band("p = 2: share of the pixels with d >= DE / 2, in percent (paper: holds)", "100", Real(share), Real("99.9"), Real(100), "half the paper's resolution and depth");
    r.note("p = 2: pixels that take part / with d < DE / 2 / with d > 2 DE", with_commas(s.pixels) + " / " + with_commas(s.lower_bad) + " / " + with_commas(s.upper_bad));
  }
  return r.done();
}
