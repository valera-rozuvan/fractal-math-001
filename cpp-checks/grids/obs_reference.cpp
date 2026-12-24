// Observation 7.5 (i): the two reference forms against the reference's branch continued along the straight
// segment, on a sample of the pixels of scene W. The exterior reference is 0.5012 + 2.1978 i (stated).
//
// The paper samples every third pixel and traces the seams on the pixel grid. Here the seams of a form are
// detected exactly (the form is compared with its own continuation, step by step along the segment), on a
// sparser sample: every 50th pixel by default (--width sets the number of sampled columns, 12 by default).
#include "continuation.hpp"
#include "scores.hpp"

#include <atomic>

using namespace sd;

namespace {
std::vector<Cx> form_orbit(const Cx& gamma, const Real& p, const std::vector<Cx>& wref, bool log_form) {
  std::vector<Cx> w = {gamma};
  for (std::size_t n = 0; n + 1 < wref.size(); ++n) {
    const Cx pw = p * w.back(), ell = log1p_exp(gamma - pw);
    if (log_form) {
      const Cx Lref = wref[n + 1] - p * wref[n];
      w.push_back(pw + Cx(ell.re, Lref.im + wrap(ell.im - Lref.im)));
    } else {
      const Cx u = pw + ell;
      w.push_back(Cx(u.re, wref[n + 1].im + wrap(u.im - wref[n + 1].im)));
    }
  }
  return w;
}
// the first level at which two orbits differ (0: none up to the level given)
int first_difference(const std::vector<Cx>& a, const std::vector<Cx>& b, int upto) {
  for (int n = 1; n <= upto; ++n)
    if (abs(a[static_cast<std::size_t>(n - 1)] - b[static_cast<std::size_t>(n - 1)]) > Real("1e-20")) return n;
  return 0;
}
}  // namespace

int main(int argc, char** argv) {
  const int cols = parse_width(argc, argv, 12);
  Report r("obs:reference (i)", "Observation 7.5 (i): reference forms against continuation along the segment");
  const Window W = scene('W', 600);
  const Real p = Real(5) / 2;
  // The paper prints the reference as 0.5012 + 2.1978 i. Looked up: it is the centre of the pixel (577, 391).
  const Cx gref = W.gamma(577, 391);
  const int N = 12;
  const std::vector<Cx> wref = lift_orbit(gref, p, N);
  const int stride = 600 / cols, rows = W.ny / stride;
  r.note("sampled pixels of scene W (paper: every third pixel, 51,783), levels, threads", std::to_string(cols * rows) + ", " + std::to_string(N) + ", " + std::to_string(thread_count()));

  struct Tally { std::atomic<long long> clean{0}, clean_equal{0}, crossed{0}, crossed_equal{0}; };
  Tally tally[2];
  std::atomic<long long> evaluations{0};
  par_for(static_cast<std::size_t>(cols) * rows, [&](std::size_t idx) {
    const int i = stride / 2 + stride * static_cast<int>(idx % static_cast<std::size_t>(cols)), j = stride / 2 + stride * static_cast<int>(idx / static_cast<std::size_t>(cols));
    const Cx target = W.gamma(i, j);
    const Continuation k(p, N, Real(0.25));
    const int pieces = 96;
    for (int f = 0; f < 2; ++f) {
      Branch cont = k.lift(gref);
      std::vector<Cx> prev = form_orbit(gref, p, wref, f == 1);
      int lowest_seam = 0;  // the lowest level of a seam of the form that the segment crosses
      bool broken = false;
      for (int s = 1; s <= pieces && !broken; ++s) {
        const Cx g = gref + (target - gref) * (Real(s) / pieces);
        Branch from;
        from.gamma = gref + (target - gref) * (Real(s - 1) / pieces);
        from.w = prev;
        for (int n = 1; n < N; ++n) from.L.push_back(prev[static_cast<std::size_t>(n)] - p * prev[static_cast<std::size_t>(n - 1)]);
        try {
          if (f == 0) evaluations += 2 * k.move(cont, g);
          else k.move(cont, g);
          k.move(from, g);
        } catch (const std::exception&) {
          broken = true;
          break;
        }
        const std::vector<Cx> here = form_orbit(g, p, wref, f == 1);
        const int d = first_difference(here, from.w, N);
        if (d && (!lowest_seam || d < lowest_seam)) lowest_seam = d;
        prev = here;
      }
      if (broken) continue;
      // the levels the pixel uses: up to the escape of its orbit under the form
      int use = N;
      for (int n = 1; n <= N; ++n)
        if (prev[static_cast<std::size_t>(n - 1)].re > RHO_ESC) { use = n; break; }
      const bool crossed = lowest_seam && lowest_seam <= use;
      const bool equal = first_difference(prev, cont.w, use) == 0;
      if (crossed) { ++tally[f].crossed; if (equal) ++tally[f].crossed_equal; }
      else { ++tally[f].clean; if (equal) ++tally[f].clean_equal; }
    }
  });
  for (int f = 0; f < 2; ++f) {
    const std::string name = f == 0 ? "z-form" : "log-form";
    const long long all = tally[f].clean + tally[f].crossed;
    r.truth(name + ": it is the continued branch on every sampled pixel whose segment crosses none of its seams (Proposition 7.4 (b))",
            tally[f].clean_equal == tally[f].clean, with_commas(tally[f].clean_equal) + " of " + with_commas(tally[f].clean), f == 0 ? "233 of 233" : "12,765 of 12,844");
    r.note(name + ": and on this many of the others (a segment can cross a seam twice)", with_commas(tally[f].crossed_equal) + " of " + with_commas(tally[f].crossed), f == 0 ? "25 of 51,550" : "26 of 38,939");
    const double share = 100.0 * static_cast<double>(tally[f].clean) / static_cast<double>(all);
    if (f == 0) r.band(name + ": share of the window whose segment crosses none of its seams, in percent (paper: 0.4)", "0.4", Real(share), Real(0), Real("1.5"), "a sparse sample; seams detected exactly, levels up to 12");
    else r.band(name + ": the same (paper: 24)", "24", Real(share), Real(17), Real(31), "a sparse sample; seams detected exactly, levels up to 12");
  }
  r.note("orbit evaluations per pixel for the continuation along the segment (paper: 1,281, to 28 levels)", str(Real(static_cast<double>(evaluations) / static_cast<double>(cols * rows)), 4), "1,281");

  // the classical criterion |delta_n| < |z_n^ref| for all n, on every pixel of the window.
  // Looked up: the paper's 0.13 % is the region around the reference, the connected piece that contains it,
  // and the criterion is tested at every level before the pixel escapes, the reference orbit being continued
  // past its own escape.
  {
    std::vector<char> holds(W.size(), 0);
    const std::vector<Cx> wr = lift_orbit(gref, p, 28);  // the reference escapes at level 7 and is iterated on
    par_for(W.size(), [&](std::size_t idx) {
      const Cx g = W.gamma(static_cast<int>(idx % static_cast<std::size_t>(W.nx)), static_cast<int>(idx / static_cast<std::size_t>(W.nx)));
      const std::vector<Cx> w = form_orbit(g, p, wr, false);
      bool ok = true;
      for (std::size_t n = 0; n < w.size() && ok; ++n) {
        if (w[n].re > RHO_ESC) break;  // the pixel has escaped
        const Cx eps = w[n] - wr[n];
        ok = eps.re < 50 && abs(exp(eps) - Cx(1, 0)) < 1;  // |z_n - z_n^ref| < |z_n^ref|
      }
      holds[idx] = ok;
    });
    long long everywhere = 0;
    for (char h : holds) everywhere += h;
    // flood fill from the pixel of the reference
    const int i0 = static_cast<int>(dbl(floor((gref.re - W.x0) / W.dx))), j0 = static_cast<int>(dbl(floor((gref.im - W.y0) / W.dy)));
    std::vector<std::size_t> stack = {W.at(i0, j0)};
    std::vector<char> seen(W.size(), 0);
    long long piece = 0;
    if (holds[stack[0]]) seen[stack[0]] = 1;
    else stack.clear();
    while (!stack.empty()) {
      const std::size_t q = stack.back();
      stack.pop_back();
      ++piece;
      const int i = static_cast<int>(q % static_cast<std::size_t>(W.nx)), j = static_cast<int>(q / static_cast<std::size_t>(W.nx));
      const int di[4] = {1, -1, 0, 0}, dj[4] = {0, 0, 1, -1};
      for (int d = 0; d < 4; ++d) {
        const int a = i + di[d], b = j + dj[d];
        if (a < 0 || b < 0 || a >= W.nx || b >= W.ny) continue;
        const std::size_t t = W.at(a, b);
        if (holds[t] && !seen[t]) {
          seen[t] = 1;
          stack.push_back(t);
        }
      }
    }
    r.band("share of the window around the reference on which |delta_n| < |z_n^ref| for all n, in percent (paper: 0.13)", "0.13",
           Real(100.0 * static_cast<double>(piece) / static_cast<double>(W.size())), Real("0.05"), Real("0.40"), "every level before the pixel escapes; the paper does not say which levels count");
    r.note("... pixels in that piece (paper: 619) / pixels of the whole window that meet the criterion", with_commas(piece) + " / " + with_commas(everywhere), "619");
  }
  return r.done();
}
