// Observation 7.3 (ii), (iii) for one order of visit: rays from infinity. Every row of scene W is marched from
// its right end, where |c| > R_p and the lift is the continuation from infinity, to the left, the branch being
// continued from pixel to pixel in sub-steps (28 levels, as in the paper; the pointwise lift beyond).
//
// The default is 200 pixels across (--width 600 for the paper's size).
#include "continuation.hpp"
#include "scores.hpp"

#include <atomic>

using namespace sd;

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv, 200);
  const bool full = nx == 600;
  Report r("obs:propagation", "Observation 7.3: rays from infinity on scene W");
  r.note("pixels across (paper: 600; default here 200), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window W = scene('W', nx);
  const Real p = Real(5) / 2;
  const Exponent e = Exponent::ratio(5, 2);
  const int continued = 28, levels = 200;

  std::vector<int> level(W.size(), 0);
  std::vector<char> state(W.size(), 0);  // 1: before the row's first seam, on the lift; 2: behind it, another branch; 3: behind it, on the lift again; 4: before it, not the lift
  std::atomic<long long> steps{0}, broken{0};
  par_for(static_cast<std::size_t>(W.ny), [&](std::size_t j) {
    const Continuation k(p, continued, Real(0.25));
    Branch b = k.lift(W.gamma(W.nx - 1, static_cast<int>(j)));
    bool parted = false, dead = false;
    for (int i = W.nx - 1; i >= 0; --i) {
      const Cx g = W.gamma(i, static_cast<int>(j));
      const std::size_t idx = W.at(i, static_cast<int>(j));
      if (!dead && i < W.nx - 1) {
        try {
          steps += k.move(b, g);
        } catch (const std::exception&) {
          dead = true;  // the row runs into a centre: the rest of it is left out
          ++broken;
        }
      }
      if (dead) continue;
      const Branch lift = k.lift(g);
      // the branch is the lift's when the levels in use agree: up to the escape of the continued orbit
      bool same = true;
      int esc = 0;
      for (int n = 1; n <= continued; ++n) {
        if (same && abs(b.w[static_cast<std::size_t>(n - 1)] - lift.w[static_cast<std::size_t>(n - 1)]) > Real("1e-20")) same = false;
        if (b.w[static_cast<std::size_t>(n - 1)].re > RHO_ESC) { esc = n; break; }
      }
      if (!same) parted = true;
      state[idx] = parted ? (same ? 3 : 2) : (same ? 1 : 4);
      if (!esc) {  // beyond the continued levels the pointwise lift takes over, from the state w_28 of the branch
        const Cx w = b.w[static_cast<std::size_t>(continued - 1)];
        const Real turns = w.im / TWO_PI(), kk = round_hd(turns);
        Alg1 o(g, e, Rule::Lift);
        o.n = continued;
        o.rho = w.re;
        o.k = to_int(kk);
        o.t = turns - kk;
        esc = run(o, levels).level;
      }
      level[idx] = esc;
    }
  });
  long long before = 0, behind = 0, behind_lift = 0, done = 0, escaped = 0;
  for (std::size_t q = 0; q < W.size(); ++q) {
    if (!state[q]) continue;
    ++done;
    escaped += level[q] > 0;
    before += state[q] == 1;
    behind += state[q] == 2 || state[q] == 3;
    behind_lift += state[q] == 3;
  }
  r.note("rows that ran into a centre and were cut short", with_commas(broken));
  compare_count(r, "(ii) pixels before their row's first seam of the lift: the ray carries the lift on all of them", 241134, before, full, 0.02);
  compare_count(r, "(ii) pixels behind it", 229866, behind, full, 0.02);
  r.truth_band("(ii) ... on all of which the ray carries another branch", behind_lift == 0, with_commas(behind_lift) + " are on the lift again", "all 229,866", "levels in use, compared to 1e-20");
  r.note("(ii) share of the pixels before the first seam, in percent (paper: 51.2)", str(Real(100.0 * static_cast<double>(before) / static_cast<double>(done)), 4), "51.2");
  const double share = static_cast<double>(escaped) / static_cast<double>(done);
  if (full) r.digits("(iii) share of the window that escapes along rays from infinity, in percent", "99.8", Real(100 * share));
  else r.band("(iii) share of the window that escapes along rays from infinity, in percent", "99.8", Real(100 * share), Real("99.3"), Real(100), "a smaller picture than the paper's");
  r.note("accepted sub-steps per pixel (the paper counts 6.6 orbit evaluations per pixel)", str(Real(static_cast<double>(steps) / static_cast<double>(done)), 3));
  return r.done();
}
