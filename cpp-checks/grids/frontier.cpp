// Observation 10.9 (i): the frontier of the lifted set. A window of width 0.36 about c = -0.42, p = 5/2,
// under the lift with an exact index, at 200, 1000 and 2000 levels; and the same with the digit that the lift
// reads from its index replaced by an integer hash of pixel and level.
//
// 2000 levels on 360,000 pixels is long at 256 bits; the default is 150 pixels across (--width 600 for the paper's).
#include "scores.hpp"

using namespace sd;

namespace {
std::uint64_t mix(std::uint64_t x) {  // a 64-bit integer hash (splitmix64)
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}
// the level of escape of the walk: the lift's step with the symbol fract(p k_n), 0 or 1/2, drawn from a hash
int walk_level(const Cx& gamma, std::uint64_t pixel, int levels) {
  const Real p = Real(5) / 2;
  const Real turns = gamma.im / TWO_PI(), t0 = turns - round_hd(turns);
  Real rho = gamma.re, t = t0;
  for (int n = 1; n <= levels; ++n) {
    if (rho > RHO_ESC) return n;
    const Real symbol = (mix(pixel * 0x100000001B3ULL + static_cast<std::uint64_t>(n)) & 1) ? Real(0.5) : Real(0);
    const Real theta = symbol + p * t;
    Real x = t0 - theta;
    x -= round_hd(x);
    const Cx ell = log1p_exp(Cx(gamma.re - p * rho, TWO_PI() * x));
    rho = p * rho + ell.re;
    const Real s = theta + ell.im / TWO_PI();
    t = s - round_hd(s);
  }
  return 0;
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv, 150);
  const bool full = nx == 600;
  Report r("obs:frontier (i)", "Observation 10.9 (i): the frontier of the lifted set");
  r.note("pixels across (paper: 600; default here 150), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window F = Window::c_plane(Cx(Real("-0.42"), 0), Real("0.36"), nx);
  const Exponent e = Exponent::ratio(5, 2);
  std::vector<int> lift(F.size()), walk(F.size());
  par_for(F.size(), [&](std::size_t idx) {
    const Cx g = F.gamma(static_cast<int>(idx % static_cast<std::size_t>(F.nx)), static_cast<int>(idx / static_cast<std::size_t>(F.nx)));
    Alg1 o(g, e, Rule::Lift);
    lift[idx] = run(o, 2000).level;
    walk[idx] = walk_level(g, idx, 2000);
  });
  auto share = [&](const std::vector<int>& lv, int depth) {
    long long n = 0;
    for (int v : lv) n += v > 0 && v <= depth;
    return 100.0 * static_cast<double>(n) / static_cast<double>(lv.size());
  };
  struct Row { int depth; const char* lift; const char* walk; };
  for (const Row& row : {Row{200, "42.45", "43.92"}, Row{1000, "50.15", "50.41"}, Row{2000, "52.04", "52.18"}}) {
    const double a = share(lift, row.depth), b = share(walk, row.depth);
    const Real pa(row.lift), pb(row.walk);
    if (full) r.digits("lift: share of the pixels escaped at " + std::to_string(row.depth) + " levels, in percent", row.lift, Real(a));
    else r.band("lift: share of the pixels escaped at " + std::to_string(row.depth) + " levels, in percent", row.lift, Real(a), pa - 1, pa + 1, "a 16th of the paper's pixels");
    r.band("hashed walk: the same", row.walk, Real(b), pb - Real("1.5"), pb + Real("1.5"), "my integer hash" + std::string(full ? "" : "; a 16th of the paper's pixels"));
  }
  r.truth("the escaped share of the lift keeps growing with the depth (the pictures are not converged there)", share(lift, 200) < share(lift, 1000) && share(lift, 1000) < share(lift, 2000));
  return r.done();
}
