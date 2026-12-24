// Observation 3.10: the sets M_all and M_some of p = 5/2, by exhausting the tree of branches.
//
// For p = 5/2 a node of the tree has two distinguishable children, z -> +-Pow(z, 5/2) + c. The tree is searched
// on a grid of cells of the z-plane (one representative per cell), which is the resolution of the search; it
// is a search of a finite graph, so it is done in double precision. c is in M_all if no branch leaves the disc
// of radius max(|c|, R_p), and in M_some if some infinite branch stays in it.
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <cmath>
#include <complex>
#include <unordered_map>
#include <vector>

using namespace sd;
using cd = std::complex<double>;

namespace {
const double kRp = 1.5874010519681994;
struct Sets { bool all, some; };
Sets classify(cd c, int cells = 512) {
  const double bound = std::max(std::abs(c), kRp), h = 2.0 * bound / cells;
  std::unordered_map<long long, int> id;  // cell -> node
  std::vector<cd> rep;
  std::vector<int> child[2];
  std::vector<int> stack;
  auto node_of = [&](cd z) -> int {  // -1: outside the disc (the branch escapes, Lemma 3.5 (c))
    if (std::abs(z) > bound) return -1;
    const long long ix = static_cast<long long>(std::floor((z.real() + bound) / h)), iy = static_cast<long long>(std::floor((z.imag() + bound) / h));
    const long long key = ix * 100000 + iy;
    auto it = id.find(key);
    if (it != id.end()) return it->second;
    const int n = static_cast<int>(rep.size());
    id.emplace(key, n);
    rep.push_back(z);
    child[0].push_back(-2);
    child[1].push_back(-2);
    stack.push_back(n);
    return n;
  };
  node_of(c);
  bool all = true;
  while (!stack.empty()) {
    const int n = stack.back();
    stack.pop_back();
    const cd z = rep[static_cast<std::size_t>(n)];
    const cd zp = z == 0.0 ? cd(0) : std::exp(2.5 * std::log(z));
    for (int s = 0; s < 2; ++s) {
      const int m = node_of((s ? -zp : zp) + c);
      child[s][static_cast<std::size_t>(n)] = m;
      if (m == -1) all = false;
    }
  }
  // M_some: the start survives when cells whose children all escape or die are removed, again and again
  std::vector<char> alive(rep.size(), 1);
  for (bool changed = true; changed;) {
    changed = false;
    for (std::size_t n = 0; n < rep.size(); ++n) {
      if (!alive[n]) continue;
      bool any = false;
      for (int s = 0; s < 2; ++s) {
        const int m = child[s][n];
        any = any || (m >= 0 && alive[static_cast<std::size_t>(m)]);
      }
      if (!any) {
        alive[n] = 0;
        changed = true;
      }
    }
  }
  return {all, alive[0] != 0};
}
}  // namespace

int main() {
  Report r("obs:Mall", "Observation 3.10: M_all and M_some for p = 5/2");
  const double cst = dbl(cstar(Real(5) / 2));

  // the boundary of M_all along rays: the largest radius in M_all, by bisection
  const int rays = 36, some_rays = 180;
  std::vector<double> edge_all(rays), edge_some(some_rays);
  par_for(rays, [&](std::size_t j) {
    const double th = 3.14159265358979 * static_cast<double>(j) / rays * 2.0 - 3.14159265358979 + 1e-9;
    double lo = 0.2, hi = 0.6;
    for (int it = 0; it < 22; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (classify(std::polar(mid, th)).all) lo = mid;
      else hi = mid;
    }
    edge_all[j] = lo;
  });
  // the outermost radius of M_some: 180 rays, scanned from outside in steps of 0.0025
  par_for(some_rays, [&](std::size_t j) {
    const double th = 3.14159265358979 * (static_cast<double>(j) + 0.5) / some_rays;  // the upper half: the set is symmetric
    double out = 0;
    for (double rad = 1.60; rad > 1.30 && out == 0; rad -= 0.0025)
      if (classify(std::polar(rad, th)).some) out = rad;
    edge_some[j] = out;
  });
  double amin = 10, amax = 0, smax = 0;
  for (int j = 0; j < rays; ++j) {
    amin = std::min(amin, edge_all[static_cast<std::size_t>(j)]);
    amax = std::max(amax, edge_all[static_cast<std::size_t>(j)]);

  }
  for (double v : edge_some) smax = std::max(smax, v);
  r.note("resolution of the search: 512 x 512 cells of the z-plane; 36 rays for M_all, 180 for M_some", "");
  r.band("boundary of M_all: smallest radius (paper: 0.328, c* up to the resolution)", "0.328", Real(amin), Real("0.322"), Real("0.334"), "my grid of cells");
  r.band("boundary of M_all: largest radius (paper: 0.388)", "0.388", Real(amax), Real("0.375"), Real("0.400"), "my grid of cells and my 36 rays");
  r.band("M_some reaches out to (paper: 1.49)", "1.49", Real(smax), Real("1.46"), Real("1.52"), "my grid of cells, 180 rays, steps of 0.0025");
  r.truth("M_some stops short of R_p = 1.587, and M_all contains the disc |c| <= c* = " + str(Real(cst), 4), smax < kRp && amin > cst - 0.006);
  // on the rays 0 and 120 degrees the boundary of M_all is c*
  {
    double lo = 0.2, hi = 0.6;
    for (int it = 0; it < 22; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (classify(std::polar(mid, 2.0943951023932)).all) lo = mid;
      else hi = mid;
    }
    r.band("... in the direction 120 degrees the boundary of M_all is at (paper: c* = 0.3257 up to the resolution)", "0.328", Real(lo), Real("0.322"), Real("0.334"), "my grid of cells");
  }

  // a window of width 3.6: the shares of the pixels
  const int nx = 120;
  std::vector<char> in_all(static_cast<std::size_t>(nx) * nx), in_some(in_all.size());
  par_for(in_all.size(), [&](std::size_t idx) {
    const cd c(-1.8 + 3.6 * (static_cast<double>(idx % nx) + 0.5) / nx, -1.8 + 3.6 * (static_cast<double>(idx / nx) + 0.5) / nx);
    const Sets s = classify(c, 384);
    in_all[idx] = s.all;
    in_some[idx] = s.some;
  });
  long long na = 0, ns = 0, nested = 0;
  for (std::size_t k = 0; k < in_all.size(); ++k) {
    na += in_all[k];
    ns += in_some[k];
    nested += in_all[k] && !in_some[k];
  }
  r.band("window of width 3.6: share of the pixels in M_all, in percent (paper: 3.5)", "3.5", Real(100.0 * static_cast<double>(na) / static_cast<double>(in_all.size())), Real("3.0"), Real("4.0"), "120 x 120 pixels");
  r.band("... in M_some (paper: 30.9)", "30.9", Real(100.0 * static_cast<double>(ns) / static_cast<double>(in_all.size())), Real("28.5"), Real("33.5"), "120 x 120 pixels");
  r.count("pixels in M_all and not in M_some (the sets are nested)", 0, nested);

  // the non-escaping sets of the three rules lie between the two (Corollary 3.7), at 256 bits
  r.label("cor:sandwich");
  {
    std::vector<char> bad(in_all.size(), 0);
    const Exponent e = Exponent::ratio(5, 2);
    par_for(in_all.size(), [&](std::size_t idx) {
      const Cx c(Real(-1.8 + 3.6 * (static_cast<double>(idx % nx) + 0.5) / nx), Real(-1.8 + 3.6 * (static_cast<double>(idx / nx) + 0.5) / nx));
      for (Rule rule : {Rule::Lift, Rule::Principal, Rule::CAnchored}) {
        Alg1 o(Log(c), e, rule);
        const bool escapes = run(o, 400).level > 0;
        if (in_all[idx] && escapes) bad[idx] = 1;    // every pixel of M_all is in every K
        if (!in_some[idx] && !escapes) bad[idx] = 1;  // and every K lies inside M_some
      }
    });
    long long nbad = 0;
    for (char b : bad) nbad += b;
    r.truth_band("M_all is inside, and M_some contains, the non-escaping set of each of the three rules (400 levels)", nbad == 0, with_commas(nbad) + " pixels against it", "each contains the first, lies in the second", "my grid of cells");
  }
  return r.done();
}
