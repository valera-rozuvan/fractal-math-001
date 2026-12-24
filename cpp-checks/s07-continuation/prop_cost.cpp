// Proposition 7.1 (the cost of passing a centre) and Proposition 7.2 (seam edges of a propagated branch).
#include "continuation.hpp"
#include "newton.hpp"
#include "orbit.hpp"
#include "report.hpp"

#include <functional>
#include <map>
#include <set>

using namespace sd;

int main() {
  Report r("prop:cost", "Propositions 7.1 and 7.2: continuation past a centre, and along a spanning tree");
  const Real p52 = Real(5) / 2;
  const Cx g0(0, 2 * PI() / 3);  // the centre of level 2

  // 7.1: near a centre of level m with a simple zero, dL_m/dgamma = -p/(gamma - gamma*) + O(1)
  Cx g3(Real("0.37"), Real("1.94"));  // a centre of level 3 of the lift, polished by Newton
  Real res;
  const bool found3 = newton_centre_lift(g3, p52, 3, &res) && res < pow2(-(BITS - 60));
  r.truth("a centre of level 3 of the lift near 0.37 + 1.94i (Newton, 256 bits)", found3, str(g3, 12));
  Real worst_pole = 0, worst_rmax = 0;
  for (int m = 2; m <= 3; ++m) {
    const Cx centre = m == 2 ? g0 : g3;
    const Continuation k(p52, m + 1);
    for (const Real& delta : {Real("1e-8"), Real("1e-16"), Real("1e-24")})
      for (int s = 0; s < 8; ++s) {
        const Cx off = delta * cis(TWO_PI() * (s + Real("0.3")) / 8);
        const Branch b = k.lift(centre + off);
        const Cx dLm = k.dL(b)[static_cast<std::size_t>(m - 1)];  // dL_m / dgamma
        worst_pole = rmax(worst_pole, abs(dLm * off + Cx(p52, 0)) / delta);
        worst_rmax = rmax(worst_rmax, bmp::abs(delta * k.max_dL(b) - p52) / delta);
      }
  }
  r.below("|(gamma - gamma*) dL_m/dgamma + p| / |gamma - gamma*| at 1e-8, 1e-16, 1e-24 (the O(1) term), m = 2, 3", worst_pole, Real(20));
  r.label("obs:propagation (v)");
  r.below("r max_n |dL_n/dgamma| -> p at the distance r from a centre: |.. - p| / r", worst_rmax, Real(20));

  // the number of steps of a path of length h that passes the centre at the distance delta
  r.label("prop:cost");
  {
    const Continuation k(p52, 4, Real(0.125));
    std::vector<long> steps;
    for (const Real& delta : {Real("1e-3"), Real("1e-6"), Real("1e-9"), Real("1e-12")}) {
      Branch b = k.lift(g0 + Cx(Real("-0.1"), delta));
      steps.push_back(k.move(b, g0 + Cx(Real("0.1"), delta)));
    }
    const double d1 = static_cast<double>(steps[1] - steps[0]), d2 = static_cast<double>(steps[2] - steps[1]), d3 = static_cast<double>(steps[3] - steps[2]);
    r.note("steps for a segment of length 0.2 passing at the distance 1e-3, 1e-6, 1e-9, 1e-12 (tolerance 1/8)",
           std::to_string(steps[0]) + ", " + std::to_string(steps[1]) + ", " + std::to_string(steps[2]) + ", " + std::to_string(steps[3]));
    r.truth("the count grows by the same amount per factor 1000: logarithmic in h/delta, not like h/delta", std::abs(d2 / d1 - 1) < 0.1 && std::abs(d3 / d2 - 1) < 0.1);
    // the proposition's order of magnitude: (2p/tol) ln(h/delta); the measured growth per e-fold
    const Real per_efold = Real(d2) / log(Real(1000));
    r.note("steps per e-fold of h/delta, in units of 2p/tol = 40", str(per_efold / (2 * p52 / Real(0.125)), 3));
  }

  // ---- 7.2: a branch propagated along a spanning tree of a grid around the centre gamma_0
  r.label("prop:forest");
  const int n = 8;  // 8 x 8 nodes, the centre in the middle of the central cell
  const Real h("0.01");
  const Continuation k(p52, 5);
  auto node = [&](int i, int j) { return g0 + Cx((i - Real("3.5")) * h, (j - Real("3.5")) * h); };
  auto same = [](const Branch& a, const Branch& b) {
    Real d = 0;
    for (std::size_t m = 0; m < a.w.size(); ++m) d = rmax(d, abs(a.w[m] - b.w[m]));
    return d < Real("1e-30");
  };
  std::vector<std::set<std::pair<int, int>>> slit_sets;
  for (int tree = 0; tree < 2; ++tree) {  // 0: along the bottom row, then up every column; 1: up the left column, then along every row
    std::vector<Branch> store(static_cast<std::size_t>(n * n));
    std::set<std::pair<int, int>> tree_edges;  // an edge is the pair of its node numbers, smaller first
    auto id = [&](int i, int j) { return j * n + i; };
    store[0] = k.lift(node(0, 0));
    auto grow = [&](int i0, int j0, int i1, int j1) {
      Branch b = store[static_cast<std::size_t>(id(i0, j0))];
      k.move(b, node(i1, j1));
      store[static_cast<std::size_t>(id(i1, j1))] = b;
      tree_edges.insert({std::min(id(i0, j0), id(i1, j1)), std::max(id(i0, j0), id(i1, j1))});
    };
    if (tree == 0) {
      for (int i = 1; i < n; ++i) grow(i - 1, 0, i, 0);
      for (int i = 0; i < n; ++i)
        for (int j = 1; j < n; ++j) grow(i, j - 1, i, j);
    } else {
      for (int j = 1; j < n; ++j) grow(0, j - 1, 0, j);
      for (int j = 0; j < n; ++j)
        for (int i = 1; i < n; ++i) grow(i - 1, j, i, j);
    }
    // an edge is a seam edge if the branch stored at one end, continued along the edge, is not the branch at the other
    std::set<std::pair<int, int>> seam;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i)
        for (int dir = 0; dir < 2; ++dir) {
          const int i1 = i + (dir == 0), j1 = j + (dir == 1);
          if (i1 >= n || j1 >= n) continue;
          Branch b = store[static_cast<std::size_t>(id(i, j))];
          k.move(b, node(i1, j1));
          if (!same(b, store[static_cast<std::size_t>(id(i1, j1))])) seam.insert({id(i, j), id(i1, j1)});
        }
    bool none_on_tree = true;
    for (const auto& e : seam) none_on_tree = none_on_tree && !tree_edges.count(e);
    // every closed loop of grid edges around the centre: the four square rings about the central cell
    bool every_ring = true;
    for (int ring = 0; ring < 4; ++ring) {
      const int lo = 3 - ring, hi = 4 + ring;
      bool has = false;
      for (int t = lo; t < hi; ++t) {
        has = has || seam.count({id(t, lo), id(t + 1, lo)}) || seam.count({id(t, hi), id(t + 1, hi)});
        has = has || seam.count({id(lo, t), id(lo, t + 1)}) || seam.count({id(hi, t), id(hi, t + 1)});
      }
      every_ring = every_ring && has;
    }
    const std::string name = tree == 0 ? "tree A (bottom row, then up the columns)" : "tree B (left column, then along the rows)";
    r.truth(name + ": no seam edge is a tree edge", none_on_tree, std::to_string(seam.size()) + " seam edges");
    r.truth(name + ": each of the four rings around the centre contains a seam edge", every_ring);
    slit_sets.push_back(seam);
  }
  r.truth("the two trees put their slits on different edges: the tree decides where the slit goes", slit_sets[0] != slit_sets[1]);
  return r.done();
}
