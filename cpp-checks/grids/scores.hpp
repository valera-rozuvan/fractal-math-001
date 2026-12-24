// Shared by the scene programs: the command line, and one rule scored on one scene as in Table 2.
#pragma once

#include "grid.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string>

namespace sd {

// --width N: pixels across (the paper: 600). A smaller picture is faster; counts are then not compared.
inline int parse_width(int argc, char** argv, int fallback = 600) {
  for (int i = 1; i + 1 < argc; ++i)
    if (!std::strcmp(argv[i], "--width")) return std::atoi(argv[i + 1]);
  if (const char* s = std::getenv("CPPCHECKS_WIDTH")) return std::atoi(s);
  return fallback;
}

// A count of the paper against the count found here. At the paper's size the two must agree to the stated
// relative tolerance (the pixel conventions were looked up, but a count of edges still depends on the last
// bit of a borderline pixel); at another size the row is a note.
inline void compare_count(Report& r, const std::string& what, long long paper, long long computed, bool paper_size, double rel_tol) {
  if (!paper_size) {
    r.note(what + "  [not the paper's size]", with_commas(computed), with_commas(paper));
    return;
  }
  if (paper == computed) {
    r.count(what, paper, computed);
    return;
  }
  const double slack = rel_tol * static_cast<double>(paper) + 1.0;
  r.band(what, with_commas(paper), Real(static_cast<double>(computed)), Real(static_cast<double>(paper) - slack), Real(static_cast<double>(paper) + slack), "edge count, " + std::to_string(static_cast<int>(rel_tol * 100)) + " % allowed");
}

inline void compare_share(Report& r, const std::string& what, const std::string& paper_percent, double share, bool paper_size) {
  if (paper_size) r.digits(what + ", in percent", paper_percent, Real(100.0 * share));
  else r.note(what + ", in percent  [not the paper's size]", str(Real(100.0 * share), 5), paper_percent);
}

struct RuleScore {
  std::vector<Pixel> lo, hi;
  CutScore cut;
  SeamScore seam;
  double escaping = 0, trapped = 0, winding = 0;
};

inline RuleScore score(const Window& w, const PixelKernel& kernel, int seam_max_level) {
  RuleScore s;
  s.lo = compute(w, kernel);
  s.hi = compute(w.refined(), kernel);
  s.cut = cut_edges(s.lo, w.nx, w.ny, s.hi);
  s.seam = seam_edges(s.lo, w.nx, w.ny, seam_max_level, &s.cut);
  long long esc = 0, trap = 0, wind = 0;
  for (const Pixel& p : s.lo) {
    if (p.escaped()) ++esc;
    else if (p.left_band) ++wind;
    else ++trap;
  }
  s.escaping = static_cast<double>(esc) / static_cast<double>(s.lo.size());
  s.trapped = static_cast<double>(trap) / static_cast<double>(s.lo.size());
  s.winding = static_cast<double>(wind) / static_cast<double>(s.lo.size());
  return s;
}

}  // namespace sd

namespace sd {

// Exact Euclidean distance transform: for every pixel the distance, in pixels, to the nearest pixel of the
// set (mask != 0). Two passes of the lower-envelope method of Felzenszwalb and Huttenlocher.
inline std::vector<double> distance_to(const std::vector<char>& mask, int nx, int ny) {
  const double inf = 1e30;
  auto pass = [&](const std::vector<double>& f, int n, std::vector<double>& d) {  // 1-D squared distance transform
    std::vector<int> v(static_cast<std::size_t>(n));
    std::vector<double> z(static_cast<std::size_t>(n) + 1);
    int k = 0;
    v[0] = 0;
    z[0] = -inf;
    z[1] = inf;
    for (int q = 1; q < n; ++q) {
      double s;
      for (;;) {
        const int p = v[static_cast<std::size_t>(k)];
        s = ((f[static_cast<std::size_t>(q)] + static_cast<double>(q) * q) - (f[static_cast<std::size_t>(p)] + static_cast<double>(p) * p)) / (2.0 * (q - p));
        if (s > z[static_cast<std::size_t>(k)] || k == 0) break;
        --k;
      }
      if (s <= z[static_cast<std::size_t>(k)]) {  // k == 0 and the new parabola is below everywhere
        v[0] = q;
        z[0] = -inf;
        z[1] = inf;
        continue;
      }
      ++k;
      v[static_cast<std::size_t>(k)] = q;
      z[static_cast<std::size_t>(k)] = s;
      z[static_cast<std::size_t>(k) + 1] = inf;
    }
    k = 0;
    for (int q = 0; q < n; ++q) {
      while (z[static_cast<std::size_t>(k) + 1] < q) ++k;
      const int p = v[static_cast<std::size_t>(k)];
      d[static_cast<std::size_t>(q)] = static_cast<double>(q - p) * (q - p) + f[static_cast<std::size_t>(p)];
    }
  };
  std::vector<double> g(mask.size());
  std::vector<double> f(static_cast<std::size_t>(std::max(nx, ny))), d(f.size());
  for (int i = 0; i < nx; ++i) {  // columns
    for (int j = 0; j < ny; ++j) f[static_cast<std::size_t>(j)] = mask[static_cast<std::size_t>(j) * nx + i] ? 0.0 : inf;
    pass(f, ny, d);
    for (int j = 0; j < ny; ++j) g[static_cast<std::size_t>(j) * nx + i] = d[static_cast<std::size_t>(j)];
  }
  for (int j = 0; j < ny; ++j) {  // rows
    for (int i = 0; i < nx; ++i) f[static_cast<std::size_t>(i)] = g[static_cast<std::size_t>(j) * nx + i];
    pass(f, nx, d);
    for (int i = 0; i < nx; ++i) g[static_cast<std::size_t>(j) * nx + i] = std::sqrt(d[static_cast<std::size_t>(i)]);
  }
  return g;
}

}  // namespace sd
