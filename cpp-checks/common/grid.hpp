// Pictures: a rule evaluated on a grid of parameters (Section 2.3), and the two scores of Appendix A.
//
// Conventions looked up in the notebook's library, because the paper does not state them (README, lookups):
// pixel centres at (i + 1/2) dx with row 0 at the bottom; the fine grid is the exact 2 x refinement;
// the roughness window is the 12 x 12 fine pixels at offsets -6 .. +5, edges replicated, and the share is
// taken among the escaped fine pixels and averaged over the four fine pixels of a coarse pixel; a side
// code is +1 / -1 where the logarithm in question has |Im| > pi/2 (sign of Im), and 0 from escape on.
#pragma once

#include "mp.hpp"
#include "orbit.hpp"

#include <cstdint>
#include <functional>
#include <vector>

namespace sd {

struct Window {
  bool unrolled = false;  // true: the grid holds gamma; false: it holds c and gamma = Log c
  Real x0, y0, dx, dy;
  int nx = 0, ny = 0;

  static Window c_plane(const Cx& centre, const Real& width, int nx, int ny = 0);
  static Window unrolled_plane(const Real& x0, const Real& x1, const Real& y0, const Real& y1, int nx, int ny = 0);
  Cx point(int i, int j) const;  // the grid value at pixel (i, j): c or gamma
  Cx gamma(int i, int j) const;  // gamma of the pixel on the sheet the chart shows
  Window refined() const;        // exactly twice the resolution
  std::size_t size() const { return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny); }
  std::size_t at(int i, int j) const { return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i); }
};

// The scenes of Section 2.3 at nx pixels across (600 in the paper): 'A', 'B', 'C', 'D', 'W'.
Window scene(char name, int nx = 600);
int scene_levels(char name);

struct Pixel {
  int level = 0;                         // level of escape, 0 = not escaped
  double mu = 0;                         // smooth count (meaningful if level > 0)
  int left_band = 0;                     // lift: first level with |Theta| > pi/(p-1), 0 = never
  std::uint64_t plus = 0, minus = 0;     // side codes: bit n-1 set = code +1 / -1 at level n (n <= 64)
  double aux[3] = {0, 0, 0};             // free for the kernel of a program
  bool escaped() const { return level > 0; }
};

using PixelKernel = std::function<Pixel(const Cx& gamma)>;

// z -> z^p + c under one of the three pointwise rules, by Algorithm 1, with side codes
PixelKernel power_kernel(const Exponent& e, Rule rule, int levels);
std::vector<Pixel> compute(const Window& w, const PixelKernel& kernel);  // multithreaded

// ---------------------------------------------------------------- cut edges (Appendix A)
struct CutScore {
  long long cut_edges = 0, exterior_edges = 0, eligible_edges = 0, candidate_edges = 0;
  std::vector<char> cut_h, cut_v;  // per coarse edge: (j, i)-(j, i+1) at j*nx+i, (j, i)-(j+1, i) at j*nx+i
  std::vector<char> eligible;      // per coarse pixel
};
// lo: nx x ny pixels, hi: the same window at twice the resolution. rough_max < 0 switches eligibility off.
CutScore cut_edges(const std::vector<Pixel>& lo, int nx, int ny, const std::vector<Pixel>& hi,
                   double j_min = 0.25, double persist = 0.7, double rough_max = 0.25, int rough_win = 12);

// ---------------------------------------------------------------- seam edges by side codes (Appendix A)
struct SeamScore {
  long long seam_edges = 0;            // between escaping pixels, first level <= max_level
  long long resolved = 0, seen = 0;    // of those: both pixels eligible; and a cut edge
  std::vector<int> level_h, level_v;   // first level with opposite codes, 0 = none (all pixel pairs)
};
SeamScore seam_edges(const std::vector<Pixel>& lo, int nx, int ny, int max_level, const CutScore* cuts = nullptr);

}  // namespace sd
