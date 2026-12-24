#include "grid.hpp"

#include "parallel.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace sd {

// ---------------------------------------------------------------- windows
Window Window::c_plane(const Cx& centre, const Real& width, int nx_, int ny_) {
  Window w;
  w.unrolled = false;
  w.nx = nx_;
  w.ny = ny_ > 0 ? ny_ : nx_;
  w.dx = width / nx_;
  w.dy = w.dx;
  w.x0 = centre.re - width / 2;
  w.y0 = centre.im - w.dy * w.ny / 2;
  return w;
}
Window Window::unrolled_plane(const Real& x0_, const Real& x1_, const Real& y0_, const Real& y1_, int nx_, int ny_) {
  Window w;
  w.unrolled = true;
  w.nx = nx_;
  w.dx = (x1_ - x0_) / nx_;
  w.ny = ny_ > 0 ? ny_ : static_cast<int>(dbl(round_hd((y1_ - y0_) / w.dx)));
  w.dy = (y1_ - y0_) / w.ny;
  w.x0 = x0_;
  w.y0 = y0_;
  return w;
}
Cx Window::point(int i, int j) const { return Cx(x0 + (Real(i) + Real(0.5)) * dx, y0 + (Real(j) + Real(0.5)) * dy); }
Cx Window::gamma(int i, int j) const { return unrolled ? point(i, j) : Log(point(i, j)); }
Window Window::refined() const {
  Window w = *this;
  w.nx = 2 * nx;
  w.ny = 2 * ny;
  w.dx = dx / 2;
  w.dy = dy / 2;
  return w;
}

Window scene(char name, int nx) {
  switch (name) {
    case 'A': return Window::c_plane(Cx(0, 0), Real(4), nx);
    case 'B': return Window::c_plane(Cx(Real("-0.15"), Real("1.10")), Real("0.5"), nx);
    case 'C': {
      // 600 x 3770 in the paper; the height scales with nx so that 2 nx is the exact refinement
      const int ny600 = static_cast<int>(dbl(round_hd(8 * PI() / (Real(4) / 600))));
      return Window::unrolled_plane(Real("-2.5"), Real("1.5"), -PI(), 7 * PI(), nx, ny600 * nx / 600);
    }
    case 'D': return Window::c_plane(Cx(0, 0), Real(8), nx);
    case 'W': {
      const int ny600 = static_cast<int>(dbl(round_hd(Real("1.7") / (Real("1.3") / 600))));  // 785
      return Window::unrolled_plane(Real("-0.75"), Real("0.55"), Real("1.35"), Real("3.05"), nx, ny600 * nx / 600);
    }
    default: throw std::runtime_error("unknown scene");
  }
}
int scene_levels(char name) { return name == 'B' ? 300 : 200; }

// ---------------------------------------------------------------- kernels
PixelKernel power_kernel(const Exponent& e, Rule rule, int levels) {
  return [e, rule, levels](const Cx& gamma) {
    Pixel px;
    Alg1 o(gamma, e, rule);
    const Real quarter(0.25);
    const Real half_pi = PI() / 2;
    while (o.n <= levels) {
      if (!px.left_band && o.outside_band()) px.left_band = o.n;
      if (o.escaped()) {
        px.level = o.n;
        px.mu = dbl(o.mu());
        if (rule == Rule::CAnchored && o.n <= 64) {  // the side of Log(z_n / c) at the level of escape itself
          const Real x = o.t - o.t0(), tau = x - round_hd(x);
          px.aux[0] = bmp::abs(tau) > quarter ? (tau >= 0 ? 1.0 : -1.0) : 0.0;
        }
        break;
      }
      if (o.n <= 64) {  // the side code of level n: on which side of its cut the logarithm lies
        int code = 0;
        if (rule == Rule::Lift) {
          if (o.n >= 2 && bmp::abs(o.ell.im) > half_pi) code = o.ell.im >= 0 ? 1 : -1;  // Log(1 + X_{n-1})
        } else if (rule == Rule::Principal) {
          if (bmp::abs(o.t) > quarter) code = o.t >= 0 ? 1 : -1;                         // Log z_n
        } else {
          const Real x = o.t - o.t0();                                                   // Log(z_n / c), in turns
          const Real tau = x - round_hd(x);
          if (bmp::abs(tau) > quarter) code = tau >= 0 ? 1 : -1;
        }
        if (code > 0) px.plus |= std::uint64_t(1) << (o.n - 1);
        if (code < 0) px.minus |= std::uint64_t(1) << (o.n - 1);
      }
      if (o.n == levels) {  // the state at the last level, for an orbit that has not escaped
        px.aux[0] = dbl(o.rho);                                           // rho_N
        px.aux[1] = dbl(TWO_PI() * o.turns() / pow(e.p, levels - 1));     // Im B = Theta_N / p^{N-1}
        px.aux[2] = dbl(o.t);                                             // the angle of z_N in turns
      }
      o.step();
    }
    return px;
  };
}

std::vector<Pixel> compute(const Window& w, const PixelKernel& kernel) {
  std::vector<Pixel> out(w.size());
  par_for(w.size(), [&](std::size_t idx) {
    const int j = static_cast<int>(idx / static_cast<std::size_t>(w.nx));
    const int i = static_cast<int>(idx % static_cast<std::size_t>(w.nx));
    out[idx] = kernel(w.gamma(i, j));
  });
  return out;
}

// ---------------------------------------------------------------- cut edges
namespace {
const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

// sum of v over the window [i-6, i+5] x [j-6, j+5] (for win = 12), edges replicated
std::vector<double> box_sum(const std::vector<double>& v, int W, int H, int win) {
  const int a = win / 2, b = win - a - 1;
  std::vector<double> tmp(v.size()), out(v.size());
  auto clampi = [](int x, int n) { return x < 0 ? 0 : (x >= n ? n - 1 : x); };
  for (int j = 0; j < H; ++j)
    for (int i = 0; i < W; ++i) {
      double s = 0;
      for (int k = -a; k <= b; ++k) s += v[static_cast<std::size_t>(j) * W + clampi(i + k, W)];
      tmp[static_cast<std::size_t>(j) * W + i] = s;
    }
  for (int j = 0; j < H; ++j)
    for (int i = 0; i < W; ++i) {
      double s = 0;
      for (int k = -a; k <= b; ++k) s += tmp[static_cast<std::size_t>(clampi(j + k, H)) * W + i];
      out[static_cast<std::size_t>(j) * W + i] = s;
    }
  return out;
}

// roughness per coarse pixel from the fine field
std::vector<double> roughness(const std::vector<double>& mu, int W, int H, double tau, int win) {
  std::vector<double> rough(mu.size(), 0.0), esc(mu.size(), 0.0);
  auto jump = [&](std::size_t p, std::size_t q) {
    const double d = std::fabs(mu[q] - mu[p]);
    return std::isnan(d) ? Inf : d;
  };
  for (int j = 0; j < H; ++j)
    for (int i = 0; i < W; ++i) {
      const std::size_t p = static_cast<std::size_t>(j) * W + i;
      if (std::isnan(mu[p])) continue;
      esc[p] = 1.0;
      const int ii = i < W - 1 ? i : W - 2;  // the last column has no right neighbour: it takes the jump before it
      const int jj = j < H - 1 ? j : H - 2;
      const double jr = jump(static_cast<std::size_t>(j) * W + ii, static_cast<std::size_t>(j) * W + ii + 1);
      const double ju = jump(static_cast<std::size_t>(jj) * W + i, static_cast<std::size_t>(jj + 1) * W + i);
      if (jr > tau || ju > tau) rough[p] = 1.0;
    }
  const std::vector<double> num = box_sum(rough, W, H, win), den = box_sum(esc, W, H, win);
  std::vector<double> out(static_cast<std::size_t>(W / 2) * (H / 2));
  for (int j = 0; j < H / 2; ++j)
    for (int i = 0; i < W / 2; ++i) {
      double s = 0;
      for (int b = 0; b < 2; ++b)
        for (int a = 0; a < 2; ++a) {
          const std::size_t p = static_cast<std::size_t>(2 * j + b) * W + (2 * i + a);
          s += den[p] > 1e-12 ? num[p] / den[p] : 1.0;
        }
      out[static_cast<std::size_t>(j) * (W / 2) + i] = 0.25 * s;
    }
  return out;
}

// one direction: edges (j, i)-(j, i+1) of the coarse field lo (nx x ny) with fine field hi (2nx x 2ny)
void cut_one_direction(const std::vector<double>& lo, int nx, int ny, const std::vector<double>& hi,
                       const std::vector<char>& good, double j_min, double persist, std::vector<char>& cut,
                       long long counts[4]) {
  const int W = 2 * nx;
  cut.assign(static_cast<std::size_t>(nx) * ny, 0);
  auto fine = [&](int r, int k) { return hi[static_cast<std::size_t>(r) * W + k]; };
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i + 1 < nx; ++i) {
      const std::size_t p = static_cast<std::size_t>(j) * nx + i;
      const double J = std::fabs(lo[p] - lo[p + 1]);
      if (std::isnan(J)) continue;
      ++counts[1];
      if (!(good[p] && good[p + 1])) continue;
      ++counts[2];
      if (!(J > j_min)) continue;
      ++counts[3];
      double m = NaN;  // the largest fine jump in the 2 x 4 block under the two coarse pixels
      auto take = [&](double d) {
        if (!std::isnan(d) && (std::isnan(m) || d > m)) m = d;
      };
      for (int r = 2 * j; r <= 2 * j + 1; ++r)
        for (int k = 2 * i; k <= 2 * i + 2; ++k) take(std::fabs(fine(r, k + 1) - fine(r, k)));
      for (int k = 2 * i; k <= 2 * i + 3; ++k) take(std::fabs(fine(2 * j + 1, k) - fine(2 * j, k)));
      if (m > persist * J) {
        cut[p] = 1;
        ++counts[0];
      }
    }
}

std::vector<double> transpose(const std::vector<double>& v, int W, int H) {
  std::vector<double> t(v.size());
  for (int j = 0; j < H; ++j)
    for (int i = 0; i < W; ++i) t[static_cast<std::size_t>(i) * H + j] = v[static_cast<std::size_t>(j) * W + i];
  return t;
}
}  // namespace

CutScore cut_edges(const std::vector<Pixel>& lo, int nx, int ny, const std::vector<Pixel>& hi, double j_min,
                   double persist, double rough_max, int rough_win) {
  if (hi.size() != 4 * lo.size()) throw std::runtime_error("cut_edges: the fine field must be the 2 x refinement");
  std::vector<double> mlo(lo.size()), mhi(hi.size());
  for (std::size_t k = 0; k < lo.size(); ++k) mlo[k] = lo[k].escaped() ? lo[k].mu : NaN;
  for (std::size_t k = 0; k < hi.size(); ++k) mhi[k] = hi[k].escaped() ? hi[k].mu : NaN;
  CutScore s;
  s.eligible.assign(lo.size(), 1);
  if (rough_max >= 0) {
    const std::vector<double> r = roughness(mhi, 2 * nx, 2 * ny, 0.5 * j_min, rough_win);
    for (std::size_t k = 0; k < lo.size(); ++k) s.eligible[k] = r[k] < rough_max ? 1 : 0;
  }
  long long counts[4] = {0, 0, 0, 0};
  cut_one_direction(mlo, nx, ny, mhi, s.eligible, j_min, persist, s.cut_h, counts);
  // the vertical edges are the horizontal edges of the transposed picture
  std::vector<char> good_t(lo.size());
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) good_t[static_cast<std::size_t>(i) * ny + j] = s.eligible[static_cast<std::size_t>(j) * nx + i];
  std::vector<char> cut_t;
  cut_one_direction(transpose(mlo, nx, ny), ny, nx, transpose(mhi, 2 * nx, 2 * ny), good_t, j_min, persist, cut_t, counts);
  s.cut_v.assign(lo.size(), 0);
  for (int j = 0; j + 1 < ny; ++j)
    for (int i = 0; i < nx; ++i) s.cut_v[static_cast<std::size_t>(j) * nx + i] = cut_t[static_cast<std::size_t>(i) * ny + j];
  s.cut_edges = counts[0];
  s.exterior_edges = counts[1];
  s.eligible_edges = counts[2];
  s.candidate_edges = counts[3];
  return s;
}

// ---------------------------------------------------------------- seam edges
namespace {
int first_opposite(const Pixel& a, const Pixel& b, int max_level) {
  std::uint64_t cross = (a.plus & b.minus) | (a.minus & b.plus);
  if (max_level < 64) cross &= (std::uint64_t(1) << max_level) - 1;
  if (!cross) return 0;
  int n = 1;
  while (!(cross & 1)) {
    cross >>= 1;
    ++n;
  }
  return n;
}
}  // namespace

SeamScore seam_edges(const std::vector<Pixel>& lo, int nx, int ny, int max_level, const CutScore* cuts) {
  SeamScore s;
  s.level_h.assign(lo.size(), 0);
  s.level_v.assign(lo.size(), 0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const std::size_t p = static_cast<std::size_t>(j) * nx + i;
      for (int dir = 0; dir < 2; ++dir) {
        if (dir == 0 && i + 1 >= nx) continue;
        if (dir == 1 && j + 1 >= ny) continue;
        const std::size_t q = dir == 0 ? p + 1 : p + static_cast<std::size_t>(nx);
        const int lvl = first_opposite(lo[p], lo[q], max_level);
        (dir == 0 ? s.level_h : s.level_v)[p] = lvl;
        if (!lvl || !lo[p].escaped() || !lo[q].escaped()) continue;
        ++s.seam_edges;
        if (cuts && cuts->eligible[p] && cuts->eligible[q]) {
          ++s.resolved;
          if ((dir == 0 ? cuts->cut_h : cuts->cut_v)[p]) ++s.seen;
        }
      }
    }
  return s;
}

}  // namespace sd
