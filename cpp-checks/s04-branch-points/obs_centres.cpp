// Observations 4.9 (census of centres), 4.12 (what a centre is under each rule), 6.1 (the trees), and
// Proposition 4.11. Centres are searched by Newton iteration in double precision from every point of a
// grid; each candidate is then polished and confirmed with 256-bit numbers, and only those count.
//
// Looked up in the notebook (the paper does not say): the lift is searched on the principal strip
// Re gamma in [-1.5, 1.1]; rings have radius 1e-4 with 64 points (escape within 28 levels) or 720 points
// (seams, levels up to m + 8); the bounded disc is the largest circle, doubling from 1e-9, on which 16
// points stay bounded; boundary pixels are non-escaping pixels with an escaping neighbour.
#include "grid.hpp"
#include "newton.hpp"
#include "orbit.hpp"
#include "parallel.hpp"
#include "report.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <mutex>
#include <set>

using namespace sd;
using cd = std::complex<double>;

namespace {
const double kPi = 3.14159265358979323846;

// ---- double precision: Newton for a zero of z_m; returns false if it does not settle
bool newton_principal_d(cd& c, double p, int m) {
  for (int it = 0; it < 60; ++it) {
    cd z = c, dz = 1.0;
    for (int n = 1; n < m; ++n) {
      if (z == 0.0) { dz = 1.0; z = c; continue; }  // z^p and its derivative vanish at 0
      const cd zp = std::exp(p * std::log(z));
      dz = p * zp / z * dz + 1.0;
      z = zp + c;
    }
    const cd step = -z / dz;
    if (!(std::abs(step) < 1.0)) return false;
    c += step;
    if (std::abs(step) < 1e-13) return std::abs(c) > 1e-6;
  }
  return false;
}
bool newton_lift_d(cd& g, double p, int m) {
  for (int it = 0; it < 60; ++it) {
    cd w = g, W = 1.0;
    for (int n = 1; n < m - 1; ++n) {
      const cd d = g - p * w;
      if (d.real() > 600 || d.real() < -600) return false;
      const cd X = std::exp(d);
      W = (p * W + X) / (1.0 + X);
      w = p * w + std::log(1.0 + X);
    }
    const cd d = g - p * w;
    if (d.real() > 600 || d.real() < -600) return false;
    const cd X = std::exp(d);
    const cd step = -(1.0 + X) / (p * W + X);
    if (!(std::abs(step) < 1.0)) return false;
    g += step;
    if (std::abs(step) < 1e-13) return true;
  }
  return false;
}

struct Census {
  std::map<int, std::vector<Cx>> zeros;    // all distinct zeros of z_m in the window, by level m
  std::map<int, std::vector<Cx>> centres;  // those that are not zeros of a lower level
  long total() const {
    long n = 0;
    for (const auto& kv : centres) n += static_cast<long>(kv.second.size());
    return n;
  }
};

// lift == false: the principal rule on the c-window [x0, x1] x [y0, y1]; lift == true: the lift on that gamma-window
Census census(const Real& p, bool lift, double x0, double x1, double y0, double y1, int nx, int m_max) {
  const double pd = dbl(p), h = (x1 - x0) / nx;
  const int ny = static_cast<int>(std::lround((y1 - y0) / h));
  std::map<int, std::set<std::pair<long long, long long>>> found;  // candidates, rounded to 1e-7
  std::mutex mtx;
  par_for(static_cast<std::size_t>(ny), [&](std::size_t j) {
    std::vector<std::pair<int, std::pair<long long, long long>>> local;
    for (int i = 0; i < nx; ++i)
      for (int m = 2; m <= m_max; ++m) {
        cd x(x0 + (i + 0.5) * h, y0 + (static_cast<double>(j) + 0.5) * h);
        if (!(lift ? newton_lift_d(x, pd, m) : newton_principal_d(x, pd, m))) continue;
        if (x.real() < x0 || x.real() > x1 || x.imag() <= y0 || x.imag() > y1) continue;
        local.push_back({m, {std::llround(x.real() * 1e7), std::llround(x.imag() * 1e7)}});
      }
    std::lock_guard<std::mutex> lock(mtx);
    for (const auto& e : local) found[e.first].insert(e.second);
  });
  // polish and confirm at full precision
  Census out;
  for (int m = 2; m <= m_max; ++m) {
    std::vector<Cx> pts;
    for (const auto& q : found[m]) pts.push_back(Cx(Real(static_cast<double>(q.first)) / 10000000, Real(static_cast<double>(q.second)) / 10000000));
    std::vector<char> good(pts.size(), 0);
    par_for(pts.size(), [&](std::size_t k) {
      Real res;
      const bool ok = lift ? newton_centre_lift(pts[k], p, m, &res) : newton_centre_principal(pts[k], p, m, &res);
      good[k] = ok && res < pow2(-(BITS - 60)) && pts[k].re >= Real(x0) && pts[k].re <= Real(x1) && pts[k].im > Real(y0) && pts[k].im <= Real(y1);
    });
    std::vector<Cx>& zs = out.zeros[m];
    out.centres[m];  // present even when empty
    for (std::size_t k = 0; k < pts.size(); ++k) {
      if (!good[k]) continue;
      bool dup = false;
      for (const Cx& z : zs) dup = dup || abs(z - pts[k]) < Real("1e-20");
      if (!dup) zs.push_back(pts[k]);
    }
    for (const Cx& z : zs) {  // a centre of level m is not a zero of a lower level
      bool lower = false;
      for (int j = 2; j < m && !lower; ++j)
        for (const Cx& q : out.zeros[j]) lower = lower || abs(q - z) < Real("1e-20");
      if (!lower) out.centres[m].push_back(z);
    }
  }
  return out;
}

double geo_mean_last_three(const std::vector<long>& counts) {  // counts by level, consecutive
  const std::size_t n = counts.size();
  return std::cbrt(static_cast<double>(counts[n - 1]) / static_cast<double>(counts[n - 4]));
}
std::string list(const std::vector<long>& v) {
  std::string s;
  for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + std::to_string(v[i]);
  return s;
}

// principal rule: does the orbit of c stay bounded? Stops early once it is periodic to working precision.
bool principal_bounded(const Cx& c, const Real& p, int levels) {
  const Cx gamma = Log(c);
  Cx w = gamma, mark = w;
  int next_mark = 8;
  const Real tiny = pow2(-(BITS - 60));
  for (int n = 1; n <= levels; ++n) {
    if (w.re > RHO_ESC) return false;
    const Cx pw = p * w;
    const Cx u = pw + log1p_exp(gamma - pw);
    w = Cx(u.re, wrap(u.im));
    if (abs(exp(w) - exp(mark)) < tiny) return true;  // the same z again: periodic from here on
    if (n == next_mark) {
      mark = w;
      next_mark *= 2;
    }
  }
  return true;
}
}  // namespace

int main() {
  Report r("obs:centres", "Observations 4.9, 4.12, 6.1 and Proposition 4.11: the centres");
  const Real p52 = Real(5) / 2;

  // ---- controls: integer exponents, zeros of z_n
  for (int d = 2; d <= 3; ++d) {
    const int m_max = d == 2 ? 8 : 6;
    const Census c = census(Real(d), false, d == 2 ? -2.5 : -2.0, d == 2 ? 1.5 : 2.0, -2.0, 2.0, 600, m_max);
    bool all = true;
    std::vector<long> zeros, fresh;
    long expect = d;
    for (int m = 2; m <= m_max; ++m, expect *= d) {
      // c = 0 is a zero of every z_n and is left out of the search, hence the - 1
      zeros.push_back(static_cast<long>(c.zeros.at(m).size()) + 1);
      fresh.push_back(static_cast<long>(c.centres.at(m).size()));
      all = all && zeros.back() == expect;
    }
    r.truth("control p = " + std::to_string(d) + ": zeros of z_n found, n = 2.." + std::to_string(m_max) + " (with c = 0), expected " + std::to_string(d) + "^(n-1)", all, list(zeros));
    if (d == 2) {
      r.truth("control p = 2: centres by exact period 2..8 (known: 1, 3, 6, 15, 27, 63, 120)", list(fresh) == "1, 3, 6, 15, 27, 63, 120", list(fresh));
      r.digits("control p = 2: growth, the ratio of the numbers of zeros of z_8 and z_7", "2.00", Real(static_cast<double>(zeros[zeros.size() - 1]) / static_cast<double>(zeros[zeros.size() - 2])));
    }
  }

  // ---- p = 5/2: principal rule on the window of scene A, lift on the principal strip
  std::vector<long> np_lo, np_hi, nl_lo, nl_hi;
  const Census P_lo = census(p52, false, -2, 2, -2, 2, 600, 7), P = census(p52, false, -2, 2, -2, 2, 1200, 7);
  const Census L_lo = census(p52, true, -1.5, 1.1, -kPi, kPi, 600, 7), L = census(p52, true, -1.5, 1.1, -kPi, kPi, 1200, 7);
  for (int m = 2; m <= 7; ++m) {
    np_lo.push_back(static_cast<long>(P_lo.centres.at(m).size()));
    np_hi.push_back(static_cast<long>(P.centres.at(m).size()));
    nl_lo.push_back(static_cast<long>(L_lo.centres.at(m).size()));
    nl_hi.push_back(static_cast<long>(L.centres.at(m).size()));
  }
  r.note("principal rule, centres by level 2..7, Newton from 600^2 / 1200^2 starts", list(np_lo) + " / " + list(np_hi));
  r.note("lift, centres by level 2..7, Newton from a 600 / 1200 wide grid of starts", list(nl_lo) + " / " + list(nl_hi));
  r.count("(i) principal rule: centres up to level 7 on the window of scene A", 498, P.total());
  r.label("obs:centre-lift");
  r.count("lift: centres up to level 7", 444, L.total());
  r.label("obs:centres");
  r.count("(ii) level 7: centres of the principal rule", 316, static_cast<long long>(P.centres.at(7).size()));
  r.count("(ii) level 7: centres of the lift", 276, static_cast<long long>(L.centres.at(7).size()));
  // centres common to both rules: e^{gamma} of a lift centre is a principal centre
  std::vector<long> common;
  bool mirror_pairs = true;
  for (int m = 2; m <= 7; ++m) {
    long n = 0;
    std::vector<Cx> shared;
    for (const Cx& g : L.centres.at(m)) {
      const Cx c = exp(g);
      for (const Cx& q : P.centres.at(m))
        if (abs(q - c) < Real("1e-20")) {
          ++n;
          shared.push_back(c);
        }
    }
    common.push_back(n);
    mirror_pairs = mirror_pairs && n == 2 && abs(shared[0] - conj(shared[1])) < Real("1e-20");
  }
  r.count("(ii) level 7: centres common to both rules", 2, common.back());
  r.truth("(ii) the rules share the two centres of level 2 and one mirror pair at each further level", mirror_pairs, list(common), "2 at every level");
  r.digits("(iii) growth per level, principal rule (geometric mean of the last three ratios)", "2.8", Real(geo_mean_last_three(np_hi)));
  r.digits("(iii) growth per level, lift", "2.7", Real(geo_mean_last_three(nl_hi)));

  // level 2 against the closed form of Proposition 4.1
  r.label("prop:level2");
  Real worst2 = 0;
  for (const Cx& c : P.centres.at(2)) worst2 = rmax(worst2, rmin(abs(c - cis(2 * PI() / 3)), abs(c - cis(-2 * PI() / 3))));
  for (const Cx& g : L.centres.at(2)) worst2 = rmax(worst2, rmin(abs(g - Cx(0, 2 * PI() / 3)), abs(g + Cx(0, 2 * PI() / 3))));
  r.identity("the level-2 centres found by both searches are c = e^{+-2 pi i/3}", worst2, 60);

  // ---- p = phi, principal rule, window of width 4: no centre on the principal sheet at the levels 2, 3, 4
  r.label("obs:centres");
  const Census F = census(PHI(), false, -2, 2, -2, 2, 1200, 4);
  r.truth("p = phi, principal rule: no centre on the principal sheet at the levels 2, 3 and 4", F.total() == 0, std::to_string(F.total()) + " centres");
  // Looked up: the growth quoted for phi is that of the lift on scene C (four sheets).
  const Census FC = census(PHI(), true, -2.5, 1.5, -kPi, 7 * kPi, 600, 8);
  std::vector<long> nphi;
  for (int m = 2; m <= 8; ++m) nphi.push_back(static_cast<long>(FC.centres.at(m).size()));
  r.note("p = phi, lift on scene C: centres by level 2..8", list(nphi));
  r.band("(iii) growth per level for p = phi (paper: about 1.7)", "1.7", Real(geo_mean_last_three(nphi)), Real("1.6"), Real("1.8"), "lift on scene C, last three ratios up to level 8");

  // ---- (i) around every principal centre z_m of its own level crosses the negative real axis
  std::vector<std::pair<int, Cx>> pc;
  for (int m = 2; m <= 7; ++m)
    for (const Cx& c : P.centres.at(m)) pc.push_back({m, c});
  std::vector<char> own(pc.size(), 0), periodic(pc.size(), 0), avoids(pc.size(), 0);
  par_for(pc.size(), [&](std::size_t k) {
    const int m = pc[k].first;
    Cx prev;
    for (int s = 0; s <= 256; ++s) {
      const Cx c = pc[k].second + Real("1e-7") * cis(TWO_PI() * s / 256);
      const Cx z = principal_orbit_z(c, p52, m).back();
      if (s > 0 && z.re < 0 && prev.re < 0 && (z.im >= 0) != (prev.im >= 0)) own[k] = 1;
      prev = z;
    }
    // Proposition 4.11: if z_1 .. z_{m-1} avoid the negative real axis the orbit of the centre has period m
    const std::vector<Cx> z = principal_orbit_z(pc[k].second, p52, m);
    bool av = true;
    for (int j = 0; j + 1 < m; ++j) av = av && !(z[static_cast<std::size_t>(j)].re < 0 && bmp::abs(z[static_cast<std::size_t>(j)].im) < Real("1e-30"));
    avoids[k] = av;
    // z_m = 0 there, and z_{m+1} = Pow(0, p) + c = c = z_1
    periodic[k] = abs(z.back()) < pow2(-(BITS - 70));
  });
  r.count("(i) centres at which z_m of the own level crosses the negative real axis on a circle of radius 1e-7", 498, std::count(own.begin(), own.end(), 1));
  r.label("prop:centre-principal");
  r.truth("at every centre found z_m = 0 to working precision, so z_{m+1} = c = z_1: period m", std::count(periodic.begin(), periodic.end(), 1) == static_cast<long>(pc.size()),
          std::to_string(std::count(avoids.begin(), avoids.end(), 1)) + " of " + std::to_string(pc.size()) + " avoid the cut");

  // ---- the bounded disc around a centre under the principal rule (median over the centres of a level)
  std::vector<double> radius(pc.size(), 0);
  par_for(pc.size(), [&](std::size_t k) {
    if (pc[k].first != 2 && pc[k].first != 7) return;
    double rr = 1e-9;
    while (rr < 1.0) {
      bool all = true;
      for (int s = 0; s < 16 && all; ++s) all = principal_bounded(pc[k].second + Real(rr) * cis(TWO_PI() * (s + Real("0.37")) / 16), p52, 2000);
      if (!all) break;
      rr *= 2;
    }
    radius[k] = 0.5 * rr;
  });
  auto median_of_level = [&](int m) {
    std::vector<double> v;
    for (std::size_t k = 0; k < pc.size(); ++k)
      if (pc[k].first == m) v.push_back(radius[k]);
    std::sort(v.begin(), v.end());
    return v.size() % 2 ? v[v.size() / 2] : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
  };
  r.label("obs:centre-lift");
  r.digits("principal rule: radius of the bounded disc around a centre of level 2", "0.067", Real(median_of_level(2)));
  r.digits("... of level 7 (median)", "1.6e-5", Real(median_of_level(7)));

  // ---- the lift: a circle of radius 1e-4 around each centre, 28 levels
  std::vector<std::pair<int, Cx>> lc;
  for (int m = 2; m <= 7; ++m)
    for (const Cx& g : L.centres.at(m)) lc.push_back({m, g});
  std::vector<int> escaped(lc.size(), 0), own_seams(lc.size(), 0), next_seams(lc.size(), 0);
  par_for(lc.size(), [&](std::size_t k) {
    for (int s = 0; s < 64; ++s) {
      const std::vector<Cx> w = lift_orbit(lc[k].second + Real("1e-4") * cis(TWO_PI() * (s + Real(0.5)) / 64), p52, 28);
      bool esc = false;
      for (const Cx& wn : w) esc = esc || wn.re > RHO_ESC;
      if (esc) ++escaped[k];
    }
    // the ring census of Observation 6.1: seams met on that circle, by the level of the first w that jumps
    const int m = lc[k].first, depth = m + 8;
    std::vector<Pixel> ring(721);
    const PixelKernel kern = power_kernel(Exponent::ratio(5, 2), Rule::Lift, depth);
    for (int s = 0; s < 720; ++s) ring[static_cast<std::size_t>(s)] = kern(lc[k].second + Real("1e-4") * cis(TWO_PI() * (s + Real(0.5)) / 720));
    ring[720] = ring[0];
    const SeamScore seams = seam_edges(ring, 721, 1, depth);
    for (int s = 0; s < 720; ++s) {
      if (seams.level_h[static_cast<std::size_t>(s)] == m) ++own_seams[k];
      if (seams.level_h[static_cast<std::size_t>(s)] == m + 1) ++next_seams[k];
    }
  });
  r.count("lift: centres around which the circle of radius 1e-4 escapes completely within 28 levels", 406, std::count(escaped.begin(), escaped.end(), 64));
  r.count("lift: centres around which it stays completely bounded", 6, std::count(escaped.begin(), escaped.end(), 0));
  r.label("obs:trees");
  r.count("centres of the lift up to level 7", 444, static_cast<long long>(lc.size()));
  r.count("... on whose ring exactly one seam of the centre's own level is met", 444, std::count(own_seams.begin(), own_seams.end(), 1));
  r.count("... and two or three seams of the next level", 442, std::count_if(next_seams.begin(), next_seams.end(), [](int n) { return n == 2 || n == 3; }));

  // the three sectors at gamma_0 = 2 pi i/3: there w_3 = gamma_0 + 2 pi i k
  {
    const Cx g0(0, 2 * PI() / 3);
    std::vector<int> ks;
    bool even_zero = true;
    for (int s = 0; s < 360; ++s) {
      const Cx g = g0 + Real("1e-12") * cis(TWO_PI() * (s + Real(0.5)) / 360);
      const std::vector<Cx> w = lift_orbit(g, p52, 4);
      const int k = static_cast<int>(dbl(round_hd((w[2].im - g0.im) / TWO_PI())));
      if (ks.empty() || ks.back() != k) ks.push_back(k);
      // z_4 = c (1 - e^{2 pi i p k}) there, which vanishes where k is even
      const Real z4 = abs(exp(w[3])), predicted = abs(Cx(1, 0) - cis(TWO_PI() * p52 * k));
      even_zero = even_zero && bmp::abs(z4 - predicted) < Real("1e-9");
    }
    if (ks.size() > 1 && ks.front() == ks.back()) ks.pop_back();
    std::string order;
    for (int k : ks) order += (order.empty() ? "" : ", ") + std::to_string(k);
    std::sort(ks.begin(), ks.end());
    r.truth("at gamma_0 = 2 pi i/3 the lift has w_3 = gamma_0 + 2 pi i k with k = 1, 2, 3 in three sectors", ks == std::vector<int>({1, 2, 3}), "k = " + order + " (going round)", "k = 2, 3 and 1");
    r.truth("... and |z_4| = |c (1 - e^{2 pi i p k})| there, which vanishes where k is even", even_zero);
  }

  // ---- (iv) accumulation: from the boundary pixels of the principal picture to the nearest centre
  r.label("obs:centres");
  {
    const Window win = scene('A', 600);
    const std::vector<Pixel> px = compute(win, power_kernel(Exponent::ratio(5, 2), Rule::Principal, 200));
    std::vector<Cx> edge;
    for (int j = 0; j < win.ny; ++j)
      for (int i = 0; i < win.nx; ++i) {
        if (px[win.at(i, j)].escaped()) continue;
        const bool out = (i > 0 && px[win.at(i - 1, j)].escaped()) || (i + 1 < win.nx && px[win.at(i + 1, j)].escaped()) ||
                         (j > 0 && px[win.at(i, j - 1)].escaped()) || (j + 1 < win.ny && px[win.at(i, j + 1)].escaped());
        if (out) edge.push_back(win.point(i, j));
      }
    auto median_distance = [&](int level) {
      std::vector<cd> cs;
      for (int m = 2; m <= level; ++m)
        for (const Cx& c : P.centres.at(m)) cs.push_back(cd(dbl(c.re), dbl(c.im)));
      std::vector<double> d(edge.size());
      par_for(edge.size(), [&](std::size_t k) {
        const cd e(dbl(edge[k].re), dbl(edge[k].im));
        double best = 1e9;
        for (const cd& c : cs) best = std::min(best, std::abs(c - e));
        d[k] = best;
      });
      std::sort(d.begin(), d.end());
      return d[d.size() / 2];
    };
    const double first = median_distance(2), last = median_distance(7);
    r.note("boundary pixels of the principal picture, scene A at 600 pixels, 200 levels", with_commas(static_cast<long long>(edge.size())));
    r.band("(iv) median distance to the nearest centre of level <= 2 (paper: 0.56, at 1200 px)", "0.56", Real(first), Real("0.53"), Real("0.59"), "600 px instead of 1200");
    r.band("(iv) ... of level <= 7 (paper: 0.047)", "0.047", Real(last), Real("0.043"), Real("0.052"), "600 px instead of 1200");
    r.note("(iv) factor per level, (last/first)^(1/5) (paper: about 0.6)", str(Real(std::pow(last / first, 0.2)), 4), "0.6");
  }
  return r.done();
}
