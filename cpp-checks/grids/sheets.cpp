// Observations 8.7 (ii) and 8.9 on grids of one sheet: do winding orbits settle in z, and how deep does a
// best-return sheet match sheet 0?
//
// Looked up in the notebook: the windows in Re gamma per exponent; the grids (120 x 192 and 200 x 320 pixels
// per sheet); a pixel is periodic when the state at level 400 returns within 1e-8 at one of the levels 401..406;
// the best-return sheets of each exponent; the depth is the first escape level N in 3..59, held by at least 30
// pixels, at which more than a quarter of the pixels with that level on sheet 0 change.
#include "scores.hpp"

#include <map>

using namespace sd;

namespace {
struct Exp { const char* name; Exponent e; const char* lo; const char* hi; };
Cx sheet_point(const Exp& x, int nx, int rows, int i, int j) {
  return Cx(Real(x.lo) + (Real(x.hi) - Real(x.lo)) * (Real(i) + Real(0.5)) / nx, -PI() + TWO_PI() * (Real(j) + Real(0.5)) / rows);
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv, 300);  // 300 gives half the paper's grids in each direction
  const double f = nx / 600.0;
  Report r("obs:pisot (ii)", "Sheets on grids: Observations 8.7 (ii) and 8.9");
  r.note("size (1 = the paper's grids; default here 0.5), threads", str(Real(f), 3) + ", " + std::to_string(thread_count()));
  const std::vector<Exp> exps = {{"5/2", Exponent::ratio(5, 2), "-1.4", "0.8"},     {"3/2", Exponent::ratio(3, 2), "-2.2", "1.8"},
                                 {"7/3", Exponent::ratio(7, 3), "-1.5", "0.9"},     {"phi", Exponent::golden(1400), "-2.5", "1.5"},
                                 {"plastic", Exponent::plastic(1400), "-2.8", "2.6"}, {"sqrt3", Exponent::sqrt_of(3, 1400), "-2.4", "1.4"}};

  // ---- 8.7 (ii): of the non-escaping winding pixels at 400 levels, the share whose z_n is periodic
  {
    const int gx = static_cast<int>(120 * f), gy = static_cast<int>(192 * f);
    const std::vector<int> sheets = {1, 2, 3, 7, 20};
    for (const Exp& x : exps) {
      double lo = 2, hi = -1;
      for (int k : sheets) {
        std::vector<int> cls(static_cast<std::size_t>(gx) * gy, 0);  // 1 winding and not periodic, 2 winding and periodic
        par_for(cls.size(), [&](std::size_t idx) {
          const Cx g = sheet_point(x, gx, gy, static_cast<int>(idx % static_cast<std::size_t>(gx)), static_cast<int>(idx / static_cast<std::size_t>(gx)));
          Alg1 o(g.re, Int(k), g.im / TWO_PI(), x.e, Rule::Lift);
          bool left = false;
          while (o.n < 400 && !o.escaped()) {
            left = left || o.outside_band();
            o.step();
          }
          if (o.escaped() || !(left || o.outside_band())) return;
          const Real rho = o.rho, t = o.t;
          cls[idx] = 1;
          for (int q = 1; q <= 6 && cls[idx] == 1 && !o.escaped(); ++q) {
            o.step();
            const Real dt = t - o.t;
            if (sqrt((rho - o.rho) * (rho - o.rho) + TWO_PI() * TWO_PI() * (dt - round_hd(dt)) * (dt - round_hd(dt))) < Real("1e-8")) cls[idx] = 2;
          }
        });
        long long winding = 0, periodic = 0;
        for (int c : cls) {
          winding += c > 0;
          periodic += c == 2;
        }
        if (winding) {
          const double share = static_cast<double>(periodic) / static_cast<double>(winding);
          lo = std::min(lo, share);
          hi = std::max(hi, share);
        }
      }
      const std::string what = std::string("p = ") + x.name + ": share of winding pixels with periodic z_n, sheets 1, 2, 3, 7, 20: smallest and largest, in percent";
      const std::string got = str(Real(100 * lo), 3) + " and " + str(Real(100 * hi), 3);
      const std::string name = x.name;
      if (name == "phi") r.truth_band(what, lo > 0.85 && hi < 0.95, got, "88 to 92", "half the paper's grid");
      else if (name == "plastic") r.truth_band(what, lo > 0.74 && hi < 0.94, got, "79 to 90", "half the paper's grid");
      else r.truth_band(what, hi == 0.0, got, "zero", "half the paper's grid");
    }
  }

  // ---- 8.9: best-return sheets against sheet 0
  r.label("obs:returns");
  {
    const double fr = f >= 0.5 ? 1.0 : 2 * f;  // the paper's own grid at the default size: the deep levels need the pixels
    const int gx = static_cast<int>(200 * fr), gy = static_cast<int>(320 * fr);
    const int min_pixels = std::max(8, static_cast<int>(30 * fr * fr));
    std::vector<long long> fib = {0, 1}, q3 = {1, 1}, perrin = {3, 0, 2};
    while (fib.size() < 30) fib.push_back(fib[fib.size() - 1] + fib[fib.size() - 2]);
    for (std::size_t i = 2; i < 22; ++i) q3.push_back((i % 2 == 0 ? 2 : 1) * q3[i - 1] + q3[i - 2]);
    while (perrin.size() < 60) perrin.push_back(perrin[perrin.size() - 2] + perrin[perrin.size() - 3]);
    struct Ret { std::size_t exp; std::vector<long long> sheets; const char* paper; double lo, hi; };
    const std::vector<Ret> rets = {{3, {fib[6], fib[9], fib[12], fib[15], fib[18], fib[21]}, "2.03", 1.7, 2.4},
                                   {5, {q3[5], q3[7], q3[9], q3[11], q3[13], q3[15]}, "0.99", 0.8, 1.2},
                                   {4, {perrin[15], perrin[20], perrin[25], perrin[30], perrin[35], perrin[40]}, "0.49", 0.35, 0.65},
                                   {0, {8, 32, 128, 512, 2048}, "1.32", 1.15, 1.5}};
    for (const Ret& rt : rets) {
      const Exp& x = exps[rt.exp];
      const std::size_t n = static_cast<std::size_t>(gx) * gy;
      auto levels_on = [&](long long k) {
        std::vector<int> lv(n);
        par_for(n, [&](std::size_t idx) {
          const Cx g = sheet_point(x, gx, gy, static_cast<int>(idx % static_cast<std::size_t>(gx)), static_cast<int>(idx / static_cast<std::size_t>(gx)));
          Alg1 o(g.re, Int(k), g.im / TWO_PI(), x.e, Rule::Lift);
          lv[idx] = run(o, 60).level;  // only the escape levels up to 59 are used
        });
        return lv;
      };
      const std::vector<int> base = levels_on(0);
      std::vector<double> xs, ys;
      std::string depths;
      for (long long k : rt.sheets) {
        const std::vector<int> lv = levels_on(k);
        int depth = 0;
        for (int N = 3; N <= 59 && !depth; ++N) {
          long long have = 0, changed = 0;
          for (std::size_t q = 0; q < n; ++q)
            if (base[q] == N) {
              ++have;
              changed += lv[q] != N;
            }
          if (have >= min_pixels && static_cast<double>(changed) > 0.25 * static_cast<double>(have)) depth = N;
        }
        depths += (depths.empty() ? "" : ", ") + std::to_string(depth);
        if (depth) {
          xs.push_back(std::log(static_cast<double>(k)) / std::log(dbl(x.e.p)));
          ys.push_back(depth);
        }
      }
      double mx = 0, my = 0, sxx = 0, sxy = 0;
      for (std::size_t i = 0; i < xs.size(); ++i) { mx += xs[i] / static_cast<double>(xs.size()); my += ys[i] / static_cast<double>(xs.size()); }
      for (std::size_t i = 0; i < xs.size(); ++i) { sxx += (xs[i] - mx) * (xs[i] - mx); sxy += (xs[i] - mx) * (ys[i] - my); }
      const double slope = xs.size() >= 2 ? sxy / sxx : 0.0;
      r.note(std::string("p = ") + x.name + ": first level with more than a quarter changed, by sheet", depths);
      const std::string what = std::string("p = ") + x.name + ": slope of that depth against log_p k" + (rt.exp == 0 ? " (one level per factor 2 is ln p / ln 2 = 1.32)" : "");
      if (fr == 1.0) r.digits(what, rt.paper, Real(slope));  // the paper's own grid
      else r.band(what, rt.paper, Real(slope), Real(rt.lo), Real(rt.hi), "a smaller grid than the paper's");
    }
  }
  return r.done();
}
