// Tetration on grids: Observations 9.2, 9.4 and 9.6.
//
// Looked up in the notebook: the strips are the grid Re gamma in [-5.5, 4.5], 400 x 256 pixels per strip, 400
// levels; a pixel is captured at level n when Re w_n < -46; a cycle is w_{N+q} = w_N to 1e-8 with q <= 64; the
// c-plane branches use 420 pixels and 400 levels; the 41 strips use 200 x 128 pixels and 200 levels; the
// kappa chart is Re kappa in [-3, 3.6], Im kappa in (-pi, pi], 400 levels.
#include "scores.hpp"

using namespace sd;

namespace {
struct Tet {
  int level = 0;    // escape: Re w_n > 46
  int capture = 0;  // first level with Re w_n < -46
  int period = 0;   // of the cycle found, 0 if none or escaped
  Real max_turns;   // largest |sheet index| met
};
// w_1 = gamma, w_{n+1} = gamma e^{w_n}
Tet tetration(const Cx& gamma, int levels, bool want_period) {
  Tet t;
  Cx w = gamma;
  for (int n = 1; n <= levels; ++n) {
    if (w.re > RHO_ESC) {
      t.level = n;
      return t;
    }
    if (!t.capture && w.re < -RHO_ESC) t.capture = n;
    t.max_turns = rmax(t.max_turns, bmp::abs(w.im) / TWO_PI());
    w = gamma * exp(w);
  }
  if (want_period) {
    const Cx base = w;
    for (int q = 1; q <= 64 && !t.period; ++q) {
      if (w.re > RHO_ESC) break;
      w = gamma * exp(w);
      if (abs(w - base) < Real("1e-8")) t.period = q;
    }
  }
  return t;
}
// the usual iteration with the principal branch: z_0 = 1, z_{n+1} = exp(z_n Log c); escape when ln|z_n| > 46
int principal_tetration_level(const Cx& c, int levels) {
  const Cx logc = Log(c);
  Cx z = c;  // z_1
  if (logc.re > RHO_ESC) return 1;           // ln|z_1| = Re Log c
  for (int n = 1; n < levels; ++n) {         // the levels 2 .. levels are tested, as for (9.1)
    const Cx t = z * logc;                   // the exponent of z_{n+1}
    if (t.re > RHO_ESC) return n + 1;        // ln|z_{n+1}| = Re(z_n Log c)
    z = exp(t);
  }
  return 0;
}
Cx sheet_point(const Real& x0, const Real& x1, int nx, int rows, int k, int i, int j) {
  return Cx(x0 + (x1 - x0) * (Real(i) + Real(0.5)) / nx, TWO_PI() * k - PI() + TWO_PI() * (Real(j) + Real(0.5)) / rows);
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  const double f = nx / 600.0;  // every grid of this program is scaled by this factor
  Report r("obs:tetration", "Tetration: Observations 9.2, 9.4, 9.6");
  r.note("size (1 = the paper's grids), threads", str(Real(f), 3) + ", " + std::to_string(thread_count()));

  // ---- (i) scene D: the kernel (9.1) with gamma = Log c against the usual principal-branch iteration
  {
    const Window D = scene('D', nx);
    std::vector<int> a(D.size()), b(D.size());
    par_for(D.size(), [&](std::size_t idx) {
      const int i = static_cast<int>(idx % static_cast<std::size_t>(D.nx)), j = static_cast<int>(idx / static_cast<std::size_t>(D.nx));
      a[idx] = tetration(D.gamma(i, j), 200, false).level;
      b[idx] = principal_tetration_level(D.point(i, j), 200);
    });
    long long differ = 0;
    for (std::size_t k = 0; k < a.size(); ++k) differ += a[k] != b[k];
    compare_count(r, "(i) scene D: pixels", 360000, static_cast<long long>(D.size()), full, 0);
    r.truth_band("(i) pixels whose escape level differs between (9.1) and the principal-branch iteration", differ <= 62, with_commas(differ), "62 (double precision)", "256 bits: the two are the same map");
  }

  // ---- the strips k = -2 .. 2
  const int snx = static_cast<int>(400 * f), rows = static_cast<int>(256 * f);
  const Real x0("-5.5"), x1("4.5");
  std::vector<Tet> strips(static_cast<std::size_t>(snx) * rows * 5);
  par_for(strips.size(), [&](std::size_t idx) {
    const int k = static_cast<int>(idx / (static_cast<std::size_t>(snx) * rows)) - 2;
    const std::size_t rest = idx % (static_cast<std::size_t>(snx) * rows);
    strips[idx] = tetration(sheet_point(x0, x1, snx, rows, k, static_cast<int>(rest % snx), static_cast<int>(rest / snx)), 400, true);
  });
  {
    std::vector<long long> p1(5, 0);
    long long captured64 = 0, captured_ok = 0;
    Real max_im = 0, max_k = 0;
    for (std::size_t idx = 0; idx < strips.size(); ++idx) {
      const Tet& t = strips[idx];
      const int k = static_cast<int>(idx / (static_cast<std::size_t>(snx) * rows));
      max_k = rmax(max_k, t.max_turns);
      if (t.level) continue;
      if (t.period == 1) {
        ++p1[static_cast<std::size_t>(k)];
        const std::size_t rest = idx % (static_cast<std::size_t>(snx) * rows);
        max_im = rmax(max_im, bmp::abs(sheet_point(x0, x1, snx, rows, k - 2, static_cast<int>(rest % snx), static_cast<int>(rest / snx)).im));
      }
      if (t.capture && t.capture < 64) {
        ++captured64;
        if (t.period == t.capture + 1) ++captured_ok;
      }
    }
    r.label("obs:strips");
    for (int k = 0; k < 5; ++k)
      compare_count(r, "strip k = " + std::to_string(k - 2) + ": pixels with an attracting fixed point", k == 2 ? 16496 : 0, p1[static_cast<std::size_t>(k)], full, 0.01);
    if (full) r.digits("the largest |Im gamma| of such a pixel", "1.902", max_im);
    else r.note("the largest |Im gamma| of such a pixel", str(max_im, 4), "1.902");
    r.label("obs:tetration");
    compare_count(r, "(iii) pixels captured before level 64 (Re w_n < -46)", 139916, captured64, full, 0.005);
    r.truth("(iii) every one of them has a cycle of period n + 1", captured_ok == captured64, with_commas(captured_ok) + " of " + with_commas(captured64));
    r.note("(ii) the largest sheet index round(Im w / 2 pi) met on the five strips (paper, 41 strips: 1.6e21); it is never used", str(max_k, 3), "1.6e21");
  }

  // ---- (iv) the branches k = -1, 0, 1 in the c-plane: classes across the negative real axis
  {
    const Window B = Window::c_plane(Cx(0, 0), Real(8), static_cast<int>(420 * f));
    long long pairs = 0, differ_pm = 0, differ_0 = 0;
    for (int k = -1; k <= 1; ++k) {
      std::vector<long long> cls(static_cast<std::size_t>(B.nx), 0), cls_below(static_cast<std::size_t>(B.nx), 0);
      par_for(static_cast<std::size_t>(B.nx / 2) * 2, [&](std::size_t idx) {
        const int i = static_cast<int>(idx / 2), j = B.ny / 2 - static_cast<int>(idx % 2);  // the rows on either side of the axis
        const Cx g = B.gamma(i, j) + Cx(0, TWO_PI() * k);
        const Tet t = tetration(g, 400, true);
        (idx % 2 == 0 ? cls : cls_below)[static_cast<std::size_t>(i)] = static_cast<long long>(t.level) * 1000 + t.period;
      });
      long long d = 0;
      for (int i = 0; i < B.nx / 2; ++i) d += cls[static_cast<std::size_t>(i)] != cls_below[static_cast<std::size_t>(i)];
      if (k == 0) differ_0 = d;
      else if (k == 1) differ_pm = d;
      pairs = B.nx / 2;
    }
    compare_count(r, "(iv) pixel pairs across the negative real axis", 210, pairs, full, 0);
    compare_count(r, "(iv) ... whose class differs on the branch k = 1", 186, differ_pm, full, 0.03);
    compare_count(r, "(iv) ... and on the principal branch k = 0", 0, differ_0, full, 0);
  }

  // ---- the strips 0 .. 40: neighbours are alike and never equal
  r.label("obs:strips");
  {
    const int knx = static_cast<int>(200 * f), krows = static_cast<int>(128 * f);
    const std::size_t per = static_cast<std::size_t>(knx) * krows;
    std::vector<int> lv(per * 41);
    par_for(lv.size(), [&](std::size_t idx) {
      const std::size_t rest = idx % per;
      lv[idx] = tetration(sheet_point(x0, x1, knx, krows, static_cast<int>(idx / per), static_cast<int>(rest % knx), static_cast<int>(rest / knx)), 200, false).level;
    });
    auto mismatch = [&](int k) {
      long long d = 0;
      for (std::size_t q = 0; q < per; ++q) d += lv[static_cast<std::size_t>(k) * per + q] != lv[static_cast<std::size_t>(k + 1) * per + q];
      return 100.0 * static_cast<double>(d) / static_cast<double>(per);
    };
    // vertical autocorrelation of the escaping mask at a lag of one strip
    double mean = 0;
    for (int v : lv) mean += v > 0;
    mean /= static_cast<double>(lv.size());
    double num = 0, den = 0;
    for (std::size_t q = 0; q < lv.size(); ++q) {
      const double a = (lv[q] > 0) - mean;
      den += a * a;
      if (q + per < lv.size()) num += a * ((lv[q + per] > 0) - mean);
    }
    const double ac = (num / static_cast<double>(lv.size() - per)) / (den / static_cast<double>(lv.size()));
    if (full) {
      r.digits("vertical autocorrelation of the escaping set at a lag of one sheet", "0.75", Real(ac));
      r.digits("escape level differs between the strips 0 and 1 on this share of the pixels, in percent", "27", Real(mismatch(0)));
      r.digits("... and between the strips 39 and 40", "7.5", Real(mismatch(39)));
    } else {
      r.note("autocorrelation at one sheet / mismatch k = 0 / mismatch k = 39, in percent", str(Real(ac), 3) + " / " + str(Real(mismatch(0)), 3) + " / " + str(Real(mismatch(39)), 3), "0.75 / 27 / 7.5");
    }
  }

  // ---- Observation 9.4: the kappa chart, a quarter of the paper's resolution in each direction
  r.label("obs:kappa");
  {
    const Window K = Window::unrolled_plane(Real(-3), Real("3.6"), -PI(), PI(), static_cast<int>(225 * f), static_cast<int>(214 * f));
    std::vector<int> a(K.size()), b(K.size()), c0(K.size());
    std::vector<char> inside(K.size());
    par_for(K.size(), [&](std::size_t idx) {
      const Cx kappa = K.point(static_cast<int>(idx % static_cast<std::size_t>(K.nx)), static_cast<int>(idx / static_cast<std::size_t>(K.nx)));
      const Cx gamma = exp(kappa);
      a[idx] = tetration(gamma, 400, false).level;
      // a kernel that knows nothing of tetration: v -> e^v + kappa from v = kappa, escape when Re v > 46 + Re kappa
      Cx v = kappa;
      int level = 0;
      for (int n = 1; n <= 400 && !level; ++n) {
        v = exp(v) + kappa;
        if (v.re > RHO_ESC + kappa.re) level = n;
      }
      b[idx] = level;
      // the principal-branch tetration at c = exp(exp kappa): branch 0 at the same c
      inside[idx] = bmp::abs(gamma.im) < PI();
      c0[idx] = tetration(Cx(gamma.re, wrap(gamma.im)), 400, false).level;
    });
    long long differ = 0, in_all = 0, in_differ = 0, out_all = 0, out_equal = 0;
    for (std::size_t k = 0; k < a.size(); ++k) {
      differ += a[k] != b[k];
      if (inside[k]) { ++in_all; in_differ += a[k] != c0[k]; }
      else { ++out_all; out_equal += a[k] == c0[k]; }
    }
    r.note("pixels of the kappa chart here (paper: 770,400)", with_commas(static_cast<long long>(K.size())));
    r.truth_band("pixels whose escape level differs between e^v + kappa and (9.1)", differ == 0, with_commas(differ), "113 of 770,400", "256 bits; a 16th of the pixels");
    r.truth_band("pixels with |Im e^kappa| < pi on which the principal branch at c = exp(exp kappa) differs", in_differ == 0, with_commas(in_differ) + " of " + with_commas(in_all), "37 of 558,312", "the same");
    const Real agree(100.0 * static_cast<double>(out_equal) / static_cast<double>(out_all));
    if (full) r.band("... and the share of the other pixels on which it agrees, in percent (paper: 78.6)", "78.6", agree, Real("76.5"), Real("80.7"), "a 16th of the pixels");
    else r.note("... and the share of the other pixels on which it agrees, in percent", str(agree, 4), "78.6");
  }
  return r.done();
}
