// Integer exponents as controls: Observation 3.4, 3.15 (iv), 6.6 (iii) and the calibration of Appendix A.
// For p = 2 and p = 3 every reported cut edge would be false, and the lift must give the classical picture.
#include "scores.hpp"

#include <cmath>
#include <complex>

using namespace sd;
using cd = std::complex<double>;

namespace {
// the classical iteration z_1 = c, z_{n+1} = z_n^d + c: the level at which ln|z_n| first exceeds 46
int classical_level(const Cx& c, int d, int levels, Real* green = nullptr) {
  Cx z = c;
  const Real limit = exp(Real(2 * RHO_ESC));  // |z|^2 > e^92
  for (int n = 1; n <= levels; ++n) {
    if (norm(z) > limit) {
      if (green) *green = log(norm(z)) / 2 / pow(Real(d), n - 1);
      return n;
    }
    z = (d == 2 ? z * z : z * z * z) + c;
  }
  return 0;
}
// the lift in double precision (the step of Section 3.1): does it escape within `levels`?
int double_lift_level(cd gamma, double p, int levels) {
  cd w = gamma;
  for (int n = 1; n <= levels; ++n) {
    if (w.real() > RHO_ESC) return n;
    const cd u = p * w, d = gamma - u;
    cd ell;
    if (d.real() > 36.0) {
      ell = cd(d.real(), d.imag() - 6.283185307179586476925 * std::ceil(d.imag() / 6.283185307179586476925 - 0.5));
    } else {
      const cd x = std::exp(d);
      ell = cd(0.5 * std::log1p(2.0 * x.real() + std::norm(x)), std::atan2(x.imag(), 1.0 + x.real()));
    }
    w = u + ell;
  }
  return 0;
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("obs:integer", "Integer exponents: the lift against the classical iteration, and the scores on a control");
  r.note("pixels across (paper: 600), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window A = scene('A', nx);
  const int levels = 200;

  for (int d = 2; d <= 3; ++d) {
    const Exponent e = Exponent::ratio(d, 1);
    const std::string name = "p = " + std::to_string(d);
    const RuleScore L = score(A, power_kernel(e, Rule::Lift, levels), 40);
    std::vector<int> classical(A.size());
    std::vector<int> false_escape(A.size(), 0);
    par_for(A.size(), [&](std::size_t idx) {
      const int i = static_cast<int>(idx % static_cast<std::size_t>(A.nx)), j = static_cast<int>(idx / static_cast<std::size_t>(A.nx));
      const Cx c = A.point(i, j);
      classical[idx] = classical_level(c, d, levels);
      const Cx g = A.gamma(i, j);
      if (!classical[idx] && double_lift_level(cd(dbl(g.re), dbl(g.im)), d, levels)) false_escape[idx] = 1;
    });
    long long same = 0, interior = 0, trapped = 0, winding = 0, falses = 0;
    for (std::size_t k = 0; k < A.size(); ++k) {
      same += classical[k] == L.lo[k].level;
      falses += false_escape[k];
      if (!classical[k]) {
        ++interior;
        if (L.lo[k].left_band) ++winding;
        else ++trapped;
      }
    }
    r.label("obs:integer");
    compare_count(r, name + ": pixels", 360000, static_cast<long long>(A.size()), full, 0);
    compare_count(r, name + ": pixels on which the lift with an exact index gives the classical escape level", 360000, same, full, 0);
    r.note(name + ": cut edges of the lift's count / eligible edges (a control: every one would be false)", with_commas(L.cut.cut_edges) + " of " + with_commas(L.cut.eligible_edges));
    r.truth(name + ": the escape count shows none of the lift's " + with_commas(L.seam.seam_edges) + " seam edges", L.cut.cut_edges == 0);
    if (d == 2) {
      r.label("obs:classes (iv)");
      compare_count(r, "p = 2, principal sheet: interior pixels that are trapped", 15564, trapped, full, 0.002);
      compare_count(r, "p = 2, principal sheet: interior pixels that are winding", 18804, winding, full, 0.002);
    }
    r.label("obs:horizon (iii)");
    compare_count(r, name + ": interior pixels that double precision lets escape within 200 levels", d == 2 ? 18022 : 20600, falses, full, 0.03);
    r.truth(name + ": with the exact index, none", same == static_cast<long long>(A.size()));
    r.label("app:metrics");
    {  // the count with no eligibility rule at all: what the roughness test is for
      const CutScore raw = cut_edges(L.lo, A.nx, A.ny, L.hi, 0.25, 0.7, -1.0);
      r.note(name + ", full view: 'cut edges' reported without the eligibility rule (all false)", with_commas(raw.cut_edges));
    }

    // the other sheets: same escape level on the sheets -2 .. 4, and for p = 2 the classes on sheet 1
    r.label("obs:integer");
    const Window small = scene('A', nx / 4);
    std::vector<int> base(small.size());
    par_for(small.size(), [&](std::size_t idx) {
      base[idx] = classical_level(small.point(static_cast<int>(idx % static_cast<std::size_t>(small.nx)), static_cast<int>(idx / static_cast<std::size_t>(small.nx))), d, levels);
    });
    long long sheets_same = 0, sheets_all = 0;
    for (int k = -2; k <= 4; ++k) {
      std::vector<int> lv(small.size());
      par_for(small.size(), [&](std::size_t idx) {
        const Cx g = small.gamma(static_cast<int>(idx % static_cast<std::size_t>(small.nx)), static_cast<int>(idx / static_cast<std::size_t>(small.nx)));
        Alg1 o(g.re, Int(k), g.im / TWO_PI(), e, Rule::Lift);
        lv[idx] = run(o, levels).level;
      });
      for (std::size_t q = 0; q < lv.size(); ++q) {
        ++sheets_all;
        sheets_same += lv[q] == base[q];
      }
    }
    r.truth(name + ": the same escape level on the sheets -2 .. 4 of gamma (a quarter of the width)", sheets_same == sheets_all, with_commas(sheets_same) + " of " + with_commas(sheets_all));
    if (d == 2) {
      std::vector<int> wind1(A.size(), 0);
      par_for(A.size(), [&](std::size_t idx) {
        if (classical[idx]) return;
        const Cx g = A.gamma(static_cast<int>(idx % static_cast<std::size_t>(A.nx)), static_cast<int>(idx / static_cast<std::size_t>(A.nx)));
        Alg1 o(g.re, Int(1), g.im / TWO_PI(), e, Rule::Lift);
        const Outcome out = run(o, levels);
        wind1[idx] = out.winding() ? 1 : 0;
      });
      long long w1 = 0;
      for (int v : wind1) w1 += v;
      r.label("obs:classes (iv)");
      compare_count(r, "p = 2, sheet 1: interior pixels, all winding", 34368, w1, full, 0.002);
      r.truth("p = 2, sheet 1: every interior pixel is winding", w1 == interior);
    }

    // Im B jumps by 2 pi / d^{m-1} across a seam of level m of the lift. The seam is located on the pixel edge
    // by bisection of the side code of that level, and B is taken on both sides of it.
    if (d == 2) {
      r.label("obs:integer");
      auto B_of = [&](const Cx& g) {
        Alg1 o(g, e, Rule::Lift);
        while (o.rho < 4000) o.step();  // far beyond the escape radius: B = w_n / 2^{n-1} to full accuracy
        const Real scale = pow(Real(2), o.n - 1);
        return Cx(o.rho / scale, TWO_PI() * o.turns() / scale);
      };
      auto code_at = [&](const Cx& g, int m) {  // the side of Log(1 + X_{m-1}): +1, -1 or 0
        Alg1 o(g, e, Rule::Lift);
        for (int n = 1; n < m; ++n) o.step();
        if (bmp::abs(o.ell.im) <= PI() / 2) return 0;
        return o.ell.im >= 0 ? 1 : -1;
      };
      struct Edge { std::size_t p; int m; };
      std::vector<Edge> edges;
      std::vector<int> taken(12, 0);
      for (int j = 0; j < A.ny; ++j)
        for (int i = 0; i + 1 < A.nx; ++i) {
          const std::size_t p = A.at(i, j);
          const int m = L.seam.level_h[p];
          if (m < 3 || m > 11 || !L.lo[p].escaped() || !L.lo[p + 1].escaped() || L.lo[p].level <= m || L.lo[p + 1].level <= m) continue;
          if (taken[static_cast<std::size_t>(m)]++ < 30) edges.push_back({p, m});
        }
      std::vector<Real> ratio(edges.size(), Real(0)), green_err(edges.size(), Real(0));
      par_for(edges.size(), [&](std::size_t q) {
        const int i = static_cast<int>(edges[q].p % static_cast<std::size_t>(A.nx)), j = static_cast<int>(edges[q].p / static_cast<std::size_t>(A.nx)), m = edges[q].m;
        Cx a = A.gamma(i, j), b = A.gamma(i + 1, j);
        const int ca = code_at(a, m);
        if (ca == 0 || code_at(b, m) != -ca) return;
        for (int it = 0; it < 120; ++it) {  // the flip of the code of level m between a and b
          const Cx mid = (a + b) / Real(2);
          const int cm = code_at(mid, m);
          if (cm == ca) a = mid;
          else if (cm == -ca) b = mid;
          else return;  // the edge leaves the neighbourhood of the cut: not a clean crossing
        }
        const Cx Ba = B_of(a), Bb = B_of(b);
        ratio[q] = bmp::abs(Bb.im - Ba.im) / (TWO_PI() / pow(Real(2), m - 1));
        // Re B against the potential from the moduli of the classical orbit
        const Cx c = exp(a);
        Cx z = c;
        int n = 1;
        while (norm(z) < exp(Real(8000))) { z = z * z + c; ++n; }
        green_err[q] = bmp::abs(Ba.re - log(norm(z)) / 2 / pow(Real(2), n - 1));
      });
      Real worst_ratio = 0, worst_green = 0;
      long long used = 0;
      for (std::size_t q = 0; q < edges.size(); ++q) {
        if (ratio[q] == 0) continue;
        ++used;
        worst_ratio = rmax(worst_ratio, bmp::abs(ratio[q] - 1));
        worst_green = rmax(worst_green, green_err[q]);
      }
      r.note("p = 2: seam edges of the levels 3..11 between escaping pixels on which the seam was located", with_commas(used));
      r.below("p = 2: jump of Im B across a seam of level m, in units of 2 pi / 2^{m-1}, minus 1 (paper: ratio 1.0000)", worst_ratio, pow2(-80), "1.0000");
      r.below("p = 2: |Re B - potential| at those points (paper: 4e-16)", worst_green, pow2(-(BITS - 60)), "4e-16");
    }
  }
  return r.done();
}
