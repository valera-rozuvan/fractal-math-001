// Appendix A: the cut-edge metric on synthetic fields. A planted step must be found on every edge it crosses
// and nowhere else; a resolved gradient and an unresolved field must give nothing.
#include "grid.hpp"
#include "report.hpp"

#include <cmath>

using namespace sd;

namespace {
// a field given by a function of the pixel centre, at nx x nx and at twice that
void fields(int nx, const std::function<double(double, double)>& f, std::vector<Pixel>& lo, std::vector<Pixel>& hi) {
  for (int pass = 0; pass < 2; ++pass) {
    const int n = pass ? 2 * nx : nx;
    std::vector<Pixel>& out = pass ? hi : lo;
    out.assign(static_cast<std::size_t>(n) * n, Pixel());
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) {
        Pixel& p = out[static_cast<std::size_t>(j) * n + i];
        p.level = 1;
        p.mu = f((i + 0.5) / n, (j + 0.5) / n);
      }
  }
}
}  // namespace

int main() {
  Report r("app:metrics", "Appendix A: the cut-edge metric on synthetic fields");
  const int nx = 300;
  auto smooth = [](double x, double y) { return 12.0 + 3.0 * std::sin(1.7 * x) * std::cos(1.3 * y); };
  auto above = [](double x, double y) { return y > 0.52 + 0.2 * std::sin(5.0 * x); };  // the planted curve

  std::vector<Pixel> lo, hi;
  // a step of height 0.6 planted on a smooth field
  fields(nx, [&](double x, double y) { return smooth(x, y) + (above(x, y) ? 0.6 : 0.0); }, lo, hi);
  const CutScore s = cut_edges(lo, nx, nx, hi);
  long long planted = 0, found = 0, elsewhere = 0;
  for (int j = 0; j < nx; ++j)
    for (int i = 0; i < nx; ++i) {
      const double x = (i + 0.5) / nx, y = (j + 0.5) / nx;
      const std::size_t p = static_cast<std::size_t>(j) * nx + i;
      if (i + 1 < nx) {
        const bool crosses = above(x, y) != above(x + 1.0 / nx, y);
        planted += crosses;
        found += crosses && s.cut_h[p];
        elsewhere += !crosses && s.cut_h[p];
      }
      if (j + 1 < nx) {
        const bool crosses = above(x, y) != above(x, y + 1.0 / nx);
        planted += crosses;
        found += crosses && s.cut_v[p];
        elsewhere += !crosses && s.cut_v[p];
      }
    }
  r.note("edges crossed by the planted step (the paper's own planted step: 1,964)", with_commas(planted), "1,964");
  r.truth("the planted step is recovered on every one of them", found == planted, with_commas(found) + " of " + with_commas(planted), "1,964 of 1,964");
  r.count("cut edges reported elsewhere", 0, elsewhere);

  // a gradient that is resolved: J = 0.4 per coarse pixel, halved at twice the resolution
  fields(nx, [&](double x, double) { return 0.4 * nx * x; }, lo, hi);
  r.count("a ramp of 0.4 per pixel (above the threshold 0.25, but halved under refinement): cut edges", 0, cut_edges(lo, nx, nx, hi).cut_edges);
  // an unresolved field: every pixel jumps against its neighbours; the roughness rule makes it ineligible
  fields(nx, [&](double x, double y) { return 12.0 + 2.0 * std::sin(9000.0 * x * x + 7000.0 * y); }, lo, hi);
  const CutScore rough = cut_edges(lo, nx, nx, hi);
  r.count("an unresolved field: cut edges", 0, rough.cut_edges);
  r.note("... its edges that are eligible / that would be cut edges without the eligibility rule",
         with_commas(rough.eligible_edges) + " / " + with_commas(cut_edges(lo, nx, nx, hi, 0.25, 0.7, -1.0).cut_edges));
  r.note("the twelve integer fields of the paper: see integer_controls (the two full views)", "");
  return r.done();
}
