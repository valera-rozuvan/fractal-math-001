// Scene W (z^{5/2} + c, unrolled, Re gamma in [-0.75, 0.55], Im gamma in [1.35, 3.05], 600 x 785 pixels,
// 200 levels): the pointwise rows of Table 3 and its rows for the stated references.
#include "scores.hpp"

using namespace sd;

namespace {
PixelKernel form_kernel(const Exponent& e, const RefOrbit& ref, Form form, int levels) {
  return [e, ref, form, levels](const Cx& gamma) {
    Pixel px;
    Alg1 o(gamma, e, Rule::Lift);
    const Outcome out = run_form(o, ref, form, levels);
    px.level = out.level;
    if (out.level) px.mu = dbl(out.mu);
    return px;
  };
}
double escaping(const std::vector<Pixel>& px) {
  long long n = 0;
  for (const Pixel& p : px) n += p.escaped();
  return static_cast<double>(n) / static_cast<double>(px.size());
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("tab:window", "Scene W: pointwise rules and reference forms (Table 3)");
  r.note("pixels across (paper: 600), rows, threads", std::to_string(nx) + ", " + std::to_string(scene('W', nx).ny) + ", " + std::to_string(thread_count()));
  const Window W = scene('W', nx);
  const Exponent e = Exponent::ratio(5, 2);
  const int levels = scene_levels('W');

  const RuleScore P = score(W, power_kernel(e, Rule::Principal, levels), 64);
  const RuleScore L = score(W, power_kernel(e, Rule::Lift, levels), 64);
  const RuleScore C = score(W, power_kernel(e, Rule::CAnchored, levels), 64);
  compare_count(r, "principal: cut edges", 607, P.cut.cut_edges, full, 0.10);
  compare_count(r, "c-anchored: cut edges", 87, C.cut.cut_edges, full, 0.15);
  compare_count(r, "lift: cut edges", 3857, L.cut.cut_edges, full, 0.10);
  compare_share(r, "principal: escaping share", "54.5", P.escaping, full);
  compare_share(r, "c-anchored: escaping share", "55.3", C.escaping, full);
  compare_share(r, "lift: escaping share", "98.6", L.escaping, full);

  // ---- reference forms. From c_ref = 0.3 the z-form is the principal rule and the log-form the lift (Proposition 7.4 (a)).
  r.label("tab:window (references)");
  {
    const RefOrbit real_ref = reference_orbit(Cx(log(Real("0.3")), 0), e, Rule::Lift, levels + 2);
    const std::vector<Pixel> z = compute(W, form_kernel(e, real_ref, Form::Z, levels)), lg = compute(W, form_kernel(e, real_ref, Form::Log, levels));
    long long dz = 0, dl = 0;
    for (std::size_t k = 0; k < z.size(); ++k) {
      dz += z[k].level != P.lo[k].level;
      dl += lg[k].level != L.lo[k].level;
    }
    r.count("z-form from c = 0.3: pixels whose escape level differs from the principal rule's", 0, dz);
    r.count("log-form from c = 0.3: pixels whose escape level differs from the lift's", 0, dl);
  }
  // The exterior reference. The paper prints it as 0.5012 + 2.1978 i. Looked up: it is the centre of the pixel
  // (577, 391) of this grid, 0.50125 + 2.197834... i. The log-form does not care; the z-form does: its picture
  // from a reference that escapes changes with digits of the reference that the paper does not print.
  {
    const RefOrbit ext = reference_orbit(scene('W', 600).gamma(577, 391), e, Rule::Lift, levels + 2);
    const PixelKernel kz = form_kernel(e, ext, Form::Z, levels), kl = form_kernel(e, ext, Form::Log, levels);
    const std::vector<Pixel> z = compute(W, kz), lg = compute(W, kl);
    const std::vector<Pixel> z_hi = compute(W.refined(), kz), lg_hi = compute(W.refined(), kl);
    compare_share(r, "log-form, exterior reference: escaping share", "99.4", escaping(lg), full);
    compare_count(r, "log-form, exterior reference: cut edges", 4008, cut_edges(lg, W.nx, W.ny, lg_hi).cut_edges, full, 0.10);
    long long on_lift = 0;
    for (std::size_t k = 0; k < lg.size(); ++k) on_lift += lg[k].level == L.lo[k].level;
    r.note("log-form, exterior reference: pixels with the escape level of the lift, in percent", str(Real(100.0 * static_cast<double>(on_lift) / static_cast<double>(lg.size())), 4));
    const Real share_z(100.0 * escaping(z));
    if (full) r.band("z-form, exterior reference: escaping share, in percent (paper: 99.91)", "99.91", share_z, Real("99.7"), Real(100), "the reference at the pixel centre; the row depends on its digits");
    else r.note("z-form, exterior reference: escaping share, in percent  [not the paper's size]", str(share_z, 5), "99.91");
    compare_count(r, "z-form, exterior reference: cut edges", 1580, cut_edges(z, W.nx, W.ny, z_hi).cut_edges, full, 0.10);
    // the same from the reference exactly as printed
    const RefOrbit printed = reference_orbit(Cx(Real("0.5012"), Real("2.1978")), e, Rule::Lift, levels + 2);
    const std::vector<Pixel> zp = compute(W, form_kernel(e, printed, Form::Z, levels)), lp = compute(W, form_kernel(e, printed, Form::Log, levels));
    r.note("from the reference as printed, 0.5012 + 2.1978 i: escaping share of the z-form / of the log-form, in percent", str(Real(100.0 * escaping(zp)), 5) + " / " + str(Real(100.0 * escaping(lp)), 5), "99.91 / 99.4");
  }
  return r.done();
}
