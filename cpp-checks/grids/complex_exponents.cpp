// Complex exponents on the c-plane window of width 4: Observations 5.6 and 9.8 (i)-(iii), 5.5 (v).
#include "scores.hpp"

using namespace sd;

namespace {
// one orbit of z^p + c for complex p under a pointwise rule, on complex numbers; aux[0] = |z_N / c - 1| at the
// last level, aux[1] = the unwrapped angle there
PixelKernel complex_kernel(const Cx& p, Rule rule, int levels) {
  return [p, rule, levels](const Cx& gamma) {
    Pixel px;
    Cx w = rule == Rule::Principal ? Cx(gamma.re, wrap(gamma.im)) : gamma;
    for (int n = 1; n <= levels; ++n) {
      if (w.re > RHO_ESC) {
        px.level = n;
        px.mu = dbl(Real(n) - log(w.re / RHO_ESC) / log(abs(p)));  // the count (2.4) with ln|p|
        return px;
      }
      if (rule == Rule::Lift) w = lift_F(w, gamma, p);
      else if (rule == Rule::CAnchored) w = gamma + log1p_exp(p * w - gamma);
      else {
        const Cx pw = p * w, u = pw + log1p_exp(gamma - pw);
        w = Cx(u.re, wrap(u.im));
      }
    }
    px.aux[0] = dbl(abs(exp(Cx(w.re - gamma.re, wrap(w.im - gamma.im))) - Cx(1, 0)));
    px.aux[1] = dbl(w.im);
    return px;
  };
}
double share_escaping(const std::vector<Pixel>& px) {
  long long n = 0;
  for (const Pixel& p : px) n += p.escaped();
  return static_cast<double>(n) / static_cast<double>(px.size());
}
}  // namespace

int main(int argc, char** argv) {
  const int nx = parse_width(argc, argv);
  const bool full = nx == 600;
  Report r("obs:complex-lift", "Complex exponents on the window of width 4: Observations 5.6, 9.8, 5.5 (v)");
  r.note("pixels across (paper: 600), threads", std::to_string(nx) + ", " + std::to_string(thread_count()));
  const Window A = scene('A', nx);
  const int levels = 200;

  struct Case { const char* name; Cx p; const char* esc_p; const char* esc_l; const char* esc_c; const char* stuck; long long cut; };
  for (const Case& cs : {Case{"2 + 0.3 i", Cx(2, Real("0.3")), "84.0", "51.9", "81.2", "39.1", 4992}, Case{"2 + i", Cx(2, 1), "60.7", "27.3", "60.4", "43.0", 6678}}) {
    const std::string name = std::string("p = ") + cs.name;
    const RuleScore P = score(A, complex_kernel(cs.p, Rule::Principal, levels), 40);
    const std::vector<Pixel> L = compute(A, complex_kernel(cs.p, Rule::Lift, levels)), C = compute(A, complex_kernel(cs.p, Rule::CAnchored, levels));
    r.label("obs:complex-lift (iii)");
    compare_share(r, name + ": escaping share, principal rule", cs.esc_p, P.escaping, full);
    compare_share(r, name + ": escaping share, lift", cs.esc_l, share_escaping(L), full);
    compare_share(r, name + ": escaping share, c-anchored rule", cs.esc_c, share_escaping(C), full);
    // (i) the class of Proposition 9.7 (a): not escaped, the angle has run away, and z_N = c
    long long runaway = 0, at_c = 0;
    for (const Pixel& p : L)
      if (!p.escaped() && std::fabs(p.aux[1]) > 1e6) {
        ++runaway;
        if (p.aux[0] < 1e-9) ++at_c;
      }
    r.label("obs:complex-lift (i)");
    compare_share(r, name + ": share of the window in the class of Proposition 9.7 (a), under the lift", cs.stuck, static_cast<double>(runaway) / static_cast<double>(L.size()), full);
    if (cs.p.im < Real("0.5")) {
      compare_count(r, name + ": pixels that do not escape and whose angle has run away", 140642, runaway, full, 0.005);
      r.truth(name + ": all of them have z_N = c to 1e-9", at_c == runaway, with_commas(at_c) + " of " + with_commas(runaway));
      // (ii) for Re Lambda < -2 the class read from Im Lambda alone: trapped inside |Im Lambda| < pi, at c above,
      // escaping below. Looked up: this one is measured on the unrolled plane, Re gamma in (-8, 6), the sheets
      // -3 .. 3, 420 x 192 pixels per sheet (the Observation's heading names the c-plane window for all its items).
      r.label("obs:complex-lift (ii)");
      const int gx = static_cast<int>(420 * nx / 600), gy = static_cast<int>(192 * nx / 600);
      const std::size_t per = static_cast<std::size_t>(gx) * gy;
      std::vector<char> is_far(per * 7, 0), is_wrong(per * 7, 0);
      const PixelKernel lift = complex_kernel(cs.p, Rule::Lift, levels);
      par_for(per * 7, [&](std::size_t idx) {
        const int k = static_cast<int>(idx / per) - 3;
        const std::size_t rest = idx % per;
        const Cx g(Real(-8) + Real(14) * (Real(static_cast<int>(rest % static_cast<std::size_t>(gx))) + Real(0.5)) / gx,
                   TWO_PI() * k - PI() + TWO_PI() * (Real(static_cast<int>(rest / static_cast<std::size_t>(gx))) + Real(0.5)) / gy);
        const Cx lam = (cs.p - Cx(1, 0)) * g;
        if (!(lam.re < -2)) return;
        is_far[idx] = 1;
        const Pixel px = lift(g);
        const int actual = px.escaped() ? -1 : (std::fabs(px.aux[1] - dbl(g.im)) > 1e6 ? 1 : 0);
        const int predicted = lam.im > PI() ? 1 : (lam.im < -PI() ? -1 : 0);
        is_wrong[idx] = actual != predicted;
      });
      long long far = 0, wrong = 0;
      for (std::size_t q = 0; q < is_far.size(); ++q) {
        far += is_far[q];
        wrong += is_wrong[q];
      }
      compare_count(r, name + ": pixels with Re Lambda < -2 on the sheets -3 .. 3", 242465, far, full, 0.002);
      compare_count(r, name + ": ... whose class is not the one read from Im Lambda", 44, wrong, full, 0.5);
    }
    r.label("obs:complex-principal");
    compare_count(r, name + ": cut edges of the principal rule (paper's count used its own smooth count)", cs.cut, P.cut.cut_edges, full, 0.3);
    if (cs.p.im < Real("0.5")) {
      r.label("obs:mirror (v)");
      long long pairs = 0, cuts = 0;
      for (int i = 0; i < A.nx / 2; ++i) {
        const std::size_t below = A.at(i, A.ny / 2 - 1);
        if (P.lo[below].escaped() && P.lo[below + static_cast<std::size_t>(A.nx)].escaped()) {
          ++pairs;
          if (P.cut.cut_v[below]) ++cuts;
        }
      }
      compare_count(r, name + ", principal: exterior pixel pairs across the negative real axis", 145, pairs, full, 0.03);
      compare_count(r, "... of which cut edges (no mirror hides them)", 122, cuts, full, 0.15);
    }
  }
  return r.done();
}
