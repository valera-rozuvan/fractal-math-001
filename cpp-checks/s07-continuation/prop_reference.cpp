// Proposition 7.4 (reference orbits), equation (7.3), and the stated reference of Observation 7.5.
#include "continuation.hpp"
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// The two forms of (7.2), written directly on complex numbers, from a reference orbit w^ref (the lift of gamma_ref).
std::vector<Cx> form_orbit(const Cx& gamma, const Real& p, const std::vector<Cx>& wref, bool log_form) {
  std::vector<Cx> w = {gamma};
  for (std::size_t n = 0; n + 1 < wref.size(); ++n) {
    const Cx pw = p * w.back(), ell = log1p_exp(gamma - pw);
    if (log_form) {
      const Cx Lref = wref[n + 1] - p * wref[n];
      w.push_back(pw + Cx(ell.re, Lref.im + wrap(ell.im - Lref.im)));  // Im(L - L^ref) in (-pi, pi]
    } else {
      const Cx u = pw + ell;
      w.push_back(Cx(u.re, wref[n + 1].im + wrap(u.im - wref[n + 1].im)));  // Im(w - w^ref) in (-pi, pi]
    }
  }
  return w;
}
Real orbit_distance(const std::vector<Cx>& a, const std::vector<Cx>& b) {
  Real d = 0;
  for (std::size_t n = 0; n < a.size() && n < b.size(); ++n) d = rmax(d, abs(a[n] - b[n]) / (1 + abs(a[n])));
  return d;
}
}  // namespace

int main() {
  Report r("prop:reference", "Proposition 7.4, equation (7.3), and the reference of Observation 7.5");
  Rng rng(74);
  const Real p52 = Real(5) / 2;

  // (a) a real reference orbit: 0 < c_ref <= c* with its principal orbit, here c_ref = 0.3
  const Cx gref_real(log(Real("0.3")), 0);
  const std::vector<Cx> wref_real = lift_orbit(gref_real, p52, 12);
  Real worst_im = 0, worst_z = 0, worst_log = 0;
  for (const Cx& w : wref_real) worst_im = rmax(worst_im, bmp::abs(w.im));
  for (int i = 0; i < 200; ++i) {
    const Cx g0(rng.uniform(-2, Real("0.8")), rng.uniform(-PI(), PI()));  // on sheet 0
    worst_z = rmax(worst_z, orbit_distance(form_orbit(g0, p52, wref_real, false), principal_orbit_w(g0, p52, 12)));
    const Cx gk(g0.re, g0.im + TWO_PI() * rng.integer(-3, 3));              // on any sheet
    worst_log = rmax(worst_log, orbit_distance(form_orbit(gk, p52, wref_real, true), lift_orbit(gk, p52, 12)));
  }
  r.identity("(a) the orbit of c_ref = 0.3 is real", worst_im, 8);
  r.identity("(a) from it the z-form is the principal rule, for parameters on sheet 0 (200 points, 12 levels)", worst_z, 40);
  r.identity("(a) from it the log-form is the lift, on every sheet", worst_log, 40);

  // the z-form is the usual recursion for delta_n = z_n - z_n^ref with the principal power
  const Cx gref(Real("0.5012"), Real("2.1978"));  // the exterior reference of Observation 7.5
  const std::vector<Cx> wref = lift_orbit(gref, p52, 12);
  Real worst_delta = 0;
  for (int i = 0; i < 100; ++i) {
    const Cx gamma = gref + Cx(rng.uniform(Real("-0.3"), Real("0.3")), rng.uniform(Real("-0.3"), Real("0.3")));
    const std::vector<Cx> w = form_orbit(gamma, p52, wref, false);
    Cx delta = exp(gamma) - exp(gref);
    const Cx delta1 = delta;
    for (std::size_t n = 0; n + 1 < 6; ++n) {
      worst_delta = rmax(worst_delta, rel_err(exp(wref[n]) + delta, exp(w[n])));
      const Cx zref = exp(wref[n]);
      delta = exp(p52 * wref[n]) * (Pow(Cx(1, 0) + delta / zref, p52) - Cx(1, 0)) + delta1;
    }
  }
  r.identity("delta_{n+1} = (z_n^ref)^p ((1 + delta_n/z_n^ref)^p - 1) + delta_1 gives the z-form, 100 points x 5 levels", worst_delta, 60);

  // the forms on the state (rho, k, t), used for the pictures, against the direct ones
  {
    const Exponent e = Exponent::ratio(5, 2);
    const RefOrbit ref = reference_orbit(gref, e, Rule::Lift, 12);
    Real worst = 0;
    for (int i = 0; i < 100; ++i) {
      const Cx gamma(rng.uniform(Real("-0.75"), Real("0.55")), rng.uniform(Real("1.35"), Real("3.05")));
      for (Form form : {Form::Z, Form::Log}) {
        const std::vector<Cx> w = form_orbit(gamma, p52, wref, form == Form::Log);
        Alg1 o(gamma, e, Rule::Lift);
        for (int n = 1; n <= 11; ++n) {
          worst = rmax(worst, abs(o.w() - w[static_cast<std::size_t>(n - 1)]) / (1 + abs(o.w())));
          step_form(o, ref, form);
        }
      }
    }
    r.identity("both forms on the state (rho, k, t) with an exact index against the direct forms, scene W", worst, 60);
  }

  // (b) the form against the reference's branch continued along the straight segment
  {
    const int N = 9;
    const Continuation k(p52, N);
    const std::vector<Cx> wr(wref.begin(), wref.begin() + N);
    long clean[2] = {0, 0}, clean_equal[2] = {0, 0}, crossed[2] = {0, 0}, crossed_equal[2] = {0, 0};
    for (int i = 0; i < 60; ++i) {
      const Cx far = gref + Cx(rng.uniform(Real("-0.5"), Real("0.05")), rng.uniform(Real("-0.4"), Real("0.4")));
      const Cx near = gref + Cx(rng.uniform(Real("-0.02"), Real("0.02")), rng.uniform(Real("-0.02"), Real("0.02")));
      for (int f = 0; f < 2; ++f) {
        const Cx target = f == 0 ? near : far;  // the z-form is the continuation only next to the reference
        // walk along the segment; at each point compare the form with its own continuation over the last step
        Branch cont = k.lift(gref);
        bool seam = false;
        std::vector<Cx> prev = form_orbit(gref, p52, wr, f == 1);
        const int pieces = 400;
        for (int s = 1; s <= pieces; ++s) {
          const Cx g = gref + (target - gref) * (Real(s) / pieces);
          k.move(cont, g);
          Branch from;  // the form at the previous point, as a branch
          from.gamma = gref + (target - gref) * (Real(s - 1) / pieces);
          from.w = prev;
          for (int n = 1; n < N; ++n) from.L.push_back(prev[static_cast<std::size_t>(n)] - p52 * prev[static_cast<std::size_t>(n - 1)]);
          k.move(from, g);
          const std::vector<Cx> here = form_orbit(g, p52, wr, f == 1);
          if (orbit_distance(here, from.w) > Real("1e-30")) seam = true;  // the form has jumped: a seam of it was crossed
          prev = here;
        }
        const bool equal = orbit_distance(prev, cont.w) < Real("1e-30");
        if (seam) { ++crossed[f]; if (equal) ++crossed_equal[f]; }
        else { ++clean[f]; if (equal) ++clean_equal[f]; }
      }
    }
    r.truth("(b) z-form: on every target whose segment crosses none of its seams it is the continued branch", clean_equal[0] == clean[0],
            std::to_string(clean_equal[0]) + " of " + std::to_string(clean[0]) + "; others: " + std::to_string(crossed_equal[0]) + " of " + std::to_string(crossed[0]));
    r.truth("(b) log-form: the same", clean_equal[1] == clean[1],
            std::to_string(clean_equal[1]) + " of " + std::to_string(clean[1]) + "; others: " + std::to_string(crossed_equal[1]) + " of " + std::to_string(crossed[1]));
  }

  // ---- Observation 7.5: the exterior reference escapes at level 7
  r.label("obs:reference");
  {
    Alg1 o(gref, Exponent::ratio(5, 2), Rule::Lift);
    r.count("the exterior reference 0.5012 + 2.1978 i escapes at level", 7, run(o, 200).level);
  }
  // (7.3): to first order the nearest seam of the z-form lies at pi / max_n |dw_n/dgamma| from the reference
  r.label("eq:zform-radius");
  {
    const std::vector<Cx> W = lift_W(std::vector<Cx>(wref.begin(), wref.begin() + 7), gref, p52);  // while the reference is iterated
    Real wmax = 0;
    for (const Cx& v : W) wmax = rmax(wmax, abs(v));
    const Real predicted = PI() / wmax;
    Real nearest = 1000;
    const std::vector<Cx> wr(wref.begin(), wref.begin() + 7);
    for (int dir = 0; dir < 72; ++dir) {  // along 72 rays: the first point where Im(w_n - w_n^ref) reaches +-pi
      const Cx u = cis(TWO_PI() * dir / 72);
      Real lo = 0, hi = 0;
      for (int s = 1; s <= 400 && hi == 0; ++s) {
        const Real d = predicted * 3 * s / 400;
        const std::vector<Cx> w = form_orbit(gref + d * u, p52, wr, false);
        const std::vector<Cx> lift = lift_orbit(gref + d * u, p52, 7);
        if (orbit_distance(w, lift) > Real("1e-30")) hi = d;  // next to the reference the z-form is the lift's branch
        else lo = d;
      }
      if (hi > 0) nearest = rmin(nearest, (lo + hi) / 2);
    }
    r.note("pi / max_n |dw_n/dgamma| at the exterior reference (levels 1..7)", str(predicted, 5));
    r.band("nearest seam of the z-form in units of that distance (paper: 0.88, median over 120 references)", "0.88", nearest / predicted, Real("0.5"), Real("1.3"), "one reference, the stated one; 72 rays");
  }
  return r.done();
}
