// Proposition 5.2 (the cut is a mirror), Corollary 5.3 (the visible jump), Remark 5.4 (parity),
// Observation 5.5 (i), (ii).
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

namespace {
// principal rule from a given z at level `level`: iterate to escape; returns the smooth count and the state
struct Escape { int level = 0; Real mu, rho, theta; };
Escape principal_from(Cx z, const Cx& c, const Real& p, int level, int max_levels = 400) {
  const Cx gamma = Log(c);
  Cx w = Log(z);
  Escape e;
  for (int n = level; n <= max_levels; ++n) {
    if (w.re > RHO_ESC) {
      e.level = n;
      e.rho = w.re;
      e.theta = w.im;
      e.mu = Real(n) - log(w.re / RHO_ESC) / log(p);
      return e;
    }
    const Cx pw = p * w;
    const Cx u = pw + log1p_exp(gamma - pw);
    w = Cx(u.re, wrap(u.im));
  }
  return e;
}
// the point of the level-2 seam of the principal rule on |c| = rad: z_2 = Pow(c, p) + c on the negative real axis
Real seam2_angle(const Real& p, const Real& rad) {
  Real lo = PI() / p * Real("0.6"), hi = PI() / p * Real("1.45");
  auto im_z2 = [&](const Real& th) { const Cx c = rad * cis(th); return (Pow(c, p) + c).im; };
  for (int it = 0; it < BITS + 8; ++it) {
    const Real mid = (lo + hi) / 2;
    if ((im_z2(lo) > 0) == (im_z2(mid) > 0)) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}
}  // namespace

int main() {
  Report r("prop:mirror", "Proposition 5.2, Corollary 5.3, Remark 5.4, Observation 5.5 (i), (ii)");
  Rng rng(52);

  // (a) f_c(conj z) = conj f_c(z) + 2 i Im c off the cut, real p
  Real worst_a = 0, worst_b = 0, worst_gap = 0, worst_c = 0, worst_lin = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 200; ++i) {
      const Cx z(rng.uniform(-3, 3), rng.uniform(-3, 3)), c(rng.uniform(-2, 2), rng.uniform(-2, 2));
      const Cx lhs = Pow(conj(z), e.p) + c, rhs = conj(Pow(z, e.p) + c) + Cx(0, 2 * c.im);
      worst_a = rmax(worst_a, rel_err(lhs, rhs));
      // (b) the two one-sided values at -s
      const Real s = rng.uniform(Real("0.1"), 4), eps = pow2(-200);
      const Cx zp = Pow(Cx(-s, eps), e.p) + c, zm = Pow(Cx(-s, -eps), e.p) + c;  // from above and from below
      worst_b = rmax(worst_b, rel_err(zp, pow(s, e.p) * cis(PI() * e.p) + c));
      worst_b = rmax(worst_b, rel_err(zm, pow(s, e.p) * cis(-PI() * e.p) + c));
      worst_b = rmax(worst_b, rel_err(zm, conj(zp) + Cx(0, 2 * c.im)));
      worst_gap = rmax(worst_gap, bmp::abs(abs(zp - zm) - 2 * bmp::abs(sin(PI() * e.p)) * pow(s, e.p)) / pow(s, e.p));
      // (c) s^p >= 2|c|: ln|z+| - ln|z-| = 2 sin(pi p) Im c / s^p + O(|c|^2 / s^{2p})
      const Real big = pow(2 * abs(c) * rng.uniform(1, 30) + Real("1e-3"), 1 / e.p);
      const Cx yp = pow(big, e.p) * cis(PI() * e.p) + c, ym = pow(big, e.p) * cis(-PI() * e.p) + c;
      const Real diff = log(abs(yp)) - log(abs(ym)), first = 2 * sin(PI() * e.p) * c.im / pow(big, e.p);
      worst_c = rmax(worst_c, bmp::abs(diff - first) / (norm(c) / pow(big, 2 * e.p)));
      // the recursion of the deviation: eps_{n+1} = 2 i Im c + p Pow(conj z+, p-1) eps_n + O(eps^2)
      const Cx dev(pow2(-80) * rng.uniform(-1, 1), pow2(-80) * rng.uniform(-1, 1));
      const Cx zminus = conj(z) + dev;
      const Cx next_dev = (Pow(zminus, e.p) + c) - conj(Pow(z, e.p) + c);
      const Cx linear = Cx(0, 2 * c.im) + e.p * Pow(conj(z), e.p - 1) * dev;
      if (!(z.re < 0 && bmp::abs(z.im) < Real("0.01"))) worst_lin = rmax(worst_lin, abs(next_dev - linear) / (1 + pow(abs(z), e.p - 2)));
    }
  r.identity("(a) f_c(conj z) = conj f_c(z) + 2 i Im c, 6 exponents x 200 points", worst_a, 40);
  r.below("(b) z+- = s^p e^{+-i pi p} + c and z- = conj z+ + 2 i Im c, at -s +- i 2^-200", worst_b, pow2(-180));
  r.below("(b) |z+ - z-| = 2 |sin pi p| s^p (relative)", worst_gap, pow2(-180));
  r.below("(c) remainder of ln|z+| - ln|z-| in units of |c|^2 / s^{2p} (it is O of that)", worst_c, Real(2));
  r.below("deviation from the mirror: eps_{n+1} = 2 i Im c + p Pow(conj z+, p-1) eps_n, remainder at |eps| = 2^-80", worst_lin, pow2(-150));
  r.label("obs:mirror (i)");
  r.note("z- = conj z+ + 2 i Im c across the cut (paper: to 3e-12 on scene A, double precision)", as_pow2(worst_b), "3e-12");

  // ---- Corollary 5.3 at the seam of level 2 of the principal rule, p = 5/2
  r.label("cor:mu-jump");
  const Real p52 = Real(5) / 2;
  struct Row { const char* radius; const char* paper; };
  Real worst_exact = 0, worst_first = 0;
  for (const Row& row : {Row{"1.5", "0.24"}, Row{"3", ""}, Row{"10", ""}, Row{"100", "2e-12"}}) {
    const Real rad(row.radius), th = seam2_angle(p52, rad), eps = pow2(-220);
    const Cx c = rad * cis(th);
    const Real s = abs(Pow(c, p52) + c);  // z_2 = -s on the seam
    const Cx zplus = pow(s, p52) * cis(PI() * p52) + c, zminus = pow(s, p52) * cis(-PI() * p52) + c;  // z_3 on the two sides
    const Escape ep = principal_from(zplus, c, p52, 3), em = principal_from(zminus, c, p52, 3);
    const Real jump = ep.mu - em.mu;
    const Real rho_p = log(abs(zplus)), rho_m = log(abs(zminus));
    const Real exact = -log(rho_p / rho_m) / log(p52);
    const Real first = -2 * sin(PI() * p52) * c.im / (pow(s, p52) * rmin(rho_p, rho_m) * log(p52));
    // the remainder of the corollary is O(|c| / (rho |z|^p))
    const Real unit = rad / (rmin(rho_p, rho_m) * pow(rmin(abs(zplus), abs(zminus)), p52));
    worst_exact = rmax(worst_exact, bmp::abs(jump - exact) / unit);
    worst_first = rmax(worst_first, bmp::abs(jump / exact - 1));
    if (rad == Real("1.5")) r.note("|c| = 1.5: the first-order form is off by this share (there |c|/s^p is not small)", str(bmp::abs(first / jump - 1), 3));
    (void)eps;
    if (row.paper[0]) {
      r.label("obs:mirror (ii)");
      r.digits(std::string("p = 5/2: jump of mu across the seam of level 2 at |c| = ") + row.radius, row.paper, bmp::abs(jump));
      r.note("... Corollary 5.3: exact form / first-order form", str(bmp::abs(exact), 4) + " / " + str(bmp::abs(first), 4));
      r.label("cor:mu-jump");
    } else {
      r.note(std::string("|c| = ") + row.radius + ": jump of mu, measured / first-order form", str(bmp::abs(jump), 5) + " / " + str(bmp::abs(first), 5));
    }
  }
  r.below("mu+ - mu- + ln(rho+/rho-)/ln p in units of |c| / (rho |z|^p), |c| = 1.5, 3, 10, 100", worst_exact, Real(4));
  r.below("-ln(rho+/rho-)/ln p against the measured jump, largest relative deviation (paper: two digits)", worst_first, Real("0.02"));
  // far out the jump decays like |c|^{1 - p^m} / ln|c| with m = 2
  {
    auto jump_at = [&](const Real& rad) {
      const Real th = seam2_angle(p52, rad);
      const Cx c = rad * cis(th);
      const Real s = abs(Pow(c, p52) + c);
      const Escape ep = principal_from(pow(s, p52) * cis(PI() * p52) + c, c, p52, 3), em = principal_from(pow(s, p52) * cis(-PI() * p52) + c, c, p52, 3);
      return bmp::abs(ep.mu - em.mu);
    };
    const Real slope = log(jump_at(Real(1000)) * log(Real(1000)) / (jump_at(Real(100)) * log(Real(100)))) / log(Real(10));
    r.digits("far out the jump decays like |c|^{1 - p^2} / ln|c|: the exponent between |c| = 100 and 1000", "-5.25", slope);
  }
  // p = phi: the exponent 1 - p^2 and the jump at the edge of a window of width 4
  r.label("obs:mirror (ii)");
  r.digits("p = phi: the exponent 1 - p^2", "-1.62", 1 - PHI() * PHI());
  {
    const Real rad(2), th = seam2_angle(PHI(), rad);
    const Cx c = rad * cis(th);
    const Real s = abs(Pow(c, PHI()) + c);
    const Escape ep = principal_from(pow(s, PHI()) * cis(PI() * PHI()) + c, c, PHI(), 3), em = principal_from(pow(s, PHI()) * cis(-PI() * PHI()) + c, c, PHI(), 3);
    r.truth("p = phi: at |c| = 2, the edge of a window of width 4, the jump is still above the threshold 0.25", bmp::abs(ep.mu - em.mu) > Real("0.25"), str(bmp::abs(ep.mu - em.mu), 5), "visible");
  }

  // ---- Remark 5.4: at escape the two continuations are mirror images up to a small relative deviation
  r.label("rem:parity");
  {
    Real worst_even = 0, worst_odd = 0, worst_unit = 0;
    for (const Real& rad : {Real(3), Real(10), Real(30)}) {
      const Real th = seam2_angle(p52, rad);
      const Cx c = rad * cis(th);
      const Real s = abs(Pow(c, p52) + c);
      const Cx zplus = pow(s, p52) * cis(PI() * p52) + c, zminus = pow(s, p52) * cis(-PI() * p52) + c;
      const Escape ep = principal_from(zplus, c, p52, 3), em = principal_from(zminus, c, p52, 3);
      // the estimate of the remark: (rho_esc / rho_{m+1}) |Im c| / |z_{m+1}|
      const Real unit = (RHO_ESC / log(abs(zplus))) * bmp::abs(c.im) / abs(zplus);
      worst_unit = rmax(worst_unit, unit);
      worst_even = rmax(worst_even, bmp::abs(cos(ep.theta) - cos(em.theta)) / unit);  // an even colouring
      worst_odd = rmax(worst_odd, bmp::abs(sin(ep.theta) + sin(em.theta)) / unit);    // an odd one changes sign
    }
    r.below("even colouring cos(theta) at escape: difference across the seam, in units of the estimate", worst_even, Real(10));
    r.below("odd colouring sin(theta): the sum across the seam (the values are opposite), in the same units", worst_odd, Real(10));
    r.note("the estimate (rho_esc/rho_{m+1}) |Im c| / |z_{m+1}| at |c| = 3 (largest of 3, 10, 30)", str(worst_unit, 4));
  }
  return r.done();
}
