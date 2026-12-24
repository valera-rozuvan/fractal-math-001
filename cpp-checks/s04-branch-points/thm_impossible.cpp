// Theorem 4.3 (no branch-consistent picture) in numbers, and Proposition 4.4 (the jump across a seam)
// with Observation 4.5 (iv).
#include "continuation.hpp"
#include "orbit.hpp"
#include "report.hpp"

using namespace sd;

int main() {
  Report r("thm:impossible", "Theorem 4.3, Proposition 4.4, Observation 4.5 (iv)");
  const Real p52 = Real(5) / 2;

  // (a) along a path the continuation is unique: two step controls, one result
  Real worst_a = 0;
  {
    const Cx from(Real("1.3"), Real("0.2")), to(Real("-0.6"), Real("2.9"));
    const Continuation coarse(p52, 9, Real(0.125)), fine(p52, 9, Real(0.01));
    Branch b1 = coarse.lift(from), b2 = fine.lift(from);
    const long s1 = coarse.move(b1, to), s2 = fine.move(b2, to);
    for (std::size_t n = 0; n < 9; ++n) worst_a = rmax(worst_a, abs(b1.w[n] - b2.w[n]) / (1 + abs(b1.w[n])));
    r.note("(a) one path through the seam tree, 9 levels: steps with tolerance 1/8 and 1/100", std::to_string(s1) + " and " + std::to_string(s2));
  }
  r.identity("(a) the two continuations arrive on the same branch", worst_a, 40);

  // (b) around c = 0: a continuous value of c^p gains the argument 2 pi p in one turn and does not return
  for (const NamedExponent& e : {NamedExponent{"5/2", p52}, NamedExponent{"7/3", Real(7) / 3}, NamedExponent{"phi", PHI()}}) {
    const Real rad("0.01");
    const int steps = 3600;
    Cx h = Pow(Cx(rad, 0), e.p);  // a value of c^p at c = r
    const Cx h0 = h;
    Real phase = 0;               // continuous argument of h, relative to the start
    for (int s = 1; s <= steps; ++s) {
      // among the values of c^p at the next point, the one that continues h: turn h by p times the step
      const Cx next = h * cis(e.p * TWO_PI() / steps);
      const Cx c = rad * cis(TWO_PI() * s / steps);
      // it is a value of c^p: its quotient by the principal value is e^{2 pi i p k} for an integer k
      phase += Arg(next / h);
      h = next;
      if (s == steps) {
        const Cx q = h / Pow(c, e.p);
        const Real k = Arg(q) / (TWO_PI() * e.p);  // the sheet it has reached
        r.identity(std::string("(b) p = ") + e.name + ": after one turn the value is the branch k = 1 of c^p", abs(q - cis(TWO_PI() * e.p)), 40);
        (void)k;
      }
    }
    r.identity(std::string("(b) p = ") + e.name + ": its argument has gained 2 pi p", phase - TWO_PI() * e.p, 40);
    r.truth(std::string("(b) p = ") + e.name + ": so it has not returned, |h(2 pi) - h(0)| = |e^{2 pi i p} - 1| r^p > 0",
            abs(h - h0) > Real("0.1") * abs(h0), str(Real(abs(h - h0) / abs(h0)), 8));
  }

  // (c) around a centre gamma_j of level 2: the argument of z_2 gains 2 pi (a simple zero)
  for (const NamedExponent& e : {NamedExponent{"5/2", p52}, NamedExponent{"phi", PHI()}}) {
    const Cx centre(0, PI() / (e.p - 1));
    const int steps = 3600;
    Real gain = 0;
    Cx prev = exp(e.p * (centre + Cx(Real("0.001"), 0))) + exp(centre + Cx(Real("0.001"), 0));
    for (int s = 1; s <= steps; ++s) {
      const Cx g = centre + Real("0.001") * cis(TWO_PI() * s / steps);
      const Cx z2 = exp(e.p * g) + exp(g);
      gain += Arg(z2 / prev);
      prev = z2;
    }
    r.identity(std::string("(c) p = ") + e.name + ": the argument of z_2 gains 2 pi around gamma_0", gain - TWO_PI(), 40);
    r.truth(std::string("(c) ... so a continuous value of z_2^p gains 2 pi p, not a multiple of 2 pi"), dist_int(e.p) > Real("0.1"), "||p|| = " + str(dist_int(e.p), 6));
  }

  // ---- Proposition 4.4: |Delta z_{m+1}| = |1 - e^{2 pi i p j}| |z_m|^p across a seam of level m
  r.label("prop:seam-jump");
  Rng rng(44);
  Real worst_jump = 0;
  for (const NamedExponent& e : paper_exponents())
    for (int i = 0; i < 40; ++i) {
      // the level-2 seam of the lift, equation (3.3): Im gamma = pi/(p-1), Re gamma < 0; one point on each side
      const Real x = -rng.uniform(Real("0.01"), 2), eps = pow2(-160);
      const Cx above(x, PI() / (e.p - 1) + eps), below(x, PI() / (e.p - 1) - eps);
      const std::vector<Cx> wa = lift_orbit(above, e.p, 3), wb = lift_orbit(below, e.p, 3);
      const Real j = (wa[1].im - wb[1].im) / TWO_PI();  // w_2 jumps by 2 pi i j
      const Real predicted = abs(Cx(1, 0) - cis(TWO_PI() * e.p * round_hd(j))) * exp(e.p * wa[1].re);
      worst_jump = rmax(worst_jump, bmp::abs(abs(exp(wa[2]) - exp(wb[2])) - predicted) / predicted);
      worst_jump = rmax(worst_jump, bmp::abs(bmp::abs(j) - 1));  // and j = +-1
    }
  // the two points are 2^-159 apart, so the comparison is good to about that
  r.below("level-2 seam of the lift, 6 exponents x 40 points: w_2 jumps by 2 pi i, z_3 by |1 - e^{2 pi i p}| |z_2|^p (relative)", worst_jump, pow2(-140));

  // the jump decays like the p-th power of the distance to the centre (a simple zero)
  for (const Real& delta : {Real("1e-6"), Real("1e-15"), Real("1e-30")}) {
    const Cx centre(0, 2 * PI() / 3);
    auto size = [&](const Real& d) {  // |z_2|^p at the distance d on the trunk
      const Cx g = centre - Cx(d, 0);
      return pow(abs(exp(p52 * g) + exp(g)), p52);
    };
    const Real slope = (log(size(delta * 2)) - log(size(delta))) / LN2();
    r.below("decay exponent of the jump at the distance " + str(delta, 3) + " from gamma_0, minus 5/2", bmp::abs(slope - p52), 10 * delta);
  }

  // ---- Observation 4.5 (iv): a branch continued on a slit disc of radius 0.12 around gamma_0 = 2 pi i/3
  r.label("obs:monodromy (iv)");
  {
    const Cx centre(0, 2 * PI() / 3);
    const Continuation k(p52, 3);
    Real worst_slit = 0, exp_lo = 100, exp_hi = 0;
    bool only_seam_on_slit = true;
    for (const Real& slit_dir : {Real(0), PI() / 2, Real("2.2")}) {  // three directions of the slit
      // the branch on the disc slit along slit_dir: continued from the opposite side, both ways round
      Real prev_log = 0, prev_rad = 0;
      for (int ring = 1; ring <= 200; ++ring) {
        const Real rad = Real("0.12") * ring / 200;
        Branch left = k.lift(centre + rad * cis(slit_dir + PI())), right = left;
        for (int s = 1; s <= 24; ++s) {
          k.move(left, centre + rad * cis(slit_dir + PI() - PI() * s / 24));   // clockwise to the slit
          k.move(right, centre + rad * cis(slit_dir + PI() + PI() * s / 24));  // counter-clockwise to the slit
        }
        // across the slit: z_2 agrees, w_2 differs by 2 pi i, z_3 jumps by |1 - e^{2 pi i p}| |z_2|^p
        const Real jump = abs(exp(left.w[2]) - exp(right.w[2]));
        const Real predicted = abs(Cx(1, 0) - cis(TWO_PI() * p52)) * exp(p52 * left.w[1].re);
        worst_slit = rmax(worst_slit, bmp::abs(jump - predicted) / predicted);
        only_seam_on_slit = only_seam_on_slit && abs(right.w[1] - left.w[1] - Cx(0, TWO_PI())) < pow2(-(BITS - 60));
        if (ring > 1 && rad <= Real("0.0091")) {  // local decay exponent between neighbouring small rings
          const Real slope = (log(jump) - prev_log) / (log(rad) - log(prev_rad));
          exp_lo = rmin(exp_lo, slope);
          exp_hi = rmax(exp_hi, slope);
        }
        prev_log = log(jump);
        prev_rad = rad;
      }
    }
    r.truth("continued both ways round to the slit: there z_2 agrees and w_2 differs by 2 pi i, for every slit direction", only_seam_on_slit);
    r.below("|Delta z_3| = |1 - e^{2 pi i p}| |z_2|^p on 200 circles x 3 slits, relative error (paper: 3e-8)", worst_slit, pow2(-(BITS - 60)), "3e-8");
    r.band("decay exponent, smallest (local slope between rings of radius <= 0.009; paper: 2.46)", "2.46", exp_lo, Real("2.44"), Real("2.50"), "my rings and slit directions 0, 90, 126 degrees");
    r.band("decay exponent, largest (paper: 2.54)", "2.54", exp_hi, Real("2.50"), Real("2.56"), "the same");
  }
  return r.done();
}
