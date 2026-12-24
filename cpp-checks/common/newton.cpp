#include "newton.hpp"

#include "orbit.hpp"

namespace sd {

void lift_zm_and_step(const Cx& gamma, const Real& p, int m, Cx& one_plus_X, Cx& step) {
  // z_m = e^{p w_{m-1}} (1 + X_{m-1});  1/W_m = (1 + X_{m-1}) / (p W_{m-1} + X_{m-1})
  Cx w = gamma, W(1, 0);
  for (int n = 1; n < m - 1; ++n) {
    const Cx d = gamma - p * w;
    const Cx u = x_over_1px(d);
    W = p * W * (Cx(1, 0) - u) + u;
    w = p * w + log1p_exp(d);
  }
  const Cx X = exp(gamma - p * w);
  one_plus_X = Cx(1, 0) + X;
  step = -(one_plus_X / (p * W + X));
}

bool newton_centre_lift(Cx& gamma, const Real& p, int m, Real* residual, int max_iter) {
  const Real tiny = pow2(-(BITS - 24));
  for (int it = 0; it < max_iter; ++it) {
    Cx f, step;
    lift_zm_and_step(gamma, p, m, f, step);
    gamma += step;
    if (abs(step) <= tiny * (1 + abs(gamma))) {
      lift_zm_and_step(gamma, p, m, f, step);
      if (residual) *residual = abs(f);
      return true;
    }
    if (abs(step) > 50) return false;
  }
  return false;
}

void principal_zm_and_derivative(const Cx& c, const Real& p, int m, Cx& z, Cx& dz) {
  z = c;
  dz = Cx(1, 0);
  for (int n = 1; n < m; ++n) {
    if (z.re == 0 && z.im == 0) {  // z^p and its derivative vanish at 0
      dz = Cx(1, 0);
      z = c;
      continue;
    }
    const Cx zp = Pow(z, p);
    dz = p * (zp / z) * dz + Cx(1, 0);
    z = zp + c;
  }
}

bool newton_centre_principal(Cx& c, const Real& p, int m, Real* residual, int max_iter) {
  const Real tiny = pow2(-(BITS - 24));
  for (int it = 0; it < max_iter; ++it) {
    Cx z, dz;
    principal_zm_and_derivative(c, p, m, z, dz);
    const Cx step = -(z / dz);
    c += step;
    if (abs(step) <= tiny * (1 + abs(c))) {
      principal_zm_and_derivative(c, p, m, z, dz);
      if (residual) *residual = abs(z) / rmax(abs(c), Real(1));
      return true;
    }
    if (abs(step) > 50) return false;
  }
  return false;
}

}  // namespace sd
