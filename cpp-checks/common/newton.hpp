// Newton iteration for the centres: the zeros of z_m as a function of the parameter.
#pragma once

#include "mp.hpp"

namespace sd {

// Lift, in the unrolled plane. With W_m = dw_m/dgamma the Newton step for z_m = e^{w_m} is -1/W_m.
// Returns true when the step has fallen below working precision; `residual` is |z_m| / |c| there.
bool newton_centre_lift(Cx& gamma, const Real& p, int m, Real* residual = nullptr, int max_iter = 80);

// Principal rule, in the c-plane: z_1 = c, z_{n+1} = Pow(z_n, p) + c, with dz/dc carried along.
bool newton_centre_principal(Cx& c, const Real& p, int m, Real* residual = nullptr, int max_iter = 80);

// The values behind the two iterations, for programs that search in double precision first.
void lift_zm_and_step(const Cx& gamma, const Real& p, int m, Cx& one_plus_X, Cx& step);
void principal_zm_and_derivative(const Cx& c, const Real& p, int m, Cx& z, Cx& dz);

}  // namespace sd
