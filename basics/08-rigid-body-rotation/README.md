# Rigid body rotation (Euler's equations)

A rigid body spinning freely, no torque, with principal moments $I = (2, 1, 0.7)$ and started at $\boldsymbol\omega = (0.1, 1, 2.5)$ in the body frame.

## Equations

In the frame of the principal axes the angular momentum $L_i = I_i\omega_i$ obeys Euler's equations

$$I_1\dot\omega_1 = (I_2 - I_3)\,\omega_2\omega_3, \qquad I_2\dot\omega_2 = (I_3 - I_1)\,\omega_3\omega_1, \qquad I_3\dot\omega_3 = (I_1 - I_2)\,\omega_1\omega_2 .$$

With no torque two quantities are constant:

$$T = \tfrac12\left(I_1\omega_1^2 + I_2\omega_2^2 + I_3\omega_3^2\right), \qquad |\mathbf L|^2 = I_1^2\omega_1^2 + I_2^2\omega_2^2 + I_3^2\omega_3^2 .$$

So $\boldsymbol\omega$ moves on the curve where the energy ellipsoid and the angular-momentum ellipsoid meet (the polhode). Here the spin is mostly about axis 3, the axis of the smallest moment, so the motion is a stable wobble. [Problem 2](../../problems/02-intermediate-axis/) spins a body about its middle axis instead, where the same equations make it flip, and checks the motion against the exact solution in Jacobi elliptic functions.

## Code

| | |
|---|---|
| Fortran | [`fortran/rigid_body_rotation.f90`](fortran/rigid_body_rotation.f90): shared `rk4_step`, $h = 10^{-3}$, 40 time units, and Dormand-Prince |
| Julia | [`julia/rigid_body_rotation.jl`](julia/rigid_body_rotation.jl): the same RK4 step for step, plus DifferentialEquations.jl (`Vern9`) |

## Checks

<!-- checks:begin rigid_body_rotation -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| RK4, largest relative change in kinetic energy | at most 1.0e-10 | 4.1157e-14 | 4.1157e-14 |  | pass |
| RK4, largest relative change in the size of L | at most 1.0e-10 | 1.9294e-14 | 1.9294e-14 |  | pass |
| adaptive solver, kinetic energy (Fortran: Dormand-Prince, Julia: Vern9) | at most 1.0e-10 | 1.2271e-11 | 1.0866e-14 |  | pass |
| adaptive solver, size of L | at most 1.0e-10 | 8.3457e-12 | 6.3583e-15 |  | pass |
| RK4 against the adaptive solver at t = 40 s | at most 1.0e-08 | 5.8955e-11 | 1.0506e-12 |  | pass |
| RK4 w1, w2, w3 at all 2001 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Rigid body](../../plots/b08-rigid-body-rotation.png)
