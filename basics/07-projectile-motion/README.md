# Projectile motion

A ball launched at 20 m/s and 45 degrees with no air resistance, followed until it lands.

## Equations

$$\ddot x = 0, \qquad \ddot y = -g$$

Exact results for launch speed $v$ and angle $\alpha$:

$$t_{\rm flight} = \frac{2v\sin\alpha}{g}, \qquad R = \frac{v^2\sin 2\alpha}{g}, \qquad t_{\rm top} = \frac{v\sin\alpha}{g}, \qquad h_{\rm top} = \frac{(v\sin\alpha)^2}{2g}.$$

## Method

The landing happens inside some RK4 step. A cubic Hermite interpolant through $y$ and $\dot y$ at both ends of that step is exact for a quadratic $y(t)$, so bisecting it finds the landing time to rounding error. The top of the arc is where $\dot y$, a linear function, changes sign. The Julia side also uses DifferentialEquations.jl with a `ContinuousCallback` that stops the solve at the ground, the same idea as the original script.

| | |
|---|---|
| Fortran | [`fortran/projectile_motion.f90`](fortran/projectile_motion.f90) |
| Julia | [`julia/projectile_motion.jl`](julia/projectile_motion.jl) |

## Checks

<!-- checks:begin projectile_motion -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| flight time against 2 v sin(a) / g, shared RK4 | 2.883208078 | 2.883208078 | 2.883208078 | relative 1.0e-12 | pass |
| range against v^2 sin(2a) / g, shared RK4 | 40.77471967 | 40.77471967 | 40.77471967 | relative 1.0e-12 | pass |
| time to the top against v sin(a) / g | 1.441604039 | 1.441604039 | 1.441604039 | relative 1.0e-12 | pass |
| height of the top against (v sin a)^2 / 2g | 10.19367992 | 10.19367992 | 10.19367992 | relative 1.0e-12 | pass |
| flight time, DifferentialEquations Tsit5 with an event | 2.883208078 (Fortran column: RK4) | 2.883208078 | 2.883208078 | relative 1.0e-10 | pass |
| landing point, Fortran against Julia | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Projectile](../../plots/b07-projectile-motion.png)

30 and 60 degrees land at the same place, as $\sin 2\alpha$ says; 45 degrees goes furthest.
