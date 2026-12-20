# Central-force orbit (Kepler problem)

A planet around a fixed sun under an inverse-square force, in units with $\mu = GM = 1$ and semi-major axis $a = 1$, eccentricity $e = 0.3$, started at perihelion.

## Equations

$$\ddot{\mathbf r} = -\mu\frac{\mathbf r}{r^3}$$

Three things must stay constant (per unit mass):

$$E = \tfrac12 v^2 - \frac{\mu}{r} = -\frac{\mu}{2a}, \qquad L_z = x v_y - y v_x, \qquad \mathbf A = \mathbf v\times\mathbf L - \mu\frac{\mathbf r}{r}.$$

The Runge-Lenz vector $\mathbf A$ points at perihelion with size $\mu e$. It is conserved only for an exact $1/r^2$ force, which makes it the most sensitive of the three; [problem 7](../../problems/07-perihelion-precession/) uses its slow turning to measure the precession of Mercury. Kepler's third law gives the period, $T = 2\pi\sqrt{a^3/\mu}$.

## Code

| | |
|---|---|
| Fortran | [`fortran/central_force_orbit.f90`](fortran/central_force_orbit.f90): shared `rk4_step`, $h = 10^{-3}$, about two orbits; Dormand-Prince for one period |
| Julia | [`julia/central_force_orbit.jl`](julia/central_force_orbit.jl): the same RK4 step for step, plus DifferentialEquations.jl (`Vern9`) |

The return to perihelion is found by linear interpolation of $y$ across the step where it changes sign, good to about $10^{-7}$, so that check uses $10^{-6}$.

## Checks

<!-- checks:begin central_force_orbit -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| RK4, largest relative energy change | at most 1.0e-09 | 8.8374e-14 | 8.8374e-14 |  | pass |
| RK4, largest relative change in L | at most 1.0e-09 | 8.8451e-15 | 8.8451e-15 |  | pass |
| RK4, Runge-Lenz size against mu e | at most 1.0e-09 | 1.3473e-13 | 1.3473e-13 |  | pass |
| RK4, Runge-Lenz direction (radians from +x) | at most 1.0e-09 | 1.5769e-12 | 1.5769e-12 |  | pass |
| period against 2 pi sqrt(a^3 / mu) | 6.283185307 | 6.283185307 | 6.283185307 | relative 1.0e-06 | pass |
| adaptive solver back at the start after one period (Fortran: Dormand-Prince, Julia: Vern9) | at most 1.0e-09 | 2.6426e-11 | 1.5449e-14 |  | pass |
| RK4 x, y at all 1201 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Kepler orbit](../../plots/b06-central-force-orbit.png)
