# Damped oscillator

The harmonic oscillator with a friction force proportional to velocity, under-damped ($\zeta = 0.08$, $\omega_0 = 2\pi$), released from $x_0 = 1$ at rest.

## Equations

$$\ddot x + 2\zeta\omega_0 \dot x + \omega_0^2 x = 0$$

With $\omega_d = \omega_0\sqrt{1-\zeta^2}$ the exact solution for $x(0) = x_0$, $\dot x(0) = 0$ is

$$x(t) = x_0\, e^{-\zeta\omega_0 t}\left(\cos \omega_d t + \frac{\zeta\omega_0}{\omega_d}\sin\omega_d t\right).$$

Energy is not conserved, but it is accounted for: the friction force does work at the rate $2\zeta\omega_0 \dot x^2$, so with

$$W(t) = \int_0^t 2\zeta\omega_0\, \dot x^2\, dt'$$

carried as a third variable, $E(t) + W(t)$ must stay equal to $E(0)$. That turns a dissipative system into a conservation check.

## Code

| | |
|---|---|
| Fortran | [`fortran/damped_oscillator.f90`](fortran/damped_oscillator.f90): shared `rk4_step` on $(x, v, W)$, $h = 1$ ms, 10 s |
| Julia | [`julia/damped_oscillator.jl`](julia/damped_oscillator.jl): the same RK4 step for step, plus DifferentialEquations.jl (`Vern9`) |

## Checks

<!-- checks:begin damped_oscillator -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| x(10 s) against the exact solution, shared RK4 | 0.006323483155 | 0.006323483156 | 0.006323483156 | absolute 1.0e-09 | pass |
| largest error in x over the run, shared RK4 | at most 1.0e-08 | 5.9611e-11 | 5.9611e-11 |  | pass |
| energy + friction work, largest relative change | at most 1.0e-08 | 3.2449e-11 | 3.2449e-11 |  | pass |
| x(10 s), DifferentialEquations Vern9 | 0.006323483155 (Fortran column: RK4) | 0.006323483156 | 0.006323483155 | absolute 1.0e-09 | pass |
| RK4 x(t) at all 1001 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Damped oscillator](../../plots/b03-damped-oscillator.png)

The motion sits inside the envelope $e^{-\zeta\omega_0 t}/\sqrt{1-\zeta^2}$, the phase portrait spirals into the origin, and the energy lost is exactly the friction work.
