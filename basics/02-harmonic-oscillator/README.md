# Harmonic oscillator

A mass on an ideal spring, the model every small oscillation reduces to. Here $\omega_0 = 2\pi$ (one swing a second), released from $x_0 = 1$ at rest.

## Equations

$$\ddot x + \omega_0^2 x = 0, \qquad E = \tfrac12 \dot x^2 + \tfrac12 \omega_0^2 x^2$$

Exact solution: $x(t) = x_0 \cos \omega_0 t$, $v(t) = -x_0 \omega_0 \sin \omega_0 t$, and $E$ is constant.

RK4 with step $h$ makes a global error of order $T\,\omega_0^5 h^4$, about $4 \times 10^{-10}$ here for $h = 1$ ms over 5 s, which sets the tolerances below.

## Code

| | |
|---|---|
| Fortran | [`fortran/harmonic_oscillator.f90`](fortran/harmonic_oscillator.f90): shared `rk4_step`, $h = 1$ ms, 5000 steps |
| Julia | [`julia/harmonic_oscillator.jl`](julia/harmonic_oscillator.jl): the same RK4 step for step, plus DifferentialEquations.jl (`Vern9`) |

## Checks

<!-- checks:begin harmonic_oscillator -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| x(5 s) against cos(w0 t), shared RK4 | 1 | 1 | 1 | absolute 1.0e-08 | pass |
| largest error in x over the run, shared RK4 | at most 1.0e-08 | 3.8791e-10 | 3.8791e-10 |  | pass |
| largest relative energy change, shared RK4 | at most 1.0e-08 | 4.2620e-12 | 4.2620e-12 |  | pass |
| x(5 s), DifferentialEquations Vern9 | 1 (Fortran column: RK4) | 1 | 1 | absolute 1.0e-08 | pass |
| RK4 x(t) at all 501 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Harmonic oscillator](../../plots/b02-harmonic-oscillator.png)

The phase portrait is a closed ellipse and the energy error stays at the $10^{-12}$ level: RK4 loses a tiny amount of energy each step, but over five periods that is far below the tolerance.
