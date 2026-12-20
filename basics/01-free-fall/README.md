# Free fall

A warm-up: a body dropped from rest at $y_0 = 10$ m falls under constant gravity $g = 9.81$ m/s². Its job here is to prove the shared RK4 in both languages before the hard problems lean on it.

## Equations

$$\ddot y = -g \qquad\Longrightarrow\qquad \dot y = v,\quad \dot v = -g$$

The exact solution is $y(t) = y_0 + v_0 t - \tfrac12 g t^2$ and $v(t) = v_0 - g t$. RK4 is exact for any solution that is a polynomial of degree four or less in $t$, so the only error left is rounding.

## Code

| | |
|---|---|
| Fortran | [`fortran/free_fall.f90`](fortran/free_fall.f90): shared `rk4_step`, step $h = 1$ ms, 2000 steps |
| Julia | [`julia/free_fall.jl`](julia/free_fall.jl): the same RK4 step for step, plus DifferentialEquations.jl (`Tsit5`) |

The body is integrated past the ground (to $t = 2$ s) on purpose: the check is about the integrator, not the landing. [Projectile motion](../07-projectile-motion/) finds a landing time.

## Checks

<!-- checks:begin free_fall -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| y(2 s), shared RK4 | -9.62 | -9.62 | -9.62 | absolute 1.0e-12 | pass |
| v(2 s), shared RK4 | -19.62 | -19.62 | -19.62 | absolute 1.0e-12 | pass |
| y(2 s), DifferentialEquations Tsit5 | -9.62 (Fortran column: RK4) | -9.62 | -9.62 | absolute 1.0e-10 | pass |
| RK4 y(t) at all 201 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
| RK4 v(t) at all 201 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Free fall](../../plots/b01-free-fall.png)
