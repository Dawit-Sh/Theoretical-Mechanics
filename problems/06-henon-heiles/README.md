# Hénon-Heiles: order and chaos in one potential

In 1964 Hénon and Heiles asked whether a star moving in an axisymmetric galaxy has a third conserved quantity besides energy and angular momentum (*Astronomical Journal* 69, 73). Their model reduced the question to a particle in a plane in a simple cubic potential. The answer they found by computer is the picture of Hamiltonian chaos: at low energy almost every orbit lies on a smooth curve in the Poincaré section, as if a third integral existed, and as the energy rises the curves break up into a chaotic sea with islands of order left in it. Here both are computed, and the difference is measured with the largest Lyapunov exponent, following Benettin, Galgani, Giorgilli and Strelcyn (*Meccanica* 15, 9, 1980).

## The model

$$H = \frac{p_x^2 + p_y^2}{2} + V(x, y),\qquad V(x, y) = \frac{x^2 + y^2}{2} + x^2 y - \frac{y^3}{3}.$$

Hamilton's equations:

$$\dot x = p_x,\quad \dot y = p_y,\quad \dot p_x = -x - 2xy,\quad \dot p_y = -y - x^2 + y^2 .$$

Energy $E = H$ is conserved, and nothing else is known to be. $V$ has a minimum at the origin and three saddles at height $\tfrac16$, at $(0, 1)$ and $(\pm\tfrac{\sqrt3}{2}, -\tfrac12)$, on the corners of the triangle where $V = \tfrac16$. Below $E = \tfrac16$ the motion stays inside a closed curve $V \le E$; above it the particle can escape. The three energies used are the classic ones, $E = \tfrac1{12}$, $\tfrac18$ and $\tfrac16$.

## The Poincaré section

A bounded orbit in four-dimensional phase space lives on the three-dimensional energy surface. Record $(y, p_y)$ each time the orbit crosses $x = 0$ with $p_x > 0$: the energy then fixes $p_x$, so the two numbers fix the point. If the orbit had a second conserved quantity, its points would fill a curve; a chaotic orbit scatters points over an area.

Starting points: $x = 0$, $p_y = 0$, $y = y_0$ and $p_x = \sqrt{2E - y_0^2 + \tfrac23 y_0^3}$. On the line $x = p_y = 0$ the reachable $y$ lie between the roots of $V(0, y) = \tfrac{y^2}{2} - \tfrac{y^3}{3} = E$; 25 starting values are spread evenly between them at each energy (by bisection; at $E = \tfrac16$ the roots are $-\tfrac12$ and the double root $1$).

## The Lyapunov exponent

Two orbits a small $\boldsymbol\delta$ apart separate as $\dot{\boldsymbol\delta} = J(t)\,\boldsymbol\delta$, where $J$ is the Jacobian of the flow along the orbit:

$$\begin{aligned}
\dot{\delta x} &= \delta p_x, & \dot{\delta p_x} &= -(1 + 2y)\,\delta x - 2x\,\delta y,\\
\dot{\delta y} &= \delta p_y, & \dot{\delta p_y} &= -2x\,\delta x - (1 - 2y)\,\delta y .
\end{aligned}$$

The largest Lyapunov exponent is

$$\lambda = \lim_{t\to\infty} \frac{1}{t} \ln \frac{|\boldsymbol\delta(t)|}{|\boldsymbol\delta(0)|}.$$

On a regular orbit (a torus) nearby orbits separate at most linearly in time, so the running estimate falls like $\ln t / t$ or faster toward 0. On a chaotic orbit they separate exponentially and the estimate settles at $\lambda > 0$. Benettin's method keeps $\boldsymbol\delta$ from overflowing: every unit of time add $\ln|\boldsymbol\delta|$ to a sum and scale $\boldsymbol\delta$ back to length 1. Two orbits at the same energy $E = \tfrac16$ are compared, one started at $y_0 = 0.1$ (inside an island) and one at $y_0 = -0.1$ (in the chaotic sea).

## Numerical method

* **Sections**: Yoshida 4 with $h = 0.01$ for $t = 1500$ per orbit, 75 orbits. A crossing of $x = 0$ inside a step is found on the cubic Hermite interpolant of $x$ (values and slopes $p_x$ at both ends) by bisection; $y$ and $p_y$ come from their own Hermite interpolants (slopes $p_y$ and $\dot p_y$). The interpolation error is of order $h^4$, well under the integrator's.
* **Lyapunov exponents**: orbit and $\boldsymbol\delta$ together with the shared RK4, $h = 0.01$, to $t = 10^4$, renormalised every 100 steps.
* **Second opinion** (Julia only): DifferentialEquations.jl's `Vern9` at tolerance $10^{-12}$ with a `ContinuousCallback` on $x = 0$ (upward) for one orbit at $E = \tfrac1{12}$, compared crossing by crossing with Yoshida at $h$ and $h/2$.

The force is a polynomial, so Fortran and Julia do the same floating-point operations in the same order. Even the chaotic orbits, where a difference in the last bit would grow by $e^{0.14 \times 1500}$, come out identical in both languages. That needed one care: the bisection brackets for the starting range are $[-1, -0.01]$ and $[0.01, 1]$ rather than $[-1, 0]$ and $[0, 1]$, because at $E = \tfrac16$ the first midpoint of $[-1, 0]$ is the exact root $-\tfrac12$, and on an exact zero the shared Fortran `bisect` (which takes the sign of zero as $+$) and the Julia `bisect` (which takes it as 0) step different ways.

## Checks

<!-- checks:begin henon_heiles -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| Yoshida 4, E = 1/12: largest relative energy error | at most 1.0e-07 | 2.5374e-09 | 2.5374e-09 |  | pass |
| Yoshida 4, E = 1/8: largest relative energy error | at most 1.0e-07 | 3.0736e-09 | 3.0736e-09 |  | pass |
| Yoshida 4, E = 1/6: largest relative energy error | at most 1.0e-07 | 3.5047e-09 | 3.5047e-09 |  | pass |
| same number of section points | Fortran = Julia | 17514 | 17514 |  | pass |
| all section points (t, y, py), 75 orbits | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
| regular orbit (y0 = 0.1): lambda at t = 10^4 | near 0: at most 5.0e-03 | 1.0526e-05 | 1.0526e-05 |  | pass |
| regular orbit: lambda(10^4) / lambda(10^3), dying away | at most 3.0e-01 | 0.0141729038 | 0.0141729038 |  | pass |
| chaotic orbit (y0 = -0.1): lambda at t = 10^4 | at least 0.02 | 0.1381058249 | 0.1381058249 |  | pass |
| chaotic orbit: lambda(10^4) / lambda(10^3), not dying away | at least 0.5 | 1.011137861 | 1.011137861 |  | pass |
| running Lyapunov estimates, both orbits, every 10 time units | Fortran = Julia |  | largest difference 9.8e-19 | absolute 1.0e-12 | pass |
| Vern9 with an event: first 50 section points against Yoshida 4, h = 0.01 (Julia only) | agree |  | largest difference 1.7e-07 | absolute 1.0e-06 | pass |
| the difference is Yoshida's h^4 error: h = 0.01 against h = 0.005 (Julia only) | ratio 16 |  | 16.04 | 10 to 22 | pass |
| Vern9: largest relative energy error (Julia only) | at most 1.0e-10 |  | 2.0e-12 |  | pass |
<!-- checks:end -->

Why these tolerances:

* Energy to $10^{-7}$ relative: Yoshida 4's energy error at $h = 0.01$ is of order $h^4 = 10^{-8}$ times a constant of order 1 and does not grow with time (the method is symplectic). The runs give $3 \times 10^{-9}$.
* Regular orbit: $|\lambda| < 5 \times 10^{-3}$ at $t = 10^4$, and the estimate drops by more than a factor of 3 between $t = 10^3$ and $10^4$ (it drops by 70; a true positive exponent would hold steady).
* Chaotic orbit: $\lambda > 0.02$ at $t = 10^4$, and the estimate at $t = 10^4$ is at least half the one at $t = 10^3$ (it is 1.01 times it). It settles at $\lambda = 0.138$, about one $e$-fold every 7 time units, roughly one trip round the potential.
* Vern9 against Yoshida: the sections differ by $1.7 \times 10^{-7}$ over 50 crossings. That is Yoshida's own error, and the check shows it: halving the step divides the difference by 16.04, the $2^4$ of a fourth-order method. The tolerance $10^{-6}$ sits above an error that grows linearly over the 300 time units covered.
* The two languages' running Lyapunov estimates differ by $10^{-18}$, from the last bit of `log` in the two runtimes, not from the orbits.

## Plots

![Sections](../../plots/p06-henon-heiles-sections.png)

The Poincaré sections, each orbit in its own colour. At $E = \tfrac1{12}$ every orbit draws a smooth closed curve: families of tori around a few stable fixed points. At $E = \tfrac18$ a chaotic layer has appeared between the families and island chains sit in it. At $E = \tfrac16$ almost everything is one chaotic sea (the chaotic orbit used for $\lambda$ in black), with two small islands left near $y = 0.1$ and $y = 0.55$ on the axis. The regular orbit (red) belongs to them: it lands in each in turn.

![Lyapunov](../../plots/p06-henon-heiles-lyapunov.png)

The running estimate of $\lambda$ on both orbits at $E = \tfrac16$, on log axes. The chaotic orbit's estimate levels off at 0.138; the regular orbit's keeps falling, below the $\ln t / t$ line of linear separation.

![Animation](../../animations/p06-henon-heiles.gif)

The chaotic orbit in the $(x, y)$ plane, inside the equipotentials $V = \tfrac1{12}$, $\tfrac18$ and the triangle $V = \tfrac16$.

## Run it

From the repo root:

```
fpm run --profile release henon_heiles
julia --project problems/06-henon-heiles/julia/henon_heiles.jl
```
