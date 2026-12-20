# Simple pendulum

A point mass on a light rod of length $l = 1$ m, released from rest at $\theta_0 = 0.8$ rad (about 46 degrees), with the full $\sin\theta$ kept.

## Equations

$$\ddot\theta = -\frac{g}{l}\sin\theta, \qquad E = \tfrac12\dot\theta^2 + \frac{g}{l}(1-\cos\theta)$$

The period has an exact closed form. Energy conservation gives $\dot\theta^2 = 2\omega_0^2(\cos\theta - \cos\theta_0)$ with $\omega_0 = \sqrt{g/l}$, and the substitution $\sin(\theta/2) = k\sin\phi$, $k = \sin(\theta_0/2)$, turns a quarter period into a complete elliptic integral:

$$T = \frac{4}{\omega_0} K(m), \qquad m = k^2 = \sin^2\frac{\theta_0}{2}, \qquad K(m) = \int_0^{\pi/2}\frac{d\phi}{\sqrt{1 - m\sin^2\phi}}.$$

$K$ is computed with the arithmetic-geometric mean, $K(m) = \pi / (2\,\mathrm{AGM}(1, \sqrt{1-m}))$, in both languages. For $\theta_0 = 0.8$ the period is about 4% longer than the small-angle $2\pi/\omega_0$.

## Method

The period is measured from the times $\theta$ crosses zero going down. Each crossing is found inside its RK4 step with a cubic Hermite interpolant built from $\theta$ and $\dot\theta$ at both ends of the step, which is accurate to $O(h^4)$, the same order as RK4 itself. The Julia side also uses DifferentialEquations.jl with a root-finding event.

| | |
|---|---|
| Fortran | [`fortran/simple_pendulum.f90`](fortran/simple_pendulum.f90): shared `rk4_step`, $h = 1$ ms, 10 s |
| Julia | [`julia/simple_pendulum.jl`](julia/simple_pendulum.jl): the same RK4 step for step, plus `Vern9` with a `ContinuousCallback` |

## Checks

<!-- checks:begin simple_pendulum -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| period against 4 K(m) / w0, shared RK4 | 2.089381132 | 2.089381132 | 2.089381132 | relative 1.0e-09 | pass |
| period, DifferentialEquations Vern9 with an event | 2.089381132 (Fortran column: RK4) | 2.089381132 | 2.089381132 | relative 1.0e-09 | pass |
| first crossing against a quarter period | 0.5223452829 | 0.5223452829 | 0.5223452829 | relative 1.0e-09 | pass |
| largest relative energy change, shared RK4 | at most 1.0e-09 | 2.1568e-13 | 2.1553e-13 |  | pass |
| RK4 theta(t) at all 1001 saved times | Fortran = Julia |  | largest difference 9.4e-16 | absolute 1.0e-12 | pass |
<!-- checks:end -->

![Simple pendulum](../../plots/b04-simple-pendulum.png)

Left: the true motion drifts behind the small-angle cosine because the period is longer. Right: the exact period against amplitude, with the measured point on it.

![Simple pendulum animation](../../animations/b04-simple-pendulum.gif)
