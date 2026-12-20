# The circular restricted three-body problem

Two heavy bodies, here the Sun and Jupiter, go round their common centre of mass on circles. A third body is so light that it feels both of them but moves neither. Where can it sit still relative to the two, which of those places are stable, and what do orbits near the stable ones look like? This is the setting of Euler's and Lagrange's equilibrium points and of the Trojan asteroids that share Jupiter's orbit. The treatment follows Szebehely's *Theory of Orbits* (1967) and Murray and Dermott's *Solar System Dynamics* (1999), chapter 3.

## Setting it up

Units: the primaries are 1 apart, their total mass is 1, and $G = 1$, so they turn at angular speed $1$ and one Jupiter year is $2\pi$. Let $\mu = m_J/(m_\odot + m_J)$; for Sun-Jupiter $\mu = 9.54 \times 10^{-4}$. In a frame turning with the primaries, the Sun sits at $(-\mu, 0)$ and Jupiter at $(1-\mu, 0)$.

The Lagrangian of the test body (per unit mass) in the rotating frame is the inertial kinetic energy written with rotating coordinates, minus the potential:

$$L = \tfrac12\left[(\dot x - y)^2 + (\dot y + x)^2\right] + \frac{1-\mu}{r_1} + \frac{\mu}{r_2},\qquad r_1 = \sqrt{(x+\mu)^2 + y^2},\quad r_2 = \sqrt{(x-1+\mu)^2+y^2}.$$

The Euler-Lagrange equations give the Coriolis terms $\mp 2\dot y$, $\pm 2\dot x$ and gather the centrifugal and gravitational terms into one function $\Omega$:

$$\ddot x - 2\dot y = \frac{\partial \Omega}{\partial x},\qquad \ddot y + 2\dot x = \frac{\partial \Omega}{\partial y},\qquad \Omega = \frac{x^2+y^2}{2} + \frac{1-\mu}{r_1} + \frac{\mu}{r_2}.$$

$L$ does not depend on time, so its energy function $\dot x\,\partial L/\partial \dot x + \dot y\,\partial L/\partial \dot y - L = \tfrac12(\dot x^2+\dot y^2) - \Omega$ is conserved. Times $-2$ it is the **Jacobi constant**

$$C = 2\Omega(x, y) - (\dot x^2 + \dot y^2).$$

Since $\dot x^2 + \dot y^2 \ge 0$, a body with Jacobi constant $C$ can only be where $2\Omega(x,y) \ge C$. The curves $2\Omega = C$ are the **zero-velocity curves**: walls the body can touch, with zero speed, but not cross.

## The five Lagrange points

An equilibrium in the rotating frame needs $\nabla\Omega = 0$.

* **L1, L2, L3** lie on the $x$ axis, where $\partial\Omega/\partial y = 0$ automatically. On the axis $\partial^2\Omega/\partial x^2 = 1 + 2(1-\mu)/r_1^3 + 2\mu/r_2^3 > 0$, so $\partial\Omega/\partial x$ rises through zero exactly once in each of the three stretches $x < -\mu$, $-\mu < x < 1-\mu$ and $x > 1-\mu$. The programs find each root by bisection to $10^{-15}$.
* **L4, L5** are where $r_1 = r_2 = 1$: the third corner of an equilateral triangle on the Sun-Jupiter line, $(\tfrac12 - \mu, \pm\tfrac{\sqrt3}{2})$. The programs do not assume this: they find L4 by Newton's method on $\nabla\Omega = 0$ and compare.

Two series give independent checks of the collinear points. For L1 and L2 (Szebehely), with $\rho = \left(\mu / (3(1-\mu))\right)^{1/3}$, the distances from Jupiter are

$$\gamma_1 = \rho - \tfrac{1}{3}\rho^2 - \tfrac{1}{9}\rho^3 - \tfrac{23}{81}\rho^4 + \dots,\qquad \gamma_2 = \rho + \tfrac13\rho^2 - \tfrac19\rho^3 - \tfrac{31}{81}\rho^4 + \dots,$$

so they agree with the numbers to about $\rho^4 \approx 2 \times 10^{-5}$ relative. For L3, put $x = -\mu - (1+s)$ into $\partial\Omega/\partial x = 0$ and keep first order in $s$ and $\mu$: $-3s - 2\mu + \mu/4 = 0$, so $s = -\tfrac{7}{12}\mu$ and $x_{L3} = -1 - \tfrac{5}{12}\mu + O(\mu^2)$.

| Point | $x$ | $y$ | $C$ |
|---|---|---|---|
| L1 | 0.932362627 | 0 | 3.038764076 |
| L2 | 1.068833502 | 0 | 3.037491822 |
| L3 | -1.000397500 | 0 | 3.000953981 |
| L4 | 0.499046000 | 0.866025404 | 2.999046910 |
| L5 | 0.499046000 | -0.866025404 | 2.999046910 |

## Stability of L4 and Routh's mass ratio

Write $x = x_4 + \xi$, $y = y_4 + \eta$ and keep first order:

$$\ddot\xi - 2\dot\eta = \Omega_{xx}\xi + \Omega_{xy}\eta,\qquad \ddot\eta + 2\dot\xi = \Omega_{xy}\xi + \Omega_{yy}\eta .$$

Trying $e^{\lambda t}$ and setting the determinant to zero gives the characteristic equation

$$\lambda^4 + (4 - \Omega_{xx} - \Omega_{yy})\lambda^2 + (\Omega_{xx}\Omega_{yy} - \Omega_{xy}^2) = 0 .$$

At L4, $\Omega_{xx} = \tfrac34$, $\Omega_{yy} = \tfrac94$ and $\Omega_{xy} = \tfrac{3\sqrt3}{4}(1-2\mu)$, so

$$\lambda^4 + \lambda^2 + \tfrac{27}{4}\mu(1-\mu) = 0,\qquad \lambda^2 = \frac{-1 \pm \sqrt{1 - 27\mu(1-\mu)}}{2}.$$

If $1 - 27\mu(1-\mu) > 0$ both values of $\lambda^2$ are negative and real: two pure frequencies, linear stability. Otherwise $\lambda^2$ is complex and one root has a positive real part. The boundary is **Routh's critical mass ratio**

$$\mu_R = \frac{1 - \sqrt{23/27}}{2} = 0.0385208965\ldots$$

Sun-Jupiter ($\mu \approx 10^{-3}$) is far below it, which is why Jupiter can keep its Trojans. The programs do not use the closed form: they evaluate the Hessian of $\Omega$ from its general second derivatives at the numerically found L4, form the discriminant $b^2 - 4c$ of the quartic, and find where it changes sign by bisection in $\mu$. Then they push a body $10^{-8}$ off L4 at $\mu = 0.037$ (just below $\mu_R$) and $\mu = 0.040$ (just above) and watch.

For $\mu = 0.040$ the largest real part is $\mathrm{Re}\,\lambda = 0.06752$. The measured rate is the slope of the log of the displacement's envelope (its largest value in each window of 10 time units) between $t = 30$ and $t = 180$, before the push is large enough to feel the nonlinear terms. The envelope of a growing oscillation has the same slope, up to the slow drift of where in each window the peak falls; that costs about 0.5% here, so the check allows 2%.

## Tadpoles and horseshoes

Near L4 the motion splits into a fast epicycle (period near one Jupiter year) and a slow drift of the "guiding centre" along Jupiter's orbit. A body a little outside Jupiter's orbit is slower than Jupiter and drifts backwards in the rotating frame, one a little inside drifts forwards, and Jupiter's pull swaps inside and outside as the body comes near. The result (Murray and Dermott, section 3.9) is libration of the angle $\phi$ from Jupiter, either about L4 alone (a **tadpole**) or, with a larger swing, round L3 and L4 and L5 together (a **horseshoe**), turning back before it reaches Jupiter on either side.

Both start on a circle of radius $r_0$ about the centre of mass at angle $\phi_0$ from Jupiter, with the circular-orbit speed $r_0^{-1/2}$ minus the frame's speed $r_0$, along the circle:

| Orbit | $\phi_0$ | $r_0$ | Integrated to | $\phi$ range found |
|---|---|---|---|---|
| tadpole | 100 deg | 1.000 | $t = 600$ (95 Jupiter years) | 35.1 to 100.3 deg |
| horseshoe | 180 deg | 1.005 | $t = 1600$ (255 Jupiter years) | 22.5 to 337.0 deg |

## Numerical method

* Orbits: the shared RK4 with $h = 0.002$ in both languages (step for step the same), plus an adaptive solution as a second opinion: the Fortran `dopri5` and DifferentialEquations.jl's `Vern9`, both at tolerance $10^{-12}$. All four keep the Jacobi constant to $10^{-12}$ or better.
* Lagrange points: bisection (L1 to L3) and capped Newton (L4) in both languages.
* Pushes at L4: `dopri5` at relative tolerance $10^{-13}$, absolute $10^{-15}$ (Fortran) and `Vern9` at the same tolerances (Julia), sampled every 0.1.

## Checks

<!-- checks:begin restricted_three_body -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| dOmega/dx = 0 at L1 | 0 | 2.3315e-15 | 2.3315e-15 | absolute 1.0e-12 | pass |
| dOmega/dx = 0 at L2 | 0 | 1.9429e-15 | 1.9429e-15 | absolute 1.0e-12 | pass |
| dOmega/dx = 0 at L3 | 0 | -4.5209e-16 | -4.5209e-16 | absolute 1.0e-12 | pass |
| L4 x = 1/2 - mu | 0.499046 | 0.499046 | 0.499046 | absolute 1.0e-13 | pass |
| L4 y = sqrt(3)/2 | 0.8660254038 | 0.8660254038 | 0.8660254038 | absolute 1.0e-13 | pass |
| all five Lagrange points | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-13 | pass |
| L1 distance from Jupiter, Hill series | 0.06668246306 | 0.06668337283 | 0.06668337283 | relative 1.0e-04 | pass |
| L2 distance from Jupiter, Hill series | 0.06978823657 | 0.06978750226 | 0.06978750226 | relative 1.0e-04 | pass |
| L3 x = -1 - 5 mu / 12 | -1.0003975 | -1.0003975 | -1.0003975 | absolute 1.0e-05 | pass |
| tadpole: Jacobi constant change, RK4 | at most 1.0e-10 | 1.3323e-15 | 1.3323e-15 |  | pass |
| horseshoe: Jacobi constant change, RK4 | at most 1.0e-10 | 3.1086e-15 | 3.1086e-15 |  | pass |
| tadpole: Jacobi change (Fortran Dormand-Prince, Julia Vern9) | at most 1.0e-10 | 1.3056e-13 | 1.7764e-15 |  | pass |
| horseshoe: Jacobi change (Fortran Dormand-Prince, Julia Vern9) | at most 1.0e-10 | 1.4695e-12 | 7.1054e-15 |  | pass |
| tadpole x, y at all 3001 saved times (RK4) | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-09 | pass |
| horseshoe x, y at all 8001 saved times (RK4) | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-09 | pass |
| tadpole stays between Jupiter and L3 on the L4 side | 0 < phi < 180 deg | 35.1 to 100.3 deg | 35.1 to 100.3 deg |  | pass |
| horseshoe goes round L3, turns back before Jupiter both ways | turning points in (5, 60) and (300, 355) deg | 22.5 to 337.0 deg | 22.5 to 337.0 deg |  | pass |
| Routh's critical mass ratio | 0.0385208965 | 0.0385208965 | 0.0385208965 | absolute 1.0e-12 | pass |
| mu = 0.037: largest growth of a 1e-8 push, t up to 1000 | at most 1.0e+02 | 42.02644477 | 42.02645851 |  | pass |
| mu = 0.037: late peak / early peak (no secular growth) | at most 1.1e+00 | 0.9999931332 | 0.9999931292 |  | pass |
| mu = 0.040: growth rate against Re(lambda) | 0.06751622936 | 0.06714834137 | 0.06714834135 | relative 2.0e-02 | pass |
<!-- checks:end -->

Why these tolerances:

* $\partial\Omega/\partial x = 0$ to $10^{-12}$: bisection stops at an interval of $10^{-15}$ and $\partial^2\Omega/\partial x^2$ is at most about 10 there, so a few times $10^{-15}$ is what is left; $10^{-12}$ leaves room for other compilers.
* L4 to $10^{-13}$: Newton cannot do better than the rounding in $\nabla\Omega$ (about $10^{-16}$) times the inverse Hessian, whose determinant $\tfrac{27}{4}\mu(1-\mu) \approx 6 \times 10^{-3}$ is small. That is about $10^{-14}$, and the runs land at $1.2 \times 10^{-14}$.
* Hill series to $10^{-4}$ relative and L3 to $10^{-5}$: these are the sizes of the first terms the series leave out ($\rho^4$ and $\mu^2$ times a modest number).
* Jacobi constant to $10^{-10}$ over hundreds of Jupiter years: RK4's error per step at $h = 0.002$ is far below this; the adaptive runs sit at their tolerance.
* Routh's ratio to $10^{-12}$: the Hessian comes from exact formulas, so only bisection and rounding are left.
* Below Routh, a push may be amplified for a while, because the two oscillation modes at L4 have nearly parallel shapes close to $\mu_R$ and a sideways push excites both with large, opposite amounts. The amplification found is 42 and it does not grow: the largest value in the second half of the run is the same as in the first (ratio 1.00).

## Plots

![Zero-velocity curves](../../plots/p04-restricted-three-body-zero-velocity.png)

The zero-velocity curves $2\Omega = C$ at the Jacobi constants of L1, L2, L3 and L4. Each Lagrange point sits where two of these curves pinch together, which is why it is an equilibrium. The right panel zooms in on Jupiter: the small oval around it is the region a body with $C = C_{L1}$ cannot leave, closed at L1.

![Tadpole and horseshoe](../../plots/p04-restricted-three-body-orbits.png)

The tadpole (blue) and horseshoe (red) in the rotating frame, with the Fortran points on the Julia curves. Both orbits keep their small epicycles as they drift. The horseshoe turns back about 22.5 deg short of Jupiter on each side.

![Routh](../../plots/p04-restricted-three-body-routh.png)

A push of $10^{-8}$ at L4. Just below Routh's value it stays small for good; just above it grows at the rate $\mathrm{Re}\,\lambda$ from the quartic (dashed line) until it is no longer small.

![Animation](../../animations/p04-restricted-three-body.gif)

## Run it

From the repo root:

```
fpm run --profile release restricted_three_body
julia --project problems/04-restricted-three-body/julia/restricted_three_body.jl
```
