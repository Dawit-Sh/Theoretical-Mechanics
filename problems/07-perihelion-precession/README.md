# Mercury's perihelion advance

Mercury's orbit is an ellipse whose long axis slowly turns. Most of the turning comes from the pull of the other planets, but in 1859 Le Verrier found a part that Newtonian gravity could not account for, later put at about 43 arcseconds per century. Einstein's general relativity explained it in 1915 (*Sitzungsberichte der Preussischen Akademie der Wissenschaften*, 831). Here the advance is computed by integrating the orbit with the first relativistic correction and reading off where each perihelion falls. The treatment follows Hartle, *Gravity: An Introduction to Einstein's General Relativity* (2003), chapter 9.

## The orbit equation

For a test body around a mass $M$, the Schwarzschild geodesics give, with $u = 1/r$ and $\phi$ the orbital angle,

$$\frac{d^2 u}{d\phi^2} + u = \frac{GM}{h^2} + \frac{3GM}{c^2}\,u^2,$$

where $h$ is the angular momentum per unit mass. Without the last term this is Newton's equation, whose solutions $u = (1 + e\cos\phi)\,GM/h^2$ are ellipses that close.

A Newtonian central force $F(r)$ gives the Binet equation $u'' + u = -F/(h^2 u^2)$. So the force per unit mass

$$\mathbf F = -\frac{GM}{r^3}\left(1 + \frac{3h^2}{c^2 r^2}\right)\mathbf r$$

gives exactly the relativistic orbit equation. Any central force conserves $h$, so $h$ can be fixed from the start and the force depends on position only. It comes from the potential

$$V(r) = -\frac{GM}{r} - \frac{GM\,h^2}{c^2 r^3}.$$

This model reproduces the shape of the relativistic orbit, $r(\phi)$, exactly; the timing along it (proper time against coordinate time) is not modelled, and the advance depends only on the shape.

**Units.** Lengths in the semi-major axis $a$ and $GM = 1$, so a Newtonian orbit takes $2\pi$. The only parameter left is

$$\tilde c^2 = \frac{c^2 a}{GM},$$

the speed of light squared in these units. For Mercury ($GM_\odot = 1.32712440018 \times 10^{20}\ \mathrm{m^3/s^2}$, $c = 299792458$ m/s, $a = 5.7909 \times 10^{10}$ m) it is $\tilde c^2 = 3.92171 \times 10^7$.

## The exact advance

Multiplying the orbit equation by $u'$ and integrating (or using energy conservation, $E = \tfrac12 h^2(u'^2 + u^2) + V$) gives, in the scaled units,

$$\left(\frac{du}{d\phi}\right)^2 = \frac{2}{\tilde c^2}u^3 - u^2 + \frac{2}{h^2}u + \frac{2E}{h^2} = \frac{2}{\tilde c^2}(u - u_1)(u_2 - u)(u_3 - u),$$

with $u_1$ (aphelion) $< u_2$ (perihelion) $< u_3$ the three roots. The body moves between $u_1$ and $u_2$. The roots add up to $\tilde c^2/2$ and multiply to $-E\tilde c^2/h^2$. The start used here is the Newtonian perihelion of an orbit with $a = 1$, $r = 1 - e$, speed $\sqrt{(1+e)/(1-e)}$ perpendicular to the radius, so $h^2 = 1 - e^2$ and $u_2 = 1/(1-e)$ is a root exactly; the other two follow from the sum and product.

The angle swept from aphelion to perihelion is a complete elliptic integral (a standard reduction, as in Byrd and Friedman, *Handbook of Elliptic Integrals for Engineers and Physicists*):

$$\int_{u_1}^{u_2} \frac{du}{\sqrt{(u-u_1)(u_2-u)(u_3-u)}} = \frac{2K(m)}{\sqrt{u_3 - u_1}},\qquad m = \frac{u_2 - u_1}{u_3 - u_1}.$$

So from one perihelion to the next the body sweeps $4K(m)\big/\sqrt{2(u_3 - u_1)/\tilde c^2}$, and the **advance per orbit** is

$$\Delta\phi = \frac{4K(m)}{\sqrt{2(u_3-u_1)/\tilde c^2}} - 2\pi .$$

This is exact for the model and is computed with the shared `ellipk`. For large $\tilde c^2$: $u_3 \approx \tilde c^2/2$, $m \approx 2(u_2 - u_1)/\tilde c^2$ and $K \approx \tfrac{\pi}{2}(1 + m/4)$, which give

$$\Delta\phi \approx \frac{3\pi(u_1 + u_2)}{\tilde c^2} \approx \frac{6\pi}{\tilde c^2(1 - e^2)} = \frac{6\pi GM}{c^2 a (1-e^2)},$$

the textbook first-order result.

**Mercury**: $e = 0.205630$, so $\Delta\phi = 5.0187 \times 10^{-7}$ rad per orbit, which is 0.10352 arcseconds. Mercury makes $36525/87.969 = 415.20$ orbits in a Julian century, so the advance is **42.98 arcseconds per century**. The exact value differs from the first-order one by $2 \times 10^{-7}$ relative.

## Measuring the advance

For a Kepler orbit the **Runge-Lenz vector** $\mathbf A = \mathbf v \times \mathbf L - \hat{\mathbf r}$ (with $GM = 1$) is constant and points at the perihelion. The correction makes it turn. At a perihelion $\mathbf v \perp \mathbf r$, so $\mathbf v \times \mathbf L = h v\,\hat{\mathbf r}$ and $\mathbf A = (hv - 1)\,\hat{\mathbf r}$ points exactly at the body. The programs watch $\mathbf r\cdot\mathbf v$, which changes from negative to positive at each perihelion, interpolate $\mathbf A$ linearly to that moment, and record its angle. Over 1000 orbits the angles lie on a straight line whose slope, from a least-squares fit, is the advance per orbit.

## Numerical method

* **Yoshida 4** (the force depends on position only, so the symplectic method applies) with 1000 steps per $2\pi$, for 1000 orbits, in both languages. A symplectic method conserves $h$ exactly for a central force (up to rounding), but it adds a small precession of its own: $-1.33 \times 10^{-8}$ rad per orbit here, 2.7% of Mercury's signal. So each run is repeated without the correction, with the same step, and the advance is the difference of the two slopes. The method's own precession cancels.
* **Adaptive**: the Fortran `dopri5` (relative and absolute tolerance $10^{-13}$, sampled at the same times) and DifferentialEquations.jl's `Vern9` (same tolerances, a `ContinuousCallback` stopping exactly at each perihelion, where the position angle is the perihelion direction). Their own precession is $10^{-13}$ rad per orbit, so they measure the advance directly.
* **Scaling**: the same Yoshida runs at $\tilde c^2 = 200,\ 10^3,\ 10^4,\ 10^5$, where the advance is large, against both the exact and the first-order value. At $\tilde c^2 = 1000$ a second pair of runs with half the step checks the order of the method.

## Checks

<!-- checks:begin perihelion_precession -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| Mercury, Yoshida 4 (GR minus Newton): arcsec per century | 42.98 | 42.98076859 | 42.98076859 | relative 1.0e-03 | pass |
| Mercury, adaptive (Fortran Dormand-Prince, Julia Vern9): arcsec per century | 42.98 | 42.98077752 | 42.98077348 | relative 1.0e-03 | pass |
| Mercury, Yoshida 4: relative error against the exact elliptic value | at most 1.0e-06 | 4.1318e-08 | 4.1318e-08 |  | pass |
| Mercury, adaptive: relative error against the exact elliptic value | at most 1.0e-06 | 1.6643e-07 | 7.2406e-08 |  | pass |
| Mercury, adaptive: advance of the Newtonian orbit (rad per orbit) | at most 1.0e-12 | 8.3722e-14 | 3.6063e-14 |  | pass |
| c^2 a/GM = 1000: advance / first-order formula | 1 | 1.007959775 | 1.007959775 | relative 1.0e-02 | pass |
| c^2 a/GM = 10000: advance / first-order formula | 1 | 1.000789322 | 1.000789322 | relative 1.0e-02 | pass |
| c^2 a/GM = 100000: advance / first-order formula | 1 | 1.000078833 | 1.000078833 | relative 1.0e-02 | pass |
| c^2 a/GM = 200: relative error against the exact elliptic value 0.1024778634 | at most 1.0e-06 | 4.1838e-08 | 4.1838e-08 |  | pass |
| c^2 a/GM = 1000: relative error against the exact elliptic value 0.01983843736 | at most 1.0e-06 | 3.8598e-08 | 3.8598e-08 |  | pass |
| c^2 a/GM = 10000: relative error against the exact elliptic value 0.00196973101 | at most 1.0e-06 | 3.7931e-08 | 3.7931e-08 |  | pass |
| c^2 a/GM = 100000: relative error against the exact elliptic value 0.000196833264 | at most 1.0e-06 | 3.7874e-08 | 3.7874e-08 |  | pass |
| c^2 a/GM = 1000: error with 1000 steps per orbit / with 2000 | 16 | 15.99562852 | 15.99563338 | relative 5.0e-02 | pass |
| Yoshida 4, Mercury: largest relative energy error | at most 1.0e-08 | 7.1362e-10 | 7.1362e-10 |  | pass |
| Yoshida 4, Mercury: largest relative change of h | at most 1.0e-12 | 1.9161e-13 | 1.9161e-13 |  | pass |
| Yoshida 4 perihelion angles, Mercury, GR on and off (1001 each) | Fortran = Julia |  | largest difference 5.4e-20 | absolute 1.0e-13 | pass |
| Yoshida 4 advances at the four values of c^2 a/GM | Fortran = Julia |  | largest relative difference 8.8e-16 | relative 1.0e-10 | pass |
<!-- checks:end -->

Why these tolerances:

* 42.98 arcseconds per century to $10^{-3}$: 42.98 is the first-order formula rounded to four figures (up to $1.2 \times 10^{-4}$ relative), and the exact advance differs from it by $2 \times 10^{-7}$. The runs give 42.98077.
* Against the exact elliptic value to $10^{-6}$: Yoshida's error in the advance is $4 \times 10^{-8}$ relative at every $\tilde c^2$, and it is the method's fourth-order error: halving the step divides it by 15.996. The adaptive runs are limited by their tolerance, about $10^{-13}$ rad per orbit, which is $2 \times 10^{-7}$ of Mercury's advance.
* Against the first-order formula to 1%: the formula leaves out terms of relative size about $8/\tilde c^2$ (the runs give $1 + 7.96 \times 10^{-3}$, $1 + 7.89 \times 10^{-4}$ and $1 + 7.88 \times 10^{-5}$ at $\tilde c^2 = 10^3, 10^4, 10^5$). At $\tilde c^2 = 200$ it is 4% off, which is why that case is checked against the exact value only.
* Energy to $10^{-8}$: Yoshida's energy error is of order $(2\pi/1000)^4 \approx 1.6 \times 10^{-9}$ times a constant of order 1, bounded in time; the runs give $7 \times 10^{-10}$.
* $h$ to $10^{-12}$: drift-kick-drift with a central force keeps $\mathbf r \times \mathbf v$ fixed except for rounding.
* Fortran = Julia: the Yoshida runs are the same operations in both languages. The perihelion angles differ by $5 \times 10^{-20}$, the last bit of `atan2` in the two runtimes.

## Plots

![Rosette](../../plots/p07-perihelion-precession-rosette.png)

The advance made visible: at $\tilde c^2 = 200$ each perihelion (red) falls 5.87 degrees further on. Mercury's is about 200,000 times smaller.

![Mercury](../../plots/p07-perihelion-precession-mercury.png)

Mercury's perihelion direction over 1000 orbits (about 240 years). The black line (Yoshida, relativistic run minus Newtonian run) and the adaptive runs of both languages lie on one straight line of slope 0.1035 arcseconds per orbit. The dashed line is the Yoshida method's own drift, removed by the subtraction.

![Scaling](../../plots/p07-perihelion-precession-scaling.png)

Left: the advance falls as $1/\tilde c^2$ over five decades, from the exaggerated cases down to Mercury. Right: the ratio to the first-order formula. The measured points sit on the exact curve, which bends away from 1 as $\tilde c^2$ becomes small.

![Animation](../../animations/p07-perihelion-precession.gif)

The orbit at $\tilde c^2 = 200$ over 30 orbits, with every perihelion so far.

## Run it

From the repo root:

```
fpm run --profile release perihelion_precession
julia --project problems/07-perihelion-precession/julia/perihelion_precession.jl
```
