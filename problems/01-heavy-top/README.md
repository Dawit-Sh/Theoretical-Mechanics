# 1. The heavy symmetric top

A symmetric top spins with its tip held at a fixed point on the floor. Its mass $M$ sits a distance $l$ up the symmetry axis, its moment of inertia about that axis is $I_3$, and about any axis through the tip at right angles to it is $I_1$. Gravity pulls the axis over, the spin turns that pull into a slow swing of the axis around the vertical (precession), and on top of the swing the axis nods up and down (nutation). The task is to find the whole motion, show the three shapes the nodding can take, and check the numbers against the exact theory.

This is Lagrange's top, the classic solvable rigid-body problem: Goldstein, *Classical Mechanics*, section 5.7, and Landau and Lifshitz, *Mechanics*, section 35.

## Derivation

Describe the top by Euler angles: $\theta$ is the tilt of the axis from the vertical, $\phi$ the direction the axis leans towards (its precession angle), and $\psi$ the spin about the axis. The spin about the axis is $\omega_3 = \dot\psi + \dot\phi\cos\theta$, and the Lagrangian is

$$L = \frac{I_1}{2}\left(\dot\theta^2 + \dot\phi^2\sin^2\theta\right) + \frac{I_3}{2}\left(\dot\psi + \dot\phi\cos\theta\right)^2 - Mgl\cos\theta .$$

### Constants of motion

$\phi$ and $\psi$ do not appear in $L$, so their momenta are constant, and since $L$ has no explicit time dependence the energy is constant too:

$$p_\psi = I_3\omega_3, \qquad p_\phi = I_1\dot\phi\sin^2\theta + I_3\omega_3\cos\theta, \qquad E = \frac{I_1}{2}\left(\dot\theta^2 + \dot\phi^2\sin^2\theta\right) + \frac{I_3}{2}\omega_3^2 + Mgl\cos\theta .$$

### The equations that are integrated

The Lagrange equation for $\theta$, together with $\dot p_\phi = 0$ and $\dot\omega_3 = 0$ written out, gives

$$\ddot\theta = \dot\phi^2\sin\theta\cos\theta - \frac{I_3}{I_1}\omega_3\dot\phi\sin\theta + \frac{Mgl}{I_1}\sin\theta,$$

$$\ddot\phi = \frac{\dot\theta}{\sin\theta}\left(\frac{I_3}{I_1}\omega_3 - 2\dot\phi\cos\theta\right), \qquad \ddot\psi = -\ddot\phi\cos\theta + \dot\phi\dot\theta\sin\theta .$$

These six first-order equations for $(\theta, \phi, \psi, \dot\theta, \dot\phi, \dot\psi)$ are what both programs integrate. The constants of motion are not built in, so $p_\phi$, $p_\psi$ and $E$ staying put is a real test of the integration.

### The cubic

Write $a = p_\psi/I_1$ and $b = p_\phi/I_1$. Then $\dot\phi = (b - a\cos\theta)/\sin^2\theta$, and taking the constant spin energy out of $E$ leaves a one-dimensional problem in $\theta$:

$$E' = E - \frac{I_3\omega_3^2}{2} = \frac{I_1}{2}\dot\theta^2 + \frac{I_1}{2}\frac{(b - a\cos\theta)^2}{\sin^2\theta} + Mgl\cos\theta .$$

With $u = \cos\theta$ this becomes

$$\dot u^2 = f(u) = (1 - u^2)(\alpha - \beta u) - (b - a u)^2, \qquad \alpha = \frac{2E'}{I_1}, \quad \beta = \frac{2Mgl}{I_1}.$$

$f$ is a cubic with $f \to +\infty$ as $u \to +\infty$ and $f(\pm 1) = -(b \mp a)^2 \le 0$. Real motion needs $f(u) \ge 0$, so $u$ is trapped between two roots $u_1 \le u_2$ in $[-1, 1]$, and the third root $u_3$ lies above 1. The axis nods between $\theta = \arccos u_2$ and $\theta = \arccos u_1$.

### The three kinds of nutation

The precession rate $\dot\phi = (b - au)/(1-u^2)$ has the sign of $b - au$:

* the same sign at $u_1$ and $u_2$: the axis keeps moving the same way round, and its tip draws a **wavy** line;
* opposite signs: $\dot\phi$ reverses during each nod and the tip draws **loops**;
* zero at one root: the tip stops dead there and draws **cusps**. This is what happens when a spinning top is let go with $\dot\theta = \dot\phi = 0$, because then $b = a\cos\theta_0$.

The programs predict the kind from the roots and check it against the kind they see.

### Exact nutation period and mean precession

Factor $f(u) = \beta(u - u_1)(u_2 - u)(u_3 - u)$ and substitute $u = u_1 + (u_2 - u_1)\sin^2 s$. The square-root singularities at both turning points cancel:

$$dt = \frac{du}{\sqrt{f(u)}} = \frac{2\,ds}{\sqrt{\beta\,(u_3 - u)}} .$$

A full nod (from $u_1$ to $u_2$ and back) therefore takes

$$T_n = 2\int_{u_1}^{u_2}\frac{du}{\sqrt{f(u)}} = \frac{4\,K(m)}{\sqrt{\beta\,(u_3 - u_1)}}, \qquad m = \frac{u_2 - u_1}{u_3 - u_1},$$

with $K$ the complete elliptic integral of the first kind. In the same time the axis precesses by

$$\Delta\phi = 4\int_0^{\pi/2}\frac{b - a\,u(s)}{\left(1 - u(s)^2\right)\sqrt{\beta\,(u_3 - u(s))}}\,ds,$$

a smooth integral (Simpson's rule with 4000 intervals), so the mean precession rate is $\bar\Omega = \Delta\phi / T_n$.

### The fast top

For the cusped start $b = a u_0$ and the cubic factors as $f(u) = (u_0 - u)\left[\beta(1 - u^2) - a^2(u_0 - u)\right]$. When the spin is large the second root is close to the first, $u_0 - u_1 \approx \beta(1 - u_0^2)/a^2$, the nodding is small and fast, and $u$ swings almost sinusoidally between $u_1$ and $u_0$. Averaging $\dot\phi \approx a(u_0 - u)/(1 - u_0^2)$ over a nod gives half the swing:

$$\bar\Omega \approx \frac{a}{1-u_0^2}\cdot\frac{\beta(1-u_0^2)}{2a^2} = \frac{\beta}{2a} = \frac{Mgl}{I_3\,\omega_3},$$

the familiar gyroscope formula. It is the leading term of an expansion in $1/\omega_3^2$, so its error should fall like $1/\omega_3^2$.

## Numbers and method

Units with $I_1 = 1$ and $Mgl = 1$, and $I_3 = 0.4$. Every run starts at $\theta_0 = 60^\circ$ with $\dot\theta = 0$. The axis stays above the horizontal in every run (the largest tilt is $84.3^\circ$, for the looping top), so the axis never dips below the floor the top stands on. That is why the looping top spins faster: at $\omega_3 = 6$, loops as clear as these need a start that dips below the horizontal.

| run | spin $\omega_3$ | $\dot\phi(0)$ |
|---|---|---|
| wavy | 6 | 0.25 |
| cusped | 6 | 0 |
| looping | 10 | -0.7 |
| fast tops | 10, 20, 40, 80 | 0 |

* **Fortran** ([`fortran/heavy_top.f90`](fortran/heavy_top.f90)): the shared RK4 with $h = 2\times10^{-4}$ for ten nutation periods. A turning point of $\theta$ is where $\dot\theta$ changes sign inside a step; its time is found from a cubic Hermite interpolant of $\dot\theta$ (using $\ddot\theta$ at both ends), and $\theta$ and $\phi$ at that instant from Hermite interpolants too. The roots of the cubic are bracketed by its two stationary points and found by bisection.
* **Julia** ([`julia/heavy_top.jl`](julia/heavy_top.jl)): the same RK4 run, compared point by point with the Fortran one, and an independent solution with DifferentialEquations.jl (`Vern9`, tolerances $10^{-13}$), whose turning points are found by bisection on its dense output. The Julia column of the table is the DifferentialEquations.jl solution.

## Checks

<!-- checks:begin heavy_top -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| wavy: lowest cos(theta) against root u1 | 0.3430230843 | 0.3430230843 | 0.3430230843 | absolute 1.0e-10 | pass |
| wavy: highest cos(theta) against root u2 | 0.5 | 0.5 | 0.5 | absolute 1.0e-10 | pass |
| wavy: nutation period against 4K(m)/sqrt(beta(u3-u1)) | 3.038638647 | 3.038638647 | 3.038638647 | relative 1.0e-10 | pass |
| wavy: mean precession rate against the quadrature | 0.4491683125 | 0.4491683125 | 0.4491683125 | relative 1.0e-10 | pass |
| wavy: largest relative change in E, p_phi, p_psi | at most 1.0e-10 | 4.8414e-14 | 1.7250e-15 |  | pass |
| wavy: kind of nutation seen is the kind the roots predict | wavy | wavy | wavy |  | pass |
| wavy: roots u1, u2, u3 from both languages | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-14 | pass |
| wavy: RK4 theta, phi, psi at all 7787 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-10 | pass |
| cusped: lowest cos(theta) against root u1 | 0.1618763753 | 0.1618763753 | 0.1618763753 | absolute 1.0e-10 | pass |
| cusped: highest cos(theta) against root u2 | 0.5 | 0.5 | 0.5 | absolute 1.0e-10 | pass |
| cusped: nutation period against 4K(m)/sqrt(beta(u3-u1)) | 2.878267414 | 2.878267414 | 2.878267414 | relative 1.0e-10 | pass |
| cusped: mean precession rate against the quadrature | 0.4293048421 | 0.4293048421 | 0.4293048421 | relative 1.0e-10 | pass |
| cusped: largest relative change in E, p_phi, p_psi | at most 1.0e-10 | 9.1593e-14 | 2.1916e-15 |  | pass |
| cusped: kind of nutation seen is the kind the roots predict | cusped | cusped | cusped |  | pass |
| cusped: roots u1, u2, u3 from both languages | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-14 | pass |
| cusped: RK4 theta, phi, psi at all 7376 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-10 | pass |
| looping: lowest cos(theta) against root u1 | 0.09996868652 | 0.09996868652 | 0.09996868652 | absolute 1.0e-10 | pass |
| looping: highest cos(theta) against root u2 | 0.5 | 0.5 | 0.5 | absolute 1.0e-10 | pass |
| looping: nutation period against 4K(m)/sqrt(beta(u3-u1)) | 1.592659387 | 1.592659387 | 1.592659387 | relative 1.0e-10 | pass |
| looping: mean precession rate against the quadrature | 0.2435284684 | 0.2435284684 | 0.2435284684 | relative 1.0e-10 | pass |
| looping: largest relative change in E, p_phi, p_psi | at most 1.0e-10 | 5.8258e-14 | 4.2151e-15 |  | pass |
| looping: kind of nutation seen is the kind the roots predict | looping | looping | looping |  | pass |
| looping: roots u1, u2, u3 from both languages | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-14 | pass |
| looping: RK4 theta, phi, psi at all 4082 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-10 | pass |
| fast10: mean precession rate against the quadrature | 0.2564992226 | 0.2564992226 | 0.2564992226 | relative 1.0e-10 | pass |
| fast20: mean precession rate against the quadrature | 0.1259435194 | 0.1259435194 | 0.1259435194 | relative 1.0e-10 | pass |
| fast40: mean precession rate against the quadrature | 0.06262109721 | 0.06262109721 | 0.06262109721 | relative 1.0e-10 | pass |
| fast80: mean precession rate against the quadrature | 0.03126522884 | 0.03126522884 | 0.03126522884 | relative 1.0e-10 | pass |
| fast top, w3 = 80: precession against Mgl/(I3 w3) | 1 | 1.000487323 | 1.000487323 | relative 1.0e-03 | pass |
| fast top: error of Mgl/(I3 w3) falls as 1/w3^2 (order 2) | 2 | 1.991288056 | 1.991288056 | relative 5.0e-02 | pass |
| fast10: RK4 theta, phi, psi at all 4256 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-10 | pass |
<!-- checks:end -->

The RK4 error with $h = 2\times10^{-4}$ is around $10^{-13}$ on these runs, and the Hermite interpolation inside a step is of the same order, so $10^{-10}$ on the turning points, the period, the precession rate and the constants of motion leaves room without hiding anything. The gyroscope formula is only the leading term: at $\omega_3 = 80$ its error is about $5\times10^{-4}$ (roughly $3/\omega_3^2$ in these units), so it is held to $10^{-3}$, and the order check takes its errors at $\omega_3 = 40$ and 80 and asks that their ratio give an order of 2 within 5% (it gives 1.99).

## Plots

![The tip of the axis seen from above](../../plots/p01-heavy-top-nutation.png)

The tip of the symmetry axis seen from above, over one turn of precession, for the three starts. The dashed circles are the two roots of the cubic, at radius $\sin\theta$ for $\cos\theta = u_1$ and $u_2$. Because $\theta$ stays below $90^\circ$ in all three runs, $\sin\theta$ grows with $\theta$, so the tip never leaves the ring between them (for a run that crossed $90^\circ$ the outer circle would be $\sin\theta = 1$, not the root). Wavy, cusped and looping, exactly as the sign of $b - au$ at the roots predicts. Black dots are the Fortran run, the coloured line the Julia run.

![The cubic f(u)](../../plots/p01-heavy-top-cubic.png)

The cubic $f(u) = \dot u^2$ for the three runs. All three share the root $u = 0.5$ (the start, where $\dot\theta = 0$); the other root sets how far the axis falls.

![Fast top](../../plots/p01-heavy-top-fast.png)

How far the mean precession rate is from $Mgl/(I_3\omega_3)$ as the spin grows: a straight line of slope $-2$ on log axes.

![The looping top](../../animations/p01-heavy-top.gif)

The looping top: the black line is the symmetry axis standing on its pivot, the blue ring is fixed to the body with a yellow spoke that turns with the spin, and the red trail is the path of the tip over the last two nods. The dashed circle is on the floor and the dotted line is the vertical.

## Run it

From the repo root:

```
fpm run --profile release heavy_top
julia --project problems/01-heavy-top/julia/heavy_top.jl
```
