# The brachistochrone and the tautochrone

A bead slides without friction along a wire from rest at the origin to a point lower down and to the side. Which shape of wire gets it there first? Johann Bernoulli put this to the mathematicians of Europe in *Acta Eruditorum* in 1696; he, his brother Jakob, Leibniz, l'Hôpital and Newton all found the answer, an upside-down cycloid. Galileo had shown in 1638 that a circular arc beats the straight chord, and thought the circle might be best; it is not. The same curve has a second property, found earlier by Huygens and published in *Horologium Oscillatorium* (1673): a bead in a cycloidal bowl takes the same time to reach the bottom from any height (the tautochrone). This problem finds the fastest path numerically, without assuming anything about cycloids, and checks it against the exact answer, then checks the tautochrone property.

## Part 1: the fastest path

### The exact answer

Let the bead start at rest at $(0, 0)$ and end at $(X, -Y)$, here $(2, -1)$ m, with $g = 9.81$ m/s². Write $u = -y \ge 0$ for the depth. Energy conservation gives the speed $v = \sqrt{2gu}$, so the time along a path $u(x)$ is

$$T[u] = \int_0^X \frac{\sqrt{1 + u'^2}}{\sqrt{2 g u}}\,dx .$$

The integrand $F(u, u')$ does not contain $x$, so the Euler-Lagrange equation has the first integral (Beltrami's identity) $F - u'\,\partial F/\partial u' = \text{const}$:

$$\frac{1}{\sqrt{2gu\,(1 + u'^2)}} = \text{const}\qquad\Longrightarrow\qquad u\,(1 + u'^2) = 2R .$$

The solution starting at the origin is the cycloid traced by a point on a wheel of radius $R$ rolling along the underside of the $x$ axis:

$$x = R(\theta - \sin\theta),\qquad u = R(1 - \cos\theta).$$

(Check: $u' = \sin\theta/(1 - \cos\theta)$, so $1 + u'^2 = 2/(1 - \cos\theta)$ and $u(1 + u'^2) = 2R$.) Along it $ds = R\sqrt{2(1 - \cos\theta)}\,d\theta$ and $v = \sqrt{2gR(1 - \cos\theta)}$, so $dt = \sqrt{R/g}\,d\theta$ and the time is simply

$$T = \theta_{\text{end}}\sqrt{R/g} .$$

The end point fixes $\theta_{\text{end}}$ and $R$: $(\theta - \sin\theta)/(1 - \cos\theta) = X/Y = 2$ gives $\theta_{\text{end}} = 3.5084$ (found by bisection), then $R = Y/(1 - \cos\theta_{\text{end}}) = 0.51720$ m and $T = 0.805564$ s. Since $\theta_{\text{end}} > \pi$, the fastest path dips below the end point (to depth $2R = 1.034$ m) and climbs the last stretch. For comparison the straight line takes $\sqrt{2(X^2 + Y^2)/(gY)} = 1.00964$ s, and Galileo's circular arc (leaving the origin straight down, centre $(1.25, 0)$) takes 0.83031 s.

### The numerical problem

Replace the wire by $N = 400$ straight pieces between fixed $x$ positions $x_i = X (i/N)^3$; the points crowd near the start, where the exact path is vertical and bends fastest. The heights $y_1, \dots, y_{N-1}$ are the unknowns ($y_0 = 0$ and $y_N = -Y$ are fixed). On a straight piece the slope is constant, so the bead's acceleration along it is constant and the time on the piece is its length over the average of the end speeds:

$$T(y_1,\dots,y_{N-1}) = \sum_{i=0}^{N-1} \frac{2 L_i}{v_i + v_{i+1}},\qquad L_i = \sqrt{(x_{i+1} - x_i)^2 + (y_{i+1} - y_i)^2},\quad v_i = \sqrt{-2 g y_i}.$$

This is exact for the polygon, not an approximation of an integral. Each term involves only two neighbouring heights, so the gradient is a sum of two-point terms and the Hessian is tridiagonal. The programs write both out exactly (the derivatives of $L_i$, of $S_i = v_i + v_{i+1}$ and of $2L_i/S_i$ are in the source) and minimise $T$ by Newton's method:

* start from the straight line;
* solve $(\mathsf H + \sigma \mathsf I)\,\delta = -\nabla T$ with the Thomas algorithm ($O(N)$); far from the minimum $\mathsf H$ may not be positive definite, so the shift $\sigma$ starts at 0 and doubles until every pivot is positive and $\delta$ points downhill;
* halve the step until all points stay below the start and $T$ does not go up (allowing $10^{-14}$ relative for rounding, since near the minimum the change in $T$ is smaller than its rounding error);
* stop when a full Newton step moves no point by more than $10^{-13}$ m.

From the straight line this takes 25 iterations, ending with a gradient at rounding level. The cycloid never enters the calculation; it is only used afterwards to judge the result.

### How good is the polygon?

A polygon is a real path, so its time can only be longer than the cycloid's. The best polygon's extra time falls exactly like $1/N^2$ (it shrinks by a factor of 4.00 each time $N$ doubles, from $4.8 \times 10^{-5}$ s at $N = 50$ to $7.5 \times 10^{-7}$ s at $N = 400$), and its corners lie within $4.8 \times 10^{-6} R$ of the cycloid.

## Part 2: the tautochrone

Turn the cycloid over to make a bowl: $x = R(\phi + \sin\phi)$, $y = R(1 - \cos\phi)$, with the bottom at $\phi = 0$ and the cusps at $\phi = \pm\pi$; here $R = 1$ m. Then $\dot x = R(1 + \cos\phi)\dot\phi$, $\dot y = R\sin\phi\,\dot\phi$, and $\dot x^2 + \dot y^2 = 4R^2\cos^2(\phi/2)\,\dot\phi^2$. Per unit mass,

$$L = 2R^2\cos^2(\phi/2)\,\dot\phi^2 - gR(1 - \cos\phi) .$$

The Euler-Lagrange equation, after dividing by $4R^2\cos^2(\phi/2)$, is

$$\ddot\phi = \tan\frac{\phi}{2}\left(\frac{\dot\phi^2}{2} - \frac{g}{2R}\right),$$

which is what the programs integrate. To see the answer, use the arc length from the bottom, $s = 4R\sin(\phi/2)$ (from $ds = 2R\cos(\phi/2)\,d\phi$). The height is $y = 2R\sin^2(\phi/2) = s^2/(8R)$, so the energy is

$$\tfrac12\dot s^2 + \frac{g}{8R}s^2 = \text{const},$$

a harmonic oscillator in $s$ with $\omega = \sqrt{g/(4R)}$, whatever the amplitude. Released from rest at $\phi_0$, the motion is $\phi(t) = 2\arcsin\left(\sin(\phi_0/2)\cos\omega t\right)$ and the period is

$$T = 4\pi\sqrt{R/g} = 4.0121333614\ \text{s}\quad (R = 1\ \text{m}),$$

so the bead reaches the bottom after a quarter of it, $\pi\sqrt{R/g}$, from any height. For contrast, a circular bowl with the same small-swing period has radius $4R$; a bead released at the same arc length from the bottom starts at angle $\theta_0 = \sin(\phi_0/2)$ and has the pendulum period $4K(\sin^2(\theta_0/2))/\omega$, which grows with the amplitude (up to 6.6% longer at $\phi_0 = 3$).

The programs release the bead at $\phi_0 = 0.1, 0.5, 1, 1.5, 2, 2.5, 3$ (the last one close to the cusp), integrate with the shared RK4 at $h = 10^{-4}$ s for 3.2 periods, and measure the period between the downward zero crossings of $\phi$ (each crossing found inside its step from the cubic Hermite interpolant). The whole $\phi(t)$ is also compared with the exact formula at every step.

## Numerical method

* Path: Newton's method as above, the same arithmetic in both languages, so the two paths agree to rounding. The Julia script repeats the minimisation for $N = 50, 100, 200, 400$ for the convergence study.
* Bowl: the shared RK4 (step for step the same in both languages), plus DifferentialEquations.jl `Vern9` at tolerance $10^{-13}$ for the hardest start ($\phi_0 = 3$).
* Root finding (end angle, cycloid angle of each corner): the shared bisection to $10^{-15}$; the circle's time: Simpson's rule after the substitution $a = s^2$, which removes the $1/\sqrt{\sin a}$ singularity at the start.

## Checks

<!-- checks:begin brachistochrone -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| time on the computed path against the cycloid, theta_end sqrt(R/g) | 0.8055638295 | 0.8055645757 | 0.8055645757 | relative 1.0e-05 | pass |
| largest distance of the path points from the cycloid, over R | at most 1.0e-04 | 4.7644e-06 | 4.7644e-06 |  | pass |
| path heights, all 401 points | Fortran = Julia |  | largest difference 5.6e-16 | absolute 1.0e-10 | pass |
| the cycloid beats the circular arc and the straight line | T(cycloid) < T(circle) < T(line) |  | 0.80556 < 0.83031 < 1.00964 s |  | pass |
| extra time of the polygon falls like 1/N^2 (ratio per doubling of N) | about 4 for N = 50, 100, 200, 400 |  | 4.0, 4.0, 4.0 | between 3.5 and 4.5 | pass |
| bowl period from phi0 = 0.1 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 0.5 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 1.0 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 1.5 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 2.0 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 2.5 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl period from phi0 = 3.0 | 4 pi sqrt(R/g) = 4.0121333614 | 4.012133361 | 4.012133361 | relative 1.0e-08 | pass |
| bowl, largest error in phi(t) against the exact motion (RK4) | at most 1.0e-08 | 4.2477e-13 | 4.2477e-13 |  | pass |
| bowl from phi0 = 3.0, DifferentialEquations Vern9 against the exact motion | at most 1.0e-08 (Fortran column: RK4) | 4.2477e-13 | 5.8675e-13 |  | pass |
<!-- checks:end -->

Why these limits:

* Time to $10^{-5}$ relative and corners to $10^{-4} R$: the convergence study shows the polygon's error going like $1/N^2$, which predicts about $10^{-6}$ for the time at $N = 400$, and the run gives $9.3 \times 10^{-7}$. The limits are ten and twenty times the measured values, tight enough that a path that is not the cycloid (the circle is 3% slower) fails by orders of magnitude.
* The convergence ratio must lie between 3.5 and 4.5 for each doubling of $N$; it is 4.00 every time.
* Fortran against Julia on the path to $10^{-10}$ m: both run the same Newton iterations. Near the minimum $T$ is flat (the Hessian's eigenvalues run from $3.6 \times 10^{-3}$ to 120), so a stopping rule based on the change in $T$ could stop at slightly different points; the rule here (a tiny full Newton step) makes both converge to rounding, $6 \times 10^{-16}$.
* Periods to $10^{-8}$ relative and $\phi(t)$ to $10^{-8}$: RK4 at $h = 10^{-4}$ s is accurate to about $10^{-13}$ here (that is what is measured), so the margin is large; the point of the check is amplitude independence, and a bowl that is not a tautochrone, like the circle above, misses by percent.

## Plots

![Fastest path](../../plots/p09-brachistochrone-path.png)

The computed 400-piece path (Julia line, every 10th Fortran point) lies on the cycloid through the end point. The straight line and Galileo's circular arc are shown with their times.

![Convergence](../../plots/p09-brachistochrone-convergence.png)

The extra time of the best polygon over the cycloid against the number of pieces, falling like $1/N^2$.

![Tautochrone periods](../../plots/p09-tautochrone-period.png)

The period of the bead in the cycloidal bowl is the same from every release angle, while the matching circular bowl's period grows with the amplitude.

![Race](../../animations/p09-brachistochrone-race.gif)

Three beads leave the origin together: straight line (blue), circular arc (green) and the computed fastest path (red). The red bead arrives first, though its path is longer than the line and goes below the finish.

![Tautochrone](../../animations/p09-tautochrone.gif)

Three beads released from different heights in a cycloidal bowl pass the bottom at the same moment, every half period.

## Run it

From the repo root:

```
fpm run --profile release brachistochrone
julia --project problems/09-brachistochrone/julia/brachistochrone.jl
```
