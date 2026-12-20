# 3. Kapitza's pendulum and the Mathieu equation

A rigid pendulum of length $l$ hangs from a pivot that is shaken up and down, $y_{\text{pivot}} = a\cos\omega t$, with a small amplitude $a$ and a high frequency $\omega$. Stand the pendulum on its head: without the shaking it falls at once, but shaken fast enough it stays upright and even swings slowly about the top when nudged. The task is to find how fast is fast enough, check Kapitza's classic answer $a\omega > \sqrt{2gl}$ and its first correction, and map where a periodically pumped oscillator is stable and where it runs away: the tongues of the Mathieu equation.

References: Landau and Lifshitz, *Mechanics*, section 27 (parametric resonance) and section 30 with its first problem (the pendulum with a vibrating point of support); P. L. Kapitza, *Dynamical stability of a pendulum when its point of suspension vibrates*, Soviet Physics JETP 21 (1951); the Mathieu characteristic values from the NIST *Digital Library of Mathematical Functions*, chapter 28.

## Derivation

### Equation of motion

Measure the angle $\varphi$ from the upward vertical. The bob sits at $x = l\sin\varphi$, $y = a\cos\omega t + l\cos\varphi$, so

$$L = \frac{m}{2}\left(l^2\dot\varphi^2 - 2l\,\dot y_{\text{pivot}}\,\dot\varphi\sin\varphi + \dot y_{\text{pivot}}^2\right) - mg\left(y_{\text{pivot}} + l\cos\varphi\right),$$

and the Lagrange equation is

$$\ddot\varphi = \frac{g - a\omega^2\cos\omega t}{l}\,\sin\varphi .$$

The shaking acts like gravity that changes strength and sign twice per cycle. This full nonlinear equation is what the programs integrate for the runs from a finite angle.

### Kapitza's averaging

Split the motion into a slow part and a small fast ripple, $\varphi = \Phi + \xi$. The ripple follows the drive, $\ddot\xi \approx -(a\omega^2/l)\cos\omega t\,\sin\Phi$, so $\xi = (a/l)\cos\omega t\,\sin\Phi$. Putting this back and averaging over one fast period (the cross term $\langle\cos^2\omega t\rangle = 1/2$ survives) gives a slow equation with an effective potential:

$$\ddot\Phi = \frac{g}{l}\sin\Phi - \frac{a^2\omega^2}{2l^2}\sin\Phi\cos\Phi, \qquad U_{\text{eff}}(\Phi) = \frac{g}{l}\cos\Phi + \frac{a^2\omega^2}{4l^2}\sin^2\Phi .$$

Near the top, $\ddot\Phi = -\left(\frac{a^2\omega^2}{2l^2} - \frac{g}{l}\right)\Phi$. The upright pendulum is stable when $a^2\omega^2 > 2gl$, and then it swings about the top with the slow frequency

$$\Omega = \sqrt{\frac{a^2\omega^2}{2l^2} - \frac{g}{l}} .$$

This is only the first term of an expansion in $a/l$ and in the ratio of the slow to the fast frequency.

### The exact threshold: Floquet theory and the Mathieu equation

Linearised about the top, the equation is $\ddot\varphi = \left(g/l - (a\omega^2/l)\cos\omega t\right)\varphi$, a linear equation with a periodic coefficient. Take two solutions starting at $(1, 0)$ and $(0, 1)$ and follow them for one drive period $T = 2\pi/\omega$. The matrix $M$ they form (the monodromy matrix) maps any state to the state one period later, and $\det M = 1$ because the equation has no damping. Its eigenvalues, the Floquet multipliers, satisfy $\mu^2 - (\mathrm{tr}\,M)\,\mu + 1 = 0$:

* $|\mathrm{tr}\,M| < 2$: the multipliers are $e^{\pm i\nu T}$ on the unit circle, every solution stays bounded, and $\nu = \arccos(\mathrm{tr}\,M/2)/T$ is the slow frequency;
* $|\mathrm{tr}\,M| > 2$: one multiplier is larger than 1 in size and the solution grows every period.

So the upright position is stable exactly when $|\mathrm{tr}\,M| < 2$, and the threshold $\omega_c$ is where $|\mathrm{tr}\,M| = 2$, found by bisection.

With $z = \omega t/2$ the linear equation becomes the Mathieu equation in its standard form,

$$\frac{d^2\varphi}{dz^2} + \left(A - 2q\cos 2z\right)\varphi = 0, \qquad A = -\frac{4g}{l\omega^2}, \quad q = -\frac{2a}{l}$$

(the sign of $q$ does not matter: shifting $z$ by $\pi/2$ flips it). Solutions are bounded for $A$ just above the lowest characteristic curve $a_0(q) = -\frac{q^2}{2} + \frac{7q^4}{128} - \frac{29q^6}{2304} + \frac{68687q^8}{18874368} - \dots$, so

$$\omega_c = \sqrt{\frac{-4g}{l\,a_0(2a/l)}} = \frac{\sqrt{2gl}}{a}\left(1 - \frac{7a^2}{16l^2} + \dots\right)^{-1/2} \approx \frac{\sqrt{2gl}}{a}\left(1 + \frac{7a^2}{32l^2}\right).$$

The leading term is Kapitza's result; the bracket is the first correction, $5.5\times10^{-4}$ at $a/l = 0.05$.

### Parametric resonance: the Mathieu chart

The same theory covers an ordinary oscillator whose stiffness is pumped,

$$\ddot x + \omega_0^2\left(1 + h\cos\Omega_d t\right)x = 0 .$$

With $z = \Omega_d t/2$ it is the Mathieu equation with $A = 4\omega_0^2/\Omega_d^2$ and $|q| = Ah/2$. For small $h$ it is unstable in narrow tongues around $\Omega_d = 2\omega_0/n$, $n = 1, 2, 3, \dots$; the widest is $n = 1$, pumping at twice the natural frequency, which is how a child works a swing. Landau and Lifshitz find the first tongue to first order in $h$: unstable for $|\Omega_d - 2\omega_0| < h\omega_0/2$, a width of $h\omega_0$. The edges of tongue $n$ are where $A$ equals a characteristic value $a_n(q)$ or $b_n(q)$ (DLMF 28.6):

$$\begin{aligned}
a_1, b_1 &= 1 \pm q - \frac{q^2}{8} \mp \frac{q^3}{64} - \frac{q^4}{1536} \pm \frac{11q^5}{36864}, \\
a_2 &= 4 + \frac{5q^2}{12} - \frac{763q^4}{13824}, \qquad b_2 = 4 - \frac{q^2}{12} + \frac{5q^4}{13824}, \\
a_3, b_3 &= 9 + \frac{q^2}{16} \pm \frac{q^3}{64} + \frac{13q^4}{20480} .
\end{aligned}$$

Because $q$ depends on $A$, each edge is the fixed point of $A = a_n(Ah/2)$ (or $b_n$), solved by iteration; then $\Omega_d = 2\omega_0/\sqrt A$.

## Numbers and method

$g = 9.81$, $l = 1$, $a/l = 0.05$ for the threshold and the runs; the threshold is also found for $a/l$ from 0.02 to 0.3. The chart has $\omega_0 = 1$, $\Omega_d/\omega_0$ from 0.3 to 2.6 and $h$ from 0 to 1, on a grid of $231\times101$ points.

* **Fortran** ([`fortran/kapitza_mathieu.f90`](fortran/kapitza_mathieu.f90)): the monodromy matrix with the shared RK4, 2000 steps per drive period (400 for the chart), and the shared `bisect` on $|\mathrm{tr}\,M| - 2$. The slow frequency is measured on the full nonlinear equation from $\varphi = 0.01$ (200 steps per drive period, 30 s, from the upward zero crossings). The nonlinear runs from $\varphi = 0.2$ use $h = 2\times10^{-4}$ for 8 s.
* **Julia** ([`julia/kapitza_mathieu.jl`](julia/kapitza_mathieu.jl)): the same RK4 monodromy, chart and runs, compared with the Fortran ones, and independent values from DifferentialEquations.jl (`Vern9`): the threshold and tongue edges from its monodromy matrix (tolerances $10^{-13}$), and the slow frequency from its nonlinear solution. The Julia column of the table is the DifferentialEquations.jl value except where a row says Fortran = Julia.

## Checks

<!-- checks:begin kapitza_mathieu -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| threshold w_c against the Mathieu value sqrt(-4g/(l a0(q))) | 88.63731385 | 88.63731385 | 88.63731385 | relative 1.0e-09 | pass |
| threshold w_c against Kapitza sqrt(2gl)/a (leading order) | 88.58893836 | 88.63731385 | 88.63731385 | relative 1.0e-03 | pass |
| threshold w_c, shared RK4 monodromy | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-09 | pass |
| slow frequency of a 0.01 rad swing against the Floquet exponent | 2.608224777 | 2.60810433 | 2.608104351 | relative 1.0e-03 | pass |
| Floquet slow frequency against Kapitza sqrt(a^2w^2/2l^2 - g/l) | 2.605189306 | 2.608224777 | 2.608224777 | relative 5.0e-03 | pass |
| w = 1.3 w_c: largest abs(phi) over 8 s (started at 0.2) | at most 2.5e-01 | 0.1999974012 | 0.1999974012 |  | pass |
| w = 0.8 w_c: largest abs(phi) over 8 s (it falls) | at least 3 | 6.102029384 | 6.102029384 |  | pass |
| nonlinear runs, phi at the 1001 saved times up to t = 2 s | Fortran = Julia |  | largest difference 2.7e-15 | absolute 1.0e-09 | pass |
| chart: monodromy trace at all 23331 grid points (relative) | Fortran = Julia |  | largest difference 1.4e-15 | absolute 1.0e-10 | pass |
| tongue 1 (W near 2), lower edge at h = 0.1 against the series | 1.949698438 | 1.949698438 | 1.949698438 | relative 1.0e-10 | pass |
| tongue 1 (W near 2), upper edge at h = 0.1 against the series | 2.049678773 | 2.049678773 | 2.049678773 | relative 1.0e-10 | pass |
| tongue 1 width against Landau and Lifshitz first order, h w0 | 0.1 | 0.09998033489 | 0.09998033489 | relative 1.0e-03 | pass |
| tongue 2 (W near 1), lower edge at h = 0.1 against the series | 0.9979169684 | 0.9979168661 | 0.9979168661 | relative 1.0e-06 | pass |
| tongue 2 (W near 1), upper edge at h = 0.1 against the series | 1.000416161 | 1.000416161 | 1.000416161 | relative 1.0e-06 | pass |
| tongue 3 (W near 2/3), lower edge at h = 0.1 against the series | 0.666143105 | 0.6661433419 | 0.6661433419 | relative 1.0e-05 | pass |
| tongue 3 (W near 2/3), upper edge at h = 0.1 against the series | 0.6662490972 | 0.666248912 | 0.666248912 | relative 1.0e-05 | pass |
<!-- checks:end -->

The monodromy trace from RK4 with 2000 steps per period is good to about $10^{-12}$, and the $a_0$ series is cut after $q^8$ (the next term is below $10^{-11}$ at $q = 0.1$), so the threshold is held to the Mathieu value within $10^{-9}$. Kapitza's formula is only the leading term, off by its first correction $7a^2/(32l^2) = 5.5\times10^{-4}$, so it gets $10^{-3}$. The slow frequency measured on the nonlinear pendulum differs from the Floquet one by the amplitude dependence of a 0.01 rad swing (about $10^{-4}$), hence $10^{-3}$; Kapitza's $\Omega$ carries corrections of order $10^{-3}$ at $\omega = 1.3\,\omega_c$, where $\Omega^2$ is a difference of two close numbers, hence $5\times10^{-3}$. Each tongue edge is held a little above the larger of the integration error and the first term left out of its series: for tongue 1 ($q = 0.05$) both are near $10^{-12}$, so $10^{-10}$; for tongue 2 ($q = 0.2$) the $q^6$ term of $a_2$ is near $10^{-7}$, so $10^{-6}$; for tongue 3 ($q = 0.45$) the $q^5$ terms are near $3\times10^{-7}$, so $10^{-5}$. The width of tongue 1 is Landau and Lifshitz's first-order result, wrong at second order in $h$ ($h^2 = 0.01$, observed $2\times10^{-4}$), so $10^{-3}$.

## Plots

![Mathieu chart](../../plots/p03-kapitza-mathieu-chart.png)

The stability chart of the pumped oscillator: white is stable, colour is the growth rate of the runaway solution. The tongues open from $\Omega_d = 2\omega_0/n$ (dotted lines); the dashed lines are the first-order edges of the main tongue, $\Omega_d = 2\omega_0(1 \pm h/4)$, which bend away from the true edge as $h$ grows. The higher tongues are thin at small $h$ (their width grows like $h^n$), which is why only the first one or two matter for a swing.

![Upright pendulum runs](../../plots/p03-kapitza-mathieu-runs.png)

The full nonlinear pendulum started 0.2 rad from the top. Shaken at $1.3\,\omega_c$ it swings slowly about the top, with the fast ripple of the drive on top; shaken at $0.8\,\omega_c$ it falls over, swings through the bottom and up the other side.

![Threshold](../../plots/p03-kapitza-mathieu-threshold.png)

The threshold frequency divided by Kapitza's $\sqrt{2gl}/a$, for shaking amplitudes up to $0.3\,l$. Kapitza is exact only as $a/l \to 0$; the Floquet bisection follows the Mathieu series, and $1 + 7a^2/(32l^2)$ holds well up to $a/l \approx 0.15$.

![Kapitza pendulum](../../animations/p03-kapitza-mathieu.gif)

Two upside-down pendulums shaken with an exaggerated amplitude $a/l = 0.2$: above the threshold (left) it stays up, below it (right) it falls.

## Run it

From the repo root:

```
fpm run --profile release kapitza_mathieu
julia --project problems/03-kapitza-mathieu/julia/kapitza_mathieu.jl
```
