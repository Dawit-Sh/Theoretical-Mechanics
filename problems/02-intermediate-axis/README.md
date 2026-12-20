# 2. Spin about the middle axis (the flipping body)

A rigid body flies freely, with no forces and no torques. Its three principal moments of inertia are all different, $I_1 < I_2 < I_3$. Spun about the axis of smallest or of largest moment it keeps spinning calmly, but spun about the middle axis it does something surprising: every so often it turns itself over, so that the middle axis points the other way, then turns back, again and again. Throw a tennis racket or a phone in the air spinning about the right axis and you can see it; astronauts have filmed a wing nut doing it in orbit. The task is to show that this is ordinary rigid-body mechanics, find the exact motion, and check how long the body waits between flips.

References: Landau and Lifshitz, *Mechanics*, sections 36 and 37 (Euler's equations and their exact solution); Goldstein, *Classical Mechanics*, section 5.6.

## Derivation

### Euler's equations

In the frame of the principal axes, with angular velocity $\boldsymbol\omega = (\omega_1, \omega_2, \omega_3)$ and no torque,

$$I_1\dot\omega_1 = (I_2 - I_3)\,\omega_2\omega_3, \qquad I_2\dot\omega_2 = (I_3 - I_1)\,\omega_3\omega_1, \qquad I_3\dot\omega_3 = (I_1 - I_2)\,\omega_1\omega_2 .$$

Two quantities stay constant: the kinetic energy and the size of the angular momentum $\mathbf L = (I_1\omega_1, I_2\omega_2, I_3\omega_3)$,

$$2E = I_1\omega_1^2 + I_2\omega_2^2 + I_3\omega_3^2, \qquad M^2 = I_1^2\omega_1^2 + I_2^2\omega_2^2 + I_3^2\omega_3^2 .$$

Seen from the body, the tip of $\mathbf L$ therefore moves on the intersection of a sphere ($|\mathbf L| = M$) with an ellipsoid (constant $E$). These curves are the polhodes. Near the axes of smallest and largest moment they are small closed loops, so a spin there only wobbles. Through the middle axis pass two curves (the separatrices) that cross there: the middle axis is a saddle.

### Why the middle axis is unstable

Spin about axis 2 with rate $\Omega$ and add small $\omega_1, \omega_3$. To first order $\omega_2 = \Omega$ stays put and

$$\ddot\omega_1 = \frac{(I_2 - I_3)\,\Omega}{I_1}\,\dot\omega_3 = \frac{(I_3 - I_2)(I_2 - I_1)}{I_1 I_3}\,\Omega^2\,\omega_1 .$$

Both factors in the numerator are positive, so the small wobble grows like $e^{\lambda t}$ with

$$\lambda = \Omega\sqrt{\frac{(I_2 - I_1)(I_3 - I_2)}{I_1 I_3}} .$$

For axis 1 or axis 3 one of the two factors changes sign, the coefficient is negative, and the wobble only oscillates. The growth cannot go on forever, because $E$ and $M^2$ are conserved: the body follows the polhode next to the separatrix all the way round to the other side of the middle axis, which is the flip, and then comes back.

### The exact solution

Landau and Lifshitz solve Euler's equations with Jacobi elliptic functions. For $M^2 > 2EI_2$ (the polhode circles axis 3, as in every run here)

$$\omega_1 = \sqrt{\frac{2EI_3 - M^2}{I_1(I_3 - I_1)}}\,\mathrm{cn}\,\tau, \qquad
\omega_2 = \sqrt{\frac{2EI_3 - M^2}{I_2(I_3 - I_2)}}\,\mathrm{sn}\,\tau, \qquad
\omega_3 = \sqrt{\frac{M^2 - 2EI_1}{I_3(I_3 - I_1)}}\,\mathrm{dn}\,\tau,$$

$$\tau = t\,\sqrt{\frac{(I_3 - I_2)(M^2 - 2EI_1)}{I_1 I_2 I_3}}, \qquad
m = k^2 = \frac{(I_2 - I_1)(2EI_3 - M^2)}{(I_3 - I_2)(M^2 - 2EI_1)} .$$

The runs here start with $\omega_1 = 0$ and $\omega_2 > 0$ at its largest, which is the point $\tau = K(m)$ ($\mathrm{sn} = 1$, $\mathrm{cn} = 0$), so the programs compare against $\boldsymbol\omega(\tau + K)$. The sign of $\dot\omega_1$ at the start, $(I_2 - I_3)\omega_2\omega_3/I_1 < 0$, matches $\mathrm{cn}$ falling through zero there.

$\mathrm{sn}$ has period $4K(m)$, so $\omega_2$ goes from $+$ to $-$ and back in

$$T = \frac{4K(m)}{\tau / t}, \qquad \text{and one flip, from } \omega_2 = +\max \text{ to } -\max, \text{ takes } T/2 .$$

### Why the wait gets long only slowly

Start nearly on the middle axis, $\boldsymbol\omega(0) = (0, \Omega, \varepsilon)$. As $\varepsilon \to 0$ the modulus $m \to 1$ with $1 - m \propto \varepsilon^2$, and $K(m) \approx \ln\left(4/\sqrt{1 - m}\right)$, so

$$T \approx \frac{4}{\lambda}\ln\frac{1}{\varepsilon} + \text{const},$$

with $\lambda$ the growth rate above (here $\tau/t \to \lambda$). Making the start ten times more exact adds only a fixed time, $4\ln 10/\lambda$, to the wait: a body spun about its middle axis by any real hand flips soon.

## Numbers and method

$I = (1, 2, 3)$, the moments of a thin rectangular plate with sides $\sqrt 2$ and $1$ (up to a common factor). Main run: $\boldsymbol\omega(0) = (0, 1, 0.05)$, three flip periods. Sweep: $\boldsymbol\omega(0) = (0, 1, \varepsilon)$ with $\varepsilon$ from 0.2 down to 0.001.

The state is $\boldsymbol\omega$ together with the attitude matrix $R$, whose columns are the body axes in the lab frame and obey $\dot R = R\,[\boldsymbol\omega]_\times$. $R$ is not built from the exact solution: it is integrated, and two things it must do are checked, staying a rotation ($R^{\mathsf T}R = 1$) and keeping the lab-frame angular momentum $R\,\mathbf L$ fixed.

* **Fortran** ([`fortran/intermediate_axis.f90`](fortran/intermediate_axis.f90)): the shared RK4 with $h = 10^{-3}$ on the 12 equations, $\boldsymbol\omega(t)$ compared with the Jacobi solution at every step (the shared `jacobi_sncndn` and `ellipk`). The times where $\omega_2$ falls through zero come from a cubic Hermite interpolant inside the step; the period is their mean spacing.
* **Julia** ([`julia/intermediate_axis.jl`](julia/intermediate_axis.jl)): the same RK4 run, compared with the Fortran one point by point, and an independent solution with DifferentialEquations.jl (`Vern9`, tolerances $10^{-13}$), whose zero crossings are found by bisection on the dense output. The Julia column of the table is the DifferentialEquations.jl solution.

## Checks

<!-- checks:begin intermediate_axis -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| omega(t) against the Jacobi elliptic solution | at most 1.0e-10 | 3.4309e-13 | 1.0912e-12 |  | pass |
| flip period against 4 K(m) / rate | 26.51721373 | 26.51721373 | 26.51721373 | relative 1.0e-10 | pass |
| time of one flip against 2 K(m) / rate | 13.25860687 | 13.25860687 | 13.25860687 | relative 1.0e-10 | pass |
| largest relative change in the energy | at most 1.0e-11 | 1.8140e-14 | 1.3273e-15 |  | pass |
| largest relative change in the size of L squared | at most 1.0e-11 | 1.7223e-14 | 1.5456e-15 |  | pass |
| L in the lab frame, largest change | at most 1.0e-09 | 3.8192e-14 | 2.4425e-15 |  | pass |
| attitude matrix stays a rotation | at most 1.0e-09 | 3.6859e-14 | 5.8065e-14 |  | pass |
| m, K(m) and the period from both languages | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-13 | pass |
| RK4 omega and R at all 1592 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-10 | pass |
| sweep of 7 small spins (0.2 to 0.001): worst relative period error | at most 1.0e-09 | 1.1596e-11 | 1.2337e-11 |  | pass |
<!-- checks:end -->

RK4's error with $h = 10^{-3}$ over three periods (about 80 time units) is near $10^{-13}$ in $\boldsymbol\omega$, so the comparison with the exact solution is held to $10^{-10}$ and the period to a relative $10^{-10}$. The energy and $|\mathbf L|^2$ are the same kind of quantity and drift by about $2\times10^{-14}$; $10^{-11}$ is the bound. The attitude matrix has nine entries and the lab-frame $\mathbf L$ is built from all of them, so those get $10^{-9}$. The sweep's closest start ($\varepsilon = 0.001$) has a period of 54 time units and $1 - m \approx 3\times10^{-6}$, where the period is most sensitive to errors; $10^{-9}$ covers it.

## Plots

![omega in the body frame](../../plots/p02-intermediate-axis-omega.png)

The body-frame angular velocity: lines are the Jacobi solution, dots the Fortran RK4. $\omega_2$ (red) sits near $+1$, flips to $-1$, waits, flips back. During each flip the spin moves through the other two axes.

![Polhodes](../../plots/p02-intermediate-axis-polhodes.png)

Polhodes on the sphere $|\mathbf L| = $ const: small loops around axis 1 (blue) and axis 3 (green), and the two separatrices (dashed) crossing at the middle axis $\pm e_2$. The main run (red) runs next to a separatrix from $+e_2$ to $-e_2$ and back.

![Flip period](../../plots/p02-intermediate-axis-period.png)

The time between flips against the small spin $\varepsilon$ about axis 3: a straight line on a log axis, the $\ln(1/\varepsilon)$ growth derived above.

![Flipping plate](../../animations/p02-intermediate-axis.gif)

The plate, seen with the fixed angular momentum $\mathbf L$ (dashed) pointing up. The gold handle is the middle axis: it spins about $\mathbf L$ pointing up, turns over, spins pointing down, and turns back.

## Run it

From the repo root:

```
fpm run --profile release intermediate_axis
julia --project problems/02-intermediate-axis/julia/intermediate_axis.jl
```
