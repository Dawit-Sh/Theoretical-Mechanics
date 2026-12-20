# The three-body figure-eight

Three equal masses, attracting each other by Newton's law, can chase one another round a single figure-eight curve forever, each a third of a period behind the next. Moore found the orbit numerically in 1993 (*Physical Review Letters* 70, 3675), and Chenciner and Montgomery proved that it exists in 2000 (*Annals of Mathematics* 152, 881) by minimising the action over all loops with the symmetries of the eight. The initial data used here are the ones published by Chenciner and Montgomery, from Simó's computation. The problem: integrate it in both languages, show that it closes after one period, and that it keeps what it must keep.

## The equations

With $G = m = 1$ and positions $\mathbf r_1, \mathbf r_2, \mathbf r_3$ in the plane, the Hamiltonian is

$$H = \sum_{i=1}^{3} \frac{|\mathbf p_i|^2}{2} - \sum_{i<j} \frac{1}{|\mathbf r_i - \mathbf r_j|},$$

so the equations of motion are

$$\ddot{\mathbf r}_i = \sum_{j \ne i} \frac{\mathbf r_j - \mathbf r_i}{|\mathbf r_j - \mathbf r_i|^3}.$$

$H$ has no explicit time, so the **energy** $E = H$ is conserved. It is unchanged by translations, so the **total momentum** $\mathbf P = \sum \mathbf p_i$ is conserved, and by rotations, so the **total angular momentum** $L = \sum (x_i p_{y,i} - y_i p_{x,i})$ is too. For the figure-eight both $\mathbf P$ and $L$ are zero.

The start, with body 3 at the centre of the eight:

$$\mathbf r_1 = -\mathbf r_2 = (0.97000436,\ -0.24308753),\quad \mathbf r_3 = 0,\qquad \mathbf v_3 = -2\mathbf v_1 = -2\mathbf v_2 = (-0.93240737,\ -0.86473146).$$

Then $\mathbf P = \mathbf v_1 + \mathbf v_2 + \mathbf v_3 = 0$ and $L = \mathbf r_1 \times \mathbf v_1 + (-\mathbf r_1) \times \mathbf v_1 = 0$ exactly, and

$$E = -1.28714199177,\qquad T = 6.32591398.$$

The orbit is a **choreography**: one curve $\mathbf q(t)$ with $\mathbf r_1(t) = \mathbf q(t)$, $\mathbf r_2(t) = \mathbf q(t - T/3)$, $\mathbf r_3(t) = \mathbf q(t + T/3)$. That is checked too.

## What the numbers can and cannot do

The data have 8 decimal places, so they sit about $10^{-8}$ from the true periodic orbit, and $T$ is given to 9 figures. No integrator, however accurate, can then close the orbit better than about $10^{-8}$ to $10^{-7}$ in phase space. The checks are set just above that floor, not at the integrators' own accuracy. To see how close the data really come, the programs also search for the time of closest return near $T$ by golden-section search, each trial a fresh adaptive run: it is $6.3259140120$, where the distance from the start is only $1.6 \times 10^{-9}$, $3.2 \times 10^{-8}$ after the quoted $T$.

## Numerical method

* **Yoshida 4**, the shared symplectic method, with $h = T/2100$ for ten periods in both languages. 2100 is a multiple of 3, so a third of a period is a whole number of steps, which the choreography check needs. A symplectic method does not let energy drift: its error oscillates at the size $h^4 \approx 10^{-10}$ and the check confirms that the peak in periods 6 to 10 equals the peak in periods 1 to 5.
* **Adaptive**: the Fortran `dopri5` and DifferentialEquations.jl's `Vern9`, both at tolerance $10^{-13}$, for one period and for the closest-return search.

## Checks

<!-- checks:begin figure_eight -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| Yoshida 4: back at the start after one period | at most 1.0e-06 | 7.8476e-08 | 7.8476e-08 |  | pass |
| back at the start after one period (Fortran Dormand-Prince, Julia Vern9) | at most 1.0e-06 | 7.5462e-08 | 7.5447e-08 |  | pass |
| Yoshida 4: back at the start after ten periods | at most 1.0e-05 | 7.7434e-07 | 7.7434e-07 |  | pass |
| Yoshida 4: largest relative energy change, ten periods | at most 1.0e-09 | 1.6028e-10 | 1.6028e-10 |  | pass |
| Yoshida 4: energy error, last five periods / first five | at most 1.5e+00 | 1.000124865 | 1.000124865 |  | pass |
| total momentum stays zero | at most 1.0e-13 | 2.1205e-14 | 2.1205e-14 |  | pass |
| total angular momentum stays zero | at most 1.0e-13 | 1.7153e-14 | 1.7167e-14 |  | pass |
| time of closest return | 6.32591398 | 6.325914012 | 6.325914012 | absolute 1.0e-07 | pass |
| energy at the start | -1.28714199177 (from the data) | -1.287141992 | -1.287141992 | absolute 1.0e-15 | pass |
| choreography: body 2 trails body 1, and body 1 trails body 3, by T/3 | at most 1.0e-06 | 1.6724e-08 | 1.6724e-08 |  | pass |
| Yoshida 4 positions at all 211 saved times | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-12 | pass |
<!-- checks:end -->

The return checks allow $10^{-6}$ after one period and $10^{-5}$ after ten: the measured $8 \times 10^{-8}$ is the data's own rounding, and it grows about linearly with the number of periods because the data's period differs slightly from the quoted $T$ (the orbit is stable, so nothing grows faster). Momentum and angular momentum stay at rounding level ($10^{-14}$) because both integrators preserve them exactly for a sum of pair forces. The two languages' Yoshida runs agree to the last bit.

## Plots

![Figure-eight](../../plots/p05-figure-eight.png)

Left: the three paths over one period (Julia lines, Fortran dots) lie on one curve; the large dots mark where each body starts. Top right: the Yoshida energy error, bounded and repeating every third of a period. Bottom right: the distance from the start dips to about $10^{-7}$ at every multiple of $T$.

![Animation](../../animations/p05-figure-eight.gif)

## Run it

From the repo root:

```
fpm run --profile release figure_eight
julia --project problems/05-figure-eight/julia/figure_eight.jl
```
