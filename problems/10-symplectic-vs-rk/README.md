# Symplectic against Runge-Kutta: 100 000 Kepler orbits

A planet on an eccentric orbit is followed for a hundred thousand revolutions with four integrators. Two are general-purpose Runge-Kutta methods, the classic fixed-step RK4 and the adaptive Dormand-Prince 5(4) pair that most libraries use by default. Two are symplectic: Störmer-Verlet (leapfrog) and Yoshida's 4th order composition of it. Per step the Runge-Kutta methods are the more accurate, yet over long times their energy error grows without limit, while the symplectic ones keep it bounded for as long as you care to run. The reason, a modified Hamiltonian that the symplectic map conserves exactly, is the subject of Hairer, Lubich and Wanner, *Geometric Numerical Integration* (2nd ed., 2006); the composition is from Yoshida, *Construction of higher order symplectic integrators*, Physics Letters A 150 (1990).

## The orbit

Units with $GM = 1$ and semi-major axis $a = 1$, so the period is $2\pi$. The planet starts at pericentre with eccentricity $e = 0.5$:

$$\mathbf r_0 = (1 - e,\ 0) = (0.5,\ 0),\qquad \mathbf v_0 = \left(0,\ \sqrt{\frac{1+e}{1-e}}\right) = (0,\ \sqrt3).$$

The equations are $\dot{\mathbf r} = \mathbf v$, $\dot{\mathbf v} = -\mathbf r/r^3$, from $H = \tfrac12 v^2 - 1/r$. The exact motion keeps

$$E = \tfrac12 v^2 - \frac1r = -\frac{1}{2a} = -\frac12,\qquad L = x v_y - y v_x = \sqrt{a(1-e^2)} = 0.8660 .$$

With $e = 0.5$ the speed at pericentre is three times the speed at apocentre, so a fixed step is coarse exactly where the orbit bends most, which makes errors easy to see.

## The four integrators

| Method | Order | Step | Force evaluations per orbit | Symplectic |
|---|---|---|---|---|
| RK4 | 4 | fixed, $2\pi/200$ | 800 | no |
| Dormand-Prince 5(4) | 5 | adaptive, tolerance $10^{-9}$ (107 steps per orbit) | 642 | no |
| Störmer-Verlet (leapfrog) | 2 | fixed, $2\pi/200$ | 200 | yes |
| Yoshida 4 | 4 | fixed, $2\pi/200$ | 600 | yes |

Leapfrog here is drift-kick-drift: $\mathbf r \mathrel{+}= \tfrac h2\mathbf v$, $\mathbf v \mathrel{+}= h\,\mathbf a(\mathbf r)$, $\mathbf r \mathrel{+}= \tfrac h2\mathbf v$. Yoshida 4 is three leapfrog steps with lengths $w_1 h$, $w_0 h$, $w_1 h$, where $w_1 = 1/(2 - 2^{1/3}) = 1.3512$ and $w_0 = -2^{1/3}/(2 - 2^{1/3}) = -1.7024$ (the middle step goes backwards). The coefficients cancel the $h^3$ error term of the symmetric composition, which makes it 4th order.

## Why the two kinds behave differently

**Runge-Kutta.** Each step makes a local error of order $h^{p+1}$, and nothing stops the energy part of those errors from adding up. For RK4 on this orbit they all have the same sign (the energy falls by $4.6 \times 10^{-7}$ every orbit), so after $n$ orbits the energy error is about $n$ times the error of one orbit: a straight line of slope 1 on a log-log plot. An adaptive method makes each step's error smaller but has the same flaw; with Dormand-Prince the energy rises, by $8.4 \times 10^{-10}$ per orbit.

**Symplectic.** Each stage of leapfrog (a drift or a kick) is the exact flow of one part of $H = T + V$, so the whole step is a symplectic map, and so is any composition of such steps. Backward error analysis shows that a symplectic method of order $p$ is, order by order in $h$, the exact flow of a nearby *modified* Hamiltonian $\tilde H = H + h^p H_p + h^{p+1} H_{p+1} + \dots$ The series does not converge, but cut off at the right order it is conserved up to an error exponentially small in $1/h$, so $H$ itself stays within $O(h^p)$ of its starting value for times exponentially long in $1/h$ (Hairer, Lubich and Wanner, chapter IX). The error in $H$ oscillates once per orbit but does not grow. Here it is zero at the start (pericentre) and largest at apocentre, where the correction $h^p H_p$ differs most from its starting value. Leapfrog has $p = 2$, Yoshida $p = 4$.

**Angular momentum.** For any central force, the kick changes $\mathbf v$ along $\mathbf r$ and the drift changes $\mathbf r$ along $\mathbf v$; neither changes $\mathbf r \times \mathbf v$. So leapfrog and Yoshida keep $L$ exactly, apart from rounding, which after $2 \times 10^7$ steps adds up like a random walk to about $\sqrt{2\times10^7}\times10^{-16} \approx 5 \times 10^{-13}$.

A symplectic method does not keep the planet on schedule: its orbit has a slightly wrong period, so the position along the orbit still drifts linearly with time. What it keeps is the shape and size of the orbit (energy and angular momentum), which is what matters for long-term behaviour.

## What the programs measure

Both programs run each method for $10^5$ orbits ($2 \times 10^7$ fixed steps). The relative energy error $|E - E_0|/|E_0|$ is evaluated after every step for the fixed-step methods, and at the end of every orbit for Dormand-Prince (which is called orbit by orbit, keeping its step size from one call to the next). The plotted quantity is the largest error in a window of orbits; windows end at ten log-spaced orbit counts per decade (1, 2, 3, 4, 5, 6, 8, 10, 13, ..., 100 000). For a drifting method the largest error in a window is its error at the window's end; for a bounded one it is the height of the oscillation, the same in every window.

The Julia script runs the same four methods step for step: the shared RK4, leapfrog and Yoshida 4, and a line-for-line port of the Fortran `dopri5`. As an independent check it also runs DifferentialEquations.jl's `Tsit5` (Tsitouras' 5(4) pair) at the same tolerance, stopping at the end of every orbit.

## Results

| Method | Error after 1 orbit | Error at 100 000 orbits | Growth from 100 to 100 000 orbits |
|---|---|---|---|
| RK4 | $1.6 \times 10^{-6}$ | $9.6 \times 10^{-2}$ | 1033 |
| Dormand-Prince 5(4) | $1.7 \times 10^{-9}$ | $1.7 \times 10^{-4}$ | 1024 |
| `Tsit5` (Julia) | | $1.1 \times 10^{-4}$ | 1005 |
| leapfrog | $6.3 \times 10^{-4}$ | $6.3 \times 10^{-4}$ | 1.000 |
| Yoshida 4 | $9.2 \times 10^{-6}$ | $9.2 \times 10^{-6}$ | 1.000 |

A purely linear drift gives a growth of exactly 1000 over this range, and the RK4 slope on the log-log plot is 1.003. Leapfrog, with a quarter of RK4's work per orbit, is ahead of it after about 680 orbits; Yoshida 4, with about the same work as Dormand-Prince, is ahead of it after about 5400 orbits, and the gap keeps widening.

## Checks

<!-- checks:begin symplectic_vs_rk -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| RK4: energy error grows (last window / window at 100 orbits) | at least 100 | 1033.085547 | 1033.085547 |  | pass |
| RK4: log-log slope of the energy error from 100 orbits on | 1 (a linear drift) | 1.002884788 | 1.002884788 | absolute 1.0e-01 | pass |
| Dormand-Prince: energy error grows (last window / window at 100 orbits) | at least 100 | 1023.874011 | 1023.874116 |  | pass |
| DifferentialEquations Tsit5: energy error grows (Fortran column: Dormand-Prince) | at least 100 | 1023.874011 | 1004.600875 |  | pass |
| leapfrog: largest error in the last decade / in the first decade | at most 1.5e+00 | 1.000000002 | 1.000000002 |  | pass |
| Yoshida 4: largest error in the last decade / in the first decade | at most 1.5e+00 | 1.000000062 | 1.000000062 |  | pass |
| leapfrog: angular momentum, largest relative change | at most 1.0e-10 | 4.0895e-13 | 4.0895e-13 |  | pass |
| Yoshida 4: angular momentum, largest relative change | at most 1.0e-10 | 3.9626e-13 | 3.9626e-13 |  | pass |
| RK4 energy-error curve, all 48 windows | Fortran = Julia |  | largest relative difference 0.0 | relative 1.0e-6 | pass |
| Dormand-Prince energy-error curve | Fortran = Julia |  | largest relative difference 1.5e-6 | relative 1.0e-5 | pass |
| leapfrog energy-error curve | Fortran = Julia |  | largest relative difference 0.0 | relative 1.0e-6 | pass |
| Yoshida 4 energy-error curve | Fortran = Julia |  | largest relative difference 0.0 | relative 1.0e-6 | pass |
| Dormand-Prince accepted steps per orbit | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-03 | pass |
<!-- checks:end -->

Why these limits:

* Growth at least 100 for the Runge-Kutta methods: a linear drift gives 1000 and a bounded error gives 1, so 100 separates the two with a wide margin either way.
* RK4 slope $1 \pm 0.1$ (fitted from 100 orbits on, where the drift has swamped the error of the first orbit): measured 1.003.
* Bounded for the symplectic methods: the largest error in the last decade (10 000 to 100 000 orbits) over the largest in the first (1 to 10 orbits) must be at most 1.5. A drift would make it about $10^4$; it is 1.0000.
* Angular momentum to $10^{-10}$: rounding alone gives about $5 \times 10^{-13}$ (measured $4 \times 10^{-13}$); a method that did not conserve $L$ would be off by many orders more.
* Fortran against Julia, relative to the error itself: the fixed-step methods run the same arithmetic and agree exactly. The Dormand-Prince curves agree to $1.5 \times 10^{-6}$ of the error, which at the start is only $10^{-9}$ of the energy, so the difference is a few tens of units of rounding in $E$: the two languages evaluate the step-size controller's power $\text{err}^{-1/5}$ and a sum with their own math libraries, the step sizes can come out a last bit apart, and that is enough. The tolerance is $10^{-5}$; the step counts agree exactly.

## Plot

![Energy error](../../plots/p10-symplectic-vs-rk-energy.png)

The largest relative energy error in each window against the number of orbits, on log-log axes (Julia lines, Fortran dots on top of them). RK4, Dormand-Prince and `Tsit5` climb with slope 1; leapfrog and Yoshida 4 are flat lines for the whole 100 000 orbits.

## Run it

From the repo root:

```
fpm run --profile release symplectic_vs_rk
julia --project problems/10-symplectic-vs-rk/julia/symplectic_vs_rk.jl
```
