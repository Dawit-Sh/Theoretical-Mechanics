# Double pendulum

Two point masses $m_1 = m_2 = 1$ on light rods $l_1 = l_2 = 1$, the second hanging from the first, released from rest. The simplest mechanical system that can be chaotic, and whether it is depends on the energy. Two starts are run:

- **run A**, the original start, $\theta_1 = 1.2$, $\theta_2 = 1.0$ rad;
- **run B**, a high-energy start, $\theta_1 = \theta_2 = 2.1$ rad (both bobs well above the horizontal).

## Equations

With angles from the downward vertical, the Lagrangian is

$$L = \tfrac12(m_1+m_2)l_1^2\dot\theta_1^2 + \tfrac12 m_2 l_2^2\dot\theta_2^2 + m_2 l_1 l_2\dot\theta_1\dot\theta_2\cos(\theta_1-\theta_2) + (m_1+m_2)g l_1\cos\theta_1 + m_2 g l_2\cos\theta_2 .$$

The two Euler-Lagrange equations are linear in $\ddot\theta_1$ and $\ddot\theta_2$; solving them gives, with $\Delta = \theta_1 - \theta_2$ and $D = 2m_1 + m_2 - m_2\cos 2\Delta$,

$$\ddot\theta_1 = \frac{-g(2m_1+m_2)\sin\theta_1 - m_2 g\sin(\theta_1 - 2\theta_2) - 2\sin\Delta\, m_2(\dot\theta_2^2 l_2 + \dot\theta_1^2 l_1\cos\Delta)}{l_1 D}$$

$$\ddot\theta_2 = \frac{2\sin\Delta\left(\dot\theta_1^2 l_1(m_1+m_2) + g(m_1+m_2)\cos\theta_1 + \dot\theta_2^2 l_2 m_2\cos\Delta\right)}{l_2 D}$$

There is no closed-form solution. The energy $E = T + V$ is conserved, and that is the main check.

## Method and checks

RK4 with $h = 10^{-4}$ s for 20 s, against an adaptive solver (Dormand-Prince in Fortran, `Vern9` in Julia) at tolerance $10^{-12}$. Energy is checked on both runs.

Chaos is tested directly. Each run has a twin started $10^{-9}$ rad away in $\theta_1$, and the gap between them is followed for 20 s. In run A it grows only about 20-fold, the slow, roughly linear spreading of nearby regular orbits. In run B it grows about $10^{10}$-fold, exponentially, until the twins are doing completely different things.

The same thing happens between the Fortran and Julia runs. They use the same RK4 with the same step, so they start out equal to the last bit, but the two languages' `sin` and `cos` can differ in the last bit. In run A that difference stays near $10^{-14}$ for the whole run. In run B it is amplified like any other small difference, so the Fortran = Julia check for run B stops at $t = 5$ s.

| | |
|---|---|
| Fortran | [`fortran/double_pendulum.f90`](fortran/double_pendulum.f90) |
| Julia | [`julia/double_pendulum.jl`](julia/double_pendulum.jl) |

<!-- checks:begin double_pendulum -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| run A, RK4, largest relative energy change over 20 s | at most 1.0e-09 | 3.4354e-14 | 3.3495e-14 |  | pass |
| run A, adaptive solver, energy (Fortran: Dormand-Prince, Julia: Vern9) | at most 1.0e-09 | 1.1515e-11 | 1.9324e-14 |  | pass |
| run A, RK4 against the adaptive solver over 20 s | at most 1.0e-08 | 1.2902e-10 | 7.1632e-13 |  | pass |
| run B, RK4, largest relative energy change over 20 s | at most 1.0e-08 | 6.1334e-13 | 5.8655e-13 |  | pass |
| run A, twins 1e-9 apart: growth of the gap by 20 s | at most 1.0e+03 | 22.35809715 | 22.35810415 |  | pass |
| run B, twins 1e-9 apart: growth of the gap by 20 s | at least 1.0000e+06 | 8.3250e+09 | 8.3250e+09 |  | pass |
| run A, RK4 angles and rates at every saved time over 20 s | Fortran = Julia |  | largest difference 3.2e-14 | absolute 1.0e-11 | pass |
| run B, RK4 angles at every saved time up to 5 s | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-09 | pass |
<!-- checks:end -->

![Double pendulum](../../plots/b05-double-pendulum.png)

Right panel: the twins of run A (green) stay together, the twins of run B (purple) separate exponentially, and the Fortran and Julia versions of run B (dashed) do the same once rounding has put a difference between them, at about 6 s.

The animation is run B with a twin started $10^{-4}$ rad away: for the first few swings the two are one picture, then they part.

![Double pendulum animation](../../animations/b05-double-pendulum.gif)
