# The Fermi-Pasta-Ulam-Tsingou chain

Thirty-two equal masses sit in a line between two fixed walls, joined by springs that are almost, but not quite, linear. Put all the energy into the slowest vibration and let go. The cubic part of the springs couples the vibrations, so the expectation in 1953 was that the energy would spread out over all 32 of them and stay spread (equipartition). It does not: it visits a handful of the lowest modes and then comes back, almost all of it, to the mode it started in. This was one of the first computer experiments in physics, run on the MANIAC in Los Alamos and written up by Fermi, Pasta and Ulam in the 1955 report *Studies of Nonlinear Problems* (the programming was by Mary Tsingou, hence the name used today). Zabusky and Kruskal (1965) explained the return with solitons of the Korteweg-de Vries equation, the continuum limit of this chain.

## The chain

Masses and spring constants are 1. Mass $j$ ($j = 1, \dots, N$, $N = 32$) is displaced by $q_j$, the walls are $q_0 = q_{N+1} = 0$, and spring $j$ (between masses $j$ and $j+1$, $j = 0, \dots, N$) is stretched by $d_j = q_{j+1} - q_j$. This is the "alpha" model, with a quadratic correction to the spring force:

$$H = \sum_{j=1}^{N} \frac{p_j^2}{2} + \sum_{j=0}^{N} \left( \frac{d_j^2}{2} + \frac{\alpha}{3} d_j^3 \right),\qquad \alpha = 0.25 .$$

Hamilton's equations give $\dot q_j = p_j$ and

$$\ddot q_j = \left(d_j + \alpha d_j^2\right) - \left(d_{j-1} + \alpha d_{j-1}^2\right) = (q_{j+1} - 2q_j + q_{j-1}) + \alpha\left[(q_{j+1} - q_j)^2 - (q_j - q_{j-1})^2\right].$$

$H$ is the only conserved quantity. With $\alpha = 0$ the chain is linear and has $N$ more.

## Normal modes of the linear chain

Try $q_j = \sin(j a)$ in the linear part. Since $\sin((j+1)a) + \sin((j-1)a) - 2\sin(ja) = -4\sin^2(a/2)\,\sin(ja)$, this is a mode with $\omega^2 = 4\sin^2(a/2)$, and the walls pick $a = k\pi/(N+1)$. So the mode coordinates and frequencies are

$$Q_k = \sqrt{\frac{2}{N+1}} \sum_{j=1}^{N} q_j \sin\frac{jk\pi}{N+1},\qquad P_k = \dot Q_k,\qquad \omega_k = 2\sin\frac{k\pi}{2(N+1)} ,$$

for $k = 1, \dots, N$. The transform matrix is orthogonal and symmetric (it is its own inverse), so the quadratic part of $H$ splits into independent oscillators,

$$H = \sum_{k=1}^{N} E_k + \frac{\alpha}{3}\sum_{j=0}^{N} d_j^3,\qquad E_k = \frac{P_k^2 + \omega_k^2 Q_k^2}{2} .$$

For $\alpha = 0$ each $E_k$ is conserved. For $\alpha \ne 0$ the cubic term trades energy between them, and the $E_k$ are what the experiment watches.

The start is the classic one: $q_j = \sin(j\pi/33)$, $p_j = 0$, which is pure mode 1 with $Q_1 = \sqrt{(N+1)/2}$. The cubes $d_j^3$ cancel in pairs about the middle of this symmetric shape, so the total energy is exactly $E_1 = \tfrac12\omega_1^2 Q_1^2 = 0.0747$. The slowest period is $T_1 = 2\pi/\omega_1 = 66.03$.

## What happens

Energy leaves mode 1 for modes 2, 3, 4 and 5 in turn. Mode 1's share of the harmonic energy $\sum_k E_k$ drops to **0.086**, but up to the first return modes 6 to 32 together never hold more than **6.3%**: the energy does not spread. Then it flows back. The first time mode 1 is back above 70% after having fallen below 30%, its share peaks at **0.981** at $t = 10127$, that is **153.4 periods** of mode 1. The run goes on to $t = 40000$, and the later returns are less complete: about 0.94 near $t = 20300$ and 0.89 near $t = 30500$. Over much longer times they get better again, the "superrecurrence" found by Tuck and Menzel (1972).

How the return is found: the share of mode 1 is sampled every time unit. Fast wiggles of the share near 0.5 would fool a single threshold, so the detector uses two (hysteresis): first wait for the share to fall below 0.3, then for it to rise above 0.7, and take the largest share before it drops below 0.3 again. That largest value and its time are the return.

## Linear chain check

With $\alpha = 0$ the programs start the chain in a sum of six modes ($k = 1, 2, 3, 8, 16, 32$), integrate to $t = 3000$ with Yoshida 4 and $h = 0.01$, project onto each mode and time the downward zero crossings of $Q_k(t)$ (the crossing inside a step is found from the cubic Hermite interpolant through $Q_k$ and $P_k$ at both ends). The frequency is $2\pi(n-1)/(t_n - t_1)$ over the $n$ crossings. This tests the mode formula, the transform and the integrator in one go.

## Numerical method

* Main run: Yoshida's 4th order symplectic composition (three Störmer-Verlet steps with weights $1/(2 - 2^{1/3})$, $-2^{1/3}/(2 - 2^{1/3})$, $1/(2 - 2^{1/3})$), shared in both languages, step $h = 0.05$, to $t = 40000$ (800 000 steps). The fastest mode has $\omega_{32} h \approx 0.1$, well inside the stable range. The energy error of a symplectic method does not drift; here it stays below $1.6 \times 10^{-8}$ for the whole run.
* Second opinion in Julia: DifferentialEquations.jl `Vern9` (adaptive 9th order Runge-Kutta, tolerance $10^{-13}$) to $t = 12000$, past the first return.
* Fortran and Julia run the same Yoshida steps in the same order, so their mode energies agree to rounding.

## Checks

<!-- checks:begin fput -->
| Check | Expected | Fortran | Julia | Tolerance | Result |
|---|---|---|---|---|---|
| total energy, largest relative change (Yoshida 4, h = 0.05) | at most 1.0e-06 | 1.6057e-08 | 1.6057e-08 |  | pass |
| total energy, largest relative change (DifferentialEquations Vern9, tolerance 1e-13) | at most 1.0e-06 (Fortran column: Yoshida 4) | 1.6057e-08 | 1.2713e-12 |  | pass |
| energy leaves mode 1: smallest share before the return | at most 2.0e-01 | 0.08565322297 | 0.08565322297 |  | pass |
| only a few modes take part: largest share of modes 6 to 32 together | at most 1.0e-01 | 0.06263843568 | 0.06263843568 |  | pass |
| energy comes back: mode 1's share at the first return | at least 0.9 | 0.9810312119 | 0.9810312119 |  | pass |
| time of the first return, Fortran and Julia Yoshida 4 | Fortran = Julia |  | largest difference 0.0e+00 | absolute 1.0e-09 | pass |
| time of the first return, Vern9 against Yoshida 4 (sampled every 1 time unit) | same peak within 2 time units and 1e-3 in share | Yoshida 4 (Julia): t = 10127.0, share 0.98103 | Vern9: t = 10127.0, share 0.98103 |  | pass |
| mode energies E1 to E8 at every saved time, divided by the total energy | Fortran = Julia |  | largest difference 5.5e-13 | absolute 1.0e-09 | pass |
| linear chain, frequency of mode 1 | 2 sin(1 pi / 66) = 0.0951638316 | 0.09516383165 | 0.09516383165 | relative 1.0e-06 | pass |
| linear chain, frequency of mode 2 | 2 sin(2 pi / 66) = 0.1901120866 | 0.1901120866 | 0.1901120866 | relative 1.0e-06 | pass |
| linear chain, frequency of mode 3 | 2 sin(3 pi / 66) = 0.2846296765 | 0.2846296765 | 0.2846296765 | relative 1.0e-06 | pass |
| linear chain, frequency of mode 8 | 2 sin(8 pi / 66) = 0.7433249113 | 0.7433249112 | 0.7433249112 | relative 1.0e-06 | pass |
| linear chain, frequency of mode 16 | 2 sin(16 pi / 66) = 1.380158023 | 1.38015802 | 1.38015802 | relative 1.0e-06 | pass |
| linear chain, frequency of mode 32 | 2 sin(32 pi / 66) = 1.9977346784 | 1.997734657 | 1.997734657 | relative 1.0e-06 | pass |
<!-- checks:end -->

Why these limits:

* Energy to $10^{-6}$: Yoshida 4's energy error is of order $(\omega h)^4$ times the energy and does not grow; it is $1.6 \times 10^{-8}$ here, so $10^{-6}$ only catches a real drift or a wrong force.
* The three statements about the energy (mode 1 falls below 0.2, modes 6 to 32 stay under 0.1 together, mode 1 comes back above 0.9) are the result of the experiment written as inequalities. The measured values (0.086, 0.063, 0.981) are far from each limit.
* The return time and the share at the return from Vern9 must match the Yoshida run within one sampling interval and $10^{-3}$: two very different integrators seeing the same peak shows it is the chain's, not the method's. They agree to the digits shown.
* Mode energies, Fortran against Julia: the same arithmetic in both, so the only differences are rounding in the order of sums, $5.5 \times 10^{-13}$ of the total.
* Frequencies to $10^{-6}$: Yoshida 4 shifts a frequency by about $(\omega h)^4$ times a small constant, which is $10^{-8}$ for mode 32 at $h = 0.01$ and much less for the slow modes. The measured errors run from $5 \times 10^{-14}$ (mode 1) to $1.05 \times 10^{-8}$ (mode 32), matching that.

## Plots

![Mode energies](../../plots/p08-fput-mode-energies.png)

The classic figure: the share of the harmonic energy in modes 1 to 5 against time in periods of mode 1 (Julia lines, Fortran dots). Mode 1 empties into modes 2 to 5 and fills up again at about 153 periods (dashed line), and then again, a little less fully each time.

![Linear frequencies](../../plots/p08-fput-linear-frequencies.png)

The measured frequencies of the linear chain on the curve $2\sin(k\pi/66)$, from both programs.

![The chain](../../animations/p08-fput-chain.gif)

The chain itself (left) and the share of energy in modes 1 to 8 (right) up to the first return. The shape gets lopsided and wrinkled as modes 2 to 5 pick up energy, then smooths back into a single sine.

## Run it

From the repo root:

```
fpm run --profile release fput
julia --project problems/08-fput/julia/fput.jl
```
