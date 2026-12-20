# Theoretical Mechanics

[![CI](https://github.com/Dawit-Sh/Theoretical-Mechanics/actions/workflows/ci.yml/badge.svg)](https://github.com/Dawit-Sh/Theoretical-Mechanics/actions/workflows/ci.yml)

University-level problems in classical mechanics, each solved twice: once in modern Fortran and once in Julia. Every solution is checked three ways: against the exact answer where one exists, against what the physics says must stay constant, and against the other language.

The level is that of Goldstein's *Classical Mechanics*, Landau and Lifshitz's *Mechanics*, and José and Saletan's *Classical Dynamics*. Each hard problem has a worked solution in its README: the problem in plain words, the derivation from the Lagrangian or Hamiltonian, the result the numbers are checked against, a table of the checks with both languages' numbers, and plots.

This repo grew out of [Theoretical-Mechanics-Julia](https://github.com/Dawit-Sh/Theoretical-Mechanics-Julia), eight Julia scripts for standard problems. Those eight are now the warm-ups in [`basics/`](basics/), solved in both languages, and the main work is the ten problems in [`problems/`](problems/).

## The problems

| # | Problem | What is checked | Fortran | Julia |
|---|---|---|---|---|
| 1 | [Heavy symmetric top](problems/01-heavy-top/) | $\theta$ stays between the roots of the cubic; exact nutation period and mean precession by quadrature; fast-top precession $Mgl/(I_3\omega_3)$ | [f90](problems/01-heavy-top/fortran/heavy_top.f90) | [jl](problems/01-heavy-top/julia/heavy_top.jl) |
| 2 | [Intermediate axis flip](problems/02-intermediate-axis/) | the motion against the exact Jacobi elliptic solution; flip period $4K(m)$ | [f90](problems/02-intermediate-axis/fortran/intermediate_axis.f90) | [jl](problems/02-intermediate-axis/julia/intermediate_axis.jl) |
| 3 | [Kapitza's pendulum and the Mathieu chart](problems/03-kapitza-mathieu/) | the upright pendulum is stable for $a^2\omega^2 > 2gl$; Floquet tongues at $2\omega_0/n$ | [f90](problems/03-kapitza-mathieu/fortran/kapitza_mathieu.f90) | [jl](problems/03-kapitza-mathieu/julia/kapitza_mathieu.jl) |
| 4 | [Restricted three-body problem](problems/04-restricted-three-body/) | Lagrange points; Jacobi constant; Routh's stability limit $\mu \approx 0.0385$ | [f90](problems/04-restricted-three-body/fortran/restricted_three_body.f90) | [jl](problems/04-restricted-three-body/julia/restricted_three_body.jl) |
| 5 | [Three-body figure-eight](problems/05-figure-eight/) | back at the start after one period $T \approx 6.3259$ | [f90](problems/05-figure-eight/fortran/figure_eight.f90) | [jl](problems/05-figure-eight/julia/figure_eight.jl) |
| 6 | [Hénon-Heiles chaos](problems/06-henon-heiles/) | Poincaré sections; Lyapunov exponents near zero on a torus, positive in the chaotic sea | [f90](problems/06-henon-heiles/fortran/henon_heiles.f90) | [jl](problems/06-henon-heiles/julia/henon_heiles.jl) |
| 7 | [Perihelion precession of Mercury](problems/07-perihelion-precession/) | 42.98 arcseconds per century from where each perihelion falls; the exact advance from an elliptic integral | [f90](problems/07-perihelion-precession/fortran/perihelion_precession.f90) | [jl](problems/07-perihelion-precession/julia/perihelion_precession.jl) |
| 8 | [Fermi-Pasta-Ulam-Tsingou](problems/08-fput/) | energy returns to mode 1 (recurrence); normal-mode frequencies of the linear chain | [f90](problems/08-fput/fortran/fput.f90) | [jl](problems/08-fput/julia/fput.jl) |
| 9 | [Brachistochrone and tautochrone](problems/09-brachistochrone/) | the fastest path found with no cycloid assumed lands on the cycloid; the cycloid's period is the same at every amplitude | [f90](problems/09-brachistochrone/fortran/brachistochrone.f90) | [jl](problems/09-brachistochrone/julia/brachistochrone.jl) |
| 10 | [Symplectic against Runge-Kutta](problems/10-symplectic-vs-rk/) | over $10^5$ Kepler orbits the RK energy error drifts, the symplectic one stays bounded | [f90](problems/10-symplectic-vs-rk/fortran/symplectic_vs_rk.f90) | [jl](problems/10-symplectic-vs-rk/julia/symplectic_vs_rk.jl) |

### Warm-ups

| # | Problem | What is checked | Fortran | Julia |
|---|---|---|---|---|
| 1 | [Free fall](basics/01-free-fall/) | exact parabola | [f90](basics/01-free-fall/fortran/free_fall.f90) | [jl](basics/01-free-fall/julia/free_fall.jl) |
| 2 | [Harmonic oscillator](basics/02-harmonic-oscillator/) | exact cosine, energy | [f90](basics/02-harmonic-oscillator/fortran/harmonic_oscillator.f90) | [jl](basics/02-harmonic-oscillator/julia/harmonic_oscillator.jl) |
| 3 | [Damped oscillator](basics/03-damped-oscillator/) | exact solution, energy plus friction work | [f90](basics/03-damped-oscillator/fortran/damped_oscillator.f90) | [jl](basics/03-damped-oscillator/julia/damped_oscillator.jl) |
| 4 | [Simple pendulum](basics/04-simple-pendulum/) | exact period $4K(m)/\omega_0$ | [f90](basics/04-simple-pendulum/fortran/simple_pendulum.f90) | [jl](basics/04-simple-pendulum/julia/simple_pendulum.jl) |
| 5 | [Double pendulum](basics/05-double-pendulum/) | energy; agreement before chaos takes over | [f90](basics/05-double-pendulum/fortran/double_pendulum.f90) | [jl](basics/05-double-pendulum/julia/double_pendulum.jl) |
| 6 | [Central-force orbit](basics/06-central-force-orbit/) | energy, angular momentum, Runge-Lenz vector, Kepler's third law | [f90](basics/06-central-force-orbit/fortran/central_force_orbit.f90) | [jl](basics/06-central-force-orbit/julia/central_force_orbit.jl) |
| 7 | [Projectile motion](basics/07-projectile-motion/) | exact flight time, range and height | [f90](basics/07-projectile-motion/fortran/projectile_motion.f90) | [jl](basics/07-projectile-motion/julia/projectile_motion.jl) |
| 8 | [Rigid body rotation](basics/08-rigid-body-rotation/) | kinetic energy and the size of $\mathbf L$ | [f90](basics/08-rigid-body-rotation/fortran/rigid_body_rotation.f90) | [jl](basics/08-rigid-body-rotation/julia/rigid_body_rotation.jl) |

## A few of the animations

<table>
<tr>
<td><img src="animations/p01-heavy-top.gif" width="260" alt="Heavy top: the tip of the axis traces loops between two circles"></td>
<td><img src="animations/p02-intermediate-axis.gif" width="260" alt="A body spun about its middle axis flips over again and again"></td>
<td><img src="animations/p04-restricted-three-body.gif" width="260" alt="Tadpole and horseshoe orbits in the rotating frame of two masses"></td>
</tr>
<tr>
<td align="center">Heavy top</td>
<td align="center">Intermediate axis flip</td>
<td align="center">Restricted three-body</td>
</tr>
<tr>
<td><img src="animations/p05-figure-eight.gif" width="260" alt="Three equal masses chase each other around a figure eight"></td>
<td><img src="animations/p08-fput-chain.gif" width="260" alt="The FPUT chain of 32 masses moving"></td>
<td><img src="animations/b05-double-pendulum.gif" width="260" alt="Two double pendulums that start almost together and then part"></td>
</tr>
<tr>
<td align="center">Figure-eight</td>
<td align="center">FPUT chain</td>
<td align="center">Double pendulum</td>
</tr>
</table>

All the figures are in [`plots/`](plots/) and all the GIFs in [`animations/`](animations/).

## How the two languages are compared

Fortran has no library like DifferentialEquations.jl, so the integrators are written by hand in [`src/mech_integrators.f90`](src/mech_integrators.f90):

- classic fixed-step Runge-Kutta (RK4);
- adaptive Dormand-Prince 5(4);
- Störmer-Verlet (leapfrog) and Yoshida's 4th order method, both symplectic, for long runs where energy has to hold.

[`julia/common.jl`](julia/common.jl) has the same RK4, leapfrog and Yoshida steps with the arithmetic in the same order. Run with the same step and the same starting point, the Fortran and Julia trajectories agree to rounding error, which is what the "Fortran = Julia" rows in each check table test. The Julia side also solves every problem with [DifferentialEquations.jl](https://github.com/SciML/DifferentialEquations.jl) as an independent second solution.

Each Fortran program checks its own numbers and writes them as CSV to `output/fortran/`. The Julia script then solves the problem again, checks its numbers, compares them with the Fortran ones, writes the check table and draws the figures from both. The tables in the READMEs are filled in by [`julia/tables.jl`](julia/tables.jl) from the latest run, so the numbers there are the ones the code produced.

## Layout

```
src/                      shared Fortran modules (integrators, special functions, CSV, checks)
julia/common.jl           shared Julia code (the same integrators, CSV, checks)
basics/NN-name/           warm-ups: README.md, fortran/, julia/
problems/NN-name/         hard problems: README.md (worked solution), fortran/, julia/
plots/  animations/       figures and GIFs made by the Julia scripts
run.jl                    builds and runs everything, then refreshes the check tables
fpm.toml  Project.toml    the Fortran and Julia projects
```

## Running it

You need gfortran, [fpm](https://github.com/fortran-lang/fpm) (the Fortran package manager) and Julia 1.12 or newer through [juliaup](https://github.com/JuliaLang/juliaup).

**Windows.** Install [MSYS2](https://github.com/msys2/msys2-installer), then in its UCRT64 shell:

```sh
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-fpm
```

and add `C:\msys64\ucrt64\bin` to your `PATH`. For Julia: `winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore`.

**macOS.** With [Homebrew](https://brew.sh/):

```sh
brew install gcc juliaup
brew tap fortran-lang/fortran && brew install fpm
```

**Linux.** gfortran from your package manager (for example `sudo apt install gfortran`), fpm from conda-forge (`conda create -n fpm fpm`) or a release binary, and Julia with `curl -fsSL https://install.julialang.org | sh`.

Then, from the repo root:

```sh
julia --project -e 'using Pkg; Pkg.instantiate()'   # once: DifferentialEquations.jl, Plots.jl
julia --project run.jl                              # everything: Fortran, Julia, checks, tables
julia --project run.jl heavy-top                    # just the folders matching a word
```

or one problem by hand:

```sh
fpm run --profile release heavy_top
julia --project problems/01-heavy-top/julia/heavy_top.jl
```

Set `MECH_NO_ANIMATIONS=1` to skip the GIFs (they take the longest), or `MECH_NO_PLOTS=1` to skip all figures.

[CI](.github/workflows/ci.yml) builds and runs every Fortran program on Linux, Windows and macOS, and the full Fortran plus Julia run with every check on Linux.

## License

MIT, see [LICENSE](LICENSE).
