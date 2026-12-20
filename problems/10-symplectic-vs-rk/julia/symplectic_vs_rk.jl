# Symplectic against non-symplectic integrators over 100 000 Kepler orbits
# (GM = a = 1, e = 0.5). The same four methods as the Fortran program, step for
# step: the shared RK4, leapfrog and Yoshida 4 from julia/common.jl, and a port of
# the Fortran Dormand-Prince 5(4) below. DifferentialEquations.jl adds Tsit5, its
# own adaptive 5(4) Runge-Kutta pair, as a second non-symplectic adaptive method.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const ECC = 0.5
const NORBITS = 100_000
const NPER = 200
const RTOL = 1e-9
const ATOL = 1e-9
const TWOPI = 2pi

function rhs(t, u)
    r = sqrt(u[1]^2 + u[2]^2)
    r3 = r * r * r
    return SVector(u[3], u[4], -u[1] / r3, -u[2] / r3)
end

function accel(q)
    r = sqrt(q[1]^2 + q[2]^2)
    r3 = r * r * r
    return SVector(-q[1] / r3, -q[2] / r3)
end

energy(q, v) = (v[1]^2 + v[2]^2) / 2 - 1 / sqrt(q[1]^2 + q[2]^2)
angmom(q, v) = q[1] * v[2] - q[2] * v[1]

# Dormand-Prince 5(4): a line-for-line port of dopri5 in src/mech_integrators.f90.
const C2, C3, C4, C5 = 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9
const A21 = 1.0 / 5
const A31, A32 = 3.0 / 40, 9.0 / 40
const A41, A42, A43 = 44.0 / 45, -56.0 / 15, 32.0 / 9
const A51, A52, A53, A54 = 19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729
const A61, A62, A63, A64, A65 = 9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656
const A71, A73, A74, A75, A76 = 35.0 / 384, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84
const E1, E3, E4, E5, E6, E7 = 71.0 / 57600, -71.0 / 16695, 71.0 / 1920, -17253.0 / 339200, 22.0 / 525, -1.0 / 40

mutable struct Counters
    accepted::Int
    rejected::Int
end

function dopri5(f, t, y, tend, rtol, atol, h, cnt::Counters)
    h <= 0 && (h = (tend - t) * 1e-3)
    k1 = f(t, y)
    while !(t >= tend)
        hh = h
        last = false
        if t + hh >= tend
            hh = tend - t
            last = true
        end
        k2 = f(t + C2 * hh, y + hh * (A21 * k1))
        k3 = f(t + C3 * hh, y + hh * (A31 * k1 + A32 * k2))
        k4 = f(t + C4 * hh, y + hh * (A41 * k1 + A42 * k2 + A43 * k3))
        k5 = f(t + C5 * hh, y + hh * (A51 * k1 + A52 * k2 + A53 * k3 + A54 * k4))
        k6 = f(t + hh, y + hh * (A61 * k1 + A62 * k2 + A63 * k3 + A64 * k4 + A65 * k5))
        ynew = y + hh * (A71 * k1 + A73 * k3 + A74 * k4 + A75 * k5 + A76 * k6)
        k7 = f(t + hh, ynew)
        errv = hh * (E1 * k1 + E3 * k3 + E4 * k4 + E5 * k5 + E6 * k6 + E7 * k7)
        sc = atol .+ rtol * max.(abs.(y), abs.(ynew))
        err = sqrt(sum((errv ./ sc) .^ 2) / length(y))
        if err <= 1
            cnt.accepted += 1
            t = last ? tend : t + hh
            y = ynew
            k1 = k7
            fac = 0.9 * max(err, 1e-10)^(-0.2)
            fac = min(5.0, max(0.2, fac))
            last || (h = hh * fac)
        else
            cnt.rejected += 1
            fac = 0.9 * err^(-0.2)
            h = hh * max(0.2, fac)
        end
    end
    return t, y, h
end

"""Ten log-spaced orbit counts per decade: 1, 2, 3, 4, 5, 6, 8, 10, 13, ... 100000."""
function sample_orbits()
    s = Int[]
    for j in 0:50
        k = round(Int, 10.0^(j / 10.0))
        (isempty(s) || k > s[end]) && push!(s, k)
    end
    return s
end

"""Run one method; returns (window errors at the sample counts, L drift, steps per orbit)."""
function run_method(m, samples)
    q0 = SVector(1 - ECC, 0.0)
    v0 = SVector(0.0, sqrt((1 + ECC) / (1 - ECC)))
    e0, l0 = energy(q0, v0), angmom(q0, v0)
    h = TWOPI / NPER
    q, v, u = q0, v0, SVector(q0[1], q0[2], v0[1], v0[2])
    t, hd = 0.0, h
    cnt = Counters(0, 0)
    err = zeros(length(samples))
    win, ldrift, next = 0.0, 0.0, 1
    for k in 1:NORBITS
        if m == :rk4
            for _ in 1:NPER
                u = rk4_step(rhs, 0.0, u, h)
                win = max(win, abs((energy(SVector(u[1], u[2]), SVector(u[3], u[4])) - e0) / e0))
            end
        elseif m == :dopri5
            t, u, hd = dopri5(rhs, t, u, k * TWOPI, RTOL, ATOL, hd, cnt)
            win = max(win, abs((energy(SVector(u[1], u[2]), SVector(u[3], u[4])) - e0) / e0))
        elseif m == :leapfrog
            for _ in 1:NPER
                q, v = leapfrog_step(accel, q, v, h)
                win = max(win, abs((energy(q, v) - e0) / e0))
            end
            ldrift = max(ldrift, abs((angmom(q, v) - l0) / l0))
        else
            for _ in 1:NPER
                q, v = yoshida4_step(accel, q, v, h)
                win = max(win, abs((energy(q, v) - e0) / e0))
            end
            ldrift = max(ldrift, abs((angmom(q, v) - l0) / l0))
        end
        if k == samples[next]
            err[next] = win
            win = 0.0
            next += 1
        end
    end
    return err, ldrift, cnt.accepted / NORBITS
end

"""Least-squares slope of log10(err) against log10(orbits), from 100 orbits on."""
function loglog_slope(samples, err)
    idx = findall(>=(100), samples)
    x, y = log10.(samples[idx]), log10.(err[idx])
    n = length(x)
    return (n * sum(x .* y) - sum(x) * sum(y)) / (n * sum(x .^ 2) - sum(x)^2)
end

growth(samples, err) = err[end] / err[findfirst(==(100), samples)]
bounded(samples, err) = maximum(err[findfirst(==(10000), samples)+1:end]) / maximum(err[1:findfirst(==(10), samples)])

function agree_rel(name, a, b, tol)
    d = maximum(abs.(a .- b) ./ abs.(a))
    check_true(name, d <= tol; expected="Fortran = Julia", julia="largest relative difference " * string(round(d, sigdigits=2)),
        tolerance="relative " * string(tol))
end

function main()
    samples = sample_orbits()
    methods = [:rk4, :dopri5, :leapfrog, :yoshida4]
    res = Dict{Symbol,Any}()
    for m in methods
        tm = @elapsed res[m] = run_method(m, samples)
        println(rpad(string(m), 9), " ", round(tm, digits=1), " s")
    end
    jerr = Dict(m => res[m][1] for m in methods)
    julia_csv_write("symplectic_vs_rk_energy.csv", "orbits,rk4,dopri5,leapfrog,yoshida4",
        hcat(Float64.(samples), (jerr[m] for m in methods)...))

    # DifferentialEquations.jl: Tsit5 at the same tolerances, stopping at every orbit's end.
    q0 = SVector(1 - ECC, 0.0)
    v0 = SVector(0.0, sqrt((1 + ECC) / (1 - ECC)))
    e0 = energy(q0, v0)
    ends = [k * TWOPI for k in 1:NORBITS]
    ttsit = @elapsed sol = solve(ODEProblem((u, p, t) -> rhs(t, u), SVector(q0[1], q0[2], v0[1], v0[2]),
            (0.0, NORBITS * TWOPI)), Tsit5(); reltol=RTOL, abstol=ATOL, tstops=ends, saveat=ends, maxiters=10^9)
    println("Tsit5     ", round(ttsit, digits=1), " s, ", round(sol.stats.naccept / NORBITS, digits=1), " steps per orbit")
    # saveat holds exactly the orbit ends (the start is not saved)
    @assert length(sol.u) == NORBITS && sol.t[1] == ends[1]
    eorb = [abs((energy(SVector(u[1], u[2]), SVector(u[3], u[4])) - e0) / e0) for u in sol.u]
    tsit = zeros(length(samples))
    lo = 1
    for (j, s) in enumerate(samples)
        tsit[j] = maximum(eorb[lo:s])
        lo = s + 1
    end

    F = fortran_csv("symplectic_vs_rk_energy.csv")
    fr = fortran_results("symplectic_vs_rk")
    fcol = Dict(:rk4 => 2, :dopri5 => 3, :leapfrog => 4, :yoshida4 => 5)
    checks = [
        check_above("RK4: energy error grows (last window / window at 100 orbits)", fr["rk4_growth"],
            growth(samples, jerr[:rk4]), 100.0),
        check_abs("RK4: log-log slope of the energy error from 100 orbits on", 1.0, fr["rk4_slope"],
            loglog_slope(samples, jerr[:rk4]), 0.1; expected_text="1 (a linear drift)"),
        check_above("Dormand-Prince: energy error grows (last window / window at 100 orbits)",
            fr["dopri5_growth"], growth(samples, jerr[:dopri5]), 100.0),
        check_above("DifferentialEquations Tsit5: energy error grows (Fortran column: Dormand-Prince)",
            fr["dopri5_growth"], growth(samples, tsit), 100.0),
        check_below("leapfrog: largest error in the last decade / in the first decade", fr["leapfrog_last_decade"] /
            fr["leapfrog_first_decade"], bounded(samples, jerr[:leapfrog]), 1.5),
        check_below("Yoshida 4: largest error in the last decade / in the first decade", fr["yoshida4_last_decade"] /
            fr["yoshida4_first_decade"], bounded(samples, jerr[:yoshida4]), 1.5),
        check_below("leapfrog: angular momentum, largest relative change", fr["leapfrog_l_drift"], res[:leapfrog][2], 1e-10),
        check_below("Yoshida 4: angular momentum, largest relative change", fr["yoshida4_l_drift"], res[:yoshida4][2], 1e-10),
        agree_rel("RK4 energy-error curve, all $(length(samples)) windows", F[:, 2], jerr[:rk4], 1e-6),
        # The step controller uses x^(-1/5); its last bit can differ between the C math
        # library and Julia, so the adaptive steps differ by rounding and the curves
        # agree to about one part in a million rather than exactly.
        agree_rel("Dormand-Prince energy-error curve", F[:, 3], jerr[:dopri5], 1e-5),
        agree_rel("leapfrog energy-error curve", F[:, 4], jerr[:leapfrog], 1e-6),
        agree_rel("Yoshida 4 energy-error curve", F[:, 5], jerr[:yoshida4], 1e-6),
        check_agree("Dormand-Prince accepted steps per orbit", abs(fr["dopri5_steps_per_orbit"] - res[:dopri5][3]), 1e-3),
    ]
    ok = write_checks("symplectic_vs_rk", checks)
    println("final window errors: ", [jerr[m][end] for m in methods], "  Tsit5 ", tsit[end])
    println("DP5 steps per orbit ", res[:dopri5][3])

    if MAKE_PLOTS
        cols = Dict(:rk4 => :orangered, :dopri5 => :darkorange, :leapfrog => :steelblue, :yoshida4 => :seagreen)
        labels = Dict(:rk4 => "RK4, 200 steps per orbit", :dopri5 => "Dormand-Prince 5(4), tolerance 1e-9",
            :leapfrog => "Stormer-Verlet (leapfrog), 200 steps", :yoshida4 => "Yoshida 4, 200 steps")
        p = plot(xscale=:log10, yscale=:log10, xlabel="orbits", ylabel="largest relative energy error in the window",
            title="Kepler orbit, e = 0.5: 100 000 orbits", legend=:bottomright, size=(900, 560),
            ylims=(1e-10, 1), yticks=10.0 .^ (-10:0), xticks=10.0 .^ (0:5))
        for m in methods
            plot!(p, samples, jerr[m], label=labels[m] * " (Julia)", c=cols[m], lw=2)
            scatter!(p, F[:, 1], F[:, fcol[m]], label="", c=cols[m], ms=3, msw=0)
        end
        plot!(p, samples, tsit, label="DifferentialEquations Tsit5, tolerance 1e-9", c=:purple, lw=1.5, ls=:dash)
        annotate!(p, 1.5, 3e-1, text("dots: Fortran", 9, :left))
        savefig(p, plot_path("p10-symplectic-vs-rk-energy.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
