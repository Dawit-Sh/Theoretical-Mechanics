# Harmonic oscillator x'' = -w0^2 x: the shared RK4 (same steps as the Fortran
# program) and DifferentialEquations.jl, checked against x = cos(w0 t).
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const w0 = 2pi
const x0 = 1.0
const v0 = 0.0

rhs(t, u) = SVector(u[2], -w0^2 * u[1])
energy(u) = u[2]^2 / 2 + w0^2 * u[1]^2 / 2

function main()
    h, nsteps, every = 1e-3, 5000, 10
    u = SVector(x0, v0)
    t = 0.0
    e0 = energy(u)
    err_x, drift = 0.0, 0.0
    rows = [[t, u..., e0]]
    for i in 1:nsteps
        u = rk4_step(rhs, t, u, h)
        t = i * h
        err_x = max(err_x, abs(u[1] - x0 * cos(w0 * t)))
        drift = max(drift, abs(energy(u) - e0) / e0)
        i % every == 0 && push!(rows, [t, u..., energy(u)])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("harmonic_oscillator_rk4.csv", "t,x,v,E", J)

    prob = ODEProblem((u, p, t) -> rhs(t, u), SVector(x0, v0), (0.0, 5.0))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13)

    F = fortran_csv("harmonic_oscillator_rk4.csv")
    fr = fortran_results("harmonic_oscillator")
    checks = [
        check_abs("x(5 s) against cos(w0 t), shared RK4", cos(w0 * 5), fr["x_end"], u[1], 1e-8),
        check_below("largest error in x over the run, shared RK4", fr["max_err_x"], err_x, 1e-8),
        check_below("largest relative energy change, shared RK4", fr["energy_drift"], drift, 1e-8),
        check_abs("x(5 s), DifferentialEquations Vern9", cos(w0 * 5), fr["x_end"], sol(5.0)[1], 1e-8;
            expected_text=fmt(cos(w0 * 5)) * " (Fortran column: RK4)"),
        check_agree("RK4 x(t) at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2] - J[:, 2])), 1e-12),
    ]
    ok = write_checks("harmonic_oscillator", checks)

    if MAKE_PLOTS
        ts = range(0, 5, length=1000)
        p1 = plot(ts, x0 .* cos.(w0 .* ts), label="exact", lw=3, c=:gray80, xlabel="t (s)", ylabel="x",
            title="Position")
        plot!(p1, J[:, 1], J[:, 2], label="Julia RK4", c=:orangered, ls=:dash)
        p2 = plot(F[:, 2], F[:, 3], label="Fortran RK4", c=:steelblue, aspect_ratio=:equal,
            xlabel="x", ylabel="v", title="Phase space")
        p3 = plot(F[:, 1], (F[:, 4] .- e0) ./ e0, label="Fortran", c=:steelblue, xlabel="t (s)",
            ylabel="(E - E0) / E0", title="Energy error")
        plot!(p3, J[:, 1], (J[:, 4] .- e0) ./ e0, label="Julia", c=:orangered, ls=:dash)
        savefig(plot(p1, p2, p3, layout=(1, 3), size=(1300, 400), margin=5Plots.mm),
            plot_path("b02-harmonic-oscillator.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
