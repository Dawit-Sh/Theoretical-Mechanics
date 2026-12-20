# Damped oscillator x'' + 2 zeta w0 x' + w0^2 x = 0: the shared RK4 (same steps as
# Fortran, with the friction work W as a third variable) and DifferentialEquations.jl.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const w0 = 2pi
const zeta = 0.08
const x0 = 1.0
const v0 = 0.0

rhs(t, u) = SVector(u[2], -2 * zeta * w0 * u[2] - w0^2 * u[1], 2 * zeta * w0 * u[2]^2)
energy(u) = u[2]^2 / 2 + w0^2 * u[1]^2 / 2
function x_exact(t)
    wd = w0 * sqrt(1 - zeta^2)
    return x0 * exp(-zeta * w0 * t) * (cos(wd * t) + zeta * w0 / wd * sin(wd * t))
end

function main()
    h, nsteps, every = 1e-3, 10000, 10
    u = SVector(x0, v0, 0.0)
    t = 0.0
    e0 = energy(u)
    err_x, budget = 0.0, 0.0
    rows = [[t, u[1], u[2], e0, u[3]]]
    for i in 1:nsteps
        u = rk4_step(rhs, t, u, h)
        t = i * h
        err_x = max(err_x, abs(u[1] - x_exact(t)))
        budget = max(budget, abs(energy(u) + u[3] - e0) / e0)
        i % every == 0 && push!(rows, [t, u[1], u[2], energy(u), u[3]])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("damped_oscillator_rk4.csv", "t,x,v,E,W", J)

    prob = ODEProblem((u, p, t) -> rhs(t, u), SVector(x0, v0, 0.0), (0.0, 10.0))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13)

    F = fortran_csv("damped_oscillator_rk4.csv")
    fr = fortran_results("damped_oscillator")
    checks = [
        check_abs("x(10 s) against the exact solution, shared RK4", x_exact(10.0), fr["x_end"], u[1], 1e-9),
        check_below("largest error in x over the run, shared RK4", fr["max_err_x"], err_x, 1e-8),
        check_below("energy + friction work, largest relative change", fr["energy_budget"], budget, 1e-8),
        check_abs("x(10 s), DifferentialEquations Vern9", x_exact(10.0), fr["x_end"], sol(10.0)[1], 1e-9;
            expected_text=fmt(x_exact(10.0)) * " (Fortran column: RK4)"),
        check_agree("RK4 x(t) at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2] - J[:, 2])), 1e-12),
    ]
    ok = write_checks("damped_oscillator", checks)

    if MAKE_PLOTS
        ts = range(0, 10, length=2000)
        env = x0 .* exp.(-zeta * w0 .* ts) ./ sqrt(1 - zeta^2)
        p1 = plot(ts, x_exact.(ts), label="exact", lw=3, c=:gray80, xlabel="t (s)", ylabel="x",
            title="Position (zeta = $zeta)")
        plot!(p1, J[:, 1], J[:, 2], label="Julia RK4", c=:orangered, ls=:dash)
        plot!(p1, ts, [env -env], label=["envelope" ""], c=:black, ls=:dot)
        p2 = plot(F[:, 2], F[:, 3], label="Fortran RK4", c=:steelblue, xlabel="x", ylabel="v",
            title="Phase space: a spiral")
        p3 = plot(F[:, 1], F[:, 4], label="E (Fortran)", c=:steelblue, xlabel="t (s)", ylabel="energy",
            title="Energy lost = friction work")
        plot!(p3, F[:, 1], F[:, 5], label="W (Fortran)", c=:seagreen)
        plot!(p3, J[:, 1], J[:, 4] .+ J[:, 5], label="E + W (Julia)", c=:orangered, ls=:dash)
        savefig(plot(p1, p2, p3, layout=(1, 3), size=(1300, 400), margin=5Plots.mm),
            plot_path("b03-damped-oscillator.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
