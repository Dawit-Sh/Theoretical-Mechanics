# Free fall, y'' = -g, solved with the shared hand-written RK4 (step for step the
# same as the Fortran program) and with DifferentialEquations.jl, then checked
# against the exact parabola and against the Fortran numbers.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const g = 9.81
const y0 = 10.0
const v0 = 0.0

rhs(t, u) = SVector(u[2], -g)
exact(t) = SVector(y0 + v0 * t - g * t^2 / 2, v0 - g * t)

function main()
    # Same run as the Fortran program: h = 1 ms, 2000 steps, every 10th step saved.
    h, nsteps, every = 1e-3, 2000, 10
    u = SVector(y0, v0)
    t = 0.0
    rows = [[t, u...]]
    for i in 1:nsteps
        u = rk4_step(rhs, t, u, h)
        t = i * h
        i % every == 0 && push!(rows, [t, u...])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("free_fall_rk4.csv", "t,y,v", J)

    # DifferentialEquations.jl, adaptive Tsit5 at tight tolerance.
    prob = ODEProblem((u, p, t) -> rhs(t, u), SVector(y0, v0), (0.0, 2.0))
    sol = solve(prob, Tsit5(); reltol=1e-12, abstol=1e-12)
    ude = sol(2.0)

    F = fortran_csv("free_fall_rk4.csv")
    fr = fortran_results("free_fall")
    yexact = exact(2.0)

    checks = [
        check_abs("y(2 s), shared RK4", yexact[1], fr["y_end"], J[end, 2], 1e-12),
        check_abs("v(2 s), shared RK4", yexact[2], fr["v_end"], J[end, 3], 1e-12),
        check_abs("y(2 s), DifferentialEquations Tsit5", yexact[1], fr["y_end"], ude[1], 1e-10;
            expected_text=fmt(yexact[1]) * " (Fortran column: RK4)"),
        check_agree("RK4 y(t) at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2] - J[:, 2])), 1e-12),
        check_agree("RK4 v(t) at all $(size(F, 1)) saved times", maximum(abs.(F[:, 3] - J[:, 3])), 1e-12),
    ]
    ok = write_checks("free_fall", checks)

    if MAKE_PLOTS
        ts = range(0, 2, length=300)
        p1 = plot(ts, [exact(t)[1] for t in ts], label="exact", lw=3, c=:gray80,
            xlabel="t (s)", ylabel="y (m)", title="Free fall from 10 m")
        scatter!(p1, F[1:10:end, 1], F[1:10:end, 2], label="Fortran RK4", ms=4, c=:steelblue)
        plot!(p1, J[:, 1], J[:, 2], label="Julia RK4", c=:orangered, ls=:dash)
        p2 = plot(ts, [exact(t)[2] for t in ts], label="exact", lw=3, c=:gray80,
            xlabel="t (s)", ylabel="v (m/s)", title="Velocity")
        plot!(p2, J[:, 1], J[:, 3], label="Julia RK4", c=:orangered, ls=:dash)
        savefig(plot(p1, p2, layout=(1, 2), size=(1000, 400), margin=5Plots.mm), plot_path("b01-free-fall.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
