# Simple pendulum with the full sin(theta): the shared RK4 (same steps as Fortran)
# and DifferentialEquations.jl with an event that finds the zero crossings. The
# period is checked against the exact 4 K(m) / w0, m = sin^2(theta0 / 2).
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const g = 9.81
const l = 1.0
const theta0 = 0.8

rhs(t, u) = SVector(u[2], -(g / l) * sin(u[1]))
energy(u) = u[2]^2 / 2 + (g / l) * (1 - cos(u[1]))

hermite(s, ya, da, yb, db, h) =
    (2s^3 - 3s^2 + 1) * ya + (s^3 - 2s^2 + s) * h * da + (-2s^3 + 3s^2) * yb + (s^3 - s^2) * h * db

function hermite_root(ya, da, yb, db, h)
    a, b, fa = 0.0, 1.0, ya
    for _ in 1:60
        s = (a + b) / 2
        fs = hermite(s, ya, da, yb, db, h)
        if sign(fs) == sign(fa)
            a, fa = s, fs
        else
            b = s
        end
    end
    return (a + b) / 2
end

function main()
    w0 = sqrt(g / l)
    period_exact = 4 * ellipk(sin(theta0 / 2)^2) / w0

    h, nsteps, every = 1e-3, 10000, 10
    u = SVector(theta0, 0.0)
    t = 0.0
    e0 = energy(u)
    drift = 0.0
    tc = Float64[]
    rows = [[t, u..., e0]]
    for i in 1:nsteps
        uold = u
        u = rk4_step(rhs, t, u, h)
        t = i * h
        drift = max(drift, abs(energy(u) - e0) / e0)
        if uold[1] > 0 && u[1] <= 0 && length(tc) < 20
            push!(tc, (i - 1) * h + h * hermite_root(uold[1], uold[2], u[1], u[2], h))
        end
        i % every == 0 && push!(rows, [t, u..., energy(u)])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("simple_pendulum_rk4.csv", "t,theta,omega,E", J)
    period = (tc[end] - tc[1]) / (length(tc) - 1)

    # DifferentialEquations.jl: Vern9 with a root-finding event at theta = 0 going down.
    crossings = Float64[]
    # affect! = nothing ignores upward crossings; affect_neg! records the downward ones.
    cb = ContinuousCallback((u, t, integ) -> u[1], nothing, integ -> push!(crossings, integ.t); abstol=1e-14)
    prob = ODEProblem((u, p, t) -> rhs(t, u), SVector(theta0, 0.0), (0.0, 10.0))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, callback=cb)
    period_de = (crossings[end] - crossings[1]) / (length(crossings) - 1)

    F = fortran_csv("simple_pendulum_rk4.csv")
    fr = fortran_results("simple_pendulum")
    checks = [
        check_rel("period against 4 K(m) / w0, shared RK4", period_exact, fr["period"], period, 1e-9),
        check_rel("period, DifferentialEquations Vern9 with an event", period_exact, fr["period"], period_de, 1e-9;
            expected_text=fmt(period_exact) * " (Fortran column: RK4)"),
        check_rel("first crossing against a quarter period", period_exact / 4, fr["first_crossing"], tc[1], 1e-9),
        check_below("largest relative energy change, shared RK4", fr["energy_drift"], drift, 1e-9),
        check_agree("RK4 theta(t) at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2] - J[:, 2])), 1e-12),
    ]
    ok = write_checks("simple_pendulum", checks)

    if MAKE_PLOTS
        small = theta0 .* cos.(w0 .* J[:, 1])
        p1 = plot(J[:, 1], J[:, 2], label="full sin(theta) (Julia RK4)", c=:orangered, xlabel="t (s)",
            ylabel="theta (rad)", title="Released from 0.8 rad")
        plot!(p1, J[:, 1], small, label="small-angle cos(w0 t)", c=:gray60, ls=:dash)
        scatter!(p1, F[1:50:end, 1], F[1:50:end, 2], label="Fortran RK4", ms=3, c=:steelblue)
        amps = range(0.05, 3.0, length=100)
        p2 = plot(amps, [4 * ellipk(sin(a / 2)^2) / w0 for a in amps] ./ (2pi / w0), lw=2, c=:steelblue,
            label="exact 4 K(m) / w0", xlabel="amplitude (rad)", ylabel="period / small-angle period",
            title="The period grows with amplitude")
        scatter!(p2, [theta0], [period / (2pi / w0)], c=:orangered, ms=6, label="measured here")
        savefig(plot(p1, p2, layout=(1, 2), size=(1100, 400), margin=5Plots.mm), plot_path("b04-simple-pendulum.png"))
    end
    if MAKE_ANIMATIONS
        idx = 1:4:min(size(J, 1), 1 + round(Int, period / (every * h)))
        anim = @animate for i in idx
            th = J[i, 2]
            x, y = l * sin(th), -l * cos(th)
            plot([0, x], [0, y], lw=3, c=:black, xlim=(-1.2, 1.2), ylim=(-1.2, 0.3), aspect_ratio=:equal,
                legend=false, title="Simple pendulum, t = $(round(J[i, 1], digits=2)) s", grid=false)
            scatter!([x], [y], ms=12, c=:orangered)
        end
        gif(anim, anim_path("b04-simple-pendulum.gif"), fps=25)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
