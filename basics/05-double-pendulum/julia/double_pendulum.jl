# Double pendulum: the shared RK4 (same steps as Fortran) and DifferentialEquations.jl.
# Run A starts where the original script did and is close to regular. Run B starts
# at high energy and is chaotic: twins started 1e-9 apart separate exponentially,
# and so do the Fortran and Julia runs, which differ only by rounding.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const g = 9.81
const m1, m2, l1, l2 = 1.0, 1.0, 1.0, 1.0

function rhs(t, u)
    d = u[1] - u[3]
    den = 2 * m1 + m2 - m2 * cos(2 * d)
    a1 = (-g * (2 * m1 + m2) * sin(u[1]) - m2 * g * sin(u[1] - 2 * u[3]) -
          2 * sin(d) * m2 * (u[4]^2 * l2 + u[2]^2 * l1 * cos(d))) / (l1 * den)
    a2 = (2 * sin(d) * (u[2]^2 * l1 * (m1 + m2) + g * (m1 + m2) * cos(u[1]) +
                        u[4]^2 * l2 * m2 * cos(d))) / (l2 * den)
    return SVector(u[2], a1, u[4], a2)
end

function energy(u)
    T = m1 * (l1 * u[2])^2 / 2 + m2 * ((l1 * u[2])^2 + (l2 * u[4])^2 + 2 * l1 * l2 * u[2] * u[4] * cos(u[1] - u[3])) / 2
    V = -(m1 + m2) * g * l1 * cos(u[1]) - m2 * g * l2 * cos(u[3])
    return T + V
end

function main()
    h, tend, every, delta = 1e-4, 20.0, 100, 1e-9
    nsteps = round(Int, tend / h)
    dvec = SVector(delta, 0.0, 0.0, 0.0)
    u = SVector(1.2, 0.0, 1.0, 0.0)        # run A
    ua = u + dvec                           # its twin
    ub = SVector(2.1, 0.0, 2.1, 0.0)        # run B
    vb = ub + dvec
    u0, ub0 = u, ub
    t = 0.0
    e0, eb0 = energy(u), energy(ub)
    drift = drift_b = 0.0
    rows = [[t, u..., e0]]
    twins = [[t, delta, delta, ub[1], ub[3]]]
    for i in 1:nsteps
        u = rk4_step(rhs, t, u, h)
        ua = rk4_step(rhs, t, ua, h)
        ub = rk4_step(rhs, t, ub, h)
        vb = rk4_step(rhs, t, vb, h)
        t = i * h
        drift = max(drift, abs((energy(u) - e0) / e0))
        drift_b = max(drift_b, abs((energy(ub) - eb0) / eb0))
        if i % every == 0
            push!(rows, [t, u..., energy(u)])
            push!(twins, [t, maximum(abs.(ua - u)), maximum(abs.(vb - ub)), ub[1], ub[3]])
        end
    end
    J = permutedims(reduce(hcat, rows))
    JT = permutedims(reduce(hcat, twins))
    julia_csv_write("double_pendulum_rk4.csv", "t,theta1,omega1,theta2,omega2,E", J)
    julia_csv_write("double_pendulum_twins.csv", "t,separation_a,separation_b,theta1_b,theta2_b", JT)

    prob = ODEProblem((u, p, t) -> rhs(t, u), u0, (0.0, tend))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, saveat=J[:, 1])
    drift_de = maximum(abs((energy(s) - e0) / e0) for s in sol.u)
    gap_de = maximum(maximum(abs.(sol.u[k] - SVector(J[k, 2:5]...))) for k in eachindex(sol.u))

    F = fortran_csv("double_pendulum_rk4.csv")
    FT = fortran_csv("double_pendulum_twins.csv")
    fr = fortran_results("double_pendulum")
    gapA = vec(maximum(abs.(F[:, 2:5] - J[:, 2:5]), dims=2))
    gapB = vec(maximum(abs.(FT[:, 4:5] - JT[:, 4:5]), dims=2))
    early = JT[:, 1] .<= 5.0
    checks = [
        check_below("run A, RK4, largest relative energy change over 20 s", fr["energy_drift_rk4"], drift, 1e-9),
        check_below("run A, adaptive solver, energy (Fortran: Dormand-Prince, Julia: Vern9)",
            fr["energy_drift_dopri5"], drift_de, 1e-9),
        check_below("run A, RK4 against the adaptive solver over 20 s", fr["rk4_vs_dopri5_gap"], gap_de, 1e-8),
        check_below("run B, RK4, largest relative energy change over 20 s", fr["energy_drift_b"], drift_b, 1e-8),
        check_below("run A, twins 1e-9 apart: growth of the gap by 20 s", fr["growth_a"], JT[end, 2] / delta, 1e3),
        check_above("run B, twins 1e-9 apart: growth of the gap by 20 s", fr["growth_b"], JT[end, 3] / delta, 1e6),
        check_agree("run A, RK4 angles and rates at every saved time over 20 s", maximum(gapA), 1e-11),
        check_agree("run B, RK4 angles at every saved time up to 5 s", maximum(gapB[early]), 1e-9),
    ]
    ok = write_checks("double_pendulum", checks)

    if MAKE_PLOTS
        p1 = plot(J[:, 1], [J[:, 2] J[:, 4]], label=["theta1" "theta2"], xlabel="t (s)", ylabel="angle (rad)",
            title="Run A: start (1.2, 1.0) rad", c=[:steelblue :orangered])
        p2 = plot(JT[:, 1], [JT[:, 4] JT[:, 5]], label=["theta1" "theta2"], xlabel="t (s)", ylabel="angle (rad)",
            title="Run B: start (2.1, 2.1) rad", c=[:steelblue :orangered])
        p3 = plot(JT[:, 1], JT[:, 2], yscale=:log10, c=:seagreen, lw=2, label="twins, run A",
            xlabel="t (s)", ylabel="largest difference", title="How fast nearby runs separate", legend=:bottomright)
        plot!(p3, JT[:, 1], JT[:, 3], c=:purple, lw=2, label="twins, run B")
        plot!(p3, JT[2:end, 1], max.(gapB[2:end], 1e-17), c=:black, ls=:dash, label="Fortran vs Julia, run B")
        savefig(plot(p1, p2, p3, layout=(1, 3), size=(1450, 420), margin=5Plots.mm), plot_path("b05-double-pendulum.png"))
    end
    if MAKE_ANIMATIONS
        # Run B and a twin started 1e-4 rad away: identical at first, then nothing alike.
        hh, n = 1e-3, 15000
        a, b = ub0, ub0 + SVector(1e-4, 0.0, 0.0, 0.0)
        frames = Tuple{SVector{4,Float64},SVector{4,Float64},Float64}[]
        for i in 1:n
            a = rk4_step(rhs, (i - 1) * hh, a, hh)
            b = rk4_step(rhs, (i - 1) * hh, b, hh)
            i % 100 == 0 && push!(frames, (a, b, i * hh))
        end
        pos(s) = (l1 * sin(s[1]), -l1 * cos(s[1]), l1 * sin(s[1]) + l2 * sin(s[3]), -l1 * cos(s[1]) - l2 * cos(s[3]))
        anim = @animate for (a, b, tt) in frames
            xa1, ya1, xa2, ya2 = pos(a)
            xb1, yb1, xb2, yb2 = pos(b)
            plot([0, xb1, xb2], [0, yb1, yb2], lw=3, c=:orangered, alpha=0.7)
            scatter!([xb1, xb2], [yb1, yb2], ms=8, c=:orangered, alpha=0.7)
            plot!([0, xa1, xa2], [0, ya1, ya2], lw=3, c=:black)
            scatter!([xa1, xa2], [ya1, ya2], ms=8, c=:steelblue, xlim=(-2.2, 2.2), ylim=(-2.2, 2.2),
                aspect_ratio=:equal, legend=false, grid=false, size=(480, 480),
                title="Twins 0.0001 rad apart, t = $(round(tt, digits=1)) s")
        end
        gif(anim, anim_path("b05-double-pendulum.gif"), fps=20)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
