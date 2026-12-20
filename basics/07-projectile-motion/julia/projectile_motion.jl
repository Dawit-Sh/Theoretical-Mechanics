# Projectile without air resistance: the shared RK4 with a Hermite landing search
# (same steps as Fortran) and DifferentialEquations.jl with a landing event.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const g = 9.81
const speed = 20.0
const angle = pi / 4

rhs(t, u) = SVector(u[3], u[4], 0.0, -g)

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
    h = 1e-3
    u0 = SVector(0.0, 0.0, speed * cos(angle), speed * sin(angle))
    u = u0
    t, i = 0.0, 0
    t_top, y_top, t_land, x_land = -1.0, 0.0, 0.0, 0.0
    rows = [[t, u...]]
    while true
        uold = u
        u = rk4_step(rhs, t, u, h)
        i += 1
        t = i * h
        if t_top < 0 && uold[4] > 0 && u[4] <= 0
            s = uold[4] / (uold[4] - u[4])
            t_top = (i - 1) * h + s * h
            y_top = hermite(s, uold[2], uold[4], u[2], u[4], h)
        end
        if u[2] < 0
            s = hermite_root(uold[2], uold[4], u[2], u[4], h)
            t_land = (i - 1) * h + s * h
            x_land = uold[1] + s * (u[1] - uold[1])
            break
        end
        i % 10 == 0 && push!(rows, [t, u...])
    end
    push!(rows, [t_land, x_land, 0.0, speed * cos(angle), speed * sin(angle) - g * t_land])
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("projectile_motion_rk4.csv", "t,x,y,vx,vy", J)

    # DifferentialEquations.jl: stop at the ground with a root-finding event.
    cb = ContinuousCallback((u, t, integ) -> u[2], nothing, terminate!; abstol=1e-14)
    prob = ODEProblem((u, p, t) -> rhs(t, u), u0, (0.0, 10.0))
    sol = solve(prob, Tsit5(); reltol=1e-12, abstol=1e-12, callback=cb)

    fr = fortran_results("projectile_motion")
    tf, xr, tt, yt = 2speed * sin(angle) / g, speed^2 * sin(2angle) / g, speed * sin(angle) / g,
    (speed * sin(angle))^2 / (2g)
    checks = [
        check_rel("flight time against 2 v sin(a) / g, shared RK4", tf, fr["t_land"], t_land, 1e-12),
        check_rel("range against v^2 sin(2a) / g, shared RK4", xr, fr["x_land"], x_land, 1e-12),
        check_rel("time to the top against v sin(a) / g", tt, fr["t_top"], t_top, 1e-12),
        check_rel("height of the top against (v sin a)^2 / 2g", yt, fr["y_top"], y_top, 1e-12),
        check_rel("flight time, DifferentialEquations Tsit5 with an event", tf, fr["t_land"], sol.t[end], 1e-10;
            expected_text=fmt(tf) * " (Fortran column: RK4)"),
        check_agree("landing point, Fortran against Julia", abs(fr["x_land"] - x_land), 1e-12),
    ]
    ok = write_checks("projectile_motion", checks)

    if MAKE_PLOTS
        p = plot(xlabel="x (m)", ylabel="y (m)", title="Launched at 20 m/s", aspect_ratio=:equal, legend=:topright)
        for (deg, c) in ((30, :seagreen), (45, :orangered), (60, :steelblue))
            th = deg2rad(deg)
            ts = range(0, 2speed * sin(th) / g, length=200)
            plot!(p, speed * cos(th) .* ts, speed * sin(th) .* ts .- g .* ts .^ 2 ./ 2, c=c, lw=2,
                label="$deg degrees (exact)")
        end
        scatter!(p, J[1:15:end, 2], J[1:15:end, 3], c=:black, ms=3, label="45 degrees, Julia RK4")
        savefig(plot(p, size=(800, 420), margin=5Plots.mm), plot_path("b07-projectile-motion.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
