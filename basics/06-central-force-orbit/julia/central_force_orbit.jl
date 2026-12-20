# Kepler orbit, r'' = -mu r / |r|^3: the shared RK4 (same steps as Fortran) and
# DifferentialEquations.jl, checked against energy, angular momentum, the
# Runge-Lenz vector and Kepler's third law.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const mu, a, ecc = 1.0, 1.0, 0.3

function rhs(t, u)
    r3 = sqrt(u[1]^2 + u[2]^2)^3
    return SVector(u[3], u[4], -mu * u[1] / r3, -mu * u[2] / r3)
end

function invariants(u)
    r = sqrt(u[1]^2 + u[2]^2)
    e = (u[3]^2 + u[4]^2) / 2 - mu / r
    lz = u[1] * u[4] - u[2] * u[3]
    ax = u[4] * lz - mu * u[1] / r
    ay = -u[3] * lz - mu * u[2] / r
    return e, lz, ax, ay
end

function main()
    h, tend, every = 1e-3, 12.0, 10
    nsteps = round(Int, tend / h)
    period_exact = 2pi * sqrt(a^3 / mu)
    u0 = SVector(a * (1 - ecc), 0.0, 0.0, sqrt(mu * (1 + ecc) / (a * (1 - ecc))))
    u = u0
    t = 0.0
    e0, l0, _, _ = invariants(u)
    de = dl = da = dang = 0.0
    tperi = -1.0
    rows = [[t, u..., e0, l0]]
    for i in 1:nsteps
        uold = u
        u = rk4_step(rhs, t, u, h)
        t = i * h
        e, lz, ax, ay = invariants(u)
        de = max(de, abs(e - e0) / abs(e0))
        dl = max(dl, abs(lz - l0) / abs(l0))
        da = max(da, abs(sqrt(ax^2 + ay^2) - mu * ecc))
        dang = max(dang, abs(atan(ay, ax)))
        if tperi < 0 && uold[2] < 0 && u[2] >= 0 && u[1] > 0
            s = uold[2] / (uold[2] - u[2])
            tperi = (i - 1) * h + s * h
        end
        i % every == 0 && push!(rows, [t, u..., e, lz])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("central_force_orbit_rk4.csv", "t,x,y,vx,vy,E,Lz", J)

    prob = ODEProblem((u, p, t) -> rhs(t, u), u0, (0.0, period_exact))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13)
    ret = maximum(abs.(sol.u[end] - u0))

    F = fortran_csv("central_force_orbit_rk4.csv")
    fr = fortran_results("central_force_orbit")
    checks = [
        check_below("RK4, largest relative energy change", fr["energy_drift"], de, 1e-9),
        check_below("RK4, largest relative change in L", fr["lz_drift"], dl, 1e-9),
        check_below("RK4, Runge-Lenz size against mu e", fr["runge_lenz_size_err"], da, 1e-9),
        check_below("RK4, Runge-Lenz direction (radians from +x)", fr["runge_lenz_angle"], dang, 1e-9),
        check_rel("period against 2 pi sqrt(a^3 / mu)", period_exact, fr["period"], tperi, 1e-6),
        check_below("adaptive solver back at the start after one period (Fortran: Dormand-Prince, Julia: Vern9)",
            fr["dopri5_return_err"], ret, 1e-9),
        check_agree("RK4 x, y at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2:3] - J[:, 2:3])), 1e-12),
    ]
    ok = write_checks("central_force_orbit", checks)

    if MAKE_PLOTS
        p1 = plot(J[:, 2], J[:, 3], aspect_ratio=:equal, c=:orangered, label="Julia RK4", xlabel="x", ylabel="y",
            title="Kepler ellipse, e = $ecc")
        scatter!(p1, F[1:40:end, 2], F[1:40:end, 3], c=:steelblue, ms=3, label="Fortran RK4")
        scatter!(p1, [0.0], [0.0], ms=8, c=:gold, label="focus")
        p2 = plot(F[:, 1], (F[:, 6] .- e0) ./ abs(e0), c=:steelblue, label="energy", xlabel="t",
            ylabel="relative change", title="Constants of motion (Fortran)")
        plot!(p2, F[:, 1], (F[:, 7] .- l0) ./ l0, c=:seagreen, label="L")
        savefig(plot(p1, p2, layout=(1, 2), size=(1100, 450), margin=5Plots.mm), plot_path("b06-central-force-orbit.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
