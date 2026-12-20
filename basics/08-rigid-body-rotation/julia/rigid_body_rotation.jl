# Torque-free rigid body (Euler's equations): the shared RK4 (same steps as Fortran)
# and DifferentialEquations.jl, checked against the kinetic energy and |L|.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const I1, I2, I3 = 2.0, 1.0, 0.7

rhs(t, w) = SVector((I2 - I3) / I1 * w[2] * w[3], (I3 - I1) / I2 * w[3] * w[1], (I1 - I2) / I3 * w[1] * w[2])
kinetic(w) = (I1 * w[1]^2 + I2 * w[2]^2 + I3 * w[3]^2) / 2
lsize(w) = sqrt((I1 * w[1])^2 + (I2 * w[2])^2 + (I3 * w[3])^2)

function main()
    h, tend, every = 1e-3, 40.0, 20
    nsteps = round(Int, tend / h)
    w0 = SVector(0.1, 1.0, 2.5)
    w = w0
    t = 0.0
    e0, l0 = kinetic(w), lsize(w)
    de = dl = 0.0
    rows = [[t, w..., e0, l0]]
    for i in 1:nsteps
        w = rk4_step(rhs, t, w, h)
        t = i * h
        de = max(de, abs(kinetic(w) - e0) / e0)
        dl = max(dl, abs(lsize(w) - l0) / l0)
        i % every == 0 && push!(rows, [t, w..., kinetic(w), lsize(w)])
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("rigid_body_rotation_rk4.csv", "t,w1,w2,w3,T,L", J)

    prob = ODEProblem((w, p, t) -> rhs(t, w), w0, (0.0, tend))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, saveat=J[:, 1])
    de_de = maximum(abs(kinetic(s) - e0) / e0 for s in sol.u)
    dl_de = maximum(abs(lsize(s) - l0) / l0 for s in sol.u)

    F = fortran_csv("rigid_body_rotation_rk4.csv")
    fr = fortran_results("rigid_body_rotation")
    checks = [
        check_below("RK4, largest relative change in kinetic energy", fr["energy_drift"], de, 1e-10),
        check_below("RK4, largest relative change in the size of L", fr["l_drift"], dl, 1e-10),
        check_below("adaptive solver, kinetic energy (Fortran: Dormand-Prince, Julia: Vern9)",
            fr["energy_drift_dopri5"], de_de, 1e-10),
        check_below("adaptive solver, size of L", fr["l_drift_dopri5"], dl_de, 1e-10),
        check_below("RK4 against the adaptive solver at t = 40 s", fr["rk4_vs_dopri5"],
            maximum(abs.(sol.u[end] - w)), 1e-8),
        check_agree("RK4 w1, w2, w3 at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2:4] - J[:, 2:4])), 1e-12),
    ]
    ok = write_checks("rigid_body_rotation", checks)

    if MAKE_PLOTS
        p1 = plot(J[:, 1], J[:, 2:4], label=["w1" "w2" "w3"], c=[:steelblue :orangered :seagreen], xlabel="t",
            ylabel="body-frame angular velocity", title="I = (2, 1, 0.7), spun mostly about axis 3")
        p2 = plot(F[:, 1], (F[:, 5] .- e0) ./ e0, label="T (Fortran)", c=:steelblue, xlabel="t",
            ylabel="relative change", title="Constants of motion")
        plot!(p2, F[:, 1], (F[:, 6] .- l0) ./ l0, label="size of L (Fortran)", c=:orangered)
        plot!(p2, J[:, 1], (J[:, 5] .- e0) ./ e0, label="T (Julia)", c=:black, ls=:dash)
        savefig(plot(p1, p2, layout=(1, 2), size=(1200, 420), margin=5Plots.mm), plot_path("b08-rigid-body-rotation.png"))
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
