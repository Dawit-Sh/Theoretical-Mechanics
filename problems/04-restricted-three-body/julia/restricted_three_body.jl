# Circular restricted three-body problem in the rotating frame (see the README).
# The shared RK4 repeats the Fortran orbits step for step; DifferentialEquations.jl
# (Vern9) gives the second, independent solution.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const MU_SJ = 9.54e-4

function omega(x, y, mu)
    r1 = sqrt((x + mu)^2 + y^2)
    r2 = sqrt((x - 1 + mu)^2 + y^2)
    return (x^2 + y^2) / 2 + (1 - mu) / r1 + mu / r2
end

function omega_grad(x, y, mu)
    r1c = sqrt((x + mu)^2 + y^2)^3
    r2c = sqrt((x - 1 + mu)^2 + y^2)^3
    ox = x - (1 - mu) * (x + mu) / r1c - mu * (x - 1 + mu) / r2c
    oy = y - (1 - mu) * y / r1c - mu * y / r2c
    return ox, oy
end

function omega_hess(x, y, mu)
    r1 = sqrt((x + mu)^2 + y^2)
    r2 = sqrt((x - 1 + mu)^2 + y^2)
    a1 = (1 - mu) / r1^3
    a2 = mu / r2^3
    oxx = 1 - a1 - a2 + 3 * a1 * (x + mu)^2 / r1^2 + 3 * a2 * (x - 1 + mu)^2 / r2^2
    oyy = 1 - a1 - a2 + 3 * a1 * y^2 / r1^2 + 3 * a2 * y^2 / r2^2
    oxy = 3 * a1 * (x + mu) * y / r1^2 + 3 * a2 * (x - 1 + mu) * y / r2^2
    return oxx, oyy, oxy
end

function rhs(u, mu)
    ox, oy = omega_grad(u[1], u[2], mu)
    return SVector(u[3], u[4], ox + 2 * u[4], oy - 2 * u[3])
end

jacobi(u, mu) = 2 * omega(u[1], u[2], mu) - (u[3]^2 + u[4]^2)

"""L4 by Newton's method, steps capped at 0.05 (same as the Fortran)."""
function find_l4(mu)
    x, y = 0.5, 0.85
    for _ in 1:40
        ox, oy = omega_grad(x, y, mu)
        oxx, oyy, oxy = omega_hess(x, y, mu)
        det = oxx * oyy - oxy^2
        dx = -(oyy * ox - oxy * oy) / det
        dy = -(oxx * oy - oxy * ox) / det
        step = sqrt(dx^2 + dy^2)
        if step > 0.05
            dx, dy = dx * 0.05 / step, dy * 0.05 / step
        end
        x, y = x + dx, y + dy
    end
    return x, y
end

function l4_discriminant(mu)
    x, y = find_l4(mu)
    oxx, oyy, oxy = omega_hess(x, y, mu)
    return (4 - oxx - oyy)^2 - 4 * (oxx * oyy - oxy^2)
end

function l4_growth_rate(mu)
    x, y = find_l4(mu)
    oxx, oyy, oxy = omega_hess(x, y, mu)
    b = 4 - oxx - oyy
    c = oxx * oyy - oxy^2
    s = sqrt(complex(b^2 - 4 * c))
    return max(abs(real(sqrt((-b + s) / 2))), abs(real(sqrt((-b - s) / 2))))
end

fit_slope(x, y) = (xm = sum(x) / length(x); ym = sum(y) / length(y);
                   sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2))

"""Same start as the Fortran: circle of radius r0 at angle phi0, circular speed."""
function start(phi0, r0)
    vt = 1 / sqrt(r0) - r0
    return SVector(r0 * cos(phi0), r0 * sin(phi0), -vt * sin(phi0), vt * cos(phi0))
end

"""Shared RK4, h = 0.002, every 100th step kept (as in the Fortran)."""
function rk4_orbit(u0, tend; h=2e-3)
    f(t, u) = rhs(u, MU_SJ)
    n = round(Int, tend / h)
    u, t = u0, 0.0
    rows = [[t, u..., jacobi(u, MU_SJ)]]
    for i in 1:n
        u = rk4_step(f, t, u, h)
        t = i * h
        i % 100 == 0 && push!(rows, [t, u..., jacobi(u, MU_SJ)])
    end
    return permutedims(reduce(hcat, rows))
end

function vern9_orbit(u0, tend)
    prob = ODEProblem((u, p, t) -> rhs(u, MU_SJ), u0, (0.0, tend))
    sol = solve(prob, Vern9(); reltol=1e-12, abstol=1e-12, saveat=0.2)
    return maximum(abs(jacobi(u, MU_SJ) - jacobi(u0, MU_SJ)) for u in sol.u)
end

"""Push of 1e-8 at L4 for mu, followed with Vern9; size of the displacement every 0.1."""
function push_run(mu; d0=1e-8, tend=1000.0)
    x4, y4 = find_l4(mu)
    prob = ODEProblem((u, p, t) -> rhs(u, mu), SVector(x4 + d0, y4, 0.0, 0.0), (0.0, tend))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-15, saveat=0.1)
    return sol.t, [sqrt((u[1] - x4)^2 + (u[2] - y4)^2) for u in sol.u]
end

function envelope_rate(t, d)
    nper = 100                      # windows of 10 time units
    nw = (length(d) - 1) ÷ nper
    tc = [(i - 0.5) * 10 for i in 1:nw]
    env = [maximum(d[(i-1)*nper+2:i*nper+1]) for i in 1:nw]
    return fit_slope(tc[4:18], log.(env[4:18]))
end

function main()
    mu = MU_SJ
    fr = fortran_results("restricted_three_body")

    # ---- Lagrange points
    oxaxis(x) = omega_grad(x, 0.0, mu)[1]
    L = [(bisect(oxaxis, -mu + 1e-3, 1 - mu - 1e-6, 1e-15), 0.0),
         (bisect(oxaxis, 1 - mu + 1e-6, 2.0, 1e-15), 0.0),
         (bisect(oxaxis, -2.0, -mu - 1e-6, 1e-15), 0.0)]
    x4, y4 = find_l4(mu)
    push!(L, (x4, y4), (x4, -y4))
    C = [2 * omega(x, y, mu) for (x, y) in L]
    rho = (mu / (3 * (1 - mu)))^(1 / 3)
    hill1 = rho - rho^2 / 3 - rho^3 / 9 - 23 * rho^4 / 81
    hill2 = rho + rho^2 / 3 - rho^3 / 9 - 31 * rho^4 / 81
    julia_csv_write("restricted_three_body_lpoints.csv", "point,x,y,C",
        reduce(vcat, [[k L[k][1] L[k][2] C[k]] for k in 1:5]))

    # ---- orbits
    u_tad, u_hor = start(100.0 * pi / 180, 1.0), start(1.0 * pi, 1.005)
    J_tad = rk4_orbit(u_tad, 600.0)
    J_hor = rk4_orbit(u_hor, 1600.0)
    F_tad = fortran_csv("restricted_three_body_tadpole.csv")
    F_hor = fortran_csv("restricted_three_body_horseshoe.csv")
    julia_csv_write("restricted_three_body_horseshoe.csv", "t,x,y,vx,vy,C", J_hor)
    phi(M) = mod.(atan.(M[:, 3], M[:, 2]) .* 180 ./ pi, 360)
    drift(M) = maximum(abs.(M[:, 6] .- M[1, 6]))
    vdrift_tad = vern9_orbit(u_tad, 600.0)
    vdrift_hor = vern9_orbit(u_hor, 1600.0)

    # ---- Routh
    mu_routh_exact = (1 - sqrt(23 / 27)) / 2
    mu_routh = bisect(l4_discriminant, 0.03, 0.05, 1e-15)

    # ---- push at L4 below and above Routh
    t1, d1 = push_run(0.037)
    t2, d2 = push_run(0.040)
    amp = maximum(d1) / 1e-8
    n = length(d1)
    halves = (maximum(d1[1:(n+1)÷2]) / 1e-8, maximum(d1[(n+1)÷2:end]) / 1e-8)
    rate = envelope_rate(t2, d2)
    rate_th = l4_growth_rate(0.040)

    lagree = maximum(max(abs(L[k][1] - fr["L$(k)_x"]), abs(L[k][2] - fr["L$(k)_y"])) for k in 1:5)
    checks = [
        check_abs("dOmega/dx = 0 at L1", 0.0, omega_grad(fr["L1_x"], 0.0, mu)[1], oxaxis(L[1][1]), 1e-12),
        check_abs("dOmega/dx = 0 at L2", 0.0, omega_grad(fr["L2_x"], 0.0, mu)[1], oxaxis(L[2][1]), 1e-12),
        check_abs("dOmega/dx = 0 at L3", 0.0, omega_grad(fr["L3_x"], 0.0, mu)[1], oxaxis(L[3][1]), 1e-12),
        check_abs("L4 x = 1/2 - mu", 0.5 - mu, fr["L4_x"], L[4][1], 1e-13),
        check_abs("L4 y = sqrt(3)/2", sqrt(3) / 2, fr["L4_y"], L[4][2], 1e-13),
        check_agree("all five Lagrange points", lagree, 1e-13),
        check_rel("L1 distance from Jupiter, Hill series", hill1, 1 - mu - fr["L1_x"], 1 - mu - L[1][1], 1e-4),
        check_rel("L2 distance from Jupiter, Hill series", hill2, fr["L2_x"] - 1 + mu, L[2][1] - 1 + mu, 1e-4),
        check_abs("L3 x = -1 - 5 mu / 12", -1 - 5 * mu / 12, fr["L3_x"], L[3][1], 1e-5),
        check_below("tadpole: Jacobi constant change, RK4", fr["tadpole_jacobi_drift_rk4"], drift(J_tad), 1e-10),
        check_below("horseshoe: Jacobi constant change, RK4", fr["horseshoe_jacobi_drift_rk4"], drift(J_hor), 1e-10),
        check_below("tadpole: Jacobi change (Fortran Dormand-Prince, Julia Vern9)",
            fr["tadpole_jacobi_drift_dopri5"], vdrift_tad, 1e-10),
        check_below("horseshoe: Jacobi change (Fortran Dormand-Prince, Julia Vern9)",
            fr["horseshoe_jacobi_drift_dopri5"], vdrift_hor, 1e-10),
        check_agree("tadpole x, y at all $(size(F_tad, 1)) saved times (RK4)",
            maximum(abs.(F_tad[:, 2:3] .- J_tad[:, 2:3])), 1e-9),
        check_agree("horseshoe x, y at all $(size(F_hor, 1)) saved times (RK4)",
            maximum(abs.(F_hor[:, 2:3] .- J_hor[:, 2:3])), 1e-9),
        check_true("tadpole stays between Jupiter and L3 on the L4 side",
            0 < minimum(phi(J_tad)) && maximum(phi(J_tad)) < 180 &&
            0 < fr["tadpole_phi_min"] && fr["tadpole_phi_max"] < 180;
            expected="0 < phi < 180 deg",
            fortran=@sprintf("%.1f to %.1f deg", fr["tadpole_phi_min"], fr["tadpole_phi_max"]),
            julia=@sprintf("%.1f to %.1f deg", minimum(phi(J_tad)), maximum(phi(J_tad)))),
        check_true("horseshoe goes round L3, turns back before Jupiter both ways",
            5 < minimum(phi(J_hor)) < 60 && 300 < maximum(phi(J_hor)) < 355 &&
            5 < fr["horseshoe_phi_min"] < 60 && 300 < fr["horseshoe_phi_max"] < 355;
            expected="turning points in (5, 60) and (300, 355) deg",
            fortran=@sprintf("%.1f to %.1f deg", fr["horseshoe_phi_min"], fr["horseshoe_phi_max"]),
            julia=@sprintf("%.1f to %.1f deg", minimum(phi(J_hor)), maximum(phi(J_hor)))),
        check_abs("Routh's critical mass ratio", mu_routh_exact, fr["mu_routh"], mu_routh, 1e-12),
        check_below("mu = 0.037: largest growth of a 1e-8 push, t up to 1000",
            fr["stable_amplification"], amp, 100.0),
        check_below("mu = 0.037: late peak / early peak (no secular growth)",
            fr["stable_amp_second_half"] / fr["stable_amp_first_half"], halves[2] / halves[1], 1.1),
        check_rel("mu = 0.040: growth rate against Re(lambda)", rate_th, fr["growth_rate_fit"], rate, 0.02),
    ]
    ok = write_checks("restricted_three_body", checks)

    if MAKE_PLOTS
        make_plots(mu, L, C, F_tad, J_tad, F_hor, J_hor, t1, d1, t2, d2, rate_th)
    end
    if MAKE_ANIMATIONS
        make_animation(mu, L, J_tad, J_hor)
    end
    return ok
end

function primaries!(p, mu; ms=1.0)
    scatter!(p, [-mu], [0.0], ms=8ms, c=:gold, msw=0, label="Sun")
    scatter!(p, [1 - mu], [0.0], ms=4ms, c=:sienna, msw=0, label="Jupiter")
end

function lpoints!(p, L; labels=true)
    scatter!(p, first.(L), last.(L), m=:x, ms=5, c=:black, label=labels ? "L1 to L5" : "")
end

function make_plots(mu, L, C, F_tad, J_tad, F_hor, J_hor, t1, d1, t2, d2, rate_th)
    # zero-velocity curves: 2 Omega(x, y) = C at the Jacobi constants of L1, L2, L3, L4
    xs = range(-1.5, 1.5, length=601)
    ys = range(-1.5, 1.5, length=601)
    Z = [min(2 * omega(x, y, mu), 3.2) for y in ys, x in xs]
    levels = sort(C[1:4])
    p1 = contour(xs, ys, Z, levels=levels, c=:viridis, lw=1.5, colorbar=false, aspect_ratio=:equal,
        xlims=(-1.5, 1.5), ylims=(-1.5, 1.5), title="Zero-velocity curves, Sun-Jupiter",
        xlabel="x", ylabel="y", legend=:bottomleft)
    primaries!(p1, mu)
    lpoints!(p1, L)
    xz = range(0.85, 1.15, length=401)
    yz = range(-0.15, 0.15, length=401)
    Zz = [min(2 * omega(x, y, mu), 3.2) for y in yz, x in xz]
    p2 = contour(xz, yz, Zz, levels=levels, c=:viridis, lw=1.5, colorbar=false, aspect_ratio=:equal,
        xlims=(0.85, 1.15), ylims=(-0.15, 0.15), title="Near Jupiter: L1 and L2", xlabel="x", ylabel="y",
        legend=false)
    scatter!(p2, [1 - mu], [0.0], ms=4, c=:sienna, msw=0)
    lpoints!(p2, L[1:2])
    savefig(plot(p1, p2, layout=(1, 2), size=(1100, 520), margin=4Plots.mm),
        plot_path("p04-restricted-three-body-zero-velocity.png"))

    # tadpole and horseshoe in the rotating frame
    p3 = plot(aspect_ratio=:equal, xlims=(-1.25, 1.25), ylims=(-1.25, 1.25), xlabel="x", ylabel="y",
        title="Tadpole and horseshoe orbits (rotating frame)", legend=:bottomleft)
    plot!(p3, J_hor[:, 2], J_hor[:, 3], c=:orangered, lw=0.8, label="horseshoe (Julia)")
    plot!(p3, J_tad[:, 2], J_tad[:, 3], c=:steelblue, lw=0.8, label="tadpole (Julia)")
    scatter!(p3, F_hor[1:400:end, 2], F_hor[1:400:end, 3], ms=2, c=:darkred, msw=0, label="Fortran points")
    scatter!(p3, F_tad[1:150:end, 2], F_tad[1:150:end, 3], ms=2, c=:navy, msw=0, label="")
    primaries!(p3, mu)
    lpoints!(p3, L)
    savefig(plot(p3, size=(650, 650)), plot_path("p04-restricted-three-body-orbits.png"))

    # growth of a push at L4 just below and just above Routh's value
    iend = something(findfirst(>=(0.05), d2), length(d2))
    p4 = plot(t1[1:iend], log10.(d1[1:iend]), c=:steelblue, label="mu = 0.037 (stable)",
        xlabel="t (one Jupiter orbit = 2 pi)", ylabel="log10 of displacement from L4",
        title="A push of 1e-8 at L4, below and above Routh's mass ratio", legend=:topleft)
    plot!(p4, t2[1:iend], log10.(d2[1:iend]), c=:orangered, label="mu = 0.040 (unstable)")
    tt = range(0, t2[iend], length=50)
    plot!(p4, tt, log10(1e-8) .+ rate_th .* tt ./ log(10), c=:black, ls=:dash,
        label=@sprintf("slope Re(lambda) = %.4f", rate_th))
    savefig(plot(p4, size=(800, 450), margin=4Plots.mm), plot_path("p04-restricted-three-body-routh.png"))
end

function make_animation(mu, L, J_tad, J_hor)
    nf = 120
    ih = round.(Int, range(1, size(J_hor, 1), length=nf))
    it = round.(Int, range(1, size(J_tad, 1), length=nf))
    anim = @animate for k in 1:nf
        p = plot(aspect_ratio=:equal, xlims=(-1.25, 1.25), ylims=(-1.25, 1.25), legend=false,
            title=@sprintf("Rotating frame, t = %.0f", J_hor[ih[k], 1]), size=(500, 500), axis=false, grid=false)
        plot!(p, J_hor[1:ih[k], 2], J_hor[1:ih[k], 3], c=:orangered, lw=0.6, alpha=0.7)
        kt = min(it[k], round(Int, size(J_tad, 1) * k / nf))
        plot!(p, J_tad[1:it[k], 2], J_tad[1:it[k], 3], c=:steelblue, lw=0.6, alpha=0.7)
        scatter!(p, [J_hor[ih[k], 2]], [J_hor[ih[k], 3]], ms=5, c=:orangered, msw=0)
        scatter!(p, [J_tad[it[k], 2]], [J_tad[it[k], 3]], ms=5, c=:steelblue, msw=0)
        scatter!(p, [-mu], [0.0], ms=9, c=:gold, msw=0)
        scatter!(p, [1 - mu], [0.0], ms=5, c=:sienna, msw=0)
        scatter!(p, first.(L), last.(L), m=:x, ms=4, c=:black)
    end
    gif(anim, anim_path("p04-restricted-three-body.gif"), fps=20)
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
