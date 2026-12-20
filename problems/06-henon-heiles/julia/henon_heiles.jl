# Henon-Heiles: Poincare sections and Lyapunov exponents (see the README).
# The shared Yoshida 4 and RK4 repeat the Fortran runs operation for operation
# (the force is a polynomial, so even the chaotic runs agree bit for bit).
# DifferentialEquations.jl (Vern9 with an event for the section) is the second solution.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const ENERGIES = (1 / 12, 1 / 8, 1 / 6)
const H = 0.01
const TSEC = 1500.0
const NORB = 25
const Y_REG, Y_CHA, E_LE = 0.1, -0.1, 1 / 6
const TLE = 10000.0

accel(q) = SVector(-q[1] - 2 * q[1] * q[2], -q[2] - q[1]^2 + q[2]^2)
energy(q, v) = (v[1]^2 + v[2]^2) / 2 + (q[1]^2 + q[2]^2) / 2 + q[1]^2 * q[2] - q[2]^3 / 3

function rhs_tangent(t, u)
    SVector(u[3], u[4],
        -u[1] - 2 * u[1] * u[2],
        -u[2] - u[1]^2 + u[2]^2,
        u[7], u[8],
        -(1 + 2 * u[2]) * u[5] - 2 * u[1] * u[6],
        -2 * u[1] * u[5] - (1 - 2 * u[2]) * u[6])
end

hermite(s, ya, da, yb, db, h) = (2 * s^3 - 3 * s^2 + 1) * ya + (s^3 - 2 * s^2 + s) * h * da +
                                (-2 * s^3 + 3 * s^2) * yb + (s^3 - s^2) * h * db

function hermite_root(ya, da, yb, db, h)
    a, b = 0.0, 1.0
    for _ in 1:60
        s = (a + b) / 2
        if hermite(s, ya, da, yb, db, h) < 0
            a = s
        else
            b = s
        end
    end
    return (a + b) / 2
end

start(e, y0) = SVector(0.0, y0, sqrt(2 * e - y0^2 + 2 * y0^3 / 3), 0.0)

"""Yoshida 4 run from (0, y0); returns section rows (t, y, py) and the largest energy error."""
function section_orbit(e, y0; tmax=TSEC, h=H)
    u = start(e, y0)
    q, v = u[SVector(1, 2)], u[SVector(3, 4)]
    e0 = energy(q, v)
    drift = 0.0
    rows = NTuple{3,Float64}[]
    for i in 1:round(Int, tmax / h)
        qo, vo = q, v
        q, v = yoshida4_step(accel, q, v, h)
        i % 10 == 0 && (drift = max(drift, abs(energy(q, v) - e0) / e0))
        if qo[1] < 0 && q[1] >= 0
            ao, an = accel(qo), accel(q)
            s = hermite_root(qo[1], vo[1], q[1], v[1], h)
            push!(rows, ((i - 1 + s) * h, hermite(s, qo[2], vo[2], q[2], v[2], h),
                hermite(s, vo[2], ao[2], v[2], an[2], h)))
        end
    end
    return rows, drift
end

"""Benettin's method with the shared RK4, as in the Fortran."""
function benettin(y0)
    w = vcat(start(E_LE, y0), SVector(1.0, 0.0, 0.0, 0.0))
    sumlog = 0.0
    n = round(Int, TLE / H)
    lam1000 = 0.0
    lam_t = Float64[]
    for j in 1:n
        w = rk4_step(rhs_tangent, (j - 1) * H, w, H)
        if j % 100 == 0
            nrm = sqrt(w[5]^2 + w[6]^2 + w[7]^2 + w[8]^2)
            sumlog += log(nrm)
            w = SVector(w[1], w[2], w[3], w[4], w[5] / nrm, w[6] / nrm, w[7] / nrm, w[8] / nrm)
            j % 1000 == 0 && push!(lam_t, sumlog / (j * H))
            j == n ÷ 10 && (lam1000 = sumlog / (j * H))
        end
    end
    return lam1000, sumlog / (n * H), lam_t
end

"""The section of one orbit with Vern9 and an event at x = 0 (upward)."""
function vern9_section(e, y0, tmax)
    pts = Tuple{Float64,Float64,Float64}[]
    f(u, p, t) = SVector(u[3], u[4], accel(u)...)
    cb = ContinuousCallback((u, t, integ) -> u[1],
        integ -> push!(pts, (integ.t, integ.u[2], integ.u[4])), nothing; save_positions=(false, false))
    prob = ODEProblem(f, start(e, y0), (0.0, tmax))
    sol = solve(prob, Vern9(); reltol=1e-12, abstol=1e-12, callback=cb, saveat=1.0)
    drift = maximum(abs(energy(u[SVector(1, 2)], u[SVector(3, 4)]) - e) / e for u in sol.u)
    return pts, drift
end

function main()
    # ---- sections
    rows = Vector{Float64}[]
    drift = zeros(3)
    first_orbit = Tuple{Float64,Float64,Float64}[]
    for (ie, e) in enumerate(ENERGIES)
        vme(y) = y^2 / 2 - y^3 / 3 - e
        ylo = bisect(vme, -1.0, -0.01, 1e-14)   # brackets as in the Fortran (see there)
        yhi = bisect(vme, 0.01, 1.0, 1e-14)
        for k in 1:NORB
            y0 = ylo + (yhi - ylo) * (k - 0.5) / NORB
            pts, d = section_orbit(e, y0)
            drift[ie] = max(drift[ie], d)
            ie == 1 && k == 1 && (first_orbit = pts)
            for p in pts
                push!(rows, [ie, k, p...])
            end
        end
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("henon_heiles_section.csv", "energy_index,orbit,t,y,py", J)
    F = fortran_csv("henon_heiles_section.csv")
    fr = fortran_results("henon_heiles")

    # ---- Lyapunov
    lr1, lr2, lr_t = benettin(Y_REG)
    lc1, lc2, lc_t = benettin(Y_CHA)
    FL = fortran_csv("henon_heiles_lyapunov.csv")

    # ---- DifferentialEquations: the first orbit at E = 1/12 again, section by event
    e1 = ENERGIES[1]
    vme1(y) = y^2 / 2 - y^3 / 3 - e1
    ylo1 = bisect(vme1, -1.0, -0.01, 1e-14)
    yhi1 = bisect(vme1, 0.01, 1.0, 1e-14)
    y01 = ylo1 + (yhi1 - ylo1) * 0.5 / NORB
    vpts, vdrift = vern9_section(e1, y01, 320.0)
    half, _ = section_orbit(e1, y01; tmax=320.0, h=H / 2)
    nc = min(50, length(vpts), length(first_orbit), length(half))
    secgap(a) = maximum(max(abs(vpts[i][2] - a[i][2]), abs(vpts[i][3] - a[i][3])) for i in 1:nc)
    vgap, vgap_half = secgap(first_orbit), secgap(half)

    same_rows = size(F) == size(J)
    secdiff = same_rows ? maximum(abs.(F .- J)) : Inf
    checks = [
        check_below("Yoshida 4, E = 1/12: largest relative energy error", fr["energy_drift_1"], drift[1], 1e-7),
        check_below("Yoshida 4, E = 1/8: largest relative energy error", fr["energy_drift_2"], drift[2], 1e-7),
        check_below("Yoshida 4, E = 1/6: largest relative energy error", fr["energy_drift_3"], drift[3], 1e-7),
        check_true("same number of section points", same_rows;
            expected="Fortran = Julia", fortran=string(size(F, 1)), julia=string(size(J, 1))),
        check_agree("all section points (t, y, py), 75 orbits", secdiff, 1e-12),
        check_below("regular orbit (y0 = 0.1): lambda at t = 10^4", abs(fr["lambda_regular_10000"]), abs(lr2), 5e-3;
            expected_text="near 0: at most 5.0e-03"),
        check_below("regular orbit: lambda(10^4) / lambda(10^3), dying away",
            abs(fr["lambda_regular_10000"] / fr["lambda_regular_1000"]), abs(lr2 / lr1), 0.3),
        check_above("chaotic orbit (y0 = -0.1): lambda at t = 10^4", fr["lambda_chaotic_10000"], lc2, 0.02),
        check_above("chaotic orbit: lambda(10^4) / lambda(10^3), not dying away",
            fr["lambda_chaotic_10000"] / fr["lambda_chaotic_1000"], lc2 / lc1, 0.5),
        check_agree("running Lyapunov estimates, both orbits, every 10 time units",
            maximum(abs.(FL[:, 2:3] .- hcat(lr_t, lc_t))), 1e-12),
        check_true("Vern9 with an event: first $nc section points against Yoshida 4, h = 0.01 (Julia only)",
            vgap <= 1e-6; expected="agree", julia=@sprintf("largest difference %.1e", vgap),
            tolerance="absolute 1.0e-06"),
        check_true("the difference is Yoshida's h^4 error: h = 0.01 against h = 0.005 (Julia only)",
            10 <= vgap / vgap_half <= 22; expected="ratio 16", julia=@sprintf("%.2f", vgap / vgap_half),
            tolerance="10 to 22"),
        check_true("Vern9: largest relative energy error (Julia only)", vdrift <= 1e-10;
            expected="at most 1.0e-10", julia=@sprintf("%.1e", vdrift)),
    ]
    ok = write_checks("henon_heiles", checks)

    if MAKE_PLOTS
        make_plots(J, lr_t, lc_t)
    end
    if MAKE_ANIMATIONS
        make_animation()
    end
    return ok
end

function make_plots(J, lr_t, lc_t)
    panels = []
    titles = ("E = 1/12", "E = 1/8", "E = 1/6")
    for ie in 1:3
        sel = J[:, 1] .== ie
        p = scatter(J[sel, 4], J[sel, 5], ms=1.0, msw=0, marker_z=J[sel, 2], c=:turbo, colorbar=false,
            legend=false, xlabel="y", ylabel="p_y", title=titles[ie], xlims=(-0.55, 1.05), ylims=(-0.55, 0.55))
        if ie == 3
            reg, _ = section_orbit(E_LE, Y_REG)
            cha, _ = section_orbit(E_LE, Y_CHA)
            scatter!(p, [r[2] for r in cha], [r[3] for r in cha], ms=1.6, msw=0, c=:black)
            scatter!(p, [r[2] for r in reg], [r[3] for r in reg], ms=2.2, msw=0, c=:red)
        end
        push!(panels, p)
    end
    savefig(plot(panels..., layout=(1, 3), size=(1350, 470), margin=5Plots.mm),
        plot_path("p06-henon-heiles-sections.png"))

    t = 10.0 .* (1:length(lr_t))
    p = plot(t, abs.(lr_t), xscale=:log10, yscale=:log10, c=:red, lw=2, label="regular orbit (red island)",
        xlabel="t", ylabel="running estimate of lambda", title="Largest Lyapunov exponent, E = 1/6",
        legend=:bottomleft, ylims=(1e-6, 1))
    plot!(p, t, lc_t, c=:black, lw=2, label=@sprintf("chaotic orbit, lambda -> %.3f", lc_t[end]))
    plot!(p, t, log.(t) ./ t, c=:gray, ls=:dash, label="ln(t) / t (a tangent vector growing like t)")
    savefig(plot(p, size=(750, 480), margin=4Plots.mm), plot_path("p06-henon-heiles-lyapunov.png"))
end

function make_animation()
    # the chaotic orbit in the (x, y) plane, inside the triangle where V <= 1/6
    u = start(E_LE, Y_CHA)
    q, v = u[SVector(1, 2)], u[SVector(3, 4)]
    path = [q]
    for i in 1:30000
        q, v = yoshida4_step(accel, q, v, H)
        i % 10 == 0 && push!(path, q)
    end
    xs, ys = first.(path), last.(path)
    gx = range(-1.1, 1.1, length=200)
    gy = range(-0.7, 1.1, length=200)
    V = [x^2 / 2 + y^2 / 2 + x^2 * y - y^3 / 3 for y in gy, x in gx]
    nf = 120
    idx = round.(Int, range(2, length(path), length=nf))
    anim = @animate for k in idx
        p = contour(gx, gy, V, levels=[1 / 12, 1 / 8, 1 / 6], c=:grays, colorbar=false, aspect_ratio=:equal,
            legend=false, xlims=(-1.1, 1.1), ylims=(-0.7, 1.1), size=(480, 420),
            title=@sprintf("A chaotic orbit at E = 1/6, t = %.0f", 0.1 * (k - 1)))
        lo = max(1, k - 150)
        plot!(p, xs[lo:k], ys[lo:k], c=:orangered, lw=1)
        scatter!(p, [xs[k]], [ys[k]], c=:black, ms=4, msw=0)
    end
    gif(anim, anim_path("p06-henon-heiles.gif"), fps=20)
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
