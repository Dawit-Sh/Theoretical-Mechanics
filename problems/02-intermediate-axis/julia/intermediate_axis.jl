# The intermediate axis flip (Dzhanibekov effect).
# 1. The shared RK4 on Euler's equations plus the attitude matrix, step for step
#    the same run as the Fortran program.
# 2. DifferentialEquations.jl (Vern9, tolerance 1e-13) as an independent solution.
# Both against the exact solution in Jacobi elliptic functions.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf, LinearAlgebra

const I1 = 1.0
const I2 = 2.0
const I3 = 3.0
const H = 1e-3

# y[1:3] = omega (body frame), y[4:12] = columns of R (body axes in the lab).
function rhs(t, y)
    SVector(
        (I2 - I3) / I1 * y[2] * y[3],
        (I3 - I1) / I2 * y[3] * y[1],
        (I1 - I2) / I3 * y[1] * y[2],
        y[3] * y[7] - y[2] * y[10], y[3] * y[8] - y[2] * y[11], y[3] * y[9] - y[2] * y[12],
        -y[3] * y[4] + y[1] * y[10], -y[3] * y[5] + y[1] * y[11], -y[3] * y[6] + y[1] * y[12],
        y[2] * y[4] - y[1] * y[7], y[2] * y[5] - y[1] * y[8], y[2] * y[6] - y[1] * y[9])
end

energy(w) = (I1 * w[1]^2 + I2 * w[2]^2 + I3 * w[3]^2) / 2
msq(w) = (I1 * w[1])^2 + (I2 * w[2])^2 + (I3 * w[3])^2
l_lab(y) = I1 * y[1] * y[4:6] + I2 * y[2] * y[7:9] + I3 * y[3] * y[10:12]

"""Exact solution for a start at omega = (0, w2, w3) (case M^2 > 2 E I2)."""
function exact_solution(w)
    e, m2 = energy(w), msq(w)
    amp = (sqrt((2e * I3 - m2) / (I1 * (I3 - I1))), sqrt((2e * I3 - m2) / (I2 * (I3 - I2))),
        sqrt((m2 - 2e * I1) / (I3 * (I3 - I1))))
    rate = sqrt((I3 - I2) * (m2 - 2e * I1) / (I1 * I2 * I3))
    m = (I2 - I1) * (2e * I3 - m2) / ((I3 - I2) * (m2 - 2e * I1))
    K = ellipk(m)
    function omega(t)
        sn, cn, dn = jacobi_sncndn(rate * t + K, m)
        SVector(amp[1] * cn, amp[2] * sn, amp[3] * dn)
    end
    return (; omega, rate, m, K, period=4K / rate)
end

start(w3) = SVector(0.0, 1.0, w3, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)

"""The Fortran main run: RK4, three periods, every 50th step saved."""
function rk4_main()
    y = start(0.05)
    ex = exact_solution(y[1:3])
    n = round(Int, 3 * ex.period / H)
    rows = [[0.0; y]]
    t = 0.0
    for i in 1:n
        y = rk4_step(rhs, t, y, H)
        t = i * H
        i % 50 == 0 && push!(rows, [t; y])
    end
    return permutedims(reduce(hcat, rows))
end

"""DifferentialEquations.jl run over `nper` periods; downward zero crossings of omega2."""
function diffeq_run(w3, nper)
    y0 = start(w3)
    ex = exact_solution(y0[1:3])
    prob = ODEProblem((y, p, t) -> rhs(t, y), y0, (0.0, nper * ex.period))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, maxiters=10^7)
    crossings = Float64[]
    for k in 2:length(sol.t)
        if sol.u[k-1][2] > 0 && sol.u[k][2] <= 0
            push!(crossings, bisect(t -> sol(t)[2], sol.t[k-1], sol.t[k], 1e-15))
        end
    end
    return (; sol, ex, crossings)
end

function main()
    fr = fortran_results("intermediate_axis")
    checks = Check[]

    # main run
    d = diffeq_run(0.05, 3)
    ex = d.ex
    ts = range(0, 3 * ex.period, length=3001)
    err_w = maximum(maximum(abs.(d.sol(t)[1:3] - ex.omega(t))) for t in ts)
    e0, m0, l0 = energy(start(0.05)), msq(start(0.05)), l_lab(start(0.05))
    de = maximum(abs(energy(u) - e0) / e0 for u in d.sol.u)
    dm = maximum(abs(msq(u) - m0) / m0 for u in d.sol.u)
    dl = maximum(maximum(abs.(l_lab(u) - l0)) for u in d.sol.u)
    orth(u) = (R = reshape(collect(u[4:12]), 3, 3); maximum(abs.(R' * R - [1 0 0; 0 1 0; 0 0 1])))
    dorth = maximum(orth(u) for u in d.sol.u)
    period = (d.crossings[end] - d.crossings[1]) / (length(d.crossings) - 1)
    tflip = 2 * d.crossings[1]

    push!(checks, check_below("omega(t) against the Jacobi elliptic solution", fr["err_omega"], err_w, 1e-10))
    push!(checks, check_rel("flip period against 4 K(m) / rate", ex.period, fr["period"], period, 1e-10))
    push!(checks, check_rel("time of one flip against 2 K(m) / rate", ex.period / 2, fr["flip_time"], tflip, 1e-10))
    push!(checks, check_below("largest relative change in the energy", fr["drift_energy"], de, 1e-11))
    push!(checks, check_below("largest relative change in the size of L squared", fr["drift_msq"], dm, 1e-11))
    push!(checks, check_below("L in the lab frame, largest change", fr["drift_l_lab"], dl, 1e-9))
    push!(checks, check_below("attitude matrix stays a rotation", fr["orth_err"], dorth, 1e-9))
    push!(checks, check_agree("m, K(m) and the period from both languages",
        maximum(abs.([fr["m"] - ex.m, fr["K"] - ex.K, fr["period_exact"] - ex.period])), 1e-13))

    J = rk4_main()
    F = fortran_csv("intermediate_axis_rk4.csv")
    push!(checks, check_agree("RK4 omega and R at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2:end] - J[:, 2:end])), 1e-10))

    # period against the small spin about axis 3
    S = fortran_csv("intermediate_axis_sweep.csv")
    sweep_j = Float64[]
    worst_f = worst_j = 0.0
    for k in axes(S, 1)
        ds = diffeq_run(S[k, 1], 1.5)
        pj = ds.crossings[2] - ds.crossings[1]
        push!(sweep_j, pj)
        worst_f = max(worst_f, abs(S[k, 3] - ds.ex.period) / ds.ex.period)
        worst_j = max(worst_j, abs(pj - ds.ex.period) / ds.ex.period)
    end
    push!(checks, check_below("sweep of $(size(S, 1)) small spins (0.2 to 0.001): worst relative period error",
        worst_f, worst_j, 1e-9))

    ok = write_checks("intermediate_axis", checks)

    if MAKE_PLOTS
        tt = range(0, 3 * ex.period, length=1500)
        W = reduce(hcat, ex.omega.(tt))
        p = plot(size=(1000, 480), xlabel="t", ylabel="omega (body frame)",
            title="Spun about the middle axis: omega2 flips sign again and again", legend=:outerright)
        for (k, c) in zip(1:3, (:steelblue, :orangered, :seagreen))
            plot!(p, tt, W[k, :], lw=3, c=c, alpha=0.35, label="omega$k exact (Jacobi sn, cn, dn)")
            scatter!(p, F[1:10:end, 1], F[1:10:end, k+1], ms=2.5, c=c, label="omega$k Fortran RK4")
        end
        savefig(p, plot_path("p02-intermediate-axis-omega.png"))

        # Polhodes: the body-frame direction of L for several starts of equal |L|, on the
        # unit sphere, projected by hand (orthographic) so the far side can be drawn faint.
        az, el = deg2rad(38), deg2rad(24)
        dview = SVector(cos(el) * cos(az), cos(el) * sin(az), sin(el))
        pr(v) = (-sin(az) * v[1] + cos(az) * v[2], -sin(el) * (cos(az) * v[1] + sin(az) * v[2]) + cos(el) * v[3])
        function sphere_curve!(p, P, c, lw; ls=:solid)
            front = [dot(q, dview) >= 0 for q in P]
            for (keep, alpha) in ((front, 1.0), (.!front, 0.22))
                xy = [k ? pr(q) : (NaN, NaN) for (q, k) in zip(P, keep)]
                plot!(p, first.(xy), last.(xy), c=c, lw=lw, alpha=alpha, ls=ls)
            end
        end
        p = plot(size=(620, 600), aspect_ratio=:equal, legend=false, grid=false, showaxis=false, ticks=false,
            xlims=(-1.25, 1.25), ylims=(-1.25, 1.25), title="Polhodes: L seen from the body (I1 < I2 < I3)")
        plot!(p, cos.(range(0, 2pi, length=200)), sin.(range(0, 2pi, length=200)), c=:gray60, lw=1)
        # The separatrices are the two great circles L3 = +-sqrt(I3(I2-I1)/(I1(I3-I2))) L1,
        # which cross at +-e2. A start (cos a, 0, sin a) circles axis 1 when tan a is below
        # that slope and axis 3 when above.
        slope = sqrt(I3 * (I2 - I1) / (I1 * (I3 - I2)))
        asep = atan(slope)
        for s in (slope, -slope)
            u = normalize(SVector(1.0, 0.0, s))
            v = SVector(0.0, 1.0, 0.0)
            sphere_curve!(p, [cos(t) * u + sin(t) * v for t in range(0, 2pi, length=400)], :black, 1.5; ls=:dash)
        end
        for a in vcat(asep .* [0.25, 0.55, 0.85], asep .+ (pi / 2 - asep) .* [0.2, 0.5, 0.8])
            L0 = SVector(cos(a), 0.0, sin(a))
            y = SVector(L0[1] / I1, L0[2] / I2, L0[3] / I3, 1.0, 0, 0, 0, 1.0, 0, 0, 0, 1.0)
            pts = [SVector(y[1] * I1, y[2] * I2, y[3] * I3)]
            for i in 1:4000
                y = rk4_step(rhs, 0.0, y, 0.01)
                push!(pts, SVector(y[1] * I1, y[2] * I2, y[3] * I3))
            end
            c = a < asep ? :steelblue : :seagreen
            sphere_curve!(p, pts, c, 1.8)
            sphere_curve!(p, [-q for q in pts], c, 1.8)
        end
        Lm = [normalize(SVector(r[2] * I1, r[3] * I2, r[4] * I3)) for r in eachrow(J)]
        sphere_curve!(p, Lm, :orangered, 2.8)
        for (k, e) in enumerate((SVector(1.0, 0, 0), SVector(0, 1.0, 0), SVector(0, 0, 1.0)))
            for sg in (1, -1)
                q = sg * e
                fr = dot(q, dview) >= 0
                scatter!(p, [pr(q)[1]], [pr(q)[2]], ms=5, c=(fr ? :black : :gray75), msw=0)
                fr && annotate!(p, pr(1.12q)..., text((sg > 0 ? "+" : "-") * "e$k", 10, :black))
            end
        end
        savefig(p, plot_path("p02-intermediate-axis-polhodes.png"))

        p = plot(S[:, 1], S[:, 2], xscale=:log10, lw=3, c=:gray70, label="exact 4K(m)/rate",
            xlabel="small spin about axis 3 at the start", ylabel="flip period",
            title="Closer to the middle axis, the longer between flips (log growth)", size=(800, 480))
        scatter!(p, S[:, 1], S[:, 3], ms=6, c=:steelblue, label="Fortran RK4")
        scatter!(p, S[:, 1], sweep_j, ms=3, c=:orangered, label="Julia Vern9")
        savefig(p, plot_path("p02-intermediate-axis-period.png"))
    end

    if MAKE_ANIMATIONS
        # A flat plate with sides sqrt(2) (along e1) and 1 (along e2) has I = (1, 2, 3) up to
        # scale. It is drawn with a fixed camera whose vertical is the constant L, so the spin
        # about the middle axis shows as a turn about the vertical, and each flip turns the
        # gold handle (along +e2) from up to down. Projected by hand, painter's order.
        idx = round.(Int, range(1, findlast(J[:, 1] .<= 1.6 * ex.period), length=160))
        Lhat = normalize(l_lab(start(0.05)))
        xh = normalize(cross(Lhat, SVector(0.0, 0.0, 1.0)))
        yh = cross(Lhat, xh)
        az, el = deg2rad(25), deg2rad(18)
        function proj(v)
            X, Y, Z = dot(v, xh), dot(v, yh), dot(v, Lhat)
            sx = -sin(az) * X + cos(az) * Y
            sy = -sin(el) * (cos(az) * X + sin(az) * Y) + cos(el) * Z
            depth = cos(el) * (cos(az) * X + sin(az) * Y) + sin(el) * Z
            return sx, sy, depth
        end
        anim = @animate for i in idx
            R = reshape(J[i, 5:13], 3, 3)
            e1, e2 = SVector{3}(R[:, 1]) * sqrt(2) / 2, SVector{3}(R[:, 2]) / 2
            items = []
            for (sgn, c) in ((1, :orangered), (-1, :steelblue))
                P = [proj(q) for q in (-e1, e1, e1 + sgn * e2, -e1 + sgn * e2)]
                push!(items, (sum(last.(P)) / 4, :shape, first.(P), getindex.(P, 2), c))
            end
            h = [proj(q) for q in (e2, 2.2 * e2)]
            push!(items, (sum(last.(h)) / 2, :handle, first.(h), getindex.(h, 2), :gold))
            p = plot(xlims=(-1.25, 1.25), ylims=(-1.3, 1.45), aspect_ratio=:equal, size=(480, 520),
                legend=false, grid=false, showaxis=false, ticks=false, titlefontsize=11,
                title=@sprintf("Spin about the middle axis   t = %.1f", J[i, 1]))
            Lp = [proj(q) for q in (-1.3 * Lhat, 1.35 * Lhat)]
            plot!(p, first.(Lp), getindex.(Lp, 2), c=:gray55, lw=1.5, ls=:dash)
            annotate!(p, Lp[2][1] + 0.08, Lp[2][2], text("L", 10, :gray40, :left))
            for it in sort(items, by=first)
                if it[2] == :shape
                    plot!(p, Shape(it[3], it[4]), fillcolor=it[5], fillalpha=0.9, linecolor=:black, lw=1.5)
                else
                    plot!(p, it[3], it[4], c=it[5], lw=7)
                    scatter!(p, [it[3][2]], [it[4][2]], ms=6, c=it[5], msc=:black)
                end
            end
        end
        gif(anim, anim_path("p02-intermediate-axis.gif"), fps=25)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
