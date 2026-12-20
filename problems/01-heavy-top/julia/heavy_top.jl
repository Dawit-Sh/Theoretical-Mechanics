# Heavy symmetric top (Lagrange's top).
# 1. The shared hand-written RK4, step for step the same run as the Fortran program.
# 2. DifferentialEquations.jl (Vern9, tolerance 1e-13) as an independent solution.
# Both are checked against the exact theory: the cubic's roots bound cos(theta),
# the nutation period is 4 K(m) / sqrt(beta (u3 - u1)), and the mean precession
# rate is a quadrature over one nutation period.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const I1 = 1.0
const I3 = 0.4
const MGL = 1.0
const THETA0 = pi / 3
const H = 2e-4

# State y = (theta, phi, psi, theta', phi', psi'), same arithmetic order as the Fortran.
function rhs(t, y)
    s = sin(y[1])
    c = cos(y[1])
    w3 = y[6] + y[5] * c
    thdd = y[5]^2 * s * c - (I3 / I1) * w3 * y[5] * s + (MGL / I1) * s
    phdd = y[4] * ((I3 / I1) * w3 - 2 * y[5] * c) / s
    psdd = -phdd * c + y[5] * y[4] * s
    return SVector(y[4], y[5], y[6], thdd, phdd, psdd)
end

function invariants(y)
    s, c = sin(y[1]), cos(y[1])
    w3 = y[6] + y[5] * c
    e = I1 * (y[4]^2 + (y[5] * s)^2) / 2 + I3 * w3^2 / 2 + MGL * c
    pphi = I1 * y[5] * s^2 + I3 * w3 * c
    ppsi = I3 * w3
    return e, pphi, ppsi
end

"""Cubic f(u) = (1 - u^2)(alpha - beta u) - (b - a u)^2 for the motion started at y."""
function cubic(y)
    e, pphi, ppsi = invariants(y)
    a = ppsi / I1
    b = pphi / I1
    alpha = 2 * (e - ppsi^2 / (2 * I3)) / I1
    beta = 2 * MGL / I1
    f(u) = (1 - u^2) * (alpha - beta * u) - (b - a * u)^2
    # stationary points bracket the three roots
    c3, c2, c1 = beta, -alpha - a^2, 2 * a * b - beta
    disc = sqrt(c2^2 - 3 * c3 * c1)
    d1 = (-c2 - disc) / (3 * c3)
    d2 = (-c2 + disc) / (3 * c3)
    r1 = bisect(f, max(-1.0, d1 - 4), d1, 1e-16)
    r2 = bisect(f, d1, d2, 1e-16)
    r3 = bisect(f, max(1.0, d2), 1e6, 1e-14)
    return (; a, b, alpha, beta, f, r1, r2, r3)
end

"""Exact nutation period and mean precession rate from the cubic."""
function exact(cb)
    m = (cb.r2 - cb.r1) / (cb.r3 - cb.r1)
    tn = 4 * ellipk(m) / sqrt(cb.beta * (cb.r3 - cb.r1))
    g(s) = (u = cb.r1 + (cb.r2 - cb.r1) * sin(s)^2; (cb.b - cb.a * u) / (1 - u^2) / sqrt(cb.beta * (cb.r3 - u)))
    dphi = 4 * simpson(g, 0.0, pi / 2, 4000)
    return tn, dphi / tn
end

hermite(s, ya, da, yb, db, h) = (2s^3 - 3s^2 + 1) * ya + (s^3 - 2s^2 + s) * h * da +
                                (-2s^3 + 3s^2) * yb + (s^3 - s^2) * h * db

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

initial(w3, phd0) = SVector(THETA0, 0.0, 0.0, 0.0, phd0, w3 - phd0 * cos(THETA0))

"""The same RK4 run as the Fortran program: returns saved rows (every 20th step)."""
function rk4_run(w3, phd0, nper)
    y = initial(w3, phd0)
    cb = cubic(y)
    tn, _ = exact(cb)
    nsteps = round(Int, nper * tn / H) + round(Int, 0.25 * tn / H)
    rows = [[0.0; y]]
    t = 0.0
    for i in 1:nsteps
        y = rk4_step(rhs, t, y, H)
        t = i * H
        i % 20 == 0 && push!(rows, [t; y])
    end
    return permutedims(reduce(hcat, rows))
end

"""DifferentialEquations.jl run: turning points of theta from the dense solution."""
function diffeq_run(w3, phd0, nper)
    y0 = initial(w3, phd0)
    cb = cubic(y0)
    tn, _ = exact(cb)
    prob = ODEProblem((y, p, t) -> rhs(t, y), y0, (0.0, (nper + 0.25) * tn))
    sol = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, maxiters=10^7)
    e0, p0, q0 = invariants(y0)
    drift = maximum(max(abs(e - e0) / abs(e0), abs(p - p0) / abs(p0), abs(q - q0) / abs(q0))
                    for (e, p, q) in (invariants(u) for u in sol.u))
    umin = umax = cos(THETA0)
    tmax = Float64[]
    phimax = Float64[]
    phd_top, phd_bottom = phd0, Inf
    for k in 2:length(sol.t)
        ya, yb = sol.u[k-1], sol.u[k]
        ya[4] * yb[4] < 0 || continue
        tt = bisect(t -> sol(t)[4], sol.t[k-1], sol.t[k], 1e-15)
        st = sol(tt)
        umin = min(umin, cos(st[1]))
        umax = max(umax, cos(st[1]))
        if ya[4] > 0
            push!(tmax, tt)
            push!(phimax, st[2])
            phd_bottom = st[5]
        else
            phd_top = st[5]
        end
    end
    period = (tmax[end] - tmax[1]) / (length(tmax) - 1)
    prec = (phimax[end] - phimax[1]) / (tmax[end] - tmax[1])
    observed = (abs(phd_top) < 1e-6 || abs(phd_bottom) < 1e-6) ? 2 : (phd_top * phd_bottom > 0 ? 1 : 3)
    return (; cb, period, prec, umin, umax, drift, observed, sol)
end

function predicted_kind(cb)
    abs(cb.b - cb.a * cb.r1) < 1e-9 || abs(cb.b - cb.a * cb.r2) < 1e-9 ? 2 :
    ((cb.b - cb.a * cb.r1) * (cb.b - cb.a * cb.r2) > 0 ? 1 : 3)
end

function main()
    fr = fortran_results("heavy_top")
    checks = Check[]
    kinds = ["wavy", "cusped", "looping"]
    phd0s = [0.25, 0.0, -0.7]
    spins = [6.0, 6.0, 10.0]   # the looping top spins faster so its axis stays above the horizontal
    runs = Dict{String,Any}()
    rk4 = Dict{String,Matrix{Float64}}()

    for (k, name) in enumerate(kinds)
        d = diffeq_run(spins[k], phd0s[k], 10)
        runs[name] = d
        cb = d.cb
        tn, om = exact(cb)
        push!(checks, check_abs("$name: lowest cos(theta) against root u1", cb.r1, fr["$(name)_umin"], d.umin, 1e-10))
        push!(checks, check_abs("$name: highest cos(theta) against root u2", cb.r2, fr["$(name)_umax"], d.umax, 1e-10))
        push!(checks, check_rel("$name: nutation period against 4K(m)/sqrt(beta(u3-u1))", tn, fr["$(name)_period"], d.period, 1e-10))
        push!(checks, check_rel("$name: mean precession rate against the quadrature", om, fr["$(name)_prec"], d.prec, 1e-10))
        push!(checks, check_below("$name: largest relative change in E, p_phi, p_psi", fr["$(name)_drift"], d.drift, 1e-10))
        push!(checks, check_true("$name: kind of nutation seen is the kind the roots predict",
            predicted_kind(cb) == k && round(Int, fr["$(name)_type"]) == k && d.observed == k;
            expected=kinds[predicted_kind(cb)], fortran=kinds[round(Int, fr["$(name)_type"])], julia=kinds[d.observed]))
        push!(checks, check_agree("$name: roots u1, u2, u3 from both languages",
            maximum(abs.([fr["$(name)_u1"] - cb.r1, fr["$(name)_u2"] - cb.r2, fr["$(name)_u3"] - cb.r3])), 1e-14))
        # step-for-step RK4 comparison
        J = rk4_run(spins[k], phd0s[k], 10)
        rk4[name] = J
        F = fortran_csv("heavy_top_$(name).csv")
        push!(checks, check_agree("$name: RK4 theta, phi, psi at all $(size(F, 1)) saved times",
            maximum(abs.(F[:, 2:4] - J[:, 2:4])), 1e-10))
    end

    # Fast tops: cusped start, mean precession -> M g l / (I3 w3)
    w3s = [10.0, 20.0, 40.0, 80.0]
    ratio_f = Float64[]
    ratio_j = Float64[]
    for w3 in w3s
        tag = "fast$(round(Int, w3))"
        d = diffeq_run(w3, 0.0, 10)
        _, om = exact(d.cb)
        push!(checks, check_rel("$tag: mean precession rate against the quadrature", om, fr["$(tag)_prec"], d.prec, 1e-10))
        push!(ratio_f, fr["$(tag)_ratio"])
        push!(ratio_j, d.prec / (MGL / (I3 * w3)))
    end
    push!(checks, check_rel("fast top, w3 = 80: precession against Mgl/(I3 w3)", 1.0, ratio_f[4], ratio_j[4], 1e-3))
    order(r) = log((r[3] - 1) / (r[4] - 1)) / log(2)
    push!(checks, check_rel("fast top: error of Mgl/(I3 w3) falls as 1/w3^2 (order 2)", 2.0, order(ratio_f), order(ratio_j), 0.05))
    Ffast = fortran_csv("heavy_top_fast10.csv")
    Jfast = rk4_run(10.0, 0.0, 10)
    push!(checks, check_agree("fast10: RK4 theta, phi, psi at all $(size(Ffast, 1)) saved times",
        maximum(abs.(Ffast[:, 2:4] - Jfast[:, 2:4])), 1e-10))

    ok = write_checks("heavy_top", checks)

    if MAKE_PLOTS
        # 1. the path of the axis tip, seen from above, for the three kinds of nutation
        colors = [:steelblue, :seagreen, :darkorange]
        panels = []
        circ(r) = (r .* cos.(range(0, 2pi, length=200)), r .* sin.(range(0, 2pi, length=200)))
        for (k, name) in enumerate(kinds)
            J = rk4[name]
            F = fortran_csv("heavy_top_$(name).csv")
            sel = abs.(J[:, 3]) .<= 2pi
            x(M, s) = sin.(M[s, 2]) .* cos.(M[s, 3])
            y(M, s) = sin.(M[s, 2]) .* sin.(M[s, 3])
            p = plot(aspect_ratio=:equal, xlims=(-1.05, 1.05), ylims=(-1.05, 1.6), legend=:top,
                title="$(name) nutation", xlabel="x of the axis tip", ylabel="y of the axis tip")
            for r in sin.(acos.([runs[name].cb.r1, runs[name].cb.r2]))
                plot!(p, circ(r)..., c=:gray, ls=:dash, label=(r == sin(acos(runs[name].cb.r1)) ? "turning circles (roots)" : ""))
            end
            plot!(p, x(J, sel), y(J, sel), lw=2, c=colors[k], label="Julia RK4")
            idx = findall(abs.(F[:, 3]) .<= 2pi)[1:40:end]
            scatter!(p, x(F, idx), y(F, idx), ms=2.5, c=:black, label="Fortran RK4")
            push!(panels, p)
        end
        savefig(plot(panels..., layout=(1, 3), size=(1500, 520), margin=5Plots.mm), plot_path("p01-heavy-top-nutation.png"))

        # 2. the cubic f(u) with its roots
        p = plot(xlabel="u = cos(theta)", ylabel="f(u) = (du/dt)^2", title="The cubic f(u): motion lives where f(u) >= 0",
            legend=:topleft, ylims=(-0.6, 1.15 * maximum(maximum(runs[n].cb.f.(range(runs[n].cb.r1, runs[n].cb.r2, length=200))) for n in kinds)), size=(800, 500))
        us = range(-1, 1.2, length=400)
        for (k, name) in enumerate(kinds)
            cb = runs[name].cb
            plot!(p, us, cb.f.(us), lw=2, c=colors[k], label=name)
            scatter!(p, [cb.r1, cb.r2], [0, 0], ms=5, label="", c=colors[k])
        end
        hline!(p, [0], c=:black, label="")
        vline!(p, [-1, 1], c=:gray, ls=:dot, label="u = -1, 1")
        savefig(p, plot_path("p01-heavy-top-cubic.png"))

        # 3. fast top: approach to M g l / (I3 w3)
        p = plot(w3s, ratio_j .- 1, xscale=:log10, yscale=:log10, marker=:circle, lw=2, label="Julia (Vern9)",
            xlabel="spin w3", ylabel="(mean precession) / (Mgl / I3 w3) - 1",
            title="Fast top: the gyroscope formula is right to order 1/w3^2", size=(800, 500))
        scatter!(p, w3s, ratio_f .- 1, ms=7, marker=:x, c=:steelblue, label="Fortran (RK4)")
        plot!(p, w3s, (ratio_j[4] - 1) .* (w3s[4] ./ w3s) .^ 2, ls=:dash, c=:gray, label="slope -2")
        savefig(p, plot_path("p01-heavy-top-fast.png"))
    end

    if MAKE_ANIMATIONS
        # The looping top, drawn with a fixed orthographic camera (projected by hand, so
        # nothing is clipped): the floor circle, the vertical through the pivot, the
        # symmetry axis, a ring fixed to the body with a spoke that turns with psi, and
        # the path of the axis tip.
        J = rk4["looping"]
        tend = 6 * runs["looping"].period
        az, el = deg2rad(35), deg2rad(22)
        proj(v) = (-sin(az) * v[1] + cos(az) * v[2],
            -sin(el) * (cos(az) * v[1] + sin(az) * v[2]) + cos(el) * v[3])
        projx(P) = (first.(proj.(P)), last.(proj.(P)))
        floorc = [[cos(a), sin(a), 0.0] for a in range(0, 2pi, length=100)]
        tip(k) = [sin(J[k, 2]) * cos(J[k, 3]), sin(J[k, 2]) * sin(J[k, 3]), cos(J[k, 2])]
        frames = range(1, findlast(J[:, 1] .<= tend), length=150)
        nkeep = round(Int, 2 * runs["looping"].period / (J[2, 1] - J[1, 1]))   # trail: the last two nods
        anim = @animate for f in frames
            i = round(Int, f)
            th, ph, ps = J[i, 2], J[i, 3], J[i, 4]
            ax = tip(i)
            e1 = [cos(th) * cos(ph), cos(th) * sin(ph), -sin(th)]
            e2 = cross3(ax, e1)
            ring = [0.75 .* ax .+ 0.3 .* (cos(a) .* e1 .+ sin(a) .* e2) for a in range(0, 2pi, length=60)]
            spoke = [0.75 .* ax, 0.75 .* ax .+ 0.3 .* (cos(ps) .* e1 .+ sin(ps) .* e2)]
            p = plot(projx(floorc)..., c=:gray75, lw=1, ls=:dash, label="", aspect_ratio=:equal,
                xlims=(-1.15, 1.15), ylims=(-0.75, 1.25), size=(520, 480), grid=false, showaxis=false,
                ticks=false, title=@sprintf("Heavy top, looping nutation   t = %.1f", J[i, 1]), titlefontsize=11)
            plot!(p, projx([[0.0, 0, 0], [0.0, 0, 1.15]])..., c=:gray60, lw=1, ls=:dot, label="")
            plot!(p, projx([tip(k) for k in max(1, i - nkeep):i])..., c=:orangered, lw=1.5, label="")
            plot!(p, projx([[0.0, 0, 0], ax])..., c=:black, lw=4, label="")
            plot!(p, projx(ring)..., c=:steelblue, lw=3, label="")
            plot!(p, projx(spoke)..., c=:gold, lw=3, label="")
            scatter!(p, projx([[0.0, 0, 0]])..., ms=5, c=:black, label="")
            scatter!(p, projx([ax])..., ms=4, c=:orangered, msw=0, label="")
        end
        gif(anim, anim_path("p01-heavy-top.gif"), fps=25)
    end
    return ok
end

cross3(a, b) = [a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1]]

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
