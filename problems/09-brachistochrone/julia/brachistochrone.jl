# Brachistochrone and tautochrone.
# Part 1: the fastest polygon from (0, 0) to (X, -Y) by Newton's method, the same
# algorithm and arithmetic as the Fortran program, checked against the cycloid
# (which never enters the calculation), plus a convergence study in N.
# Part 2: a bead on a cycloid bowl, released from rest at any height, has the
# period 4 pi sqrt(R / g): the shared RK4 (step for step as in Fortran) and
# DifferentialEquations.jl (Vern9) against the exact motion.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const g = 9.81
const XEND, YEND = 2.0, 1.0
const RBOWL = 1.0

make_grid(n; p=3.0) = [XEND * (i / n)^p for i in 0:n]

"""Total time along the polygon (xs, y), both indexed 1..n+1, y[1] = 0."""
function total_time(xs, y)
    t, va = 0.0, 0.0
    for i in 1:length(xs)-1
        vb = sqrt(-2 * g * y[i+1])
        l = sqrt((xs[i+1] - xs[i])^2 + (y[i+1] - y[i])^2)
        t = t + 2 * l / (va + vb)
        va = vb
    end
    return t
end

"""Gradient and tridiagonal Hessian of the total time over the free heights y[2..n]."""
function derivatives(xs, y)
    n = length(xs) - 1
    m = n - 1
    grad, hd, ho = zeros(m), zeros(m), zeros(max(m - 1, 0))
    for i in 0:n-1               # piece from point i to point i + 1 (0-based, as in Fortran)
        dx = xs[i+2] - xs[i+1]
        d = y[i+2] - y[i+1]
        l = sqrt(dx^2 + d^2)
        la, lb = -d / l, d / l
        laa = dx^2 / l^3
        va = sqrt(-2 * g * y[i+1])
        vb = sqrt(-2 * g * y[i+2])
        s = va + vb
        sb = -g / vb
        sbb = -g^2 / vb^3
        fb = 2 * (lb / s - l * sb / s^2)
        fbb = 2 * (laa / s - 2 * lb * sb / s^2 - l * sbb / s^2 + 2 * l * sb^2 / s^3)
        if i + 1 <= n - 1
            grad[i+1] = grad[i+1] + fb
            hd[i+1] = hd[i+1] + fbb
        end
        if i >= 1
            sa = -g / va
            saa = -g^2 / va^3
            fa = 2 * (la / s - l * sa / s^2)
            faa = 2 * (laa / s - 2 * la * sa / s^2 - l * saa / s^2 + 2 * l * sa^2 / s^3)
            fab = 2 * (-laa / s - la * sb / s^2 - lb * sa / s^2 + 2 * l * sa * sb / s^3)
            grad[i] = grad[i] + fa
            hd[i] = hd[i] + faa
            i + 1 <= n - 1 && (ho[i] = ho[i] + fab)
        end
    end
    return grad, hd, ho
end

"""Thomas algorithm for (hd + shift, ho) x = b. Returns (x, ok)."""
function solve_tridiagonal(hd, ho, shift, b)
    m = length(b)
    c, dd, x = zeros(m), zeros(m), zeros(m)
    piv = hd[1] + shift
    piv <= 0 && return x, false
    m > 1 && (c[1] = ho[1] / piv)
    dd[1] = b[1] / piv
    for i in 2:m
        piv = hd[i] + shift - ho[i-1] * c[i-1]
        piv <= 0 && return x, false
        i < m && (c[i] = ho[i] / piv)
        dd[i] = (b[i] - ho[i-1] * dd[i-1]) / piv
    end
    x[m] = dd[m]
    for i in m-1:-1:1
        x[i] = dd[i] - c[i] * x[i+1]
    end
    return x, true
end

"""Newton's method from the straight line, as in the Fortran program."""
function fastest_path(xs)
    n = length(xs) - 1
    y = [-YEND * x / XEND for x in xs]
    iterations = 0
    for it in 1:200
        iterations = it
        grad, hd, ho = derivatives(xs, y)
        shift = 0.0
        step = zeros(n - 1)
        while true
            step, ok = solve_tridiagonal(hd, ho, shift, -grad)
            ok && sum(step .* grad) < 0 && break
            shift = max(2 * shift, 1e-6 * maximum(abs.(hd)))
        end
        t0 = total_time(xs, y)
        alpha = 1.0
        ytry = copy(y)
        for _ in 1:60
            ytry = copy(y)
            ytry[2:n] = y[2:n] + alpha * step
            if all(ytry[2:end] .< 0)
                # allow a few units of rounding in the time, as in the Fortran program
                total_time(xs, ytry) <= t0 * (1 + 1e-14) && break
            end
            alpha = alpha / 2
        end
        y = ytry
        alpha == 1 && maximum(abs.(step)) < 1e-13 && break
    end
    return y, iterations
end

"""The cycloid through the end point: angle, radius, exact time."""
function cycloid_through_end()
    th_end = bisect(th -> (th - sin(th)) / (1 - cos(th)) - XEND / YEND, 1e-6, 2pi - 1e-6, 1e-15)
    r = YEND / (1 - cos(th_end))
    return th_end, r, th_end * sqrt(r / g)
end

"""Largest vertical distance of the points from the cycloid, over R."""
function deviation(xs, y, th_end, r)
    dev = 0.0
    for (x, yy) in zip(xs, y)
        th = x == 0 ? 0.0 : bisect(t -> r * (t - sin(t)) - x, 0.0, th_end + 1e-9, 1e-15)
        dev = max(dev, abs(yy + r * (1 - cos(th))))
    end
    return dev / r
end

# Galileo's candidate: the circular arc that leaves (0, 0) straight down and passes
# through the end point. Centre (c, 0), radius c; angle a from the start point:
# x = c - c cos a, y = -c sin a, speed sqrt(2 g c sin a), so
# t(a) = sqrt(c / (2g)) * integral_0^a da' / sqrt(sin a'). With a' = s^2 the integrand
# 2 s / sqrt(sin s^2) is smooth (it tends to 2 at s = 0) and Simpson's rule converges.
const CCIRC = (XEND^2 + YEND^2) / (2 * XEND)
const AEND = atan(YEND, CCIRC - XEND)
circle_time(a) = sqrt(CCIRC / (2 * g)) * simpson(s -> s == 0 ? 2.0 : 2 * s / sqrt(sin(s^2)), 0.0, sqrt(a), 2000)
circle_point(a) = (CCIRC - CCIRC * cos(a), -CCIRC * sin(a))

bowl_rhs(t, u) = SVector(u[2], tan(u[1] / 2) * (u[2]^2 / 2 - g / (2 * RBOWL)))
bowl_exact(phi0, t) = 2 * asin(sin(phi0 / 2) * cos(sqrt(g / (4 * RBOWL)) * t))

function hermite_root(ya, da, yb, db, h)
    a, b, fa = 0.0, 1.0, ya
    for _ in 1:60
        s = (a + b) / 2
        fs = (2 * s^3 - 3 * s^2 + 1) * ya + (s^3 - 2 * s^2 + s) * h * da +
             (-2 * s^3 + 3 * s^2) * yb + (s^3 - s^2) * h * db
        if sign(fs) == sign(fa)
            a, fa = s, fs
        else
            b = s
        end
    end
    return (a + b) / 2
end

"""Position along a polygon at time t (bead from rest at the first point)."""
function bead_on_polygon(xs, y, t)
    tnode = 0.0
    for i in 1:length(xs)-1
        va, vb = sqrt(-2 * g * y[i]), sqrt(-2 * g * y[i+1])
        l = sqrt((xs[i+1] - xs[i])^2 + (y[i+1] - y[i])^2)
        dt = 2 * l / (va + vb)
        if t <= tnode + dt
            tau = t - tnode
            acc = (vb^2 - va^2) / (2 * l)
            s = va * tau + acc * tau^2 / 2
            return xs[i] + s / l * (xs[i+1] - xs[i]), y[i] + s / l * (y[i+1] - y[i])
        end
        tnode += dt
    end
    return xs[end], y[end]
end

function main()
    # ---- Part 1 ---------------------------------------------------------------
    n = 400
    xs = make_grid(n)
    y, iters = fastest_path(xs)
    t_path = total_time(xs, y)
    th_end, rc, t_exact = cycloid_through_end()
    dev = deviation(xs, y, th_end, rc)
    t_line = sqrt(2 * (XEND^2 + YEND^2) / (g * YEND))
    t_circle = circle_time(AEND)
    julia_csv_write("brachistochrone_path.csv", "x,y", hcat(xs, y))

    # Convergence: the polygon's extra time should fall like 1 / N^2.
    ns = [50, 100, 200, 400]
    extra = Float64[]
    for nn in ns
        xx = make_grid(nn)
        yy, _ = fastest_path(xx)
        push!(extra, total_time(xx, yy) - t_exact)
    end
    ratios = extra[1:end-1] ./ extra[2:end]

    # ---- Part 2 ---------------------------------------------------------------
    amps = [0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    hb = 1e-4
    period_exact = 4pi * sqrt(RBOWL / g)
    w = sqrt(g / (4 * RBOWL))
    nsteps = round(Int, 3.2 * period_exact / hb)
    periods, err_max = Float64[], 0.0
    for phi0 in amps
        u = SVector(phi0, 0.0)
        tc = Float64[]
        for i in 1:nsteps
            uold = u
            u = rk4_step(bowl_rhs, 0.0, u, hb)
            t = i * hb
            err_max = max(err_max, abs(u[1] - bowl_exact(phi0, t)))
            if uold[1] > 0 && u[1] <= 0 && length(tc) < 10
                push!(tc, (i - 1) * hb + hb * hermite_root(uold[1], uold[2], u[1], u[2], hb))
            end
        end
        push!(periods, (tc[end] - tc[1]) / (length(tc) - 1))
    end
    circle = [4 * ellipk(sin(sin(a / 2) / 2)^2) / w for a in amps]

    # DifferentialEquations.jl on the hardest start, phi0 = 3.0 (near the cusp)
    sol = solve(ODEProblem((u, p, t) -> bowl_rhs(t, u), SVector(3.0, 0.0), (0.0, 3 * period_exact)),
        Vern9(); reltol=1e-13, abstol=1e-13)
    tt = range(0, 3 * period_exact, length=3001)
    de_err = maximum(abs(sol(t)[1] - bowl_exact(3.0, t)) for t in tt)

    # ---- Checks ---------------------------------------------------------------
    fr = fortran_results("brachistochrone")
    F = fortran_csv("brachistochrone_path.csv")
    checks = [
        check_rel("time on the computed path against the cycloid, theta_end sqrt(R/g)", t_exact,
            fr["time_path"], t_path, 1e-5),
        check_below("largest distance of the path points from the cycloid, over R", fr["max_deviation_over_r"], dev, 1e-4),
        check_agree("path heights, all $(n + 1) points", maximum(abs.(F[:, 2] - y)), 1e-10),
        check_true("the cycloid beats the circular arc and the straight line", t_exact < t_circle < t_line;
            expected="T(cycloid) < T(circle) < T(line)",
            julia="$(round(t_exact, digits=5)) < $(round(t_circle, digits=5)) < $(round(t_line, digits=5)) s"),
        check_true("extra time of the polygon falls like 1/N^2 (ratio per doubling of N)",
            all(3.5 .< ratios .< 4.5); expected="about 4 for N = 50, 100, 200, 400",
            julia=join(round.(ratios, digits=3), ", "), tolerance="between 3.5 and 4.5"),
    ]
    for (k, a) in enumerate(amps)
        push!(checks, check_rel("bowl period from phi0 = $a", period_exact, fr["period_$a"], periods[k], 1e-8;
            expected_text="4 pi sqrt(R/g) = $(round(period_exact, digits=10))"))
    end
    push!(checks, check_below("bowl, largest error in phi(t) against the exact motion (RK4)",
        fr["bowl_shape_error"], err_max, 1e-8))
    push!(checks, check_below("bowl from phi0 = 3.0, DifferentialEquations Vern9 against the exact motion",
        fr["bowl_shape_error"], de_err, 1e-8; expected_text="at most 1.0e-08 (Fortran column: RK4)"))
    ok = write_checks("brachistochrone", checks)
    println("Newton iterations: ", iters, "; time ", t_path, " vs cycloid ", t_exact, " vs circle ", t_circle,
        " vs line ", t_line)
    println("extra time by N: ", extra)

    if MAKE_PLOTS
        th = range(0, th_end, length=400)
        p1 = plot(rc .* (th .- sin.(th)), -rc .* (1 .- cos.(th)), label="cycloid through the end point",
            c=:gray70, lw=6, aspect_ratio=:equal, xlabel="x (m)", ylabel="y (m)", legend=:topright,
            title="Fastest path from (0, 0) to (2, -1)", size=(800, 480))
        plot!(p1, [0, XEND], [0, -YEND], label="straight line, $(round(t_line, digits=4)) s", c=:steelblue, lw=2)
        ac = range(0, AEND, length=300)
        plot!(p1, CCIRC .- CCIRC .* cos.(ac), -CCIRC .* sin.(ac), label="circular arc, $(round(t_circle, digits=4)) s",
            c=:seagreen, lw=2)
        plot!(p1, xs, y, label="computed path (Julia), $(round(t_path, digits=5)) s", c=:orangered, lw=2)
        scatter!(p1, F[1:10:end, 1], F[1:10:end, 2], label="computed path (Fortran), every 10th point",
            c=:black, ms=2.5, msw=0)
        savefig(p1, plot_path("p09-brachistochrone-path.png"))

        p2 = plot(amps, periods, label="cycloid bowl (computed)", marker=:circle, c=:orangered, lw=2,
            xlabel="release angle phi0 on the cycloid (rad)", ylabel="period (s)",
            title="Tautochrone: the period does not depend on the release height", legend=:topleft,
            ylims=(3.9, 5.0), size=(800, 450))
        plot!(p2, amps, circle, label="circular bowl of radius 4R, same release arc length",
            marker=:diamond, c=:steelblue, lw=2)
        hline!(p2, [period_exact], label="4 pi sqrt(R/g)", c=:gray, ls=:dash)
        savefig(p2, plot_path("p09-tautochrone-period.png"))

        p3 = plot(ns, extra, xscale=:log10, yscale=:log10, marker=:circle, label="T(N) - T(cycloid)",
            xlabel="number of straight pieces N", ylabel="extra time (s)", c=:orangered,
            title="Polygon error falls like 1/N^2", size=(650, 430), xticks=(ns, string.(ns)))
        plot!(p3, ns, 0.6 .* extra[1] .* (ns[1] ./ ns) .^ 2, label="slope -2 (shifted down)", c=:gray, ls=:dash)
        savefig(p3, plot_path("p09-brachistochrone-convergence.png"))
    end

    if MAKE_ANIMATIONS
        # Race: straight line against the computed fastest path.
        tl = t_line
        frames = range(0, tl * 1.05, length=90)
        L = sqrt(XEND^2 + YEND^2)
        atab = range(0, AEND, length=600)
        ttab = [circle_time(a) for a in atab]
        function circle_at(t)
            t >= ttab[end] && return circle_point(AEND)
            k = searchsortedlast(ttab, t)
            a = atab[k] + (atab[k+1] - atab[k]) * (t - ttab[k]) / (ttab[k+1] - ttab[k])
            return circle_point(a)
        end
        anim = @animate for t in frames
            plot(rc .* (th_end .* (0:0.01:1) .- sin.(th_end .* (0:0.01:1))), -rc .* (1 .- cos.(th_end .* (0:0.01:1))),
                c=:gray80, lw=4, label="", aspect_ratio=:equal, xlims=(-0.1, 2.15), ylims=(-1.45, 0.15),
                title="t = $(round(t, digits=2)) s", legend=:topright, size=(600, 420))
            plot!([0, XEND], [0, -YEND], c=:steelblue, lw=2, label="straight line")
            plot!(CCIRC .- CCIRC .* cos.(atab), -CCIRC .* sin.(atab), c=:seagreen, lw=2, label="circle")
            plot!(xs, y, c=:orangered, lw=2, label="fastest path")
            cx, cy = circle_at(t)
            scatter!([cx], [cy], c=:seagreen, ms=9, label="")
            s = min(g * YEND / (2 * L) * t^2, L)
            scatter!([s / L * XEND], [-s / L * YEND], c=:steelblue, ms=9, label="")
            bx, by = bead_on_polygon(xs, y, t)
            scatter!([bx], [by], c=:orangered, ms=9, label="")
        end
        gif(anim, anim_path("p09-brachistochrone-race.gif"), fps=20)

        # Tautochrone: beads released at different heights meet at the bottom.
        starts = [0.6, 1.6, 2.8]
        cols = [:seagreen, :steelblue, :orangered]
        phis = range(-pi, pi, length=300)
        anim2 = @animate for t in range(0, period_exact, length=80)
            plot(RBOWL .* (phis .+ sin.(phis)), RBOWL .* (1 .- cos.(phis)), c=:gray60, lw=3, label="",
                aspect_ratio=:equal, xlims=(-3.4, 3.4), ylims=(-0.1, 2.2), size=(640, 320),
                title="Tautochrone: same arrival time from any height")
            for (k, a) in enumerate(starts)
                ph = bowl_exact(a, t)
                scatter!([RBOWL * (ph + sin(ph))], [RBOWL * (1 - cos(ph))], c=cols[k], ms=9, label="")
            end
        end
        gif(anim2, anim_path("p09-tautochrone.gif"), fps=20)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
