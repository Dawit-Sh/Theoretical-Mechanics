# Kapitza's pendulum and the Mathieu stability chart.
# 1. The shared hand-written RK4, step for step the same as the Fortran program
#    (monodromy traces, the nonlinear runs, the chart).
# 2. DifferentialEquations.jl (Vern9, tolerance 1e-12) for an independent threshold,
#    slow frequency and tongue edges.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const G = 9.81
const L = 1.0
const NFLOQ = 2000

# ---------------------------------------------------------------------------
# Upright pendulum, angle phi from the upward vertical, pivot y = amp cos(wd t)
# ---------------------------------------------------------------------------
pend(amp, wd) = (t, y) -> SVector(y[2], (G - amp * wd^2 * cos(wd * t)) * sin(y[1]) / L)

function lin(amp, wd)
    function f(t, y)
        k = (G - amp * wd^2 * cos(wd * t)) / L
        SVector(y[2], k * y[1], y[4], k * y[3])
    end
end

"""Monodromy trace over one drive period with the shared RK4 (same as Fortran)."""
function trace_rk4(f, period, n)
    y = SVector(1.0, 0.0, 0.0, 1.0)
    h = period / n
    t = 0.0
    for i in 1:n
        y = rk4_step(f, t, y, h)
        t = i * h
    end
    return y[1] + y[4]
end

"""Monodromy trace with DifferentialEquations.jl (Vern9)."""
function trace_de(f, period)
    prob = ODEProblem((y, p, t) -> f(t, y), SVector(1.0, 0.0, 0.0, 1.0), (0.0, period))
    y = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, save_everystep=false).u[end]
    return y[1] + y[4]
end

trace_pend(amp, wd; de=false) = de ? trace_de(lin(amp, wd), 2pi / wd) : trace_rk4(lin(amp, wd), 2pi / wd, NFLOQ)

a0_series(q) = -q^2 / 2 + 7 * q^4 / 128 - 29 * q^6 / 2304 + 68687 * q^8 / 18874368.0

# ---------------------------------------------------------------------------
# Mathieu oscillator x'' = -(1 + h cos(W t)) x   (w0 = 1)
# ---------------------------------------------------------------------------
mathieu(hm, wm) = (t, y) -> (k = -(1 + hm * cos(wm * t)); SVector(y[2], k * y[1], y[4], k * y[3]))
trace_mathieu(hm, wm, n) = trace_rk4(mathieu(hm, wm), 2pi / wm, n)

"""Series for the Mathieu characteristic values bounding tongue n (q > 0, DLMF 28.6)."""
function edge_a(n, q, upper)
    if n == 1
        upper ? 1 + q - q^2 / 8 - q^3 / 64 - q^4 / 1536 + 11 * q^5 / 36864 :
        1 - q - q^2 / 8 + q^3 / 64 - q^4 / 1536 - 11 * q^5 / 36864
    elseif n == 2
        upper ? 4 + 5 * q^2 / 12 - 763 * q^4 / 13824 : 4 - q^2 / 12 + 5 * q^4 / 13824
    else
        upper ? 9 + q^2 / 16 + q^3 / 64 + 13 * q^4 / 20480 : 9 + q^2 / 16 - q^3 / 64 + 13 * q^4 / 20480
    end
end

"""Edge W of tongue n from the series (fixed point, since q = a h / 2 depends on a)."""
function series_edge(n, hm, upper)
    a = float(n^2)
    for _ in 1:100
        a = edge_a(n, a * hm / 2, upper)
    end
    return 2 / sqrt(a)
end

function main()
    fr = fortran_results("kapitza_mathieu")
    checks = Check[]

    # ---- 1. threshold at a / l = 0.05 -------------------------------------------
    amp = 0.05
    wk = sqrt(2 * G * L) / amp
    wc_series = sqrt(-4 * G / (L * a0_series(2amp / L)))
    wc_rk4 = bisect(w -> abs(trace_pend(amp, w)) - 2, 0.9wk, 1.1wk, 1e-11)
    wc_de = bisect(w -> abs(trace_pend(amp, w; de=true)) - 2, 0.9wk, 1.1wk, 1e-11)
    push!(checks, check_rel("threshold w_c against the Mathieu value sqrt(-4g/(l a0(q)))", wc_series, fr["wc"], wc_de, 1e-9))
    push!(checks, check_rel("threshold w_c against Kapitza sqrt(2gl)/a (leading order)", wk, fr["wc"], wc_de, 1e-3))
    push!(checks, check_agree("threshold w_c, shared RK4 monodromy", abs(fr["wc"] - wc_rk4), 1e-9))

    # ---- 2. slow oscillation at w = 1.3 w_c ---------------------------------------
    wd = 1.3 * fr["wc"]
    mu = acos(trace_pend(amp, wd; de=true) / 2) / (2pi / wd)
    slow_kap = sqrt(amp^2 * wd^2 / (2L^2) - G / L)
    prob = ODEProblem((y, p, t) -> pend(amp, wd)(t, y), SVector(0.01, 0.0), (0.0, 30.0))
    sol = solve(prob, Vern9(); reltol=1e-12, abstol=1e-14, maxiters=10^7)
    cross = Float64[]
    for k in 2:length(sol.t)
        sol.u[k-1][1] < 0 && sol.u[k][1] >= 0 && push!(cross, bisect(t -> sol(t)[1], sol.t[k-1], sol.t[k], 1e-14))
    end
    slow_meas = 2pi * (length(cross) - 1) / (cross[end] - cross[1])
    push!(checks, check_rel("slow frequency of a 0.01 rad swing against the Floquet exponent",
        mu, fr["slow_measured"], slow_meas, 1e-3))
    push!(checks, check_rel("Floquet slow frequency against Kapitza sqrt(a^2w^2/2l^2 - g/l)",
        slow_kap, fr["slow_floquet"], mu, 5e-3))

    # ---- 3. nonlinear runs from 0.2 rad, same RK4 as Fortran ----------------------
    h = 2e-4
    n = round(Int, 8.0 / h)
    fa, fb = pend(amp, 1.3 * fr["wc"]), pend(amp, 0.8 * fr["wc"])
    ya = yb = SVector(0.2, 0.0)
    rows = [[0.0, 0.2, 0.2]]
    pmax_a = pmax_b = 0.0
    for i in 1:n
        t = (i - 1) * h
        ya = rk4_step(fa, t, ya, h)
        yb = rk4_step(fb, t, yb, h)
        pmax_a = max(pmax_a, abs(ya[1]))
        pmax_b = max(pmax_b, abs(yb[1]))
        i % 10 == 0 && push!(rows, [i * h, ya[1], yb[1]])
    end
    J = permutedims(reduce(hcat, rows))
    F = fortran_csv("kapitza_mathieu_runs.csv")
    push!(checks, check_below("w = 1.3 w_c: largest abs(phi) over 8 s (started at 0.2)", fr["phimax_above"], pmax_a, 0.25))
    push!(checks, check_above("w = 0.8 w_c: largest abs(phi) over 8 s (it falls)", fr["phimax_below"], pmax_b, 3.0))
    sel = J[:, 1] .<= 2.0
    push!(checks, check_agree("nonlinear runs, phi at the $(count(sel)) saved times up to t = 2 s",
        maximum(abs.(F[sel, 2:3] - J[sel, 2:3])), 1e-9))

    # ---- 4. Mathieu chart and tongue edges ----------------------------------------
    C = fortran_csv("kapitza_mathieu_chart.csv")
    trj = [trace_mathieu(C[i, 2], C[i, 1], 400) for i in axes(C, 1)]
    push!(checks, check_agree("chart: monodromy trace at all $(size(C, 1)) grid points (relative)",
        maximum(abs.(C[:, 3] - trj) ./ max.(1.0, abs.(trj))), 1e-10))
    hm = 0.1
    margin(w) = abs(trace_de(mathieu(hm, w), 2pi / w)) - 2
    tols = (1e-10, 1e-6, 1e-5)
    for nn in 1:3
        if nn < 3
            lo = bisect(margin, 2 / nn - 0.12 / nn, 2 / nn - 1e-9, 1e-13)
            hi = bisect(margin, 2 / nn + 1e-9, 2 / nn + 0.12 / nn, 1e-13)
        else
            lo = bisect(margin, 0.64, 0.6662, 1e-13)
            hi = bisect(margin, 0.6662, 0.69, 1e-13)
        end
        where = ("W near 2", "W near 1", "W near 2/3")[nn]
        push!(checks, check_rel("tongue $nn ($where), lower edge at h = 0.1 against the series",
            series_edge(nn, hm, true), fr["tongue$(nn)_lo"], lo, tols[nn]))
        push!(checks, check_rel("tongue $nn ($where), upper edge at h = 0.1 against the series",
            series_edge(nn, hm, false), fr["tongue$(nn)_hi"], hi, tols[nn]))
        nn == 1 && push!(checks, check_rel("tongue 1 width against Landau and Lifshitz first order, h w0",
            hm, fr["tongue1_hi"] - fr["tongue1_lo"], hi - lo, 1e-3))
    end

    ok = write_checks("kapitza_mathieu", checks)

    if MAKE_PLOTS
        Ws = unique(C[:, 1])
        Hs = unique(C[:, 2])
        T = reshape(C[:, 3], length(Ws), length(Hs))
        # growth rate of the unstable solution per unit time (w0 = 1): acosh(abs(trace)/2) / (2 pi / W)
        Z = [abs(T[i, j]) > 2 ? acosh(abs(T[i, j]) / 2) * Ws[i] / (2pi) : NaN for j in eachindex(Hs), i in eachindex(Ws)]
        p = heatmap(Ws, Hs, Z, c=:YlOrRd, xlabel="drive frequency W / w0", ylabel="modulation depth h",
            title="x'' + w0^2 (1 + h cos W t) x = 0: white is stable, colour is the growth rate (w0 = 1)",
            size=(1000, 560), titlefontsize=11, background_color_inside=:white)
        for nn in 1:4
            vline!(p, [2 / nn], c=:black, ls=:dot, label=(nn == 1 ? "W = 2 w0 / n" : ""))
        end
        hh = range(0, 0.6, length=50)
        plot!(p, 2 .+ hh ./ 2, hh, c=:steelblue, lw=2, ls=:dash, label="first order: W = 2 w0 (1 +- h/4)")
        plot!(p, 2 .- hh ./ 2, hh, c=:steelblue, lw=2, ls=:dash, label="")
        savefig(p, plot_path("p03-kapitza-mathieu-chart.png"))

        p = plot(F[:, 1], F[:, 2], lw=2, c=:steelblue, label="w = 1.3 w_c (Fortran)", xlabel="t (s)",
            ylabel="phi (rad from upright)", title="Upright pendulum on a shaken pivot, a/l = 0.05, from 0.2 rad",
            size=(900, 450), ylims=(-0.5, 6.5))
        plot!(p, J[:, 1], J[:, 2], lw=1, c=:black, ls=:dash, label="w = 1.3 w_c (Julia)")
        plot!(p, F[:, 1], F[:, 3], lw=2, c=:orangered, label="w = 0.8 w_c (Fortran): it falls")
        savefig(p, plot_path("p03-kapitza-mathieu-runs.png"))

        Th = fortran_csv("kapitza_mathieu_threshold.csv")
        r = range(0.005, 0.32, length=200)
        kap(x) = sqrt(2G * L) / (x * L)
        p = plot(r, 1 .+ 7 .* r .^ 2 ./ 32, lw=2, ls=:dash, c=:gray, label="1 + 7 (a/l)^2 / 32 (first correction)",
            xlabel="a / l", ylabel="w_c / (sqrt(2 g l) / a)", legend=:topleft,
            title="Threshold drive frequency over Kapitza's estimate", size=(800, 500))
        plot!(p, r, [sqrt(-4G / (L * a0_series(2x))) / kap(x) for x in r], lw=2, c=:steelblue,
            label="Mathieu a0(q), series to q^8")
        scatter!(p, Th[:, 1], Th[:, 2] ./ kap.(Th[:, 1]), ms=6, c=:orangered, label="Floquet bisection (Fortran)")
        hline!(p, [1], c=:black, lw=1, label="Kapitza: a w = sqrt(2 g l)")
        savefig(p, plot_path("p03-kapitza-mathieu-threshold.png"))
    end

    if MAKE_ANIMATIONS
        # Exaggerated shaking (a / l = 0.2) so the pivot motion shows in the frames.
        a2 = 0.2
        Th = fortran_csv("kapitza_mathieu_threshold.csv")
        wc2 = Th[findfirst(Th[:, 1] .== a2), 2]
        ws = (1.4 * wc2, 0.8 * wc2)
        hh = 2pi / ws[1] / 200
        nframes, dtf = 160, 0.025
        ys = [SVector(0.3, 0.0), SVector(0.3, 0.0)]
        fs = [pend(a2, w) for w in ws]
        t = 0.0
        anim = Animation()
        for f in 1:nframes
            while t < f * dtf - 1e-12
                ys = [rk4_step(fs[k], t, ys[k], hh) for k in 1:2]
                t += hh
            end
            panels = []
            for k in 1:2
                yp = a2 * cos(ws[k] * t)
                bx, by = sin(ys[k][1]), yp + cos(ys[k][1])
                p = plot([0, bx], [yp, by], lw=4, c=:black, xlims=(-1.3, 1.3), ylims=(-1.3, 1.5),
                    aspect_ratio=:equal, legend=false, grid=false, showaxis=false, ticks=false, titlefontsize=11,
                    title=(k == 1 ? "w = 1.4 w_c: stays up" : "w = 0.8 w_c: falls"))
                plot!(p, [0, 0], [-1.25, 1.45], c=:gray80, ls=:dot)
                plot!(p, [-0.25, 0.25], [yp, yp], lw=6, c=:gray)
                scatter!(p, [bx], [by], ms=12, c=(k == 1 ? :steelblue : :orangered))
                push!(panels, p)
            end
            annotate!(panels[1], -1.25, -1.2, text(@sprintf("a/l = 0.2   t = %.2f s", t), 9, :left, :gray30))
            frame(anim, plot(panels..., layout=(1, 2), size=(700, 420)))
        end
        gif(anim, anim_path("p03-kapitza-mathieu.gif"), fps=25)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
