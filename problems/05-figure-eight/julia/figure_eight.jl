# The three-body figure-eight (see the README). The shared Yoshida 4 step repeats
# the Fortran run step for step; DifferentialEquations.jl (Vern9) is the second solution.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const PERIOD = 6.32591398
const Q0 = SVector(0.97000436, -0.24308753, -0.97000436, 0.24308753, 0.0, 0.0)
const V3 = (-0.93240737, -0.86473146)
const V0 = SVector(-V3[1] / 2, -V3[2] / 2, -V3[1] / 2, -V3[2] / 2, V3[1], V3[2])

function accel(q)
    a = zeros(MVector{6,Float64})
    for i in 1:3, j in 1:3
        i == j && continue
        dx = q[2j-1] - q[2i-1]
        dy = q[2j] - q[2i]
        r3 = sqrt(dx^2 + dy^2)^3
        a[2i-1] += dx / r3
        a[2i] += dy / r3
    end
    return SVector(a)
end

function energy(q, v)
    e = sum(v .^ 2) / 2
    for i in 1:2, j in i+1:3
        e -= 1 / sqrt((q[2i-1] - q[2j-1])^2 + (q[2i] - q[2j])^2)
    end
    return e
end

ang_mom(q, v) = sum(q[2i-1] * v[2i] - q[2i] * v[2i-1] for i in 1:3)
gap(q, v) = sqrt(sum((q - Q0) .^ 2) + sum((v - V0) .^ 2))

function vern9_gap(t)
    prob = ODEProblem((u, p, s) -> vcat(u[SVector{6}(7:12)], accel(u[SVector{6}(1:6)])),
        vcat(Q0, V0), (0.0, t))
    u = solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, save_everystep=false).u[end]
    return gap(u[SVector{6}(1:6)], u[SVector{6}(7:12)])
end

function golden_min(f, a, b; tol=1e-11)
    g = 0.6180339887498949
    c, d = b - (b - a) * g, a + (b - a) * g
    fc, fd = f(c), f(d)
    for _ in 1:60
        if fc < fd
            b, d, fd = d, c, fc
            c = b - (b - a) * g
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + (b - a) * g
            fd = f(d)
        end
        b - a < tol && break
    end
    return (a + b) / 2
end

function main()
    nper, nrun = 2100, 10          # 2100 = 3 x 700: a third of a period is a whole number of steps
    h = PERIOD / nper
    q, v = Q0, V0
    e0 = energy(q, v)
    de = de_early = de_late = 0.0
    pmax = lmax = 0.0
    gap1 = 0.0
    rows = [[0.0, q..., e0]]
    tE, errE, gaps = Float64[], Float64[], Float64[]
    for i in 1:nrun*nper
        q, v = yoshida4_step(accel, q, v, h)
        t = i * h
        err = abs(energy(q, v) - e0) / abs(e0)
        de = max(de, err)
        if i <= nrun * nper ÷ 2
            de_early = de
        else
            de_late = max(de_late, err)
        end
        pmax = max(pmax, abs(v[1] + v[3] + v[5]), abs(v[2] + v[4] + v[6]))
        lmax = max(lmax, abs(ang_mom(q, v)))
        i <= nper && i % 10 == 0 && push!(rows, [t, q..., energy(q, v)])
        if i % 10 == 0
            push!(tE, t)
            push!(errE, err)
            push!(gaps, gap(q, v))
        end
        i == nper && (gap1 = gap(q, v))
    end
    gap10 = gap(q, v)
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("figure_eight_yoshida.csv", "t,x1,y1,x2,y2,x3,y3,E", J)

    gapv = vern9_gap(PERIOD)
    t_best = golden_min(vern9_gap, PERIOD - 1e-4, PERIOD + 1e-4)

    F = fortran_csv("figure_eight_yoshida.csv")
    fr = fortran_results("figure_eight")

    # Choreography: the bodies run the same curve a third of a period apart.
    # Rows are 10 steps apart, so T/3 = 700 steps = 70 rows. Body 2 reaches each
    # point T/3 after body 1, and body 1 reaches each point T/3 after body 3.
    function chase(M)
        n = size(M, 1)
        d2 = maximum(abs(M[i+70, 3+c] - M[i, 1+c]) for i in 1:n-70, c in 1:2)
        d3 = maximum(abs(M[i, 5+c] - M[i+70, 1+c]) for i in 1:n-70, c in 1:2)
        return max(d2, d3)
    end
    checks = [
        check_below("Yoshida 4: back at the start after one period", fr["gap_one_period_yoshida"], gap1, 1e-6),
        check_below("back at the start after one period (Fortran Dormand-Prince, Julia Vern9)",
            fr["gap_one_period_dopri5"], gapv, 1e-6),
        check_below("Yoshida 4: back at the start after ten periods", fr["gap_ten_periods_yoshida"], gap10, 1e-5),
        check_below("Yoshida 4: largest relative energy change, ten periods", fr["energy_drift_yoshida"], de, 1e-9),
        check_below("Yoshida 4: energy error, last five periods / first five",
            fr["energy_err_last_five"] / fr["energy_err_first_five"], de_late / de_early, 1.5),
        check_below("total momentum stays zero", fr["momentum_max"], pmax, 1e-13),
        check_below("total angular momentum stays zero", fr["angmom_max"], lmax, 1e-13),
        check_abs("time of closest return", PERIOD, fr["closest_return_time"], t_best, 1e-7;
            expected_text="6.32591398"),
        check_abs("energy at the start", -1.2871419917663258, fr["energy0"], e0, 1e-15;
            expected_text="-1.28714199177 (from the data)"),
        check_below("choreography: body 2 trails body 1, and body 1 trails body 3, by T/3", chase(F), chase(J), 1e-6),
        check_agree("Yoshida 4 positions at all $(size(F, 1)) saved times", maximum(abs.(F[:, 2:7] .- J[:, 2:7])), 1e-12),
    ]
    ok = write_checks("figure_eight", checks)

    if MAKE_PLOTS
        cols = [:steelblue, :orangered, :seagreen]
        p1 = plot(aspect_ratio=:equal, xlabel="x", ylabel="y", title="One period: three bodies, one curve",
            legend=:topright)
        for b in 1:3
            plot!(p1, J[:, 2b], J[:, 2b+1], c=cols[b], lw=2, label="body $b (Julia)")
            scatter!(p1, F[1:10:end, 2b], F[1:10:end, 2b+1], c=cols[b], ms=2.5, msw=0, label="")
            scatter!(p1, [J[1, 2b]], [J[1, 2b+1]], c=cols[b], ms=7, label="")
        end
        p2 = plot(tE ./ PERIOD, log10.(max.(errE, 1e-17)), c=:black, lw=0.6, label="",
            xlabel="t / T", ylabel="log10 relative energy error", title="Yoshida 4, h = T/2100")
        p3 = plot(tE ./ PERIOD, log10.(gaps), c=:purple, lw=0.8, label="",
            xlabel="t / T", ylabel="log10 distance from start", title="Returns after every period")
        savefig(plot(p1, plot(p2, p3, layout=(2, 1)), layout=(1, 2), size=(1150, 520), margin=4Plots.mm),
            plot_path("p05-figure-eight.png"))
    end

    if MAKE_ANIMATIONS
        cols = [:steelblue, :orangered, :seagreen]
        n = size(J, 1)
        frames = round.(Int, range(1, n, length=101))[1:100]
        tail = n ÷ 4
        anim = @animate for k in frames
            p = plot(aspect_ratio=:equal, xlims=(-1.15, 1.15), ylims=(-0.6, 0.6), legend=false,
                axis=false, grid=false, size=(560, 320), title="Figure-eight choreography")
            plot!(p, J[:, 2], J[:, 3], c=:gray85, lw=1)
            for b in 1:3
                idx = [mod1(i, n) for i in k-tail:k]
                plot!(p, J[idx, 2b], J[idx, 2b+1], c=cols[b], lw=2)
                scatter!(p, [J[k, 2b]], [J[k, 2b+1]], c=cols[b], ms=8, msw=0)
            end
        end
        gif(anim, anim_path("p05-figure-eight.gif"), fps=25)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
