# Fermi-Pasta-Ulam-Tsingou alpha chain, N = 32, alpha = 0.25, all energy in mode 1.
# Solved with the shared hand-written Yoshida 4 (step for step the same as the
# Fortran program) and with DifferentialEquations.jl (Vern9, adaptive 9th order
# Runge-Kutta at a tight tolerance), then checked: total energy, the energy leaving mode 1 and
# coming back (the recurrence), the linear chain's mode frequencies, and Fortran
# against Julia.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots

const N = 32
const ALPHA = 0.25
const SMAT = [sqrt(2.0 / (N + 1)) * sin(j * k * pi / (N + 1)) for k in 1:N, j in 1:N]
const WK = [2 * sin(k * pi / (2 * (N + 1))) for k in 1:N]

"""Spring stretches d_0 .. d_N (index 1 .. N+1), walls at q_0 = q_(N+1) = 0."""
@inline stretches(q) = SVector{N + 1}(ntuple(i -> i == 1 ? q[1] : (i == N + 1 ? -q[N] : q[i] - q[i-1]), N + 1))

"""Force on each mass: d_j + alpha d_j^2 - d_(j-1) - alpha d_(j-1)^2 (same order as Fortran)."""
function make_accel(alpha)
    return function (q)
        d = stretches(q)
        SVector{N}(ntuple(j -> d[j+1] + alpha * d[j+1]^2 - d[j] - alpha * d[j]^2, N))
    end
end

function hamiltonian(q, p, alpha)
    d = stretches(q)
    h = 0.0
    for j in 1:N
        h = h + p[j]^2 / 2
    end
    for j in 1:N+1
        h = h + d[j]^2 / 2 + alpha * d[j]^3 / 3
    end
    return h
end

"""Q_k = sum_j SMAT[k, j] q_j, summed in the same order as the Fortran loop."""
function mode(q, k)
    s = 0.0
    for j in 1:N
        s = s + SMAT[k, j] * q[j]
    end
    return s
end

function mode_energies(q, p)
    return [(mode(p, k)^2 + WK[k]^2 * mode(q, k)^2) / 2 for k in 1:N]
end

"""The first cycle of mode 1's share: below 0.3, back above 0.7 (peak recorded), below 0.3."""
function first_return(ts, share, others)
    phase, fmin, fback, tback, omax = 0, 1.0, 0.0, -1.0, 0.0
    for (t, f, o) in zip(ts, share, others)
        phase < 3 && (omax = max(omax, o))
        if phase == 0
            f < 0.3 && (phase = 1)
        elseif phase == 1
            fmin = min(fmin, f)
            f > 0.7 && (phase = 2)
        elseif phase == 2
            if f > fback
                fback, tback = f, t
            end
            f < 0.3 && (phase = 3)
        end
    end
    return (; fmin, fback, tback, omax)
end

function hermite(s, ya, da, yb, db, h)
    return (2 * s^3 - 3 * s^2 + 1) * ya + (s^3 - 2 * s^2 + s) * h * da +
           (-2 * s^3 + 3 * s^2) * yb + (s^3 - s^2) * h * db
end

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
    # ---- Run 1: the nonlinear chain, same steps as the Fortran program --------
    h, t_run, t_sample, csv_every = 0.05, 40000.0, 1.0, 10
    acc = make_accel(ALPHA)
    q = SVector{N}(ntuple(j -> sin(j * pi / (N + 1)), N))
    p = zero(q)
    h0 = hamiltonian(q, p, ALPHA)
    nsteps, every = round(Int, t_run / h), round(Int, t_sample / h)
    ts, share, others, drift = Float64[], Float64[], Float64[], 0.0
    rows = Vector{Vector{Float64}}()
    ek = mode_energies(q, p)
    push!(rows, [0.0; ek[1:8]; sum(ek); h0])
    frame_every = 85          # snapshots of the chain for the animation, every 85 time units
    frames = Tuple{Float64,Vector{Float64},Vector{Float64}}[(0.0, collect(q), ek[1:8] ./ sum(ek))]
    for i in 1:nsteps
        q, p = yoshida4_step(acc, q, p, h)
        if i % every == 0
            t = i * h
            ek = mode_energies(q, p)
            H = hamiltonian(q, p, ALPHA)
            drift = max(drift, abs(H - h0) / h0)
            push!(ts, t)
            push!(share, ek[1] / sum(ek))
            push!(others, sum(ek[6:N]) / sum(ek))
            i % (every * csv_every) == 0 && push!(rows, [t; ek[1:8]; sum(ek); H])
            if round(Int, t) % frame_every == 0 && t <= 10500
                push!(frames, (t, collect(q), ek[1:8] ./ sum(ek)))
            end
        end
    end
    J = permutedims(reduce(hcat, rows))
    julia_csv_write("fput_modes.csv", "t,E1,E2,E3,E4,E5,E6,E7,E8,Eharm,H", J)
    rj = first_return(ts, share, others)

    # ---- DifferentialEquations.jl: Vern9 (adaptive, 9th order) to past the first return
    # State u = (q, p) as one static vector of length 2N.
    function f1(u, par, t)
        qv = SVector{N}(ntuple(j -> u[j], N))
        a = acc(qv)
        return SVector{2N}(ntuple(j -> j <= N ? u[N+j] : a[j-N], 2N))
    end
    q0 = SVector{N}(ntuple(j -> sin(j * pi / (N + 1)), N))
    u0 = SVector{2N}(ntuple(j -> j <= N ? q0[j] : 0.0, 2N))
    sol = solve(ODEProblem(f1, u0, (0.0, 12000.0)), Vern9(); reltol=1e-13, abstol=1e-13, saveat=1.0)
    de_share = Float64[]
    de_others = Float64[]
    de_drift = 0.0
    for u in sol.u
        qv = SVector{N}(ntuple(j -> u[j], N))
        pv = SVector{N}(ntuple(j -> u[N+j], N))
        e = mode_energies(qv, pv)
        push!(de_share, e[1] / sum(e))
        push!(de_others, sum(e[6:N]) / sum(e))
        de_drift = max(de_drift, abs(hamiltonian(qv, pv, ALPHA) - h0) / h0)
    end
    rd = first_return(sol.t, de_share, de_others)

    # ---- Run 2: the linear chain, six modes excited at once -------------------
    probe = [1, 2, 3, 8, 16, 32]
    acc0 = make_accel(0.0)
    hl, tl = 0.01, 3000.0
    ql = zeros(N)
    for m in probe, j in 1:N
        ql[j] = ql[j] + sin(j * m * pi / (N + 1))
    end
    q = SVector{N}(ql)
    p = zero(q)
    qk = [mode(q, k) for k in probe]
    pk = [mode(p, k) for k in probe]
    crossings = [Float64[] for _ in probe]
    for i in 1:round(Int, tl / hl)
        qk_old, pk_old = qk, pk
        q, p = yoshida4_step(acc0, q, p, hl)
        qk = [mode(q, k) for k in probe]
        pk = [mode(p, k) for k in probe]
        for m in eachindex(probe)
            if qk_old[m] > 0 && qk[m] <= 0 && length(crossings[m]) < 200
                s = hermite_root(qk_old[m], pk_old[m], qk[m], pk[m], hl)
                push!(crossings[m], (i - 1) * hl + s * hl)
            end
        end
    end
    wj = [2pi * (length(c) - 1) / (c[end] - c[1]) for c in crossings]

    # ---- Checks ---------------------------------------------------------------
    F = fortran_csv("fput_modes.csv")
    fr = fortran_results("fput")
    ediff = maximum(abs.(F[:, 2:9] - J[:, 2:9])) / h0
    checks = [
        check_below("total energy, largest relative change (Yoshida 4, h = 0.05)", fr["energy_drift"], drift, 1e-6),
        check_below("total energy, largest relative change (DifferentialEquations Vern9, tolerance 1e-13)",
            fr["energy_drift"], de_drift, 1e-6; expected_text="at most 1.0e-06 (Fortran column: Yoshida 4)"),
        check_below("energy leaves mode 1: smallest share before the return", fr["mode1_fraction_min"], rj.fmin, 0.2),
        check_below("only a few modes take part: largest share of modes 6 to 32 together",
            fr["modes_6_up_max"], rj.omax, 0.1),
        check_above("energy comes back: mode 1's share at the first return", fr["recurrence_fraction"], rj.fback, 0.9),
        check_agree("time of the first return, Fortran and Julia Yoshida 4", abs(fr["recurrence_time"] - rj.tback), 1e-9),
        check_true("time of the first return, Vern9 against Yoshida 4 (sampled every 1 time unit)",
            abs(rd.tback - rj.tback) <= 2.0 && abs(rd.fback - rj.fback) <= 1e-3;
            expected="same peak within 2 time units and 1e-3 in share",
            fortran="Yoshida 4 (Julia): t = $(round(rj.tback, digits=1)), share $(round(rj.fback, digits=5))",
            julia="Vern9: t = $(round(rd.tback, digits=1)), share $(round(rd.fback, digits=5))"),
        check_agree("mode energies E1 to E8 at every saved time, divided by the total energy", ediff, 1e-9),
    ]
    for (m, k) in enumerate(probe)
        push!(checks, check_rel("linear chain, frequency of mode $k", WK[k], fr["w_$k"], wj[m], 1e-6;
            expected_text="2 sin($k pi / 66) = $(round(WK[k], digits=10))"))
    end
    ok = write_checks("fput", checks)
    println("first return: t = ", rj.tback, " (", rj.tback / (2pi / WK[1]), " periods of mode 1), share ", rj.fback)

    if MAKE_PLOTS
        cols = [:black, :orangered, :steelblue, :seagreen, :purple]
        p1 = plot(xlabel="t / T1 (periods of mode 1)", ylabel="share of the harmonic energy",
            title="FPUT, N = 32, alpha = 0.25: energy in the lowest modes", legend=:right, size=(950, 500))
        T1 = 2pi / WK[1]
        for k in 1:5
            plot!(p1, J[:, 1] ./ T1, J[:, k+1] ./ J[:, 10], label="mode $k", c=cols[k], lw=1.5)
            scatter!(p1, F[1:40:end, 1] ./ T1, F[1:40:end, k+1] ./ F[1:40:end, 10], label="", c=cols[k], ms=2.5, msw=0)
        end
        vline!(p1, [rj.tback / T1], c=:gray, ls=:dash, label="first return")
        savefig(p1, plot_path("p08-fput-mode-energies.png"))

        ks = range(0, N + 1, length=400)
        p2 = plot(ks, 2 .* sin.(ks .* pi ./ (2 * (N + 1))), label="2 sin(k pi / (2(N+1)))", c=:gray60, lw=3,
            xlabel="mode number k", ylabel="frequency", title="Linear chain: measured mode frequencies",
            legend=:bottomright, size=(650, 450))
        scatter!(p2, probe, [fr["w_$k"] for k in probe], label="Fortran", ms=7, c=:steelblue)
        scatter!(p2, probe, wj, label="Julia", ms=4, c=:orangered, markershape=:diamond)
        savefig(p2, plot_path("p08-fput-linear-frequencies.png"))
    end

    if MAKE_ANIMATIONS
        T1 = 2pi / WK[1]
        anim = @animate for (t, qs, fr8) in frames
            a = plot([0; qs; 0], 0:N+1, xlims=(-1.6, 1.6), ylims=(0, N + 1), lw=2, c=:steelblue,
                marker=:circle, ms=3, xlabel="displacement", ylabel="mass", legend=false,
                title="t = $(round(t / T1, digits=1)) T1")
            b = bar(1:8, fr8, ylims=(0, 1), c=:orangered, xlabel="mode", ylabel="share of energy",
                legend=false, title="mode energies", xticks=1:8)
            plot(a, b, layout=(1, 2), size=(700, 380))
        end
        gif(anim, anim_path("p08-fput-chain.gif"), fps=15)
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
