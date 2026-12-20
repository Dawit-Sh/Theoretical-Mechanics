# Mercury's perihelion advance (see the README). The shared Yoshida 4 repeats the
# Fortran runs step for step; DifferentialEquations.jl (Vern9 with an event at
# each perihelion) is the second solution, in place of the Fortran Dormand-Prince.
include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl"))
using .Mech
using DifferentialEquations, StaticArrays, Plots, Printf

const ECC = 0.205630
const GM_SUN, C_LIGHT, A_MERC, PERIOD_DAYS = 1.32712440018e20, 299792458.0, 5.7909e10, 87.969
const ORBITS_PER_CENTURY = 36525.0 / PERIOD_DAYS
const ARCSEC = 180.0 / pi * 3600.0
const C2_MERCURY = C_LIGHT^2 * A_MERC / GM_SUN
const C2_SCALE = (200.0, 1e3, 1e4, 1e5)
const NORB = 1000

function accel(q, kgr)
    r2 = q[1]^2 + q[2]^2
    r = sqrt(r2)
    f = -(1 + kgr / r2) / (r2 * r)
    return SVector(f * q[1], f * q[2])
end

function energy(q, v, kgr)
    r = sqrt(q[1]^2 + q[2]^2)
    return (v[1]^2 + v[2]^2) / 2 - 1 / r - kgr / (3 * r^3)
end

function runge_lenz(q, v)
    h = q[1] * v[2] - q[2] * v[1]
    r = sqrt(q[1]^2 + q[2]^2)
    return SVector(h * v[2] - q[1] / r, -h * v[1] - q[2] / r)
end

"""Exact advance per orbit from the elliptic integral (see the README and the Fortran)."""
function exact_advance(c2)
    h = sqrt((1 - ECC) * (1 + ECC))
    u2 = 1 / (1 - ECC)
    en = (1 + ECC) / (1 - ECC) / 2 - u2 - h^2 * u2^3 / c2
    s = c2 / 2 - u2
    p = -en * c2 / (h^2 * u2)
    u3 = (s + sqrt(s^2 - 4 * p)) / 2
    u1 = p / u3
    m = (u2 - u1) / (u3 - u1)
    return 4 * ellipk(m) / sqrt(2 * (u3 - u1) / c2) - 2pi
end

first_order(c2) = 6pi / (c2 * (1 - ECC^2))
relerr(x, ref) = abs(x - ref) / abs(ref)

function fit_slope(x, y)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
end

start() = (SVector(1 - ECC, 0.0), SVector(0.0, sqrt((1 + ECC) / (1 - ECC))))

unwrap(th, prev) = th + 2pi * round((prev - th) / 2pi)

"""Yoshida 4, nper steps per 2 pi, until norb perihelion passages. As the Fortran."""
function perihelia(c2, gr; norb=NORB, nper=1000, keep_path=false)
    q, v = start()
    h0 = q[1] * v[2]
    kgr = gr ? 3 * h0^2 / c2 : 0.0
    acc = x -> accel(x, kgr)
    e0 = energy(q, v, kgr)
    edrift = hdrift = 0.0
    a0 = runge_lenz(q, v)
    ang = [atan(a0[2], a0[1])]
    path = [q]
    pidx = [1]        # index in path of each perihelion (when keep_path)
    dt = 2pi / nper
    i = 0
    while length(ang) <= norb
        i += 1
        ao = runge_lenz(q, v)
        rvo = q[1] * v[1] + q[2] * v[2]
        q, v = yoshida4_step(acc, q, v, dt)
        if i % 10 == 0
            edrift = max(edrift, abs((energy(q, v, kgr) - e0) / e0))
            hdrift = max(hdrift, abs((q[1] * v[2] - q[2] * v[1] - h0) / h0))
        end
        keep_path && i % 5 == 0 && push!(path, q)
        rvn = q[1] * v[1] + q[2] * v[2]
        if rvo < 0 && rvn >= 0
            an = runge_lenz(q, v)
            s = -rvo / (rvn - rvo)
            ai = ao + s * (an - ao)
            push!(ang, unwrap(atan(ai[2], ai[1]), ang[end]))
            push!(pidx, length(path))
        end
    end
    return (ang=ang, edrift=edrift, hdrift=hdrift, path=path, pidx=pidx)
end

"""Vern9 with an event at each perihelion (r.v = 0, rising): the position angle there."""
function vern9_perihelia(c2, gr; norb=NORB)
    q, v = start()
    kgr = gr ? 3 * (q[1] * v[2])^2 / c2 : 0.0
    ang = [0.0]
    f(u, p, t) = SVector(u[3], u[4], accel(SVector(u[1], u[2]), kgr)...)
    cb = ContinuousCallback((u, t, integ) -> u[1] * u[3] + u[2] * u[4],
        integ -> begin
            push!(ang, unwrap(atan(integ.u[2], integ.u[1]), ang[end]))
            length(ang) > norb && terminate!(integ)
        end, nothing; save_positions=(false, false))
    prob = ODEProblem(f, SVector(q..., v...), (0.0, 2pi * (norb + 2)))
    solve(prob, Vern9(); reltol=1e-13, abstol=1e-13, callback=cb, save_everystep=false)
    return ang
end

function main()
    n = collect(0.0:NORB)
    gr = perihelia(C2_MERCURY, true)
    nw = perihelia(C2_MERCURY, false)
    adv_y = fit_slope(n, gr.ang) - fit_slope(n, nw.ang)
    v_gr = vern9_perihelia(C2_MERCURY, true)
    v_nw = vern9_perihelia(C2_MERCURY, false)
    adv_v = fit_slope(n, v_gr)
    adv_vn = fit_slope(n, v_nw)
    exact_m = exact_advance(C2_MERCURY)
    to_sec(a) = a * ARCSEC * ORBITS_PER_CENTURY

    adv_s = Float64[]
    for c2 in C2_SCALE
        push!(adv_s, fit_slope(n, perihelia(c2, true).ang) - fit_slope(n, perihelia(c2, false).ang))
    end
    ex_s = exact_advance.(C2_SCALE)
    adv_half = fit_slope(n, perihelia(1e3, true; nper=2000).ang) - fit_slope(n, perihelia(1e3, false; nper=2000).ang)
    order_ratio = (adv_s[2] - ex_s[2]) / (adv_half - ex_s[2])

    J = hcat(n, gr.ang, nw.ang)
    julia_csv_write("perihelion_precession_mercury.csv", "orbit,angle_gr_yoshida,angle_newton_yoshida", J)
    F = fortran_csv("perihelion_precession_mercury.csv")
    fr = fortran_results("perihelion_precession")
    fs = [fr["advance_scale_$k"] for k in 1:4]

    checks = [
        check_rel("Mercury, Yoshida 4 (GR minus Newton): arcsec per century", 42.98,
            fr["arcsec_century_yoshida"], to_sec(adv_y), 1e-3; expected_text="42.98"),
        check_rel("Mercury, adaptive (Fortran Dormand-Prince, Julia Vern9): arcsec per century", 42.98,
            fr["arcsec_century_dopri5"], to_sec(adv_v), 1e-3; expected_text="42.98"),
        check_below("Mercury, Yoshida 4: relative error against the exact elliptic value",
            relerr(fr["advance_yoshida"], exact_m), relerr(adv_y, exact_m), 1e-6),
        check_below("Mercury, adaptive: relative error against the exact elliptic value",
            relerr(fr["advance_dopri5"], exact_m), relerr(adv_v, exact_m), 1e-6),
        check_below("Mercury, adaptive: advance of the Newtonian orbit (rad per orbit)",
            abs(fr["newton_advance_dopri5"]), abs(adv_vn), 1e-12),
    ]
    for k in 2:4
        push!(checks, check_rel(@sprintf("c^2 a/GM = %.0f: advance / first-order formula", C2_SCALE[k]), 1.0,
            fs[k] / first_order(C2_SCALE[k]), adv_s[k] / first_order(C2_SCALE[k]), 1e-2))
    end
    for k in 1:4
        push!(checks, check_below(@sprintf("c^2 a/GM = %.0f: relative error against the exact elliptic value %.10g",
                C2_SCALE[k], ex_s[k]), relerr(fs[k], ex_s[k]), relerr(adv_s[k], ex_s[k]), 1e-6))
    end
    append!(checks, [
        check_rel("c^2 a/GM = 1000: error with 1000 steps per orbit / with 2000", 16.0,
            fr["order_ratio"], order_ratio, 0.05),
        check_below("Yoshida 4, Mercury: largest relative energy error",
            max(fr["energy_drift_1"], fr["energy_drift_2"]), max(gr.edrift, nw.edrift), 1e-8),
        check_below("Yoshida 4, Mercury: largest relative change of h",
            max(fr["h_drift_1"], fr["h_drift_2"]), max(gr.hdrift, nw.hdrift), 1e-12),
        check_agree("Yoshida 4 perihelion angles, Mercury, GR on and off (1001 each)",
            maximum(abs.(F[:, 2:3] .- J[:, 2:3])), 1e-13),
        check_true("Yoshida 4 advances at the four values of c^2 a/GM", maximum(abs.(fs .- adv_s) ./ abs.(ex_s)) <= 1e-10;
            expected="Fortran = Julia", julia=@sprintf("largest relative difference %.1e", maximum(abs.(fs .- adv_s) ./ abs.(ex_s))),
            tolerance="relative 1.0e-10"),
    ])
    ok = write_checks("perihelion_precession", checks)

    if MAKE_PLOTS || MAKE_ANIMATIONS
        ros = perihelia(200.0, true; norb=62, keep_path=true)
    end
    if MAKE_PLOTS
        make_plots(ros, gr, nw, v_gr, F, adv_y, adv_s, ex_s)
    end
    if MAKE_ANIMATIONS
        make_animation(ros)
    end
    return ok
end

function make_plots(ros, gr, nw, v_gr, F, adv_y, adv_s, ex_s)
    # 1. the exaggerated rosette: the first 12 orbits, shading from light to dark
    P = ros.path
    p = plot(aspect_ratio=:equal, legend=:topright, xlabel="x / a", ylabel="y / a", grid=false,
        title="c^2 a / GM = 200: the first 12 orbits", xlims=(-1.35, 1.35), ylims=(-1.35, 1.35))
    for j in 1:12
        seg = P[ros.pidx[j]:ros.pidx[j+1]]
        plot!(p, first.(seg), last.(seg), c=cgrad(:blues)[0.3+0.7*j/12], lw=1.2, label=j == 12 ? "orbit" : "")
    end
    rp = 1 - ECC
    for j in 1:13
        th = ros.ang[j]
        plot!(p, [0, 1.3 * cos(th)], [0, 1.3 * sin(th)], c=:orangered, lw=0.6, alpha=0.5, label="")
    end
    scatter!(p, rp .* cos.(ros.ang[1:13]), rp .* sin.(ros.ang[1:13]), c=:orangered, ms=4, msw=0,
        label=@sprintf("perihelia, %.2f deg apart", rad2deg(ros.ang[2] - ros.ang[1])))
    scatter!(p, [0.0], [0.0], c=:gold, ms=9, msw=0.5, label="Sun")
    savefig(plot(p, size=(620, 620), margin=3Plots.mm), plot_path("p07-perihelion-precession-rosette.png"))

    # 2. Mercury: Runge-Lenz angle against orbit number
    n = 0:NORB
    sec = x -> x .* ARCSEC
    q = plot(n, sec(gr.ang .- nw.ang), c=:black, lw=2, label="Yoshida 4, GR minus Newton",
        xlabel="orbits of Mercury", ylabel="perihelion direction (arcsec)", legend=:topleft,
        title=@sprintf("Mercury: %.4f arcsec per orbit = %.2f arcsec per century",
            adv_y * ARCSEC, adv_y * ARCSEC * ORBITS_PER_CENTURY))
    plot!(q, n, sec(nw.ang), c=:gray, lw=1.5, ls=:dash, label="Yoshida 4, Newton alone (method error)")
    scatter!(q, n[1:50:end], sec(F[1:50:end, 4]), c=:orangered, ms=4, msw=0, label="Fortran Dormand-Prince")
    scatter!(q, n[26:50:end], sec(v_gr[26:50:end]), c=:seagreen, ms=4, msw=0, marker=:diamond, label="Julia Vern9")
    savefig(plot(q, size=(760, 480), margin=4Plots.mm), plot_path("p07-perihelion-precession-mercury.png"))

    # 3. how the advance scales with c~^2
    cs = 10 .^ range(log10(150), log10(1e8), length=200)
    c2pts = [collect(C2_SCALE); C2_MERCURY]
    advpts = [adv_s; adv_y]
    r1 = plot(cs, exact_advance.(cs), xscale=:log10, yscale=:log10, c=:black, lw=1.5, label="exact (elliptic integral)",
        xlabel="c^2 a / GM", ylabel="advance per orbit (rad)", title="Advance per orbit")
    plot!(r1, cs, first_order.(cs), c=:orangered, ls=:dash, lw=1.5, label="first order, 6 pi GM / (c^2 a (1 - e^2))")
    scatter!(r1, c2pts, advpts, c=:steelblue, ms=5, msw=0, label="Yoshida 4 (last point: Mercury)")
    r2 = plot(1 ./ cs, exact_advance.(cs) ./ first_order.(cs), xscale=:log10, c=:black, lw=1.5,
        label="exact", xlabel="GM / (c^2 a)", ylabel="advance / first-order formula",
        title="Beyond first order", legend=:topleft)
    scatter!(r2, 1 ./ c2pts, advpts ./ first_order.(c2pts), c=:steelblue, ms=5, msw=0, label="Yoshida 4")
    savefig(plot(r1, r2, layout=(1, 2), size=(1150, 470), margin=5Plots.mm),
        plot_path("p07-perihelion-precession-scaling.png"))
end

function make_animation(ros)
    # 30 orbits (about half a turn of the perihelion): the last two orbits as a
    # trail, every perihelion so far, and the line to the newest one.
    P = ros.path
    xs, ys = first.(P), last.(P)
    rp = 1 - ECC
    last_pt = ros.pidx[31]
    idx = round.(Int, range(2, last_pt, length=120))
    anim = @animate for k in idx
        norbit = count(<=(k), ros.pidx) - 1
        p = plot(aspect_ratio=:equal, legend=false, grid=false, axis=false, xlims=(-1.3, 1.3), ylims=(-1.3, 1.3),
            size=(480, 480), title=@sprintf("c^2 a / GM = 200: orbit %d", norbit))
        lo = max(1, k - 400)
        plot!(p, xs[lo:k], ys[lo:k], c=:steelblue, lw=1.2)
        np = norbit + 1
        scatter!(p, rp .* cos.(ros.ang[1:np]), rp .* sin.(ros.ang[1:np]), c=:orangered, ms=3, msw=0)
        plot!(p, [0, 1.25 * cos(ros.ang[np])], [0, 1.25 * sin(ros.ang[np])], c=:orangered, lw=1)
        scatter!(p, [0.0], [0.0], c=:gold, ms=8, msw=0.5)
        scatter!(p, [xs[k]], [ys[k]], c=:black, ms=4, msw=0)
    end
    gif(anim, anim_path("p07-perihelion-precession.gif"), fps=20)
end

if abspath(PROGRAM_FILE) == @__FILE__
    finish(main())
end
