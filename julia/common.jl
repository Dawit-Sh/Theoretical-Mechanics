# Shared Julia code for every problem.
#
# * The same hand-written integrators as src/mech_integrators.f90 (RK4, leapfrog,
#   Yoshida 4), with the arithmetic in the same order, so a Julia run and a
#   Fortran run agree step for step to rounding error.
# * The same special functions as src/mech_special.f90.
# * Reading the Fortran CSV files, writing Julia CSV files.
# * The check table: each problem's script builds a list of checks, writes it to
#   output/checks/<name>.tsv, and julia/tables.jl copies it into the README.
#
# Each problem script starts with
#     include(joinpath(@__DIR__, "..", "..", "..", "julia", "common.jl")); using .Mech

# Draw plots off screen (no windows), also on machines with no display.
haskey(ENV, "GKSwstype") || (ENV["GKSwstype"] = "100")

module Mech

using Printf
using StaticArrays

export ROOT, fortran_csv, fortran_results, julia_csv_write, read_csv
export rk4_step, leapfrog_step, yoshida4_step, YOSHIDA_W1, YOSHIDA_W0
export agm, ellipk, jacobi_sncndn, bisect, simpson
export Check, check_rel, check_abs, check_below, check_above, check_agree, check_true
export write_checks, report, finish, plot_path, anim_path, MAKE_PLOTS, MAKE_ANIMATIONS, fmt

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT_FORTRAN = joinpath(ROOT, "output", "fortran")
const OUT_JULIA = joinpath(ROOT, "output", "julia")
const OUT_CHECKS = joinpath(ROOT, "output", "checks")

# Set MECH_NO_PLOTS=1 or MECH_NO_ANIMATIONS=1 to skip figures (CI skips the GIFs).
const MAKE_PLOTS = get(ENV, "MECH_NO_PLOTS", "0") != "1"
const MAKE_ANIMATIONS = MAKE_PLOTS && get(ENV, "MECH_NO_ANIMATIONS", "0") != "1"

plot_path(name) = (mkpath(joinpath(ROOT, "plots")); joinpath(ROOT, "plots", name))
anim_path(name) = (mkpath(joinpath(ROOT, "animations")); joinpath(ROOT, "animations", name))

# ---------------------------------------------------------------------------
# CSV files
# ---------------------------------------------------------------------------

"""Read a CSV with a header line. Returns (header::Vector{String}, data::Matrix{Float64})."""
function read_csv(path)
    lines = filter(!isempty, strip.(readlines(path)))
    header = String.(strip.(split(lines[1], ',')))
    rows = [parse.(Float64, strip.(split(l, ','))) for l in lines[2:end]]
    data = isempty(rows) ? zeros(0, length(header)) : permutedims(reduce(hcat, rows))
    return header, data
end

"""Read output/fortran/<name> as a matrix (header dropped)."""
function fortran_csv(name)
    path = joinpath(OUT_FORTRAN, name)
    isfile(path) || error("$path is missing: run the Fortran program first (fpm run --profile release <name>)")
    return read_csv(path)[2]
end

"""Read output/fortran/<prog>_results.csv into a Dict name => value."""
function fortran_results(prog)
    path = joinpath(OUT_FORTRAN, prog * "_results.csv")
    isfile(path) || error("$path is missing: run the Fortran program first")
    d = Dict{String,Float64}()
    for l in readlines(path)[2:end]
        isempty(strip(l)) && continue
        k, v = split(l, ',')
        d[strip(k)] = parse(Float64, strip(v))
    end
    return d
end

"""Write a matrix to output/julia/<name> with a header."""
function julia_csv_write(name, header::AbstractString, data::AbstractMatrix)
    mkpath(OUT_JULIA)
    open(joinpath(OUT_JULIA, name), "w") do io
        println(io, header)
        for i in axes(data, 1)
            println(io, join((@sprintf("%.16e", x) for x in data[i, :]), ","))
        end
    end
end

# ---------------------------------------------------------------------------
# Integrators (same arithmetic order as src/mech_integrators.f90)
# ---------------------------------------------------------------------------

"""One classic RK4 step for dy/dt = f(t, y) on a static vector. Returns the new y."""
@inline function rk4_step(f, t, y, h)
    k1 = f(t, y)
    k2 = f(t + h / 2, y + (h / 2) * k1)
    k3 = f(t + h / 2, y + (h / 2) * k2)
    k4 = f(t + h, y + h * k3)
    return y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
end

"""Stormer-Verlet, drift-kick-drift, for q'' = a(q). Returns (q, v)."""
@inline function leapfrog_step(acc, q, v, h)
    q = q + (h / 2) * v
    v = v + h * acc(q)
    q = q + (h / 2) * v
    return q, v
end

const YOSHIDA_W1 = 1.3512071919596578
const YOSHIDA_W0 = -1.7024143839193153

"""Yoshida's 4th order step: leapfrog steps of w1 h, w0 h, w1 h. Returns (q, v)."""
@inline function yoshida4_step(acc, q, v, h)
    q, v = leapfrog_step(acc, q, v, YOSHIDA_W1 * h)
    q, v = leapfrog_step(acc, q, v, YOSHIDA_W0 * h)
    q, v = leapfrog_step(acc, q, v, YOSHIDA_W1 * h)
    return q, v
end

# ---------------------------------------------------------------------------
# Special functions (same algorithms as src/mech_special.f90)
# ---------------------------------------------------------------------------

function agm(a0, b0)
    a, b = float(a0), float(b0)
    for _ in 1:60
        an = (a + b) / 2
        b = sqrt(a * b)
        a = an
        abs(a - b) <= 1e-16 * a && break
    end
    return a
end

"""Complete elliptic integral of the first kind, parameter m = k^2."""
ellipk(m) = pi / (2 * agm(1.0, sqrt(1 - m)))

"""Jacobi sn, cn, dn of u with parameter m = k^2 (Abramowitz and Stegun 16.4)."""
function jacobi_sncndn(u, m)
    nmax = 40
    a = zeros(nmax + 1)   # a[n+1] holds a_n
    c = zeros(nmax + 1)
    a[1] = 1.0
    b = sqrt(1 - m)
    c[1] = sqrt(m)
    n = 0
    while abs(c[n+1]) > 1e-16 && n < nmax
        an = (a[n+1] + b) / 2
        c[n+2] = (a[n+1] - b) / 2
        b = sqrt(a[n+1] * b)
        n += 1
        a[n+1] = an
    end
    phi = 2.0^n * a[n+1] * u
    for j in n:-1:1
        phi = (phi + asin(c[j+1] / a[j+1] * sin(phi))) / 2
    end
    sn, cn = sin(phi), cos(phi)
    # dn^2 = (1 - m) + m cn^2: no 0/0 at u = K, unlike cos(phi0) / cos(phi1 - phi0).
    dn = sqrt((1 - m) + m * cn^2)
    return sn, cn, dn
end

"""Root of f in [a, b] by bisection."""
function bisect(f, a0, b0, tol)
    a, b = float(a0), float(b0)
    fa = f(a)
    x = (a + b) / 2
    for _ in 1:200
        x = (a + b) / 2
        b - a <= tol && break
        fx = f(x)
        fx == 0 && break
        if sign(fx) == sign(fa)
            a, fa = x, fx
        else
            b = x
        end
    end
    return x
end

"""Composite Simpson rule with n intervals (rounded up to even)."""
function simpson(f, a, b, n0)
    n = n0 + n0 % 2
    h = (b - a) / n
    s = f(a) + f(b)
    for i in 1:2:n-1
        s += 4 * f(a + i * h)
    end
    for i in 2:2:n-2
        s += 2 * f(a + i * h)
    end
    return s * h / 3
end

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------

"""One row of a problem's check table."""
struct Check
    name::String
    expected::String
    fortran::String
    julia::String
    tolerance::String
    pass::Bool
end

fmt(x::Real) = x == 0 ? "0" : (1e-3 <= abs(x) < 1e6 ? @sprintf("%.10g", x) : @sprintf("%.4e", x))
fmt(x) = string(x)
fmte(x) = @sprintf("%.1e", x)

"""Both languages within a relative tolerance of an expected value."""
function check_rel(name, expected, f, j, tol; expected_text=fmt(expected))
    ok = abs(f - expected) <= tol * abs(expected) && abs(j - expected) <= tol * abs(expected)
    Check(name, expected_text, fmt(f), fmt(j), "relative " * fmte(tol), ok)
end

"""Both languages within an absolute tolerance of an expected value."""
function check_abs(name, expected, f, j, tol; expected_text=fmt(expected))
    ok = abs(f - expected) <= tol && abs(j - expected) <= tol
    Check(name, expected_text, fmt(f), fmt(j), "absolute " * fmte(tol), ok)
end

"""Both values at most `limit` (errors, drifts)."""
function check_below(name, f, j, limit; expected_text="at most " * fmte(limit))
    Check(name, expected_text, fmt(f), fmt(j), "", f <= limit && j <= limit)
end

"""Both values at least `limit`."""
function check_above(name, f, j, limit; expected_text="at least " * fmt(limit))
    Check(name, expected_text, fmt(f), fmt(j), "", f >= limit && j >= limit)
end

"""Fortran and Julia agree: `diff` is the largest difference found."""
function check_agree(name, diff, tol)
    Check(name, "Fortran = Julia", "", "largest difference " * fmte(diff), "absolute " * fmte(tol), diff <= tol)
end

"""Anything else: a pass/fail with free text in each column."""
check_true(name, ok; expected="", fortran="", julia="", tolerance="") =
    Check(name, expected, fortran, julia, tolerance, ok)

"""Write output/checks/<prog>.tsv and print the checks."""
function write_checks(prog, checks::Vector{Check})
    mkpath(OUT_CHECKS)
    open(joinpath(OUT_CHECKS, prog * ".tsv"), "w") do io
        println(io, join(["check", "expected", "fortran", "julia", "tolerance", "pass"], '\t'))
        for c in checks
            println(io, join([c.name, c.expected, c.fortran, c.julia, c.tolerance, c.pass ? "pass" : "FAIL"], '\t'))
        end
    end
    report(prog, checks)
    return all(c.pass for c in checks)
end

function report(prog, checks)
    for c in checks
        println(c.pass ? "PASS  " : "FAIL  ", c.name, "  expected ", c.expected,
            "  fortran ", c.fortran, "  julia ", c.julia, "  ", c.tolerance)
    end
    np = count(c -> c.pass, checks)
    println(prog, ": ", np, " checks passed, ", length(checks) - np, " failed")
end

"""End a script run on its own: exit with code 1 if any check failed."""
finish(ok::Bool) = ok || exit(1)

end # module Mech
