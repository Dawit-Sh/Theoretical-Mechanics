# Build and run everything, then refresh the check tables in the READMEs.
#
#   julia --project run.jl                    every problem
#   julia --project run.jl heavy-top fput     only folders whose name contains a word given
#   julia --project run.jl --julia-only ...   skip the Fortran build and runs
#
# Run it from the repo root. fpm and gfortran must be on the PATH.

const ROOT = @__DIR__
cd(ROOT)
include(joinpath(ROOT, "julia", "tables.jl"))

function find_items()
    items = Tuple{String,String}[]          # (folder, program name)
    for group in ("basics", "problems")
        isdir(joinpath(ROOT, group)) || continue
        for folder in sort(readdir(joinpath(ROOT, group)))
            fdir = joinpath(ROOT, group, folder, "fortran")
            isdir(fdir) || continue
            for f in readdir(fdir)
                endswith(f, ".f90") && push!(items, (joinpath(group, folder), splitext(f)[1]))
            end
        end
    end
    return items
end

function main(args)
    julia_only = "--julia-only" in args
    words = filter(a -> !startswith(a, "--"), args)
    items = filter(find_items()) do (folder, _)
        isempty(words) || any(w -> occursin(w, folder), words)
    end
    failed = String[]

    if !julia_only
        println("== fpm build")
        run(`fpm build --profile release`)
        for (folder, prog) in items
            println("\n== Fortran: ", folder)
            p = run(ignorestatus(`fpm run --profile release $prog`))
            p.exitcode == 0 || push!(failed, "$folder (Fortran)")
        end
    end

    for (folder, prog) in items
        script = joinpath(ROOT, folder, "julia", prog * ".jl")
        isfile(script) || continue
        println("\n== Julia: ", folder)
        ok = try
            # A fresh module per script, with the include/eval a `module` block would give it.
            m = Module(Symbol(prog))
            Core.eval(m, :(include(p) = Base.include($m, p)))
            Core.eval(m, :(eval(x) = Core.eval($m, x)))
            Base.include(m, script)
            Core.eval(m, :(main()))
        catch err
            showerror(stdout, err, catch_backtrace())
            println()
            false
        end
        ok === true || push!(failed, "$folder (Julia)")
    end

    update_tables(ROOT)

    println()
    if isempty(failed)
        println("All ", length(items), " problems passed their checks.")
    else
        println("Failed: ", join(failed, ", "))
        exit(1)
    end
end

main(ARGS)
