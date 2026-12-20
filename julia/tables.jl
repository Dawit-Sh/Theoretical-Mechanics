# Copy each problem's check table (output/checks/<name>.tsv, written by its Julia
# script) into its README, between the lines
#     <!-- checks:begin <name> -->
#     <!-- checks:end -->
# Run on its own with: julia --project julia/tables.jl

function checks_markdown(tsv)
    lines = filter(!isempty, readlines(tsv))
    esc(s) = replace(s, "|" => "\\|")
    out = String[]
    push!(out, "| Check | Expected | Fortran | Julia | Tolerance | Result |")
    push!(out, "|---|---|---|---|---|---|")
    for l in lines[2:end]
        cells = split(l, '\t')
        push!(out, "| " * join(esc.(cells), " | ") * " |")
    end
    return join(out, "\n")
end

function update_tables(root)
    pattern = r"<!-- checks:begin ([A-Za-z0-9_]+) -->.*?<!-- checks:end -->"s
    for group in ("basics", "problems"), folder in readdir(joinpath(root, group))
        readme = joinpath(root, group, folder, "README.md")
        isfile(readme) || continue
        text = read(readme, String)
        changed = false
        text = replace(text, pattern => function (block)
            name = match(pattern, block).captures[1]
            tsv = joinpath(root, "output", "checks", name * ".tsv")
            isfile(tsv) || return block
            changed = true
            "<!-- checks:begin $name -->\n" * checks_markdown(tsv) * "\n<!-- checks:end -->"
        end)
        if changed
            write(readme, text)
            println("tables: updated ", joinpath(group, folder, "README.md"))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    update_tables(normpath(joinpath(@__DIR__, "..")))
end
