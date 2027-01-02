# Runs the cells of the manual (cells.jl) in one session and writes out/cells.json with the code, the printed text and the
# value of each, and out/ID.svg for figures. From the folder docs/manual, with threads:
#     julia -t auto --project=ENV run_cells.jl [--from ID | --only ID,ID]
# ENV needs Cosmic, CairoMakie, JSON, ForwardDiff, AdvancedHMC and MCMCDiagnosticTools. The last cell reads two files of
# github.com/CobayaSampler/bao_data (folder desi_bao_dr2), to be put in docs/manual.
using JSON, CairoMakie
include("cells.jl")
update_theme!(fontsize=13, palette=(color=["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"],),
    Lines=(linewidth=2,), Axis=(xgridcolor=(:black, 0.07), ygridcolor=(:black, 0.07), topspinevisible=false, rightspinevisible=false),
    Legend=(framevisible=false,))
start = (i = findfirst(==("--from"), ARGS)) === nothing ? 1 : findfirst(x -> first(x) == ARGS[i+1], CELLS)
chosen = (i = findfirst(==("--only"), ARGS)) === nothing ? nothing : split(ARGS[i+1], ",")
results = start > 1 || chosen !== nothing ? JSON.parsefile("out/cells.json") : Dict{String,Any}()
for (n, (id, code)) in enumerate(CELLS)
    (n < start || !(chosen === nothing || id in chosen)) && !(id in ("load", "tour")) && continue       # these two define what the others use
    file = tempname()
    seconds = @elapsed value = open(io -> redirect_stdout(() -> include_string(Main, code, id), io), file, "w")
    figure = value isa Figure
    figure && save("out/$id.svg", value)
    text = figure || value === nothing || id in ("load",) ? nothing :
           repr(MIME("text/plain"), value; context=IOContext(stdout, :limit => true, :compact => true))
    results[id] = Dict("n" => n, "code" => strip(code), "stdout" => rstrip(read(file, String)), "text" => text,
        "fig" => figure ? "out/$id.svg" : nothing, "seconds" => round(seconds; digits=1))
    println("[", n, "] ", id, "  ", round(seconds; digits=1), " s   ", something(text, ""))
    flush(stdout)
    open(io -> JSON.print(io, results, 1), "out/cells.json", "w")
end
