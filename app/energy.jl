# Julia's side of the energy work: finds the kit, hands it molecules, reads the answers.
module Energy
using Printf
import ..Palette: json
const KIT = get(ENV, "PALETTE_KIT", Sys.iswindows() ? joinpath(get(ENV, "LOCALAPPDATA", homedir()), "GodsPalette", "energy-kit") : joinpath(homedir(), ".gods-palette", "energy-kit"))
python() = Sys.iswindows() ? joinpath(KIT, "python.exe") : joinpath(KIT, "bin", "python")
installed() = isfile(python())
"Run a job file. `each` is called with every line the worker prints, `started` once with the running program, so it can be stopped."
function run_job(each, job; threads=max(1, Sys.CPU_THREADS ÷ 2), started=p -> nothing)
    installed() || error("The energy kit isn't installed yet. Double-click palette-energy-setup.bat first.")
    path = Sys.iswindows() ? join([KIT, joinpath(KIT, "Library", "mingw-w64", "bin"), joinpath(KIT, "Library", "bin"), joinpath(KIT, "Scripts"), get(ENV, "PATH", "")], ';') : ENV["PATH"]
    cmd = addenv(Cmd(`$(python()) -I $(joinpath(@__DIR__, "energy", "worker.py")) $job $threads`; windows_hide=true), "PATH" => path); err = IOBuffer(); other = String[]; done = false
    p = open(pipeline(ignorestatus(cmd); stderr=err)); started(p); for l in eachline(p); startswith(l, "{") || (push!(other, l); continue); q = json(l); q["kind"] == "end" && (done = true); each(q); end; wait(p)
    done || error("The energy worker stopped early.\n" * last(join(other, "\n") * String(take!(err)), 1500)); nothing
end
function check(io=stdout)
    job = joinpath(@__DIR__, "energy", "check.json"); C = json(read(job, String)); want = Dict(m["id"] => m for m in C["molecules"]); got = Dict{String,Any}(); n = length(want); t = time()
    println(io, "Working out ", n, " molecules. The big ones at the end take the longest."); flush(io)
    run_job(job) do q
        if q["kind"] == "start"; @printf(io, "Python %s on %s, %d threads, Julia %s\n", q["python"], q["system"], q["threads"], VERSION)
        elseif q["kind"] == "done"; got[q["id"]] = q; @printf(io, "%3d of %d  %-14s %6.1f seconds  %s\n", length(got), n, q["id"], q["seconds"], q["ok"] ? "" : "PROBLEM " * string(get(q, "problem", "it did not settle"))); end
        flush(io)
    end
    ok = length(got) == n && all(q -> q["ok"], values(got)); lim = C["limits"]
    if ok
        side(L) = sum(got[x]["energy"]+got[x]["zero_point"] for x in L); println(io, "\nHeat given off (minus) or taken in (plus), kJ/mol\n", rpad("reaction", 60), "    here   before  measured")
        for r in C["reactions"]
            v = side(r["right"])-side(r["left"]); good = abs(v-r["ours_kJ"]) <= lim["each_reaction_kJ"]; ok &= good; @printf(io, "%-60s %7.1f  %7.1f  %7.1f  %s\n", first(r["text"], 60), v, r["ours_kJ"], r["measured_kJ"], good ? "same" : "DIFFERENT")
        end
        z = maximum(abs(got[k]["zero_point"]-want[k]["zero_point"]) for k in keys(want)); ok &= z <= lim["each_zero_point_kJ"]; @printf(io, "\nZero-point energies: worst difference %.3f kJ/mol (allowed %g). Reactions: allowed %g.\n", z, lim["each_zero_point_kJ"], lim["each_reaction_kJ"])
    end
    @printf(io, "Took %.1f minutes\n%s\n", (time()-t)/60, ok ? "PASS" : "FAIL"); ok
end
end
