# The energy work list: takes molecules by name, works them out one by one, and writes every answer in a book so it's never done twice.
module Work
using SHA
import ..Palette: json
import ..Energy
const RECIPE = "GFN2-xTB shape + M06-2X/def2-TZVP, v1"; const CLIMB = "string and top with PBE0/def2-SVP, energy M06-2X/def2-TZVP, v2"
const MOL = json(read(joinpath(@__DIR__, "energy", "molecules.json"), String)); const FILE = get(ENV, "PALETTE_BOOK", joinpath(dirname(Energy.KIT), "energies.jsonl"))
const BOOK = Dict{String,Any}(); const FAILED = Dict{String,String}(); const LINE = String[]; const NOW = Ref(""); const STEP = Ref(""); const SINCE = Ref(0.0); const PROC = Ref{Any}(nothing); const RUNNING = Ref(false); const HALT = Ref(false)
# Julia -> JSON text
jot(x::AbstractString) = (io = IOBuffer(); print(io, '"'); for c in x; c == '"' ? print(io, "\\\"") : c == '\\' ? print(io, "\\\\") : c == '\n' ? print(io, "\\n") : c < ' ' ? print(io, ' ') : print(io, c); end; print(io, '"'); String(take!(io)))
jot(x::Bool) = x ? "true" : "false"; jot(::Nothing) = "null"; jot(x::Integer) = string(x); jot(x::Real) = isfinite(x) ? (isinteger(x) && abs(x) < 1e15 ? string(Int(x)) : string(Float64(x))) : "null"
jot(x::AbstractVector) = "[" * join(jot.(x), ",") * "]"; jot(x::AbstractDict) = "{" * join((jot(string(k)) * ":" * jot(v) for (k, v) in x), ",") * "}"
# a hump is asked for as "hump:in+in>out+out", with the names from the list
ishump(n) = startswith(n, "hump:")
sides(n) = (s = split(n[6:end], '>'); length(s) == 2 ? [String.(split(x, '+')) for x in s] : [String[], String[]])
untried(n) = any(!in(("H", "C", "N", "O", "S")), MOL[n]["sym"])       # humps were only tested with these
heavy(n) = count(!=("H"), MOL[n]["sym"]); atoms(ns) = sort(reduce(vcat, [MOL[n]["sym"] for n in ns]; init=String[]))
function can(n)
    ishump(n) || return haskey(MOL, n) && haskey(MOL[n], "sym")
    a, b = sides(n); 1 <= length(a) <= 2 && 1 <= length(b) <= 3 && all(can, a) && all(can, b) && all(x -> MOL[x]["unpaired"] == 0, [a; b]) && sum(heavy, a) <= 7 && !any(untried, [a; b]) && atoms(a) == atoms(b)
end
size_(n) = ishump(n) ? 1000+sum(MOL[x]["functions"] for x in sides(n)[1]) : MOL[n]["functions"]
job(n) = ishump(n) ? Dict("id" => n, "hump" => Dict("in" => [job(x) for x in sides(n)[1]], "out" => [job(x) for x in sides(n)[2]])) : Dict("id" => n, (k => MOL[n][k] for k in ("sym", "X", "charge", "unpaired"))...)
stamp(n) = ishump(n) ? bytes2hex(sha256(CLIMB * join(stamp.(reduce(vcat, sides(n))))))[1:16] : (m = MOL[n]; bytes2hex(sha256(RECIPE * join(m["sym"], ",") * join(Iterators.flatten(m["X"]), ",") * string(m["charge"], "/", m["unpaired"])))[1:16])      # changes when the shape or the recipe does
function open_book()
    isfile(FILE) || return
    for l in eachline(FILE); try q = json(l); can(q["name"]) && q["stamp"] == stamp(q["name"]) && (BOOK[q["name"]] = q) catch; end; end      # a half-written last line is skipped
end
busy() = RUNNING[]
function ask(names)
    for n in names; can(n) && !haskey(BOOK, n) && !(n in LINE) && n != NOW[] && (delete!(FAILED, n); push!(LINE, n)); end
    sort!(LINE; by=size_); isempty(LINE) || RUNNING[] || (RUNNING[] = true; HALT[] = false; @async go())
end
function stop(); HALT[] = true; empty!(LINE); p = PROC[]; p === nothing || try kill(p, Base.SIGKILL) catch; end; end
function note(q)
    n = q["id"]; delete!(FAILED, n)
    if q["ok"] && ishump(n)
        b = Dict{String,Any}("name" => n, "stamp" => stamp(n), "recipe" => CLIMB, "hump" => q["hump"], "sym" => q["sym"], "X" => q["X"], "seconds" => q["seconds"], "day" => time()); BOOK[n] = b; mkpath(dirname(FILE)); open(io -> println(io, jot(b)), FILE, "a")
    elseif q["ok"]
        b = Dict{String,Any}("name" => n, "stamp" => stamp(n), "recipe" => RECIPE, "energy" => q["energy"], "zero_point" => q["zero_point"], "warm" => q["warm"], "seconds" => q["seconds"], "day" => time()); BOOK[n] = b
        mkpath(dirname(FILE)); open(io -> println(io, jot(b)), FILE, "a")
    else; FAILED[n] = string(get(q, "problem", get(q, "energy", 0) === nothing ? "The electrons never settled down." : "Its shape never settled down.")); end
end
function go()
    try
        while !isempty(LINE) && !HALT[]
            batch = copy(LINE); f = tempname() * ".json"; write(f, jot(Dict("molecules" => job.(batch)))); NOW[] = batch[1]; STEP[] = "start"; SINCE[] = time()
            try
                Energy.run_job(f; threads=max(1, Sys.CPU_THREADS ÷ 2 - 2), started=p -> (PROC[] = p)) do q                  # leave some of the computer for its owner
                    if q["kind"] == "step"; q["id"] == NOW[] && STEP[] != "start" || (SINCE[] = time()); NOW[] = q["id"]; STEP[] = q["step"]; filter!(!=(q["id"]), LINE)
                    elseif q["kind"] == "done"; note(q); filter!(!=(q["id"]), LINE); STEP[] = "start"; SINCE[] = time(); end
                end
            catch e
                HALT[] && break; m = sprint(showerror, e); println("energy: ", m); for n in batch; haskey(BOOK, n) || haskey(FAILED, n) || (FAILED[n] = last(m, 300)); end; filter!(n -> !(n in batch), LINE)
            finally; PROC[] = nothing; rm(f; force=true); NOW[] = ""; STEP[] = ""; end
        end
    finally; RUNNING[] = false; end
end
status() = jot(Dict("kit" => Energy.installed(), "busy" => busy(), "now" => NOW[], "step" => STEP[], "for" => NOW[] == "" ? 0 : round(time()-SINCE[]; digits=1), "line" => LINE, "failed" => FAILED, "done" => Dict(n => Dict("kJ" => b["energy"]+b["zero_point"]+b["warm"], "seconds" => b["seconds"]) for (n, b) in BOOK if !ishump(n)), "humps" => Dict(n => Dict("kJ" => b["hump"], "seconds" => b["seconds"]) for (n, b) in BOOK if ishump(n))))
about() = jot(Dict(n => haskey(m, "why") ? Dict("why" => m["why"]) : Dict("n" => m["functions"], "gas" => m["gas_kJ"], "from" => m["gas_from"], "little" => m["little_tested"], "heavy" => heavy(n), "loose" => m["unpaired"], "untried" => untried(n)) for (n, m) in MOL))
atexit(stop); open_book()
end
