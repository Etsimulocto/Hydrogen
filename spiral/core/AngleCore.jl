# GOD'S PALETTE | AngleCore v0.1 | headless angle-embedding core
# No GLMakie, no globals filled at load time, no reading of ARGS.
# Same loss, gradient, gauge normalisation and line search as angle_solver.jl
# (v0.2), so results are comparable; that file is unchanged and still drives the GUIs.
# Adds: typed observations, frozen splits, an explicit problem object,
# convergence reporting and a JSON run manifest.
module AngleCore

using LinearAlgebra, Random, Statistics, SHA, Dates

export Observation, read_element_symbols, load_observations, load_frozen_split,
       triple_key, AngleProblem, build_problem, lossgrad, score, solve, best_of,
       write_manifest, file_sha256

const CORE_VERSION = "0.1"

"""One measured A-B-C angle (B is the vertex). Units: degrees."""
struct Observation
    a::String
    b::String
    c::String
    angle_deg::Float64
    molecule::String
    split::String     # "train" or "test" after any frozen split is applied
    source::String
end

"""Canonical, orientation-free triple key, as in import_nist.py."""
triple_key(a, b, c) = a <= c ? (a, b, c) : (c, b, a)
triple_key(o::Observation) = triple_key(o.a, o.b, o.c)

file_sha256(path) = bytes2hex(open(sha256, path))

"""Element symbols in file order from elements6_xyz.csv (column 2)."""
function read_element_symbols(path)
    String[strip(split(l, ',')[2]) for l in readlines(path)[2:end] if !isempty(strip(l))]
end

"""Held-out triple keys from a split file with header a,b,c,split,..."""
function load_frozen_split(path)
    keys = Set{NTuple{3,String}}()
    for l in readlines(path)[2:end]
        isempty(strip(l)) && continue
        f = strip.(split(l, ','))
        length(f) >= 4 && f[4] == "test" && push!(keys, triple_key(String(f[1]), String(f[2]), String(f[3])))
    end
    keys
end

"""
    load_observations(path; symbols, split_file=nothing)

Read an angle CSV (a,b,c,angle_deg,molecule,split,source). Applies the same
validity filter as angle_solver.jl: known symbols, three distinct elements,
0 < angle <= 180. With `split_file`, the frozen split replaces the CSV's own
split column. Returns (observations, report).
"""
function load_observations(path; symbols, split_file=nothing)
    known = Set(symbols)
    frozen = split_file === nothing ? nothing : load_frozen_split(split_file)
    obs = Observation[]; skipped = 0; relabelled = 0
    for l in readlines(path)[2:end]
        isempty(strip(l)) && continue
        r = split(l, ','; limit=7)
        if length(r) != 7
            skipped += 1; continue
        end
        a, b, c = String(r[1]), String(r[2]), String(r[3])
        t = tryparse(Float64, r[4])
        if t === nothing || !(a in known && b in known && c in known) ||
           length(unique((a, b, c))) != 3 || !(0 < t <= 180)
            skipped += 1; continue
        end
        s = String(r[6])
        if frozen !== nothing
            new = triple_key(a, b, c) in frozen ? "test" : "train"
            relabelled += new != s
            s = new
        end
        push!(obs, Observation(a, b, c, t, String(r[5]), s, String(r[7])))
    end
    obs, (; input=path, input_sha256=file_sha256(path), skipped, relabelled,
          split_file=something(split_file, "csv split column"),
          split_sha256=split_file === nothing ? "" : file_sha256(split_file))
end

"""A fully specified fitting problem. Nothing in it depends on global state."""
struct AngleProblem
    symbols::Vector{String}                       # fitted elements, local order
    train::Vector{Tuple{Int,Int,Int,Float64}}
    test::Vector{Tuple{Int,Int,Int,Float64}}
    dimension::Int
    test_rows_dropped::Int                        # test rows touching unfitted elements
end

"""Elements are those appearing in training rows, sorted by position in `symbols`."""
function build_problem(obs::Vector{Observation}; symbols, dimension=3)
    dimension >= 2 || throw(ArgumentError("At least two embedding dimensions required"))
    order = Dict(s => i for (i, s) in enumerate(symbols))
    train = [o for o in obs if o.split == "train"]
    isempty(train) && throw(ArgumentError("No training observations"))
    active = sort(unique([s for o in train for s in (o.a, o.b, o.c)]); by=s -> order[s])
    loc = Dict(s => i for (i, s) in enumerate(active))
    enc(o) = (loc[o.a], loc[o.b], loc[o.c], o.angle_deg)
    test = [o for o in obs if o.split == "test"]
    kept = [o for o in test if all(s -> haskey(loc, s), (o.a, o.b, o.c))]
    AngleProblem(active, enc.(train), enc.(kept), dimension, length(test) - length(kept))
end

function normalize!(p)
    p .-= sum(p; dims=2) ./ size(p, 2)
    p ./= max(sqrt(sum(abs2, p) / size(p, 2)), 1e-8)
    p
end

"""Mean squared cosine error and its gradient (identical to angle_solver.jl v0.2)."""
function lossgrad(p, rows)
    g = zeros(size(p)); loss = 0.0
    for (a, b, c, target) in rows
        u = p[:, a] - p[:, b]; v = p[:, c] - p[:, b]
        x = norm(u); y = norm(v)
        min(x, y) < 1e-8 && return Inf, g
        q = clamp(dot(u, v) / (x * y), -1.0, 1.0)
        d = q - cosd(target)
        loss += d * d
        gu = 2 * d * (v / (x * y) - q * u / x^2)
        gv = 2 * d * (u / (x * y) - q * v / y^2)
        g[:, a] += gu; g[:, c] += gv; g[:, b] -= gu + gv
    end
    loss / length(rows), g / length(rows)
end

"""Mean absolute angle error in degrees; NaN for no rows, Inf on a degenerate angle."""
function score(p, rows)
    isempty(rows) && return NaN
    err = Float64[]
    for (a, b, c, target) in rows
        u = p[:, a] - p[:, b]; v = p[:, c] - p[:, b]
        denom = norm(u) * norm(v)
        denom < 1e-12 && return Inf
        push!(err, abs(rad2deg(acos(clamp(dot(u, v) / denom, -1, 1))) - target))
    end
    mean(err)
end

"""
    solve(problem; seed, steps=1500, initial_rate=0.25, halvings=14)

Backtracking gradient descent with gauge re-normalisation, as in angle_solver.jl.
Defaults reproduce that solver. Returns coordinates, start, loss, scores and
convergence status: "line_search_exhausted" (no improving step found),
"step_limit" (stopped by `steps`, i.e. not shown to be converged) or "degenerate".
"""
function solve(pr::AngleProblem; seed, steps=1500, initial_rate=0.25, halvings=14)
    p = normalize!(randn(MersenneTwister(seed), pr.dimension, length(pr.symbols)))
    start = copy(p)
    cost, g = lossgrad(p, pr.train)
    status = isfinite(cost) ? "step_limit" : "degenerate"
    iterations = 0
    t0 = time()
    while iterations < steps && isfinite(cost)
        rate = initial_rate; improved = false
        for _ in 1:halvings
            trial = normalize!(p - rate * g)
            newcost, newg = lossgrad(trial, pr.train)
            if newcost < cost
                p = trial; cost = newcost; g = newg; improved = true
                break
            end
            rate *= 0.5
        end
        if !improved
            status = "line_search_exhausted"; break
        end
        iterations += 1
    end
    (; p, start, cost, seed, iterations, status, gradnorm=norm(g),
       train_mae=score(p, pr.train), test_mae=score(p, pr.test),
       random_train_mae=score(start, pr.train), random_test_mae=score(start, pr.test),
       seconds=time() - t0, steps, initial_rate, halvings)
end

"""Best of several seeds, chosen by training loss only. Returns (best, runs)."""
function best_of(pr::AngleProblem, seeds; kwargs...)
    runs = [solve(pr; seed=s, kwargs...) for s in seeds]
    runs[argmin([r.cost for r in runs])], runs
end

# Minimal JSON writer (no package dependency) for run manifests.
json(x::AbstractString) = "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n") * "\""
json(x::Bool) = x ? "true" : "false"
json(x::Integer) = string(x)
json(x::Real) = isfinite(x) ? string(Float64(x)) : "null"
json(::Nothing) = "null"
json(x::Symbol) = json(string(x))
json(x::Union{AbstractVector,Tuple}) = "[" * join(json.(collect(x)), ",") * "]"
json(x::AbstractDict) = "{" * join([json(string(k)) * ":" * json(v) for (k, v) in x], ",") * "}"
json(x::NamedTuple) = "{" * join([json(string(k)) * ":" * json(v) for (k, v) in pairs(x)], ",") * "}"

"""Write a run manifest: code revision, inputs and hashes, settings, environment."""
function write_manifest(path, fields::NamedTuple)
    commit = try
        strip(read(`git -C $(dirname(@__DIR__)) rev-parse HEAD`, String))
    catch
        "unknown"
    end
    base = (; core_version=CORE_VERSION, git_commit=commit,
            written_utc=string(Dates.now(Dates.UTC)), julia_version=string(VERSION))
    open(io -> println(io, json(merge(base, fields))), path, "w")
    path
end

end # module
