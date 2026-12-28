# GOD'S PALETTE | held-out benchmark for angle-only layouts v0.3
#
# Question: if each element is a point in space, and bond angles are read off
# the points, how well do angles from molecules the fit never saw come out?
# Compared against baselines that need no geometry, and against the same fit
# done on shuffled angles (which must not work if the geometry means anything).
#
# Two models, both fitted only to training angles, starting from random points:
#   element      one point per element; the angle a–b–c is measured at b.
#   environment  terminal atoms are element points; the vertex is a point per
#                (element, pair of bond orders from the CCCBDB descriptor),
#                e.g. C[single,double]. The rule picks the state from data
#                recorded with the measurement; no shape or hybridisation
#                angle is assumed.
# Baselines (training data only, no geometry): global median; median by vertex
# element; median by vertex environment; median by element triple; median by
# environment triple. Each falls back to the coarser one when a key is unseen.
# Controls: random (unfitted) points; fits on shuffled training angles.
using LinearAlgebra, Random, Statistics, Printf

const BENCH_ROOT = @__DIR__
isdefined(@__MODULE__, :new_export_run) || include(joinpath(BENCH_ROOT, "export_runs.jl"))

function load_angle_rows(path=joinpath(BENCH_ROOT, "data", "angles_cccbdb.csv"))
    lines = readlines(path)
    header = split(lines[1], ',')
    col = Dict(h => i for (i, h) in enumerate(header))
    rows = NamedTuple[]
    for l in lines[2:end]
        f = split(l, ',')
        f[col["status"]] in ("used", "environment_only") || continue
        bonds = sort([f[col["bond_ab"]], f[col["bond_bc"]]])
        push!(rows, (; a=String(f[col["a"]]), b=String(f[col["b"]]), c=String(f[col["c"]]),
                     env=String(f[col["b"]]) * "[" * join(bonds, ",") * "]",
                     angle=parse(Float64, f[col["angle_deg"]]), molecule=String(f[col["molecule"]]),
                     casno=String(f[col["casno"]]), split=String(f[col["split"]]),
                     status=String(f[col["status"]])))
    end
    rows
end

# ---------- geometry ----------
function bench_normalize!(p)
    p .-= sum(p; dims=2) ./ size(p, 2)
    p ./= max(sqrt(sum(abs2, p) / size(p, 2)), 1e-8)
    p
end

function bench_lossgrad(p, idx, targets)
    g = zeros(size(p)); loss = 0.0; d = size(p, 1)
    u = zeros(d); v = zeros(d)
    for (k, (a, b, c)) in enumerate(idx)
        @inbounds for i in 1:d
            u[i] = p[i, a] - p[i, b]; v[i] = p[i, c] - p[i, b]
        end
        x = norm(u); y = norm(v)
        min(x, y) < 1e-8 && return Inf, g
        q = clamp(dot(u, v) / (x * y), -1.0, 1.0)
        r = q - cosd(targets[k])
        loss += r * r
        @inbounds for i in 1:d
            gu = 2r * (v[i] / (x * y) - q * u[i] / x^2)
            gv = 2r * (u[i] / (x * y) - q * v[i] / y^2)
            g[i, a] += gu; g[i, c] += gv; g[i, b] -= gu + gv
        end
    end
    loss / length(idx), g ./ length(idx)
end

function bench_fit(idx, targets, n; seed, dims=3, steps=1500)
    p = bench_normalize!(randn(MersenneTwister(seed), dims, n))
    start = copy(p)
    cost, g = bench_lossgrad(p, idx, targets)
    for _ in 1:steps
        rate = 0.25; improved = false
        for _ in 1:14
            trial = bench_normalize!(p - rate * g)
            newcost, newg = bench_lossgrad(trial, idx, targets)
            if newcost < cost
                p, cost, g, improved = trial, newcost, newg, true
                break
            end
            rate *= 0.5
        end
        improved || break
    end
    (; p, start, cost, seed)
end

function best_fit(idx, targets, n; starts=8, dims=3)
    fits = [bench_fit(idx, targets, n; seed, dims) for seed in 1:starts]
    fits[argmin([f.cost for f in fits])]
end

function point_angle(p, a, b, c)
    u = p[:, a] - p[:, b]; v = p[:, c] - p[:, b]
    d = norm(u) * norm(v)
    d > 1e-12 ? rad2deg(acos(clamp(dot(u, v) / d, -1.0, 1.0))) : NaN
end

# ---------- models ----------
# Returns a predictor row -> angle or NaN (NaN = the model cannot place this row).
function element_model(train; starts=8, targets=[r.angle for r in train], seed_offset=0)
    nodes = sort(unique(vcat([[r.a, r.b, r.c] for r in train]...)))
    id = Dict(s => i for (i, s) in enumerate(nodes))
    idx = [(id[r.a], id[r.b], id[r.c]) for r in train]
    fit = best_fit(idx, targets, length(nodes); starts)
    predict(r) = all(haskey(id, s) for s in (r.a, r.b, r.c)) ? point_angle(fit.p, id[r.a], id[r.b], id[r.c]) : NaN
    random(r) = all(haskey(id, s) for s in (r.a, r.b, r.c)) ? point_angle(fit.start, id[r.a], id[r.b], id[r.c]) : NaN
    (; predict, random, fit, nodes)
end

function environment_model(train; starts=8, targets=[r.angle for r in train])
    ends = sort(unique(vcat([[r.a, r.c] for r in train]...)))
    envs = sort(unique([r.env for r in train]))
    names = vcat(ends, envs)
    id = Dict(s => i for (i, s) in enumerate(names))
    idx = [(id[r.a], id[r.env], id[r.c]) for r in train]
    fit = best_fit(idx, targets, length(names); starts)
    # Unseen vertex environment: use the element's most common training environment.
    usual = Dict{String,String}()
    for (el, group) in Iterators.map(e -> (e, [r.env for r in train if r.b == e]), unique(r.b for r in train))
        usual[el] = argmax(e -> count(==(e), group), unique(group))
    end
    vertex(r) = haskey(id, r.env) ? r.env : get(usual, r.b, "")
    function predict(r; p=fit.p)
        v = vertex(r)
        (haskey(id, r.a) && haskey(id, r.c) && haskey(id, v)) || return NaN
        point_angle(p, id[r.a], id[v], id[r.c])
    end
    (; predict, random=r -> predict(r; p=fit.start), fit, nodes=names, n_envs=length(envs))
end

bench_triple_key(r) = r.a <= r.c ? (r.a, r.b, r.c) : (r.c, r.b, r.a)
bench_env_triple_key(r) = r.a <= r.c ? (r.a, r.env, r.c) : (r.c, r.env, r.a)

function bench_lookup(train, key)
    groups = Dict{Any,Vector{Float64}}()
    for r in train
        push!(get!(groups, key(r), Float64[]), r.angle)
    end
    table = Dict(k => median(v) for (k, v) in groups)
    r -> get(table, key(r), NaN)
end

# ---------- evaluation ----------
function bench_scores(pred, truth)
    ok = isfinite.(pred)
    err = abs.(pred[ok] .- truth[ok])
    (; n=length(truth), covered=count(ok), mae=isempty(err) ? NaN : mean(err),
       medae=isempty(err) ? NaN : median(err), rmse=isempty(err) ? NaN : sqrt(mean(err .^ 2)))
end

with_fallback(f, g) = r -> (x = f(r); isfinite(x) ? x : g(r))

function run_benchmark(; path=joinpath(BENCH_ROOT, "data", "angles_cccbdb.csv"), starts=8, shuffles=3,
                         progress=s -> nothing, write=true)
    rows = load_angle_rows(path)
    train_all = [r for r in rows if r.split == "train"]
    test_all = [r for r in rows if r.split == "test"]
    train_el = [r for r in train_all if r.status == "used"]
    test_common = [r for r in test_all if r.status == "used"]
    test_envonly = [r for r in test_all if r.status == "environment_only"]

    globalmed = median([r.angle for r in train_all])
    g(r) = globalmed
    vmed = with_fallback(bench_lookup(train_all, r -> r.b), g)
    emed = with_fallback(bench_lookup(train_all, r -> r.env), vmed)
    tmed = with_fallback(bench_lookup(train_all, bench_triple_key), vmed)
    etmed = with_fallback(bench_lookup(train_all, bench_env_triple_key), tmed)

    progress("Fitting element model ($(length(train_el)) training angles)")
    el = element_model(train_el; starts)
    progress("Fitting environment model ($(length(train_all)) training angles)")
    env = environment_model(train_all; starts)

    shuffled_el, shuffled_env = Float64[], Float64[]
    shuffled_el_preds, shuffled_env_preds = [], []
    for s in 1:shuffles
        progress("Shuffled-label control $(s) / $(shuffles)")
        rng = MersenneTwister(1000 + s)
        e1 = element_model(train_el; starts=max(1, starts ÷ 2), targets=shuffle(rng, [r.angle for r in train_el]))
        e2 = environment_model(train_all; starts=max(1, starts ÷ 2), targets=shuffle(rng, [r.angle for r in train_all]))
        push!(shuffled_el_preds, e1.predict); push!(shuffled_env_preds, e2.predict)
    end

    models = [
        ("Global median (baseline)", g),
        ("Vertex element median (baseline)", vmed),
        ("Vertex environment median (baseline)", emed),
        ("Element triple median (baseline)", tmed),
        ("Environment triple median (baseline)", etmed),
        ("Element points, random start (control)", el.random),
        ("Element points, fitted", el.predict),
        ("Environment points, random start (control)", env.random),
        ("Environment points, fitted", env.predict),
    ]
    for (i, f) in enumerate(shuffled_el_preds)
        push!(models, ("Element points, shuffled angles #$(i) (control)", f))
    end
    for (i, f) in enumerate(shuffled_env_preds)
        push!(models, ("Environment points, shuffled angles #$(i) (control)", f))
    end

    summary = []
    # Same rows for every model: the held-out rows both fitted models can place.
    test_fair = [r for r in test_common if isfinite(el.predict(r)) && isfinite(env.predict(r))]
    for (setname, set) in (("held-out, rows both fitted models cover", test_fair),
                           ("held-out, element-representable", test_common),
                           ("held-out, environment-only rows", test_envonly),
                           ("training, element-representable", [r for r in train_all if r.status == "used"]))
        truth = [r.angle for r in set]
        for (name, f) in models
            isempty(set) && continue
            # Element models cannot represent environment-only rows; leave them uncovered.
            if setname == "held-out, environment-only rows" && startswith(name, "Element points")
                pred = fill(NaN, length(set))
            else
                pred = [f(r) for r in set]
            end
            s = bench_scores(pred, truth)
            push!(summary, (; set=setname, model=name, s...))
        end
    end

    info = (; rows=length(rows), train=length(train_all), test=length(test_all), train_el=length(train_el),
            test_common=length(test_common), test_fair=length(test_fair), test_envonly=length(test_envonly),
            molecules_train=length(unique(r.casno for r in train_all)),
            molecules_test=length(unique(r.casno for r in test_all)),
            element_nodes=length(el.nodes), env_nodes=env.n_envs, starts, shuffles,
            el_cost=el.fit.cost, env_cost=env.fit.cost)
    dir = ""
    if write
        run = new_export_run(BENCH_ROOT)
        dir = run.dir
        open(export_path(run, "angle_benchmark_summary.csv"), "w") do io
            println(io, "set,model,n,covered,mae_deg,median_abs_err_deg,rmse_deg")
            for s in summary
                println(io, join([s.set, s.model, s.n, s.covered, s.mae, s.medae, s.rmse], ","))
            end
        end
        open(export_path(run, "angle_benchmark_predictions.csv"), "w") do io
            names = [m[1] for m in models if !occursin("shuffled", m[1])]
            println(io, "a,b,c,environment,molecule,casno,status,reference_deg,", join(names, ","))
            for r in test_all
                preds = [(r.status == "environment_only" && startswith(n, "Element points")) ? NaN : f(r)
                         for (n, f) in models if !occursin("shuffled", n)]
                println(io, join([r.a, r.b, r.c, r.env, r.molecule, r.casno, r.status, r.angle, preds...], ","))
            end
        end
        open(export_path(run, "angle_benchmark_layout.csv"), "w") do io
            println(io, "model,node,x,y,z")
            for (name, m) in (("element", el), ("environment", env))
                for (i, node) in enumerate(m.nodes)
                    println(io, join([name, node, m.fit.p[:, i]...], ","))
                end
            end
        end
        open(export_path(run, "angle_benchmark_info.csv"), "w") do io
            println(io, "key,value")
            for (k, v) in pairs(info)
                println(io, k, ",", v)
            end
            println(io, "dataset,", relpath(path, BENCH_ROOT))
        end
    end
    (; summary, info, dir, element=el, environment=env)
end

function print_summary(result)
    i = result.info
    @printf("Rows used: %d (train %d from %d molecules, test %d from %d molecules)\n",
            i.rows, i.train, i.molecules_train, i.test, i.molecules_test)
    @printf("Element model: %d points, %d training angles.  Environment model: %d end points + %d vertex states.\n",
            i.element_nodes, i.train_el, length(result.environment.nodes) - i.env_nodes, i.env_nodes)
    for set in unique(s.set for s in result.summary)
        println("\n", set)
        for s in result.summary
            s.set == set || continue
            @printf("  %-52s n=%4d covered=%4d  MAE=%6.2f°  median=%6.2f°  RMSE=%6.2f°\n",
                    s.model, s.n, s.covered, s.mae, s.medae, s.rmse)
        end
    end
    isempty(result.dir) || println("\nSaved in ", result.dir)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    print_summary(run_benchmark(; progress=println))
end
