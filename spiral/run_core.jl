# GOD'S PALETTE | headless dimension study on AngleCore v0.1
# No window, no GLMakie. From the repository root:
#   julia spiral/run_core.jl                         (bundled seed table, CSV split)
#   julia spiral/run_core.jl --imported --split spiral/splits/holdout_v1.csv
# Options: --dims 2,3,4,5,6,7,8  --seeds 8  --steps 1500
# Writes core_dimension_scores_NNNNNN.csv, core_seed_runs_NNNNNN.csv and
# manifest_NNNNNN.json into a new spiral/exports/run_NNNNNN folder. Never overwrites.
# Defaults reproduce angle_solver.jl / Palette "Compare dimensions" settings.
include(joinpath(@__DIR__, "core", "AngleCore.jl"))
include(joinpath(@__DIR__, "export_runs.jl"))
using .AngleCore, Printf

function option(args, name, default)
    i = findfirst(==(name), args)
    i === nothing ? default : args[i + 1]
end

function main(args=ARGS)
    root = @__DIR__
    input = joinpath(root, "--imported" in args ? "angle_imported.csv" : "angle_constraints.csv")
    isfile(input) || error("Missing $(basename(input)). Run import_angles.bat first.")
    split_arg = option(args, "--split", nothing)
    split_file = split_arg === nothing ? nothing : abspath(split_arg)
    dims = parse.(Int, split(option(args, "--dims", "2,3,4,5,6,7,8"), ','))
    nseeds = parse(Int, option(args, "--seeds", "8"))
    steps = parse(Int, option(args, "--steps", "1500"))
    symbols = read_element_symbols(joinpath(root, "elements6_xyz.csv"))
    obs, report = load_observations(input; symbols, split_file)
    run = new_export_run(root)
    scores = export_path(run, "core_dimension_scores.csv")
    seedfile = export_path(run, "core_seed_runs.csv")
    summary = []
    open(scores, "w") do io
        println(io, "dimensions,seeds,best_seed,cosine_loss,train_mae_deg,holdout_mae_deg,random_train_mae_deg,random_holdout_mae_deg,status,iterations,gradient_norm")
        open(seedfile, "w") do sio
            println(sio, "dimensions,seed,cosine_loss,train_mae_deg,holdout_mae_deg,status,iterations,gradient_norm,seconds")
            for d in dims
                pr = build_problem(obs; symbols, dimension=d)
                best, runs = best_of(pr, 1:nseeds; steps)
                for r in runs
                    println(sio, join([d, r.seed, r.cost, r.train_mae, r.test_mae, r.status, r.iterations, r.gradnorm, r.seconds], ","))
                end
                println(io, join([d, nseeds, best.seed, best.cost, best.train_mae, best.test_mae,
                                  best.random_train_mae, best.random_test_mae, best.status, best.iterations, best.gradnorm], ","))
                push!(summary, (; dimension=d, best_seed=best.seed, cosine_loss=best.cost,
                                status=best.status, iterations=best.iterations))
                println(@sprintf("%dD  train %.2f  held-out %.2f  loss %.4g  %s after %d steps",
                                 d, best.train_mae, best.test_mae, best.cost, best.status, best.iterations))
            end
        end
    end
    pr = build_problem(obs; symbols, dimension=first(dims))
    write_manifest(export_path(run, "manifest.json"),
        (; tool="run_core.jl", input=report.input, input_sha256=report.input_sha256,
           split=report.split_file, split_sha256=report.split_sha256,
           rows_skipped=report.skipped, rows_relabelled_by_split=report.relabelled,
           train_rows=length(pr.train), test_rows=length(pr.test),
           test_rows_dropped=pr.test_rows_dropped, fitted_elements=pr.symbols,
           dimensions=dims, seeds=collect(1:nseeds), steps, initial_rate=0.25, halvings=14,
           selection="lowest training cosine loss per dimension", results=summary))
    println("Saved ", run.dir)
    run.dir
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
