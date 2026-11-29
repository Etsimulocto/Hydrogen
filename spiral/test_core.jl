# AngleCore tests. Headless: no GLMakie, no display, no network.
# From the repository root: julia spiral/test_core.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "core", "AngleCore.jl"))
using .AngleCore
const SYMS = read_element_symbols(joinpath(@__DIR__, "elements6_xyz.csv"))
const SEED = joinpath(@__DIR__, "angle_constraints.csv")

@testset "AngleCore" begin
    @test length(SYMS) == 118 && SYMS[1] == "H" && SYMS[118] == "Og"
    @test !any(m -> string(m) == "GLMakie", values(Base.loaded_modules))

    obs, rep = load_observations(SEED; symbols=SYMS)
    @test length(obs) == 16 && rep.skipped == 0
    @test count(o -> o.split == "train", obs) == 13
    @test count(o -> o.split == "test", obs) == 3
    @test triple_key("H", "O", "C") == triple_key("C", "O", "H") == ("C", "O", "H")

    # Frozen split overrides the CSV column and is counted.
    mktempdir() do dir
        f = joinpath(dir, "split.csv")
        write(f, "a,b,c,split\nC,O,H,test\n")
        o2, r2 = load_observations(SEED; symbols=SYMS, split_file=f)
        @test count(o -> o.split == "test", o2) == 4      # all four H-O-C rows
        # 3 H-O-C train rows -> test; trichlorosilane and methanethiol test rows -> train
        @test r2.relabelled == 5
        @test all(o -> (o.split == "test") == (triple_key(o) == ("C", "O", "H")), o2)
        @test length(r2.split_sha256) == 64
    end

    pr = build_problem(obs; symbols=SYMS, dimension=3)
    @test length(pr.symbols) == 9 && length(pr.train) == 13 && length(pr.test) == 3
    @test_throws ArgumentError build_problem(obs; symbols=SYMS, dimension=1)

    # Analytic gradient against central finite differences.
    p = randn(3, length(pr.symbols))
    _, g = lossgrad(p, pr.train)
    h = 1e-6; fd = similar(p)
    for i in eachindex(p)
        q = copy(p); q[i] += h; lp, _ = lossgrad(q, pr.train)
        q[i] -= 2h; lm, _ = lossgrad(q, pr.train)
        fd[i] = (lp - lm) / 2h
    end
    @test isapprox(g, fd; rtol=1e-5, atol=1e-8)

    # Exact right angle scores zero error.
    x = [1.0 0 0; 0 0 1; 0 0 0]
    @test score(x, [(1, 2, 3, 90.0)]) ≈ 0 atol=1e-9

    # Solver: deterministic, reports status, never worse than its start.
    r1 = solve(pr; seed=1, steps=200); r2 = solve(pr; seed=1, steps=200)
    @test r1.p == r2.p && r1.cost == r2.cost
    @test r1.status in ("step_limit", "line_search_exhausted")
    @test r1.cost <= AngleCore.lossgrad(r1.start, pr.train)[1]
    @test size(solve(build_problem(obs; symbols=SYMS, dimension=5); seed=1, steps=2).p, 1) == 5
    best, runs = best_of(pr, 1:3; steps=50)
    @test best.cost == minimum(r.cost for r in runs)

    # Manifest is written and contains the inputs' hashes.
    mktempdir() do dir
        m = write_manifest(joinpath(dir, "m.json"), (; input_sha256=rep.input_sha256, dims=[2, 3], ok=true, x=NaN))
        s = read(m, String)
        @test occursin(rep.input_sha256, s) && occursin("\"dims\":[2,3]", s) && occursin("\"x\":null", s)
    end
end
