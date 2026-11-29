# Local Julia tests for the new diagnostic calculations.
using Test
include(joinpath(@__DIR__,"angle_solver.jl"))
include(joinpath(@__DIR__,"palette_diagnostics.jl"))
@testset "Palette diagnostics" begin
    p=fill(NaN,3,length(SYMBOLS))
    p[:,IDX["H"]]=[1.0,0.0,0.0]
    p[:,IDX["O"]]=[0.0,0.0,0.0]
    p[:,IDX["C"]]=[0.0,1.0,0.0]
    row=["H","O","C","90.0","fixture","train","fixture"]
    other=["C","O","H","110.0","fixture 2","test","fixture"]
    @test diagnostic_angle(p,row) ≈ 90
    @test all(v->v≈20,values(edge_errors(p,[row,other])))
    @test context_summary([row,other]).floor ≈ 10
    @test length(proximity(p).close)==0
    @test proximity(p).nearest[3] ≈ proximity(10 .* p).nearest[3]
    p[:,IDX["C"]]=[0.001,0.0,0.0]
    @test length(proximity(p).close)==1
    @test size(solve(1;steps=2,dimensions=5).p,1)==5
    @test size(solve(1;steps=2).p,1)==3
end
