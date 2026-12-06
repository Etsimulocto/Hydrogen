using Test
include("circuit_solver.jl")
@testset "Circuit scales" begin
    a=response(1,13.5984,121.567,0,52.9177,0,0)
    @test !a.allowed
    @test a.thermal==0
    @test isapprox(a.potential,27.2114;rtol=1e-4)
    @test a.stark==a.zeeman==0
    b=response(1,13.5984,80,300,52.9177,1e6,1)
    @test b.allowed && b.excess>0
    @test isapprox(b.thermal,0.025852;rtol=1e-4)
    @test isapprox(response(2,24.5874,80,300,52.9177,0,0).potential,2a.potential)
end
