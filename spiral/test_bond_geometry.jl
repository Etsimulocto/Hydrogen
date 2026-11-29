using Test
include("bond_geometry.jl")
@testset "Bond geometry" begin
    p=[1.0 0.0 0.0;0.0 0.0 1.0;0.0 0.0 0.0]
    idx=Dict("H"=>1,"O"=>2,"C"=>3)
    @test map_measure(p,idx,("H","O","C")).theta ≈ 90
    @test map_measure(p,idx,("H","O","H")).theta ≈ 0
    @test !map_measure(p,idx,("H","O","H")).distinct
    @test ismissing(map_measure(p,idx,("O","O","C")).theta)
    @test reference_for(("C","O","H"),"Methanol")[3] == 108.87
    @test isnothing(reference_for(("C","O","H"),"Water"))
    @test reference_for(("H","O","C"),"Ethanol")[3] == 105.4
end
