using Test
include(joinpath(@__DIR__,"hydrogen.jl"))
@testset "Hydrogen numerical validation" begin
    coarse=solve_radial(0; N=3000)
    fine=solve_radial(0; N=6000)
    p=solve_radial(1; N=6000)
    m=measure(fine)
    # Independent benchmarks are used only for validation.
    @test abs(m.energy_eV + 13.5984) < 0.005
    @test abs(m.peak_pm - 52.95) < 1.0
    @test abs(m.mean_pm - 79.42) < 0.2
    @test abs(m.norm - 1) < 1e-10
    @test abs(fine.energies[1]+0.5) < abs(coarse.energies[1]+0.5)
    @test abs(fine.energies[2]-p.energies[1]) < 0.0001
    @test abs(fine.energies[2]/fine.energies[1]-0.25) < 0.001
end
