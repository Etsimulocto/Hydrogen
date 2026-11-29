using Test
include(joinpath(@__DIR__,"export_runs.jl"))
@testset "Numbered export archive" begin
    mktempdir() do root
        a=new_export_run(root)
        @test a.id==1
        x=export_path(a,"palette_layout.csv")
        write(x,"first")
        b=new_export_run(root)
        @test b.id==2
        @test basename(export_path(b,"palette_layout.csv"))=="palette_layout_000002.csv"
        @test read(x,String)=="first"
        @test dirname(export_path(b,"palette_close_pairs.csv"))==b.dir
        @test new_export_run(root).id==3
    end
end
