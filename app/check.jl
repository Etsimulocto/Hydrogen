# Step 1 on its own, in a black window: rebuild the map from raw angles and say PASS or FAIL.
include("palette.jl")
p = Palette.load(Palette.newest(joinpath(@__DIR__, "..", "cards", "release"))); Palette.rebuild!(p); Palette.report(p); exit(Palette.passed(p) ? 0 : 1)
