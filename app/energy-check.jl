# Repeat six reactions we already checked, and see if this computer gets the same answers.
include("palette.jl"); include("energy.jl")
struct Both <: IO; f::IO; end                      # say it on screen and keep a copy
Base.unsafe_write(b::Both, p::Ptr{UInt8}, n::UInt) = (unsafe_write(stdout, p, n); unsafe_write(b.f, p, n)); Base.write(b::Both, x::UInt8) = (write(stdout, x); write(b.f, x)); Base.flush(b::Both) = (flush(stdout); flush(b.f))
ok = open(joinpath(@__DIR__, "energy", "last-check.txt"), "w") do f
    io = Both(f); try Energy.check(io) catch e; println(io, "\n", sprint(showerror, e), "\nFAIL"); false; end
end
exit(ok ? 0 : 1)
