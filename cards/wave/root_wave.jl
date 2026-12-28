# Root wave: solve the electron wave equation for Z = 1..118 and fill the lowest waves first.
# The only inputs are Z and the electron capacity of each wave shape, 2(2l+1).
# No periodic table, period lengths or filling order is typed in.
#
# Run from the repository root:   julia cards/wave/root_wave.jl
# Quick test, light atoms only:   julia cards/wave/root_wave.jl 36
# It writes cards/wave/root_wave_julia.csv and compares it with root_wave_reference.csv,
# which was made by the Python twin, root_wave_check.py.
#
# Method: self-consistent radial Schroedinger equation, Hartree repulsion, local
# (Kohn-Sham) exchange, -1/r tail (Latter), as in Herman-Skillman atoms (1963).
# Left out: relativity, correlation, multiplets. Heavy atoms suffer most.
using LinearAlgebra, Printf, DelimitedFiles

const N = 800
const X = collect(range(log(1e-4), log(60.0), length=N)) # smaller inner radius => rounding error swamps outer waves
const H = X[2]-X[1]
const R = exp.(X)
const KT = 0.003          # hartree; lets near-tied waves share electrons
const LETTER = ['s','p','d','f']
const COUNT = (8,7,5,3)   # how many waves of each shape to look for

function levels(V, l, k)
    d = (1/H^2 + (l+0.5)^2/2) ./ R.^2 .+ V
    e = -0.5/H^2 ./ (R[1:end-1] .* R[2:end])
    F = eigen(SymTridiagonal(d, e), 1:k)
    return F.values, F.vectors.^2 ./ (R .* H)   # u^2 per unit r
end

function fill_waves(E, cap, z)
    lo, hi = minimum(E)-1, maximum(E)+1
    occ = zeros(length(E))
    for _ in 1:80
        mu = (lo+hi)/2
        occ = cap ./ (1 .+ exp.(clamp.((E .- mu)./KT, -60, 60)))
        sum(occ) < z ? (lo = mu) : (hi = mu)
    end
    return occ
end

function atom(z, rho)
    st = NamedTuple[]; err = Inf
    for it in 0:1499
        q = cumsum(rho .* R) .* H
        outer = reverse(cumsum(reverse(rho .* H)))
        VH = q ./ R .+ outer .- rho .* H
        n = max.(rho, 0) ./ (4pi .* R.^2)
        V = min.(-z ./ R .+ VH .- cbrt.(3 .* n ./ pi), -1 ./ R)
        E = Float64[]; L = Int[]; NQ = Int[]; U = Vector{Float64}[]
        for (l,k) in zip(0:3, COUNT)
            w, u2 = levels(V, l, k)
            for i in 1:k
                push!(E, w[i]); push!(L, l); push!(NQ, i+l); push!(U, u2[:,i])
            end
        end
        occ = fill_waves(E, 2.0 .* (2 .* L .+ 1), z)
        new = sum(occ[i] .* U[i] for i in eachindex(E))
        err = sum(abs.(new .- rho) .* R)*H
        st = [(E=E[i], l=L[i], n=NQ[i], occ=occ[i]) for i in eachindex(E)]
        err < 1e-4*max(z,5) && break
        rho = rho .+ (it < 40 ? 0.35 : it < 200 ? 0.08 : 0.02) .* (new .- rho)
    end
    return rho, st, err
end

function main(zmax=118)
    rho = 4 .* R.^2 .* exp.(-2 .* R)
    prev = Dict{Tuple{Int,Int},Float64}()
    out = Any["z" "last_wave_filled" "all_waves_full" "gap_to_next_wave_eV" "settled"]
    for z in 1:zmax
        trial, st, err = atom(z, rho .* (z/(sum(rho .* R)*H)))
        settled = err < 1e-4*max(z,5)
        settled && (rho = trial)
        occ = Dict((s.n,s.l)=>s.occ for s in st)
        gain = [sum(v-get(prev,k,0.0) for (k,v) in occ if k[2]==l) for l in 0:3]
        cap(s) = 2*(2*s.l+1)
        full = [s.E for s in st if s.occ > cap(s)/2]; empty = [s.E for s in st if s.occ <= cap(s)/2]
        gap = isempty(full) ? 0.0 : (minimum(empty)-maximum(full))*27.2114
        whole = all(min(s.occ, cap(s)-s.occ) < 0.02 for s in st)
        row = Any[z string(LETTER[argmax(gain)]) Int(whole) round(gap,digits=3) Int(settled)]
        out = vcat(out, row); prev = occ
        @printf("Z=%3d  last wave: %s  %s gap %.2f eV%s\n", z, LETTER[argmax(gain)], whole ? "FULL " : "     ", gap, settled ? "" : "  (not settled)")
    end
    writedlm(joinpath(@__DIR__,"root_wave_julia.csv"), out, ',')
    noble = [out[i,1] for i in 2:size(out,1) if out[i,3]==1 && out[i,5]==1 && out[i,4]>4]
    println("\nFull with a gap over 4 eV, the big closures: ", noble)
    println("Noble gases are:                             ", filter(<=(zmax), [2,10,18,36,54,86,118]))
    ref = readdlm(joinpath(@__DIR__,"root_wave_reference.csv"), ',', skipstart=1)
    both = [z for z in 1:zmax if out[z+1,5]==1 && ref[z,6]==1]
    bad = [z for z in both if string(out[z+1,2])!=string(ref[z,2]) || abs(out[z+1,4]-ref[z,4])>0.05]
    println("Compared with the Python twin on ", length(both), " settled atoms: ", isempty(bad) ? "all match" : "differs at Z=$bad")
end

main(isempty(ARGS) ? 118 : parse(Int, ARGS[1]))
