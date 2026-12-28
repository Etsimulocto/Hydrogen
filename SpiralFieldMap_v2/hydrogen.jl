# Hydrogen v0.1 — numerical two-body Coulomb model
using LinearAlgebra, Printf, DelimitedFiles

# SI inputs; no measured atomic radii or energies in the solver.
const HBAR = 1.054571817e-34
const Q = 1.602176634e-19
const EPS0 = 8.8541878188e-12
const ME = 9.1093837139e-31
const MP = 1.67262192595e-27
const C = 299792458.0
const MU = ME*MP/(ME+MP)
const K = Q^2/(4*pi*EPS0)
const LENGTH = HBAR^2/(MU*K)
const ENERGY = K/LENGTH

# Radial Schrödinger equation for u(r)=rR(r).
# Dimensionless units derived from constants, not fitted.
# Dirichlet boundaries u(0)=u(Rmax)=0.
function solve_radial(l::Int; N=6000, Rmax=100.0, states=4)
    @assert l >= 0 && N >= states >= 1 && Rmax > 0
    h = Rmax/(N+1)
    r = h .* collect(1:N)
    potential = -1 ./ r .+ l*(l+1) ./ (2 .* r.^2)
    H = SymTridiagonal(1/h^2 .+ potential, fill(-0.5/h^2, N-1))
    result = eigen(H, 1:states)
    u = result.vectors ./ sqrt(h)
    return (r=r, h=h, energies=result.values, u=u)
end

function measure(s, i=1)
    p = abs2.(s.u[:,i])
    mean_r = sum(s.r .* p)*s.h
    peak_r = s.r[argmax(p)]
    return (energy_eV=s.energies[i]*ENERGY/Q,
            mean_pm=mean_r*LENGTH*1e12,
            peak_pm=peak_r*LENGTH*1e12,
            norm=sum(p)*s.h)
end

function main()
    println("HYDROGEN | numerical emergence experiment v0.1")
    println("Model: nonrelativistic point proton + electron")
    s = solve_radial(0)
    p = solve_radial(1; states=3)
    for (l, sol) in [(0,s),(1,p)]
        for i in eachindex(sol.energies)
            m = measure(sol,i)
            @printf("l=%d radial state=%d E=% .8f eV mean=%8.3f pm peak=%8.3f pm norm=%.8f\n",
                    l,i,m.energy_eV,m.mean_pm,m.peak_pm,m.norm)
        end
    end
    delta = (p.energies[1]-s.energies[1])*ENERGY
    @printf("2p -> 1s: %.5f nm | %.6e Hz\n", 2*pi*HBAR*C/delta*1e9, delta/(2*pi*HBAR))
    mkpath("output")
    open("output/radial.csv","w") do io
        println(io,"radius_pm,1s_radial_density_per_pm,2s_radial_density_per_pm,2p_radial_density_per_pm")
        scale = LENGTH*1e12
        writedlm(io,hcat(s.r .* scale,abs2.(s.u[:,1])./scale,abs2.(s.u[:,2])./scale,abs2.(p.u[:,1])./scale),',')
    end
    println("Saved output/radial.csv")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
