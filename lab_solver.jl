# Hydrogen Laboratory v0.2 — parameterized radial eigenproblem
include(joinpath(@__DIR__, "hydrogen.jl"))
function experiment(args)
    length(args)==8 || error("Expected mass_e mass_p charge_e charge_p hbar epsilon N Rmax")
    a,b,q1,q2,hb,ep=parse.(Float64,args[1:6])
    N=parse(Int,args[7]); Rmax=parse(Float64,args[8])
    @assert all(x->isfinite(x)&&0.1<=x<=10,[a,b,q1,q2,hb,ep])
    @assert 1000<=N<=50000 && 30<=Rmax<=200
    mu=(ME*a)*(MP*b)/(ME*a+MP*b)
    k=K*q1*q2/ep
    lengthscale=(HBAR*hb)^2/(mu*k)
    energyscale=k/lengthscale
    t=@elapsed begin
        s=solve_radial(0;N=N,Rmax=Rmax,states=4)
        p=solve_radial(1;N=N,Rmax=Rmax,states=3)
        coarse=solve_radial(0;N=N÷2,Rmax=Rmax,states=1)
    end
    ev=energyscale/Q
    pm=lengthscale*1e12
    delta=(p.energies[1]-s.energies[1])*energyscale
    @printf("META,%.16g,%.16g,%.16g,%.16g,%.16g,%d,%d,%d\n",pm,ev,t,abs(s.energies[1]-coarse.energies[1])*ev,2*pi*HBAR*hb*C/delta*1e9,Sys.CPU_THREADS,Sys.total_memory(),Sys.free_memory())
    for (l,sol) in [(0,s),(1,p)]
        for i in eachindex(sol.energies)
            density=abs2.(sol.u[:,i])
            @printf("STATE,%d,%d,%.16g,%.16g,%.16g,%.16g\n",l,i,sol.energies[i]*ev,sum(sol.r.*density)*sol.h*pm,sol.r[argmax(density)]*pm,sum(density)*sol.h)
        end
    end
    # Keep full radial grid for sampling, including excited-state nodes.
    for i in eachindex(s.r)
        @printf("RAD,%.10g,%.10g,%.10g,%.10g\n",s.r[i]*pm,abs2(s.u[i,1])/pm,abs2(s.u[i,2])/pm,abs2(p.u[i,1])/pm)
    end
end
experiment(ARGS)
