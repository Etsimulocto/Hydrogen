# SPIRAL FIELD MAP | angle-only inverse geometry experiment v0.2
# Original ELEMENTS6 chart stays intact; no historical or mass coordinates in fitting.
using GLMakie, LinearAlgebra, Random, Printf, Statistics
const ROOT=@__DIR__
include(joinpath(ROOT,"export_runs.jl"))
const TABLE=[split(l,',') for l in readlines(joinpath(ROOT,"elements6_xyz.csv"))[2:end]]
const SYMBOLS=String[r[2] for r in TABLE]
const ORIGINAL=hcat([parse.(Float64,r[3:5]) for r in TABLE]...)
const IDX=Dict(s=>i for (i,s) in enumerate(SYMBOLS))
# Default: the full CCCBDB download (data/angles_cccbdb.csv, built by build_angles.jl).
# --seed and --imported select the original hand-picked files, which are unchanged.
const INPUT=joinpath(ROOT,"--seed" in ARGS ? "angle_constraints.csv" :
                          "--imported" in ARGS ? "angle_imported.csv" : joinpath("data","angles_cccbdb.csv"))
isfile(INPUT)||error("Missing "*INPUT*". Run build_angles.jl first.")
# The CCCBDB file has extra columns and a status; only rows marked "used" enter
# the one-point-per-element model, reordered to the 7 columns used below.
function read_angle_rows(path)
    lines=[l for l in readlines(path) if !isempty(strip(l))]
    header=split(lines[1],',')
    if "status" in header
        col=Dict(h=>i for (i,h) in enumerate(header))
        keep=("a","b","c","angle_deg","molecule","split","source")
        [[f[col[k]] for k in keep] for f in (split(l,',') for l in lines[2:end]) if f[col["status"]]=="used"]
    else
        [split(l,',';limit=7) for l in lines[2:end]]
    end
end
const ROWS=read_angle_rows(INPUT)
const VALID=[r for r in ROWS if length(r)==7 && all(s->haskey(IDX,s),r[1:3]) && length(unique(r[1:3]))==3 && 0<parse(Float64,r[4])<=180]
const TRAIN=[r for r in VALID if r[6]=="train"]
const TEST=[r for r in VALID if r[6]=="test"]
const ACTIVE=sort(unique([IDX[s] for r in TRAIN for s in r[1:3]]))
const LOCAL=Dict(SYMBOLS[k]=>i for (i,k) in enumerate(ACTIVE))
const FIT=[(LOCAL[r[1]],LOCAL[r[2]],LOCAL[r[3]],parse(Float64,r[4])) for r in TRAIN]
const HOLD=[(LOCAL[r[1]],LOCAL[r[2]],LOCAL[r[3]],parse(Float64,r[4])) for r in TEST if all(s->haskey(LOCAL,s),r[1:3])]
function normalize!(p)
    p .-= sum(p;dims=2)./size(p,2)
    p ./= max(sqrt(sum(abs2,p)/size(p,2)),1e-8)
    p
end
function lossgrad(p,rows)
    # Same loss and gradient as v0.2, written without per-row allocations so the
    # full CCCBDB set (~10² × more rows) still solves interactively.
    g=zeros(size(p)); loss=0.0; n=size(p,1)
    u=zeros(n); v=zeros(n)
    for (a,b,c,target) in rows
        @inbounds for i in 1:n
            u[i]=p[i,a]-p[i,b]; v[i]=p[i,c]-p[i,b]
        end
        x=norm(u);y=norm(v)
        if min(x,y)<1e-8
            return Inf,g
        end
        q=clamp(dot(u,v)/(x*y),-1.0,1.0)
        d=q-cosd(target)
        loss+=d*d
        @inbounds for i in 1:n
            gu=2*d*(v[i]/(x*y)-q*u[i]/x^2)
            gv=2*d*(u[i]/(x*y)-q*v[i]/y^2)
            g[i,a]+=gu;g[i,c]+=gv;g[i,b]-=gu+gv
        end
    end
    loss/length(rows),g/length(rows)
end
function score(p,rows)
    isempty(rows)&&return NaN
    err=Float64[]
    for (a,b,c,target) in rows
        u=p[:,a]-p[:,b];v=p[:,c]-p[:,b]
        denom=norm(u)*norm(v)
        denom<1e-12&&return Inf
        push!(err,abs(rad2deg(acos(clamp(dot(u,v)/denom,-1,1)))-target))
    end
    mean(err)
end
function solve(seed;steps=1500,dimensions=3)
    dimensions>=2||throw(ArgumentError("At least two embedding dimensions required"))
    p=normalize!(randn(MersenneTwister(seed),dimensions,length(ACTIVE)))
    start=copy(p)
    cost,g=lossgrad(p,FIT)
    for k in 1:steps
        rate=0.25
        improved=false
        for attempt in 1:14
            trial=normalize!(p-rate*g)
            newcost,newg=lossgrad(trial,FIT)
            if newcost<cost
                p=trial;cost=newcost;g=newg;improved=true
                break
            end
            rate*=0.5
        end
        improved||break
    end
    (;p,start,cost,seed)
end
pts(p)=[Point3f(p[:,i]...) for i in axes(p,2)]
# Compare pair-distance ratios across near-optimal seeds. Rotation, translation,
# reflection and overall scale do not affect this metric; it is not a confidence interval.
function distance_signature(p)
    d=[norm(p[:,i]-p[:,j]) for i in axes(p,2) for j in i+1:size(p,2)]
    d./max(mean(d),1e-12)
end
function ensemble(n)
    runs=[solve(s) for s in 1:n]
    best=runs[argmin([r.cost for r in runs])]
    # Explicit exploratory threshold: within 10% of best cosine loss, plus numeric tolerance.
    near=[r for r in runs if r.cost<=1.1*best.cost+1e-8]
    signatures=hcat([distance_signature(r.p) for r in near]...)
    spreads=vec(maximum(signatures;dims=2)-minimum(signatures;dims=2))
    pairs=[(SYMBOLS[ACTIVE[i]],SYMBOLS[ACTIVE[j]]) for i in 1:length(ACTIVE) for j in i+1:length(ACTIVE)]
    (;best,near,runs,signatures,spreads,pairs)
end
function main()
    isempty(FIT)&&error("No usable distinct-element training constraints")
    fig=Figure(size=(1250,820),backgroundcolor=:black)
    ax=Axis3(fig[1:6,1],title="ANGLE-ONLY LAYOUT | no prescribed shape",titlecolor=:white,
        xlabelcolor=:white,ylabelcolor=:white,zlabelcolor=:white,xticklabelcolor=:gray,
        yticklabelcolor=:gray,zticklabelcolor=:gray,backgroundcolor=:black,aspect=:data,perspectiveness=0.0)
    mode=Menu(fig[1,2],options=["Angle fit","Random start","Original 118 chart"],default="Angle fit",width=230)
    seedmenu=Menu(fig[2,2],options=["1","2","3","4","5","6","7","8"],default="1",width=230)
    btn=Button(fig[3,2],label="Solve selected seed")
    bestbtn=Button(fig[4,2],label="Solve 8 seeds / best fit")
    savebtn=Button(fig[5,2],label="Export fitted XYZ")
    ensemblebtn=Button(fig[6,2],label="Compare 32 seeds")
    folderbtn=Button(fig[7,2],label="Open output folder")
    status=Label(fig[8,1:2],"Dataset: "*basename(INPUT),color=:gray80,fontsize=13,tellwidth=false)
    colsize!(fig.layout,2,Fixed(270))
    rowsize!(fig.layout,1,Relative(0.13))
    on(folderbtn.clicks) do _
        if Sys.iswindows()
            run(`explorer.exe $ROOT`;wait=false)
        else
            status.text[]=ROOT
        end
    end
    result=Observable(solve(1))
    dataset=lift(result,mode.selection) do r,m
        if m=="Original 118 chart"
            (ORIGINAL,SYMBOLS)
        elseif m=="Random start"
            (r.start,SYMBOLS[ACTIVE])
        else
            (r.p,SYMBOLS[ACTIVE])
        end
    end
    originalvisible=lift(m->m=="Original 118 chart",mode.selection)
    fittedvisible=lift(!,originalvisible)
    positions=lift(result,mode.selection) do r,m
        pts(m=="Random start" ? r.start : r.p)
    end
    scatter!(ax,positions,color=:white,markersize=11,visible=fittedvisible)
    text!(ax,positions,text=SYMBOLS[ACTIVE],color=:white,fontsize=14,offset=(5,5),visible=fittedvisible)
    scatter!(ax,pts(ORIGINAL),color=:white,markersize=7,visible=originalvisible)
    text!(ax,pts(ORIGINAL),text=SYMBOLS,color=:white,fontsize=11,offset=(4,4),visible=originalvisible)
    edges=unique([minmax(i,j) for (a,b,c,_) in FIT for (i,j) in ((a,b),(b,c))])
    segments=lift(result,mode.selection) do r,m
        p=m=="Original 118 chart" ? ORIGINAL[:,ACTIVE] : m=="Random start" ? r.start : r.p
        Point3f[Point3f(p[:,k]...) for (i,j) in edges for k in (i,j)]
    end
    linesegments!(ax,segments,color=:cyan,linewidth=1.3)
    info=Label(fig[7,1],"",color=:white,fontsize=14,tellwidth=false)
    function report(r)
        original=ORIGINAL[:,ACTIVE]
        info.text[]=@sprintf("Coverage: %d / %d elements | %d training / %d held-out contexts | seed %d\nMean absolute error (degrees): random %.2f → fit %.2f | original %.2f\nHeld-out context error: random %.2f → fit %.2f | original %.2f\nUnconstrained elements omitted from fit. Scale and orientation arbitrary; no spiral objective.",
            length(ACTIVE),length(SYMBOLS),length(FIT),length(HOLD),r.seed,score(r.start,FIT),score(r.p,FIT),score(original,FIT),score(r.start,HOLD),score(r.p,HOLD),score(original,HOLD))
    end
    on(report,result);report(result[])
    function fitview(d)
        p=d[1]
        bounds=[begin
            lo,hi=extrema(p[k,:])
            margin=max(0.1*(hi-lo),0.05)
            (lo-margin,hi+margin)
        end for k in 1:3]
        limits!(ax,bounds[1]...,bounds[2]...,bounds[3]...)
    end
    on(fitview,dataset);fitview(dataset[])
    on(btn.clicks) do _
        result[]=solve(parse(Int,seedmenu.selection[]))
    end
    on(bestbtn.clicks) do _
        runs=[solve(s) for s in 1:8]
        result[]=runs[argmin([r.cost for r in runs])]
    end
    on(ensemblebtn.clicks) do _
        status.text[]="Computing 32 independent initializations..."
        @async begin
            yield()
            try
                e=ensemble(32)
                result[]=e.best
                run=new_export_run(ROOT)
                open(export_path(run,"angle_seed_scores.csv"),"w") do io
                    println(io,"seed,cosine_loss,train_mae_deg,test_mae_deg,near_best")
                    for r in e.runs
                        println(io,join([r.seed,r.cost,score(r.p,FIT),score(r.p,HOLD),r.seed in [q.seed for q in e.near]],","))
                    end
                end
                open(export_path(run,"angle_pair_stability.csv"),"w") do io
                    println(io,"a,b,min_normalized_distance,max_normalized_distance,spread,near_best_runs")
                    for (i,(a,b)) in enumerate(e.pairs)
                        println(io,join([a,b,minimum(e.signatures[i,:]),maximum(e.signatures[i,:]),e.spreads[i],length(e.near)],","))
                    end
                end
                status.text[]=@sprintf("%d/32 near-best seeds | median pair-distance spread %.3f | %s",
                    length(e.near),median(e.spreads),length(e.near)<2 ? "insufficient comparable runs" : "see "*basename(run.dir))
            catch err
                status.text[]="Ensemble error: "*sprint(showerror,err)
            end
        end
    end
    on(savebtn.clicks) do _
        run=new_export_run(ROOT)
        path=export_path(run,"angle_fit.csv")
        open(path,"w") do io
            println(io,"symbol,x,y,z,seed,status")
            for (i,s) in enumerate(SYMBOLS)
                if haskey(LOCAL,s)
                    println(io,join([s,result[].p[:,LOCAL[s]]...,result[].seed,"fitted"],","))
                else
                    println(io,s,",,,,,unconstrained")
                end
            end
        end
        println("Exported ",path)
        status.text[]="Saved "*path
    end
    screen=display(fig);wait(screen)
end
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
