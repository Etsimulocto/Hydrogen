# SPIRAL FIELD MAP | angle-only inverse geometry experiment v0.1
# Original ELEMENTS6 chart stays intact; no historical or mass coordinates in fitting.
using GLMakie, LinearAlgebra, Random, Printf, Statistics
const ROOT=@__DIR__
const TABLE=[split(l,',') for l in readlines(joinpath(ROOT,"elements6_xyz.csv"))[2:end]]
const SYMBOLS=String[r[2] for r in TABLE]
const ORIGINAL=hcat([parse.(Float64,r[3:5]) for r in TABLE]...)
const IDX=Dict(s=>i for (i,s) in enumerate(SYMBOLS))
const ROWS=[split(l,',';limit=7) for l in readlines(joinpath(ROOT,"angle_constraints.csv"))[2:end] if !isempty(strip(l))]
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
    g=zeros(size(p)); loss=0.0
    for (a,b,c,target) in rows
        u=p[:,a]-p[:,b]; v=p[:,c]-p[:,b]
        x=norm(u);y=norm(v)
        if min(x,y)<1e-8
            return Inf,g
        end
        q=clamp(dot(u,v)/(x*y),-1.0,1.0)
        d=q-cosd(target)
        loss+=d*d
        gu=2*d*(v/(x*y)-q*u/x^2)
        gv=2*d*(u/(x*y)-q*v/y^2)
        g[:,a]+=gu;g[:,c]+=gv;g[:,b]-=gu+gv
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
function solve(seed;steps=1500)
    p=normalize!(randn(MersenneTwister(seed),3,length(ACTIVE)))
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
function main()
    isempty(FIT)&&error("No usable distinct-element training constraints")
    fig=Figure(size=(1250,820),backgroundcolor=:black)
    ax=Axis3(fig[1:5,1],title="ANGLE-ONLY LAYOUT | no prescribed shape",titlecolor=:white,
        xlabelcolor=:white,ylabelcolor=:white,zlabelcolor=:white,xticklabelcolor=:gray,
        yticklabelcolor=:gray,zticklabelcolor=:gray,backgroundcolor=:black,aspect=:data,perspectiveness=0.0)
    mode=Menu(fig[1,2],options=["Angle fit","Random start","Original 118 chart"],default="Angle fit",width=230)
    seedmenu=Menu(fig[2,2],options=["1","2","3","4","5","6","7","8"],default="1",width=230)
    btn=Button(fig[3,2],label="Solve selected seed")
    bestbtn=Button(fig[4,2],label="Solve 8 seeds / best fit")
    savebtn=Button(fig[5,2],label="Export fitted XYZ")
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
    info=Label(fig[6,1:2],"",color=:white,fontsize=14,tellwidth=false)
    function report(r)
        original=ORIGINAL[:,ACTIVE]
        info.text[]=@sprintf("Coverage: %d / %d elements | %d training / %d held-out contexts | seed %d\nMean absolute error (degrees): random %.2f → fit %.2f | original %.2f\nHeld-out context error: random %.2f → fit %.2f | original %.2f\nUnconstrained elements omitted from fit. Scale and orientation arbitrary; no spiral objective.",
            length(ACTIVE),length(SYMBOLS),length(FIT),length(HOLD),r.seed,score(r.start,FIT),score(r.p,FIT),score(original,FIT),score(r.start,HOLD),score(r.p,HOLD),score(original,HOLD))
    end
    on(report,result);report(result[])
    on(_->autolimits!(ax),dataset)
    on(btn.clicks) do _
        result[]=solve(parse(Int,seedmenu.selection[]))
    end
    on(bestbtn.clicks) do _
        runs=[solve(s) for s in 1:8]
        result[]=runs[argmin([r.cost for r in runs])]
    end
    on(savebtn.clicks) do _
        path=joinpath(ROOT,"angle_fit.csv")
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
    end
    screen=display(fig);wait(screen)
end
main()
