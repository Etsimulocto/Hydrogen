# Spiral Field Map — standalone scientific wireframe prototype v0.1
# Historical coordinates are visualization constraints, not physical positions.
using GLMakie, LinearAlgebra, Random, Printf

const ROOT = @__DIR__
const RECORDS = [split(line, ','; limit=5, keepempty=true) for line in readlines(joinpath(ROOT,"reynolds.csv"))[2:end]]
const SYMBOLS = String[r[1] for r in RECORDS]
const MASS = [parse(Float64,r[2]) for r in RECORDS]
const CLASS = [parse(Int,r[3]) for r in RECORDS]
const N = length(SYMBOLS)
const INDEX = Dict(s=>i for (i,s) in enumerate(SYMBOLS))
# Formula, constituent counts. Composition only; not reaction pathways.
const COMPOUNDS = [
 ("H₂O",["H"=>2,"O"=>1]), ("CO₂",["C"=>1,"O"=>2]),
 ("CH₄",["C"=>1,"H"=>4]), ("NH₃",["N"=>1,"H"=>3]),
 ("H₂S",["H"=>2,"S"=>1]), ("NaCl",["Na"=>1,"Cl"=>1]),
 ("CaCO₃",["Ca"=>1,"C"=>1,"O"=>3]), ("MgO",["Mg"=>1,"O"=>1]),
 ("SiO₂",["Si"=>1,"O"=>2]), ("Fe₂O₃",["Fe"=>2,"O"=>3]),
 ("H₂O₂",["H"=>2,"O"=>2]), ("CO",["C"=>1,"O"=>1]),
 ("C₂H₆",["C"=>2,"H"=>6]), ("C₂H₅OH",["C"=>2,"H"=>6,"O"=>1]),
 ("C₆H₁₂O₆",["C"=>6,"H"=>12,"O"=>6]), ("H₃PO₄",["H"=>3,"P"=>1,"O"=>4]),
 ("KCl",["K"=>1,"Cl"=>1]), ("BF₃",["B"=>1,"F"=>3])
]
# Transform historical mass/class into a radial spiral with class as height.
function spiral(turns, height)
    p = zeros(3,N)
    for i in 1:N
        t=(MASS[i]-MASS[1])/(maximum(MASS)-MASS[1])
        a=2pi*turns*t
        p[:,i]=[t*cos(a),t*sin(a),height*(CLASS[i]-CLASS[1])/4]
    end
    p
end
# Exploratory force-directed embedding from composition edges alone.
# No historical curve, bond angle, or spiral constraint enters this optimizer.
# The node graph includes compounds; constituent bonds are graph links only.
function free_layout(seed=42; iterations=350)
    rng=MersenneTwister(seed)
    n=N+length(COMPOUNDS)
    p=randn(rng,3,n).*0.3
    edges=[(INDEX[s],N+j) for (j,(_,parts)) in enumerate(COMPOUNDS) for (s,_) in parts]
    for k in 1:iterations
        f=zeros(size(p))
        for i in 1:n-1,j in i+1:n
            d=p[:,i]-p[:,j]; r2=dot(d,d)+0.002
            v=0.003*d/(r2*sqrt(r2))
            f[:,i]+=v; f[:,j]-=v
        end
        for (i,j) in edges
            d=p[:,j]-p[:,i]; len=max(norm(d),1e-6)
            v=0.3*(len-0.25)*d/len
            f[:,i]+=v; f[:,j]-=v
        end
        f .-= 0.04.*p
        p .+= (0.045*(1-k/(iterations+1))).*clamp.(f,-2,2)
    end
    p .-= p[:,1:1]
    p ./= max(maximum(norm.(eachcol(p))),1e-6)
    p
end
function compound_positions(p, offset)
    q=zeros(3,length(COMPOUNDS))
    for (j,(_,parts)) in enumerate(COMPOUNDS)
        count=sum(last,parts)
        q[:,j]=sum([p[:,INDEX[s]].*n for (s,n) in parts])/count
        q[3,j]+=offset
    end
    q
end
points(p) = [Point3f(p[1,i],p[2,i],p[3,i]) for i in axes(p,2)]
function main()
    fig=Figure(size=(1360,850),backgroundcolor=:black)
    ax=Axis3(fig[1:8,1],aspect=:data,backgroundcolor=:black,
        title="SPIRAL FIELD MAP | coordinate experiment",
        titlecolor=:white,xlabel="X",ylabel="Y",zlabel="Z",
        xlabelcolor=:white,ylabelcolor=:white,zlabelcolor=:white,
        xticklabelcolor=:gray,yticklabelcolor=:gray,zticklabelcolor=:gray)
    Label(fig[1,2],"REFERENCE / LAYOUT",color=:white)
    mode=Menu(fig[2,2],options=["Spiral","Flat historical","Free graph"],default="Spiral",width=240)
    Label(fig[3,2],"Turns / signed-class height / compound offset",color=:white)
    sg=SliderGrid(fig[4,2],(label="Turns",range=1:0.25:8,startvalue=3.0),
      (label="Height",range=0.05:0.05:1,startvalue=0.35),
      (label="Layer offset",range=0.05:0.05:1,startvalue=0.3);
      width=300)
    controls=GridLayout(fig[5,2])
    showcurve=Toggle(controls[1,1],active=true);Label(controls[1,2],"Historical trace",color=:white)
    showc=Toggle(controls[2,1],active=true);Label(controls[2,2],"Compound layer",color=:white)
    showlabels=Toggle(controls[3,1],active=true);Label(controls[3,2],"Labels",color=:white)
    pair=GridLayout(fig[6,2])
    Label(pair[1,1],"A",color=:white);a=Menu(pair[1,2],options=SYMBOLS,default="H")
    Label(pair[2,1],"B",color=:white);b=Menu(pair[2,2],options=SYMBOLS,default="O")
    info=Label(fig[7,2],"",color=:white,fontsize=14,tellwidth=false)
    savebtn=Button(fig[8,2],label="Export coordinates CSV")
    free=free_layout()
    layout=lift(mode.selection,sg.sliders[1].value,sg.sliders[2].value,sg.sliders[3].value) do m,t,h,o
        if m=="Free graph"
            return (free[:,1:N],free[:,N+1:end])
        elseif m=="Flat historical"
            p=permutedims(hcat((MASS.-1)./239,zeros(N),h.*(CLASS.+1)./4))
        else
            p=spiral(t,h)
        end
        (p,compound_positions(p,o))
    end
    ep=lift(l->points(l[1]),layout);cp=lift(l->points(l[2]),layout)
    scatter!(ax,ep,color=:white,markersize=7)
    scatter!(ax,cp,color=:gray80,markersize=5,visible=showc.active)
    trace=lift(layout) do l
        out=Point3f[]
        for i in 2:N
            # Preserve gaps rather than drawing fictitious solid links.
            RECORDS[i][4]=="1" && continue
            append!(out,points(l[1][:,[i-1,i]]))
        end
        out
    end
    tracevisible=lift((v,m)->v&&m!="Free graph",showcurve.active,mode.selection)
    linesegments!(ax,trace,color=:gray55,linewidth=1,visible=tracevisible)
    links=lift(layout) do l
        out=Point3f[]
        for (j,(_,parts)) in enumerate(COMPOUNDS),(s,_) in parts
            push!(out,Point3f(l[1][:,INDEX[s]]...),Point3f(l[2][:,j]...))
        end
        out
    end
    linesegments!(ax,links,color=(:white,0.22),linewidth=1,visible=showc.active)
    text!(ax,ep,text=SYMBOLS,color=:white,fontsize=12,offset=(4,4),visible=showlabels.active)
    clabels=lift((x,y)->x&&y,showlabels.active,showc.active)
    text!(ax,cp,text=first.(COMPOUNDS),color=:gray80,fontsize=11,offset=(4,4),visible=clabels)
    selected=lift(layout,a.selection,b.selection) do l,s,t
        points(l[1][:,[INDEX[s],INDEX[t]]])
    end
    linesegments!(ax,selected,color=:gold,linewidth=2)
    scatter!(ax,selected,color=:gold,markersize=12)
    function report()
        s,t=a.selection[],b.selection[]
        p=layout[][1];i,j=INDEX[s],INDEX[t]
        products=[name for (name,parts) in COMPOUNDS if s!=t && all(x->x in first.(parts),(s,t))]
        info.text[]="Pair: $s / $t\nMap distance: "*string(round(norm(p[:,i]-p[:,j]),digits=5))*"\nShared compounds: "*join(products,", ")*"\nCoordinates are arbitrary map units."
    end
    on(_->report(),layout);on(_->report(),a.selection);on(_->report(),b.selection);report()
    on(savebtn.clicks) do _
        p,q=layout[]
        path=joinpath(ROOT,"coordinates.csv")
        open(path,"w") do io
            println(io,"kind,label,x,y,z,layout")
            for (kind,names,arr) in [("element",SYMBOLS,p),("compound",first.(COMPOUNDS),q)]
                for (i,s) in enumerate(names)
                    println(io,join([kind,s,arr[:,i]...,mode.selection[]],","))
                end
            end
        end
        println("Exported ",path)
    end
    screen=display(fig)
    wait(screen)
end
main()
