# Spiral Field Map — standalone scientific wireframe prototype v0.3
# Historical coordinates are visualization constraints, not physical positions.
using GLMakie, LinearAlgebra, Random, Printf, Dates

const ROOT = @__DIR__
include(joinpath(ROOT,"export_runs.jl"))
include(joinpath(ROOT,"bond_geometry.jl"))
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
function spiral(turns, height, logmass=false)
    p = zeros(3,N)
    for i in 1:N
        t=(MASS[i]-MASS[1])/(maximum(MASS)-MASS[1])
        t=logmass ? log(MASS[i])/log(maximum(MASS)) : t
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
# Windows process counters; unavailable metrics remain missing.
struct WinMemoryCounters
    cb::UInt32
    faults::UInt32
    sizes::NTuple{8,UInt}
end
function process_stats()
    rss=missing; cpu=missing
    if Sys.iswindows()
        try
            handle=ccall((:GetCurrentProcess,"kernel32"),stdcall,Ptr{Cvoid},())
            mem=Ref(WinMemoryCounters(UInt32(sizeof(WinMemoryCounters)),UInt32(0),ntuple(_->UInt(0),8)))
            ok=ccall((:GetProcessMemoryInfo,"psapi"),stdcall,Cint,
                (Ptr{Cvoid},Ref{WinMemoryCounters},UInt32),handle,mem,UInt32(sizeof(WinMemoryCounters)))
            if ok!=0
                rss=Int(mem[].sizes[2])
            end
            creation=Ref{UInt64}(0);exited=Ref{UInt64}(0);kernel=Ref{UInt64}(0);user=Ref{UInt64}(0)
            ok=ccall((:GetProcessTimes,"kernel32"),stdcall,Cint,
                (Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),handle,creation,exited,kernel,user)
            if ok!=0
                cpu=Float64(kernel[]+user[])*1e-7
            end
        catch
        end
    end
    heap=try Int(Base.gc_live_bytes()) catch; missing end
    peak=try Int(Sys.maxrss()) catch; missing end
    (;rss,cpu,heap,peak)
end
mib(x)=ismissing(x) ? "n/a" : @sprintf("%.1f MiB",x/2^20)
# Synthetic CPU storage benchmark; not a rendering or scientific simulation test.
function geometry_benchmark(n)
    result=@timed begin
        coords=Matrix{Float32}(undef,3,n)
        edges=Matrix{Int32}(undef,2,10*n)
        for i in 1:n
            coords[1,i]=Float32(i/n)
            coords[2,i]=sin(Float32(i))
            coords[3,i]=cos(Float32(i))
            for k in 1:10
                j=(i-1)*10+k
                edges[1,j]=Int32(i)
                edges[2,j]=Int32(mod1(i+k,n))
            end
        end
        sizeof(coords)+sizeof(edges)
    end
    @sprintf("%d nodes / %d edges | packed %s\nAllocated %s | %.3f s (CPU only)",
        n,10*n,mib(result.value),mib(result.bytes),result.time)
end
function main()
    fig=Figure(size=(1500,940),backgroundcolor=:black)
    ax=Axis3(fig[1:7,1],aspect=:data,backgroundcolor=:black,perspectiveness=0.0,
        title="SPIRAL FIELD MAP | coordinate experiment",
        titlecolor=:white,xlabel="X",ylabel="Y",zlabel="Z",
        xlabelcolor=:white,ylabelcolor=:white,zlabelcolor=:white,
        xticklabelcolor=:gray,yticklabelcolor=:gray,zticklabelcolor=:gray)
    Label(fig[1,2],"REFERENCE / LAYOUT",color=:white)
    mode=Menu(fig[2,2],options=["Spiral","Flat historical","Free graph"],default="Spiral",width=240)
    Label(fig[3,2],"Mapping geometry (changes model coordinates)",color=:white)
    sg=SliderGrid(fig[4,2],(label="Turns",range=1:0.25:8,startvalue=3.0),
      (label="Height",range=0.05:0.05:1,startvalue=0.35),
      (label="Layer offset",range=0.05:0.05:1,startvalue=0.3);
      width=300)
    controls=GridLayout(fig[5,2])
    showcurve=Toggle(controls[1,1],active=true);Label(controls[1,2],"Historical trace",color=:white)
    showc=Toggle(controls[2,1],active=true);Label(controls[2,2],"Compound layer",color=:white)
    showlabels=Toggle(controls[3,1],active=true);Label(controls[3,2],"Labels",color=:white)
    showlinks=Toggle(controls[4,1],active=true);Label(controls[4,2],"Composition links",color=:white)
    logmass=Toggle(controls[5,1],active=false);Label(controls[5,2],"Log mass (model transform)",color=:white)
    filterpair=Toggle(controls[6,1],active=false);Label(controls[6,2],"Only shared compounds",color=:white)
    selectedlabels=Toggle(controls[7,1],active=false);Label(controls[7,2],"Selected labels only",color=:white)
    pair=GridLayout(fig[6,2])
    Label(pair[1,1],"A",color=:white);a=Menu(pair[1,2],options=SYMBOLS,default="H")
    Label(pair[2,1],"B",color=:white);b=Menu(pair[2,2],options=SYMBOLS,default="O")
    Label(pair[3,1],"C",color=:white);third=Menu(pair[3,2],options=SYMBOLS,default="C")
    info=Label(fig[7,2],"",color=:white,fontsize=12,tellwidth=false)
    view=GridLayout(fig[8,2])
    camera=Menu(view[1,1],options=["Oblique","Top XY","Front XZ","Side YZ"],default="Oblique")
    fitbtn=Button(view[1,2],label="Fit")
    on(camera.selection) do v
        az,ev=v=="Top XY" ? (-pi/2,pi/2-0.001) : v=="Front XZ" ? (-pi/2,0.0) : v=="Side YZ" ? (0.0,0.0) : (1.275pi,pi/8)
        ax.azimuth[]=az;ax.elevation[]=ev
    end
    on(fitbtn.clicks) do _
        autolimits!(ax)
    end
    stretch=SliderGrid(fig[9,2],(label="View X",range=0.25:0.25:4,startvalue=1.0),
      (label="View Y",range=0.25:0.25:4,startvalue=1.0),
      (label="View Z",range=0.25:0.25:4,startvalue=1.0);width=300)
    actions=GridLayout(fig[10,2])
    savebtn=Button(actions[1,1],label="Export XYZ")
    logbtn=Button(actions[1,2],label="Log diagnostics")
    benchmenu=Menu(actions[2,1],options=["1000","10000","100000","1000000"],default="10000")
    benchbtn=Button(actions[2,2],label="Storage test")
    diag=Label(fig[11,1],"Diagnostics initializing…",color=:white,fontsize=13,tellwidth=false)
    benchtext=Label(fig[11,2],"CPU storage benchmark (10 edges/node)",color=:gray80,fontsize=11,tellwidth=false)
    base=process_stats()
    benchbusy=Ref(false)
    on(benchbtn.clicks) do _
        benchbusy[] && return
        benchbusy[]=true
        benchtext.text[]="Running CPU storage benchmark…"
        @async begin
            try
                yield()
                benchtext.text[]=geometry_benchmark(parse(Int,benchmenu.selection[]))
            catch e
                benchtext.text[]="Benchmark error: "*sprint(showerror,e)
            finally
                benchbusy[]=false
            end
        end
    end
    free=free_layout()
    layout=lift(mode.selection,sg.sliders[1].value,sg.sliders[2].value,sg.sliders[3].value,logmass.active) do m,t,h,o,lg
        if m=="Free graph"
            return (free[:,1:N],free[:,N+1:end])
        elseif m=="Flat historical"
            x=lg ? log.(MASS)./log(maximum(MASS)) : (MASS.-1)./239
            p=permutedims(hcat(x,zeros(N),h.*(CLASS.+1)./4))
        else
            p=spiral(t,h,lg)
        end
        (p,compound_positions(p,o))
    end
    # Display stretch never changes exported coordinates or measurements.
    displaylayout=lift(layout,stretch.sliders[1].value,stretch.sliders[2].value,stretch.sliders[3].value) do l,x,y,z
        scale=reshape([x,y,z],3,1)
        (scale.*l[1],scale.*l[2])
    end
    subset=lift(filterpair.active,a.selection,b.selection) do f,s,t
        [j for (j,(_,parts)) in enumerate(COMPOUNDS) if !f || all(x->x in first.(parts),(s,t))]
    end
    ep=lift(l->points(l[1]),displaylayout)
    cp=lift((l,ids)->points(l[2][:,ids]),displaylayout,subset)
    scatter!(ax,ep,color=:white,markersize=7)
    scatter!(ax,cp,color=:gray80,markersize=5,visible=showc.active)
    trace=lift(displaylayout) do l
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
    links=lift(displaylayout,subset) do l,ids
        out=Point3f[]
        for j in ids,(s,_) in COMPOUNDS[j][2]
            push!(out,Point3f(l[1][:,INDEX[s]]...),Point3f(l[2][:,j]...))
        end
        out
    end
    linkvisible=lift((x,y)->x&&y,showc.active,showlinks.active)
    linesegments!(ax,links,color=(:white,0.22),linewidth=1,visible=linkvisible)
        etext=lift(selectedlabels.active,a.selection,b.selection,third.selection) do f,s,t,u
        [!f||x in (s,t,u) ? x : "" for x in SYMBOLS]
    end
    text!(ax,ep,text=etext,color=:white,fontsize=12,offset=(4,4),visible=showlabels.active)
    clabels=lift((x,y)->x&&y,showlabels.active,showc.active)
    ctext=lift(ids->first.(COMPOUNDS[ids]),subset)
    text!(ax,cp,text=ctext,color=:gray80,fontsize=11,offset=(4,4),visible=clabels)
    selected=lift(displaylayout,a.selection,b.selection) do l,s,t
        points(l[1][:,[INDEX[s],INDEX[t]]])
    end
    linesegments!(ax,selected,color=:gold,linewidth=2)
    scatter!(ax,selected,color=:gold,markersize=12)
    thirdline=lift(displaylayout,b.selection,third.selection) do l,s,t
        points(l[1][:,[INDEX[s],INDEX[t]]])
    end
    linesegments!(ax,thirdline,color=:cyan,linewidth=2.5)
    scatter!(ax,thirdline,color=:cyan,markersize=9)
    # True-angle inset: project the two model vectors into their common plane.
    # Unit-length rays keep angular display independent of view stretch.
    anglepanel=GridLayout(fig[8:10,1])
    Label(anglepanel[1,1:2],"BOND ANGLE VALIDATION | model vs reference",color=:white,fontsize=15)
    angleax=Axis(anglepanel[2:3,1],aspect=DataAspect(),backgroundcolor=:black)
    hidedecorations!(angleax);hidespines!(angleax)
    limits!(angleax,-1.25,1.25,-0.18,1.25)
    refmenu=Menu(anglepanel[2,2],options=vcat(["Auto match"],[ref[1] for ref in BOND_REFERENCES]),default="Auto match",width=220)
    angleinfo=Label(anglepanel[3,2],"",color=:white,fontsize=12,tellwidth=false,halign=:left)
    measured=lift(layout,a.selection,b.selection,third.selection,refmenu.selection) do l,s,t,u,choice
        triple=(s,t,u)
        (map_measure(l[1],INDEX,triple),reference_for(triple,choice),triple)
    end
    raypoints=lift(measured) do v
        theta=v[1].theta
        ismissing(theta) ? [Point2f(NaN,NaN),Point2f(0,0),Point2f(NaN,NaN)] :
            [Point2f(1,0),Point2f(0,0),Point2f(cosd(theta),sind(theta))]
    end
    refpoints=lift(measured) do v
        ref=v[2]
        isnothing(ref) ? [Point2f(NaN,NaN),Point2f(NaN,NaN)] :
            [Point2f(0,0),Point2f(cosd(ref[3]),sind(ref[3]))]
    end
    arcpoints=lift(measured) do v
        theta=v[1].theta
        ismissing(theta) ? Point2f[Point2f(NaN,NaN)] :
            [Point2f(0.35*cosd(t),0.35*sind(t)) for t in range(0,theta;length=41)]
    end
    lines!(angleax,raypoints,color=:gold,linewidth=2.5)
    lines!(angleax,refpoints,color=:cyan,linewidth=2,linestyle=:dash)
    lines!(angleax,arcpoints,color=:gold,linewidth=1.5)
    scatter!(angleax,raypoints,color=:gold,markersize=7)
    anglelabels=lift(v->[v[3][1],v[3][2],v[3][3]],measured)
    text!(angleax,raypoints,text=anglelabels,color=:white,fontsize=12,offset=(5,5))
    function angle_report(v)
        m,ref,triple=v
        fmt=ismissing(m.theta) ? "undefined" : @sprintf("%.2f°",m.theta)
        msg=join(triple," – ")*" | Map angle: "*fmt*
            "\nAB: "*@sprintf("%.5f",m.ab)*"  BC: "*@sprintf("%.5f",m.bc)*" map units"
        if isnothing(ref)
            msg*="\nReference: no matching context\nDelta: n/a"
        else
            msg*="\n"*ref[1]*": "*@sprintf("%.2f°",ref[3])*" | "*ref[4]
            if !m.distinct || ismissing(m.theta)
                msg*="\nDelta: n/a (need distinct atom sites)"
            else
                msg*="\nDelta (map − ref): "*@sprintf("%+.2f°",m.theta-ref[3])
            end
        end
        angleinfo.text[]=msg*"\nGold: map | Cyan: reference | Unit rays"
    end
    on(angle_report,measured);angle_report(measured[])
    function report()
        s,t,u=a.selection[],b.selection[],third.selection[]
        p=layout[][1];i,j=INDEX[s],INDEX[t]
        products=[name for (name,parts) in COMPOUNDS if s!=t && all(x->x in first.(parts),(s,t))]
        v1=p[:,i]-p[:,j];v2=p[:,INDEX[u]]-p[:,j]
        angle=norm(v1)*norm(v2)>1e-12 ? (@sprintf("%.2f°",rad2deg(acos(clamp(dot(v1,v2)/(norm(v1)*norm(v2)),-1,1))))) : "undefined"
        info.text[]="Pair: $s / $t\nMap distance: "*string(round(norm(v1),digits=5))*"\nMap angle $(s)–$(t)–$(u): "*angle*"\nShared: "*join(products,", ")*"\nMap units, not physical bond geometry."
    end
    on(_->report(),layout);on(_->report(),a.selection);on(_->report(),b.selection);on(_->report(),third.selection);report()
    on(savebtn.clicks) do _
        p,q=layout[]
        run=new_export_run(ROOT)
        path=export_path(run,"coordinates.csv")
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
    on(logbtn.clicks) do _
        s=process_stats()
        run=new_export_run(ROOT)
        path=export_path(run,"diagnostics.csv")
        header=!isfile(path)||filesize(path)==0
        open(path,"a") do io
            header && println(io,"timestamp,layout,working_set_bytes,peak_rss_bytes,julia_gc_live_bytes,system_free_bytes,element_count,visible_compounds")
            println(io,join([string(now()),mode.selection[],s.rss,s.peak,s.heap,Sys.free_memory(),N,showc.active[] ? length(subset[]) : 0],","))
        end
        benchtext.text[]="Saved "*basename(path)
    end
    screen=display(fig)
    @async begin
        previous=process_stats(); stamp=time_ns()
        while isopen(screen)
            sleep(1.0)
            isopen(screen)||break
            s=process_stats(); t=time_ns()
            pct=ismissing(s.cpu)||ismissing(previous.cpu) ? "n/a" : @sprintf("%.1f%% of one core",100*max(0,s.cpu-previous.cpu)/max((t-stamp)/1e9,1e-9))
            delta=ismissing(s.rss)||ismissing(base.rss) ? "n/a" : mib(s.rss-base.rss)
            ids=showc.active[] ? subset[] : Int[]
            links_count=showlinks.active[] ? sum([length(COMPOUNDS[j][2]) for j in ids];init=0) : 0
            diag.text[]="Process RAM "*mib(s.rss)*" | Peak "*mib(s.peak)*" | GC live "*mib(s.heap)*" | CPU "*pct*
                "\nStartup delta "*delta*" | System free "*mib(Sys.free_memory())*" | Nodes "*string(N+length(ids))*" | Composition links "*string(links_count)*
                "\nGPU VRAM / FPS: not instrumented"
            previous=s;stamp=t
        end
    end
    wait(screen)
end
main()
