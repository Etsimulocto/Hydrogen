# GOD'S PALETTE | shared construction environment | GUI prototype v0.1
# One model, multiple observation modes. No prescribed geometry.
# Existing angle solver is shared; pending physics modules are explicitly unavailable.
include(joinpath(@__DIR__,"angle_solver.jl"))
const NAMES=split("Hydrogen|Helium|Lithium|Beryllium|Boron|Carbon|Nitrogen|Oxygen|Fluorine|Neon|Sodium|Magnesium|Aluminum|Silicon|Phosphorus|Sulfur|Chlorine|Argon|Potassium|Calcium|Scandium|Titanium|Vanadium|Chromium|Manganese|Iron|Cobalt|Nickel|Copper|Zinc|Gallium|Germanium|Arsenic|Selenium|Bromine|Krypton|Rubidium|Strontium|Yttrium|Zirconium|Niobium|Molybdenum|Technetium|Ruthenium|Rhodium|Palladium|Silver|Cadmium|Indium|Tin|Antimony|Tellurium|Iodine|Xenon|Cesium|Barium|Lanthanum|Cerium|Praseodymium|Neodymium|Promethium|Samarium|Europium|Gadolinium|Terbium|Dysprosium|Holmium|Erbium|Thulium|Ytterbium|Lutetium|Hafnium|Tantalum|Tungsten|Rhenium|Osmium|Iridium|Platinum|Gold|Mercury|Thallium|Lead|Bismuth|Polonium|Astatine|Radon|Francium|Radium|Actinium|Thorium|Protactinium|Uranium|Neptunium|Plutonium|Americium|Curium|Berkelium|Californium|Einsteinium|Fermium|Mendelevium|Nobelium|Lawrencium|Rutherfordium|Dubnium|Seaborgium|Bohrium|Hassium|Meitnerium|Darmstadtium|Roentgenium|Copernicium|Nihonium|Flerovium|Moscovium|Livermorium|Tennessine|Oganesson","|")
const INK=:gray90
const DIM=:gray65
const ACCENT=:cyan
const BG=RGBf(0.045,0.055,0.075)
const PANEL=RGBf(0.075,0.09,0.12)
const ACTIVESET=Set(ACTIVE)
const EDGE_IDS=unique([minmax(IDX[r[1]],IDX[r[2]]) for r in TRAIN] ∪ [minmax(IDX[r[2]],IDX[r[3]]) for r in TRAIN])
const CHOICES=[join(r[1:3],"–")*" | "*r[5]*" ["*r[6]*"]" for r in VALID]
const INSPECT_ROWS=Dict(zip(CHOICES,VALID))

function whole_model(r,mode)
    if mode=="Original chart"
        return copy(ORIGINAL)
    end
    p=fill(NaN,3,length(SYMBOLS))
    p[:,ACTIVE]=mode=="Random start" ? r.start : r.p
    p
end
function angle_at(p,a,b,c)
    u=p[:,a]-p[:,b];v=p[:,c]-p[:,b]
    d=norm(u)*norm(v)
    isfinite(d)&&d>1e-12 ? rad2deg(acos(clamp(dot(u,v)/d,-1.0,1.0))) : NaN
end
function formatnum(x;digits=2)
    isfinite(x) ? string(round(x;digits=digits)) : "n/a"
end
function palette_main()
    isempty(FIT)&&error("No usable training constraints. Check selected angle dataset.")
    fig=Figure(size=(1500,900),backgroundcolor=BG,fontsize=13)
    header=GridLayout(fig[1,1:3])
    Label(header[1,1],"GOD'S PALETTE",color=ACCENT,fontsize=24,halign=:left,tellwidth=false)
    Label(header[2,1],"SPIRAL FIELD MAP  /  SHARED CONSTRUCTION ENVIRONMENT",color=DIM,fontsize=11,halign=:left,tellwidth=false)
    Label(header[1:2,2],"PROTOTYPE 0.1  |  "*basename(INPUT),color=INK,fontsize=13,halign=:right)
    left=GridLayout(fig[2,1])
    right=GridLayout(fig[2,3])
    Label(left[1,1],"01  /  MODEL & VIEWS",color=ACCENT,halign=:left)
    mode=Menu(left[2,1],options=["Angle fit","Random start","Original chart"],default="Angle fit",width=225)
    lens=Menu(left[3,1],options=["Construction","Bonding","Data coverage"],default="Construction",width=225)
    camera=Menu(left[4,1],options=["Oblique","Top XY","Front XZ","Side YZ"],default="Oblique",width=225)
    showlabels=Toggle(left[5,1],active=true,tellwidth=false)
    Label(left[6,1],"Element labels",color=INK)
    fitbtn=Button(left[7,1],label="Fit camera")
    Label(left[8,1],"02  /  CONSTRAINTS",color=ACCENT,halign=:left)
    Label(left[9,1],"● Angles: active solver input",color=INK,halign=:left)
    Label(left[10,1],"○ Bond lengths: pending data\n○ Bond energies: pending data\n○ Charge / orbital states: pending\n○ Temperature / pressure: pending",color=DIM,halign=:left,fontsize=12)
    Label(left[11,1],"03  /  EXPERIMENT",color=ACCENT,halign=:left)
    runs=Menu(left[12,1],options=["1","8","32"],default="1",width=225)
    solvebtn=Button(left[13,1],label="SOLVE LAYOUT")
    exportbtn=Button(left[14,1],label="Export current fit")
    folderbtn=Button(left[15,1],label="Open data folder")
    Label(left[16,1],"No spiral objective.\nViews do not alter coordinates.",color=DIM,fontsize=11,halign=:left)
    ax=Axis3(fig[2,2],title="CONSTRUCTION SPACE",titlecolor=INK,
        backgroundcolor=BG,aspect=:data,perspectiveness=0.0,
        xlabel="X",ylabel="Y",zlabel="Z",xlabelcolor=DIM,ylabelcolor=DIM,zlabelcolor=DIM,
        xticklabelcolor=DIM,yticklabelcolor=DIM,zticklabelcolor=DIM)
    Label(right[1,1],"04  /  ELEMENT INSPECTOR",color=ACCENT,halign=:left)
    element=Menu(right[2,1],options=SYMBOLS,default="H",width=290)
    einfo=Label(right[3,1],"",color=INK,halign=:left,tellwidth=false,fontsize=12)
    Label(right[4,1],"05  /  RELATIONSHIP INSPECTOR",color=ACCENT,halign=:left)
    rowmenu=Menu(right[5,1],options=CHOICES,default=first(CHOICES),width=290)
    ainfo=Label(right[6,1],"",color=INK,halign=:left,tellwidth=false,fontsize=12)
    angleax=Axis(right[7,1],aspect=DataAspect(),backgroundcolor=BG)
    hidedecorations!(angleax);hidespines!(angleax);limits!(angleax,-1.2,1.2,-0.2,1.2)
    rowsize!(right,7,Fixed(135))
    Label(right[8,1],"Gold: map angle  |  Cyan: reference",color=DIM,fontsize=11)
    Label(right[9,1],"06  /  STATE ENVIRONMENT",color=ACCENT,halign=:left)
    Label(right[10,1],"Temperature (K): not modeled\nPressure (Pa): not modeled\nCharge / phase: not modeled\n0 K reference: proposed hypothesis",color=DIM,fontsize=12,halign=:left)
    Label(right[11,1],"State controls activate only when\ncondition-dependent data or a\nvalidated physical model exists.",color=DIM,fontsize=11,halign=:left)
    footer=GridLayout(fig[3,1:3])
    # GridLayoutBase requires rows and columns to exist before sizing them.
    colsize!(fig.layout,1,Fixed(240))
    colsize!(fig.layout,3,Fixed(310))
    rowsize!(fig.layout,1,Fixed(58))
    rowsize!(fig.layout,3,Fixed(100))
    stats=Label(footer[1,1],"",color=INK,halign=:left,tellwidth=false)
    status=Label(footer[2,1],"Ready. Choose a view or solve.",color=ACCENT,halign=:left,tellwidth=false)
    result=Observable(solve(1))
    model=lift(whole_model,result,mode.selection)
    coords=lift(pts,model)
    nodecolors=lift(lens.selection) do v
        [v=="Data coverage" ? (i in ACTIVESET ? :cyan : :gray50) : :white for i in eachindex(SYMBOLS)]
    end
    scatter!(ax,coords,color=nodecolors,markersize=8)
    labels=lift(mode.selection) do m
        [m=="Original chart" || i in ACTIVESET ? s : "" for (i,s) in enumerate(SYMBOLS)]
    end
    text!(ax,coords,text=labels,color=INK,fontsize=11,offset=(5,5),visible=showlabels.active)
    edgepts=lift(model) do p
        Point3f[Point3f(p[:,k]...) for (i,j) in EDGE_IDS for k in (i,j)]
    end
    edgevis=lift(v->v!="Data coverage",lens.selection)
    linesegments!(ax,edgepts,color=(:cyan,0.35),linewidth=1.2,visible=edgevis)
    selected=lift(model,element.selection) do p,s
        Point3f[Point3f(p[:,IDX[s]]...)]
    end
    scatter!(ax,selected,color=:gold,markersize=15)
    observation=lift(model,rowmenu.selection) do p,key
        r=INSPECT_ROWS[key];ids=[IDX[s] for s in r[1:3]]
        (;r,ids,theta=angle_at(p,ids...))
    end
    gold3d=lift(model,observation) do p,o
        pts(p[:,o.ids[1:2]])
    end
    cyan3d=lift(model,observation) do p,o
        pts(p[:,o.ids[2:3]])
    end
    bonding=lift(v->v=="Bonding",lens.selection)
    linesegments!(ax,gold3d,color=:gold,linewidth=3,visible=bonding)
    linesegments!(ax,cyan3d,color=:cyan,linewidth=3,visible=bonding)
    ray=lift(observation) do o
        t=o.theta
        isfinite(t) ? [Point2f(1,0),Point2f(0,0),Point2f(cosd(t),sind(t))] :
            [Point2f(NaN,NaN),Point2f(0,0),Point2f(NaN,NaN)]
    end
    refray=lift(observation) do o
        t=parse(Float64,o.r[4])
        [Point2f(0,0),Point2f(cosd(t),sind(t))]
    end
    lines!(angleax,ray,color=:gold,linewidth=2.5)
    lines!(angleax,refray,color=:cyan,linewidth=2,linestyle=:dash)
    function inspect_angle(o)
        ref=parse(Float64,o.r[4])
        ainfo.text[]=join(o.r[1:3]," – ")*"  |  "*o.r[6]*
            "\nMap: "*formatnum(o.theta)*"°   Reference: "*formatnum(ref)*"°"*
            "\nDelta: "*formatnum(o.theta-ref)*"°"*
            "\nContext: "*o.r[5]
    end
    on(inspect_angle,observation);inspect_angle(observation[])
    function inspect_element()
        s=element.selection[];i=IDX[s];p=model[][:,i]
        n=count(r->s in r[1:3],TRAIN)
        einfo.text[]="$(NAMES[i])  |  Z = $(i)\n"* (i in ACTIVESET ? "Training-constrained" : "Not constrained by training")*
            "\nXYZ: "*join(formatnum.(p;digits=4),", ")*"\nTraining observations: "*string(n)
    end
    on(_->inspect_element(),model);on(_->inspect_element(),element.selection);inspect_element()
    function report()
        r=result[]
        stats.text[]="COVERAGE  $(length(ACTIVE))/$(length(SYMBOLS))   |   TRAIN  $(length(FIT))   |   HOLDOUT  $(length(HOLD))   |   SEED  $(r.seed)"*
            "\nFit MAE: "*formatnum(score(r.p,FIT))*"°   |   Held-out MAE: "*formatnum(score(r.p,HOLD))*"°   |   Random MAE: "*formatnum(score(r.start,FIT))*"°   |   Coordinates: arbitrary units"
    end
    on(_->report(),result);report()
    function fitview()
        p=model[];valid=[i for i in axes(p,2) if all(isfinite,p[:,i])]
        isempty(valid)&&return
        bounds=[begin
            lo,hi=extrema(p[k,valid]);margin=max(0.12*(hi-lo),0.08)
            (lo-margin,hi+margin)
        end for k in 1:3]
        limits!(ax,bounds[1]...,bounds[2]...,bounds[3]...)
    end
    on(_->fitview(),model);on(_->fitview(),fitbtn.clicks);fitview()
    on(camera.selection) do v
        az,ev=v=="Top XY" ? (-pi/2,pi/2-0.001) : v=="Front XZ" ? (-pi/2,0.0) : v=="Side YZ" ? (0.0,0.0) : (1.275pi,pi/8)
        ax.azimuth[]=az;ax.elevation[]=ev
    end
    busy=Ref(false)
    on(solvebtn.clicks) do _
        busy[]&&return
        busy[]=true
        n=parse(Int,runs.selection[])
        @async begin
            try
                candidates=[]
                for seed in 1:n
                    status.text[]="Solving seed $(seed) / $(n)…"
                    yield()
                    push!(candidates,solve(seed))
                end
                best=candidates[argmin([r.cost for r in candidates])]
                result[]=best
                if n>1
                    near=[r for r in candidates if r.cost<=1.1*best.cost+1e-8]
                    status.text[]="Completed $(n) starts | $(length(near)) near-best | selected by training loss only."
                else
                    status.text[]="Solved. Held-out data never used to choose coordinates."
                end
            catch e
                status.text[]="Solve failed: "*sprint(showerror,e)
            finally
                busy[]=false
            end
        end
    end
    on(exportbtn.clicks) do _
        r=result[];path=joinpath(ROOT,"palette_layout.csv")
        try
            open(path,"w") do io
                println(io,"symbol,x,y,z,seed,status,dataset")
                for s in SYMBOLS
                    if haskey(LOCAL,s)
                        println(io,join([s,r.p[:,LOCAL[s]]...,r.seed,"fitted",basename(INPUT)],","))
                    else
                        println(io,s,",,,,,unconstrained,",basename(INPUT))
                    end
                end
            end
            status.text[]="Saved "*path
        catch e
            status.text[]="Export failed: "*sprint(showerror,e)
        end
    end
    on(folderbtn.clicks) do _
        try
            Sys.iswindows() ? run(`explorer.exe $ROOT`;wait=false) : (status.text[]=ROOT)
        catch e
            status.text[]=ROOT
        end
    end
    screen=display(fig);wait(screen)
end
palette_main()
