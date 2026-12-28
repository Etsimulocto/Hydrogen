# GOD'S PALETTE | shared construction environment | GUI prototype v0.2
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
const CHOICES=[string(i)*". "*join(r[1:3],"–")*" | "*r[5]*" ["*r[6]*"]" for (i,r) in enumerate(VALID)]
const INSPECT_ROWS=Dict(zip(CHOICES,VALID))
# With hundreds of observations the inspector lists only rows that involve the
# selected element (all rows when it has none).
function choices_for(symbol)
    c=[k for (k,r) in zip(CHOICES,VALID) if symbol in r[1:3]]
    isempty(c) ? CHOICES : c
end
include(joinpath(@__DIR__,"palette_diagnostics.jl"))
include(joinpath(@__DIR__,"angle_benchmark.jl"))

# Baselines that use no geometry, computed from training angles only and scored
# on the same held-out rows as the fit (HOLD). A layout that cannot beat these
# has not learned anything an angle table does not already know.
const HOLD_ROWS=[r for r in TEST if all(s->haskey(LOCAL,s),r[1:3])]
const TRAIN_MEDIAN=isempty(TRAIN) ? NaN : median(parse(Float64,r[4]) for r in TRAIN)
function median_table(key)
    groups=Dict{Any,Vector{Float64}}()
    for r in TRAIN
        push!(get!(groups,key(r),Float64[]),parse(Float64,r[4]))
    end
    Dict(k=>median(v) for (k,v) in groups)
end
const VERTEX_MEDIAN=median_table(r->r[2])
const TRIPLE_MEDIAN=median_table(r->r[1]<=r[3] ? (r[1],r[2],r[3]) : (r[3],r[2],r[1]))
function baseline_mae(predict)
    isempty(HOLD_ROWS)&&return NaN
    mean(abs(predict(r)-parse(Float64,r[4])) for r in HOLD_ROWS)
end
const BASELINE_GLOBAL=baseline_mae(r->TRAIN_MEDIAN)
const BASELINE_TRIPLE=baseline_mae(r->get(TRIPLE_MEDIAN,r[1]<=r[3] ? (r[1],r[2],r[3]) : (r[3],r[2],r[1]),
                                           get(VERTEX_MEDIAN,r[2],TRAIN_MEDIAN)))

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
function build_palette(fig, selected_symbol)
    isempty(FIT)&&error("No usable training constraints. Check selected angle dataset.")
    header=GridLayout(fig[1,1:3])
    Label(header[1,1],"Molecular geometry",color=INK,fontsize=21,halign=:left,tellwidth=false)
    Label(header[1,2],basename(INPUT),color=DIM,fontsize=13,halign=:right)
    left=GridLayout(fig[2,1]; default_rowgap=5, valign=:top)
    right=GridLayout(fig[2,3]; default_rowgap=7, valign=:top)
    Label(left[1,1],"Model and views",color=INK,fontsize=16,halign=:left)
    mode=Menu(left[2,1],options=["Angle fit","Random start","Original chart"],default="Angle fit",width=225)
    lens=Menu(left[3,1],options=["Construction","Bonding","Data coverage","Constraint heatmap","Relationship density","Close pairs"],default="Construction",width=225)
    camera=Menu(left[4,1],options=["Oblique","Top XY","Front XZ","Side YZ"],default="Oblique",width=225)
    labelrow=GridLayout(left[5,1])
    showlabels=Toggle(labelrow[1,1],active=true)
    Label(labelrow[1,2],"Element labels",color=INK)
    splitmenu=Menu(left[6,1],options=["All observations","train","test"],default="All observations",width=225)
    fitbtn=Button(left[7,1],label="Fit camera")
    focusmenu=Menu(left[8,1],options=["All elements","Selected element"],default="All elements",width=225)
    Label(left[9,1],"Angle experiment",color=INK,fontsize=16,halign=:left)
    solve_controls=GridLayout(left[10,1]; default_colgap=6)
    runs=Menu(solve_controls[1,1],options=[("1 start","1"),("8 starts","8"),("32 starts","32")],default=1,width=94)
    solvebtn=Button(solve_controls[1,2],label="Solve layout")
    dimbtn=Button(left[11,1],label="Compare dimensions 2–8",width=225)
    exportbtn=Button(left[12,1],label="Export current fit",width=225)
    diagbtn=Button(left[13,1],label="Export view diagnostics",width=225)
    folderbtn=Button(left[14,1],label="Open data folder",width=225)
    benchbtn=Button(left[15,1],label="Run held-out benchmark",width=225)
    ax=Axis3(fig[2,2],title="Construction space",titlecolor=INK,
        aspect=:data,perspectiveness=0.0,
        xlabel="X",ylabel="Y",zlabel="Z",xlabelcolor=DIM,ylabelcolor=DIM,zlabelcolor=DIM,
        xticklabelcolor=DIM,yticklabelcolor=DIM,zticklabelcolor=DIM)
    Label(right[1,1],"Element inspector",color=INK,fontsize=16,halign=:left)
    element=Menu(right[2,1],options=SYMBOLS,default=String(selected_symbol[]),width=290)
    on(element.selection) do symbol
        selected_symbol[] == symbol || (selected_symbol[] = symbol)
    end
    on(selected_symbol) do symbol
        element.selection[] == symbol || (element.i_selected[] = IDX[symbol])
    end
    einfo=Label(right[3,1],"",color=INK,halign=:left,tellwidth=false,fontsize=12)
    Label(right[4,1],"Relationship inspector",color=INK,fontsize=16,halign=:left)
    rowmenu=Menu(right[5,1],options=choices_for(selected_symbol[]),width=290)
    ainfo=Label(right[6,1],"",color=INK,halign=:left,tellwidth=false,fontsize=12)
    on(element.selection) do symbol
        rowmenu.options[]=choices_for(symbol)
        rowmenu.i_selected[]=1
    end
    angleax=Axis(right[7,1],aspect=DataAspect())
    hidedecorations!(angleax);hidespines!(angleax);limits!(angleax,-1.2,1.2,-0.2,1.2)
    rowsize!(right,7,Fixed(105))
    Label(right[8,1],"Gold: map angle  |  Cyan: reference",color=DIM,fontsize=11)
    Label(right[9,1],"Geometry diagnostics",color=INK,fontsize=16,halign=:left)
    dinfo=Label(right[10,1],"",color=INK,fontsize=12,halign=:left,tellwidth=false)
    footer=GridLayout(fig[3,1:3]; default_rowgap=4)
    # GridLayoutBase requires rows and columns to exist before sizing them.
    colsize!(fig,1,Fixed(230))
    colsize!(fig,3,Fixed(294))
    rowsize!(fig,1,Fixed(34))
    rowsize!(fig,2,Auto(false))
    rowsize!(fig,3,Fixed(54))
    stats=Label(footer[1,1],"",color=INK,halign=:left,tellwidth=false)
    status=Label(footer[2,1],"Ready. Choose a view or solve.",color=ACCENT,halign=:left,tellwidth=false)
    result=Observable(solve(1))
    model=lift(whole_model,result,mode.selection)
    coords=lift(pts,model)
    filtered=lift(diagnostic_rows,splitmenu.selection,focusmenu.selection,element.selection)
    prox=lift(proximity,model)
    density=lift(filtered) do rows
        [count(r->s in r[1:3],rows) for s in SYMBOLS]
    end
    nodecolors=lift(lens.selection,prox,density) do v,n,counts
        near=Set(k for (i,j,_) in n.close for k in (i,j))
        [v=="Data coverage" ? (i in ACTIVESET ? :cyan : :gray50) :
         v=="Close pairs" ? (i in near ? :red : :gray70) :
         v=="Relationship density" ? (counts[i]>0 ? :cyan : :gray50) : :white for i in eachindex(SYMBOLS)]
    end
    nodesizes=lift(lens.selection,density) do v,counts
        m=max(maximum(counts),1)
        Float32[v=="Relationship density" ? 6+16*sqrt(x/m) : 8 for x in counts]
    end
    scatter!(ax,coords,color=nodecolors,markersize=nodesizes)
    labels=lift(mode.selection) do m
        [m=="Original chart" || i in ACTIVESET ? s : "" for (i,s) in enumerate(SYMBOLS)]
    end
    text!(ax,coords,text=labels,color=INK,fontsize=11,offset=(5,5),visible=showlabels.active)
    edgepts=lift(model) do p
        Point3f[Point3f(p[:,k]...) for (i,j) in ALL_EDGE_IDS for k in (i,j)]
    end
    edgecolors=lift(model,filtered,lens.selection) do p,rows,v
        errors=edge_errors(p,rows)
        colors=RGBAf[]
        for e in ALL_EDGE_IDS
            col=if !haskey(errors,e) || v in ("Data coverage","Close pairs")
                RGBAf(0,0,0,0)
            elseif v=="Constraint heatmap"
                x=errors[e]
                !isfinite(x) ? RGBAf(.5,.5,.5,.8) : x<=HEAT_LOW ? RGBAf(.15,.9,.35,.9) :
                    x<=HEAT_HIGH ? RGBAf(1,.72,.1,.9) : RGBAf(1,.2,.2,.9)
            else
                RGBAf(0,.85,.9,.32)
            end
            push!(colors,col,col)
        end
        colors
    end
    linesegments!(ax,edgepts,color=edgecolors,linewidth=2)
    closepts=lift(model,prox) do p,n
        Point3f[Point3f(p[:,k]...) for (i,j,_) in n.close for k in (i,j)]
    end
    closevis=lift(v->v=="Close pairs",lens.selection)
    linesegments!(ax,closepts,color=:red,linewidth=3,visible=closevis)
    function diagnose()
        n=prox[];rows=filtered[];summary=context_summary(rows)
        nearest=isnothing(n.nearest) ? "n/a" : begin
            i,j,d=n.nearest
            SYMBOLS[i]*"–"*SYMBOLS[j]*"  "*formatnum(d*100)*"% of mean"
        end
        dinfo.text[]="Visible observations: "*string(length(rows))*
            "\nClosest: "*nearest*
            "\nClose pairs (≤5% mean): "*string(length(n.close))*
            "\nContext MAE floor: "*formatnum(summary.floor)*"°"*
            "\nHeat: ≤5° green / ≤20° gold / >20° red"*
            "\nWorst finite error per edge; gray = n/a."*
            "\nDensity: marker size = observation count."
    end
    on(_->diagnose(),prox);on(_->diagnose(),filtered);diagnose()
    selected=lift(model,element.selection) do p,s
        Point3f[Point3f(p[:,IDX[s]]...)]
    end
    scatter!(ax,selected,color=:gold,markersize=15)
    observation=lift(model,rowmenu.selection) do p,key
        r=get(INSPECT_ROWS,something(key,""),first(VALID));ids=[IDX[s] for s in r[1:3]]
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
            "\nFit MAE: "*formatnum(score(r.p,FIT))*"°   |   Held-out MAE: "*formatnum(score(r.p,HOLD))*"°   |   Random MAE: "*formatnum(score(r.start,FIT))*"°"*
            "   |   Held-out baselines (no geometry): training median "*formatnum(BASELINE_GLOBAL)*"°, element-triple median "*formatnum(BASELINE_TRIPLE)*"°"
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
    on(diagbtn.clicks) do _
        try
            path=export_diagnostics(model[],filtered[],mode.selection[])
            status.text[]="Saved both diagnostic files in "*basename(dirname(path))
        catch e
            status.text[]="Diagnostic export failed: "*sprint(showerror,e)
        end
    end
    on(dimbtn.clicks) do _
        busy[]&&return
        busy[]=true
        n=parse(Int,runs.selection[])
        @async begin
            try
                scores=dimension_study(n;progress=(d,s)->begin
                    status.text[]="Dimension $(d) / 8 | seed $(s) / $(n)"
                    yield()
                end)
                status.text[]="Saved "*basename(scores.path)*" | 2–8D, $(n) seeds per dimension."
            catch e
                status.text[]="Dimension experiment failed: "*sprint(showerror,e)
            finally
                busy[]=false
            end
        end
    end
    on(exportbtn.clicks) do _
        r=result[];run=new_export_run(ROOT);path=export_path(run,"palette_layout.csv")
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
    on(benchbtn.clicks) do _
        busy[]&&return
        if !occursin("angles_cccbdb",INPUT)
            status.text[]="The benchmark uses data/angles_cccbdb.csv. Start without --seed / --imported."
            return
        end
        busy[]=true
        @async begin
            try
                b=run_benchmark(;path=INPUT,progress=s->(status.text[]=s; yield()))
                row_for(set,name)=only(filter(s->s.set==set && s.model==name,b.summary))
                set="held-out, rows both fitted models cover"
                el=row_for(set,"Element points, fitted");env=row_for(set,"Environment points, fitted")
                tri=row_for(set,"Element triple median (baseline)");med=row_for(set,"Global median (baseline)")
                sh=mean(s.mae for s in b.summary if s.set==set && occursin("Element points, shuffled",s.model))
                status.text[]=@sprintf("Held-out MAE on %d angles: element %.2f°, environment %.2f°, triple median %.2f°, global median %.2f°, shuffled %.2f° | %s",
                    el.n,el.mae,env.mae,tri.mae,med.mae,sh,basename(b.dir))
            catch e
                status.text[]="Benchmark failed: "*sprint(showerror,e)
            finally
                busy[]=false
            end
        end
    end
    on(folderbtn.clicks) do _
        try
            folder=joinpath(ROOT,"exports");mkpath(folder)
            Sys.iswindows() ? Base.run(`explorer.exe $folder`;wait=false) : (status.text[]=folder)
        catch e
            status.text[]=ROOT
        end
    end
    return (; result, element, solvebtn, dimbtn, exportbtn, axis=ax)
end
