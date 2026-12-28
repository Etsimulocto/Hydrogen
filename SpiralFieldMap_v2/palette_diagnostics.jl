# GOD'S PALETTE | diagnostic helpers v0.2
# Requires the shared angle solver; all distances are abstract map units.
# No physical radius, collision volume or temperature assumption is introduced.

const HEAT_LOW=5.0
const HEAT_HIGH=20.0
const CLOSE_RATIO=0.05
const TRAIN_COUNTS=[count(r->s in r[1:3],TRAIN) for s in SYMBOLS]
const ALL_EDGE_IDS=sort!(unique([minmax(IDX[r[k]],IDX[r[k+1]]) for r in VALID for k in 1:2]))
const EDGE_ROWS=Dict(e=>[r for r in VALID if e==minmax(IDX[r[1]],IDX[r[2]]) || e==minmax(IDX[r[2]],IDX[r[3]])] for e in ALL_EDGE_IDS)

function diagnostic_angle(p,r)
    a,b,c=[IDX[s] for s in r[1:3]]
    u=p[:,a]-p[:,b];v=p[:,c]-p[:,b]
    d=norm(u)*norm(v)
    isfinite(d)&&d>1e-12 ? rad2deg(acos(clamp(dot(u,v)/d,-1,1))) : NaN
end
function diagnostic_rows(split,focus,selected)
    [r for r in VALID if (split=="All observations" || r[6]==split) &&
        (focus=="All elements" || selected in r[1:3])]
end
function edge_errors(p,rows)
    d=Dict{Tuple{Int,Int},Vector{Float64}}()
    for r in rows
        err=abs(diagnostic_angle(p,r)-parse(Float64,r[4]))
        a,b,c=[IDX[s] for s in r[1:3]]
        for e in (minmax(a,b),minmax(b,c))
            vals=get!(d,e,Float64[])
            isfinite(err)&&push!(vals,err)
        end
    end
    Dict(e=>isempty(v) ? NaN : maximum(v) for (e,v) in d)
end
heat_color(v)=!isfinite(v) ? :gray50 : v<=HEAT_LOW ? :green : v<=HEAT_HIGH ? :gold : :red
function proximity(p;threshold=CLOSE_RATIO)
    ids=[i for i in axes(p,2) if all(isfinite,p[:,i])]
    pairs=[(i,j,norm(p[:,i]-p[:,j])) for (k,i) in enumerate(ids) for j in ids[k+1:end]]
    isempty(pairs)&&return (;scale=NaN,nearest=nothing,close=Tuple{Int,Int,Float64}[])
    scale=mean(last.(pairs))
    ratios=[(i,j,scale>0 ? d/scale : 0.0) for (i,j,d) in pairs]
    sort!(ratios;by=last)
    (;scale,nearest=first(ratios),close=filter(t->t[3]<=threshold,ratios))
end
function triple_key(r)
    a,b,c=r[1:3]; a<=c ? (a,b,c) : (c,b,a)
end
function context_summary(rows)
    groups=Dict{Tuple{String,String,String},Vector{Float64}}()
    for r in rows
        push!(get!(groups,triple_key(r),Float64[]),parse(Float64,r[4]))
    end
    total=sum(length(v) for v in values(groups);init=0)
    # Optimistic bound for a single angle per elemental triple. Not a prediction.
    floor=total==0 ? NaN : sum(sum(abs.(v.-median(v))) for v in values(groups))/total
    (;groups,floor)
end
function csvcell(x)
    s=string(x)
    "\""*replace(s,"\""=>"\"\"")*"\""
end
function write_csv_row(io,row)
    println(io,join(csvcell.(row),","))
end
function export_diagnostics(p,rows,mode)
    run=new_export_run(ROOT)
    path=export_path(run,"palette_constraint_errors.csv")
    open(path,"w") do io
        write_csv_row(io,["a","b","c","molecule","split","reference_deg","map_deg","absolute_error_deg","model","source"])
        for r in rows
            t=diagnostic_angle(p,r);target=parse(Float64,r[4])
            write_csv_row(io,[r[1:3]...,r[5],r[6],target,t,abs(t-target),mode,r[7]])
        end
    end
    near=proximity(p)
    open(export_path(run,"palette_close_pairs.csv"),"w") do io
        write_csv_row(io,["a","b","distance_over_mean","threshold","model"])
        for (i,j,d) in near.close
            write_csv_row(io,[SYMBOLS[i],SYMBOLS[j],d,CLOSE_RATIO,mode])
        end
    end
    path
end
function dimension_study(n;progress=(d,s)->nothing)
    output=[]
    for d in (2,3,4,5,6,7,8)
        candidates=[]
        for seed in 1:n
            progress(d,seed)
            push!(candidates,solve(seed;dimensions=d))
        end
        best=candidates[argmin([r.cost for r in candidates])]
        push!(output,(d,n,best.seed,best.cost,score(best.p,FIT),score(best.p,HOLD),score(best.start,FIT),score(best.start,HOLD)))
    end
    run=new_export_run(ROOT)
    path=export_path(run,"palette_dimension_scores.csv")
    open(path,"w") do io
        println(io,"dimensions,seeds,best_seed,cosine_loss,train_mae_deg,holdout_mae_deg,random_train_mae_deg,random_holdout_mae_deg")
        for row in output
            write_csv_row(io,collect(row))
        end
    end
    (;scores=output,path)
end
