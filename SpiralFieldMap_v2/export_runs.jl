# SPIRAL FIELD MAP | numbered export archive
# One folder per export operation. Related files share the same number.
# mkdir reserves the ID atomically; existing files are never overwritten.
using Printf
function new_export_run(root)
    base=joinpath(root,"exports")
    mkpath(base)
    ids=Int[]
    for name in readdir(base)
        m=match(r"^run_(\d+)$",name)
        m===nothing || push!(ids,parse(Int,m.captures[1]))
    end
    id=isempty(ids) ? 1 : maximum(ids)+1
    while true
        dir=joinpath(base,@sprintf("run_%06d",id))
        try
            mkdir(dir)
            return (;id,dir)
        catch
            isdir(dir)||rethrow()
            id+=1
        end
    end
end
function export_path(run,name)
    stem,ext=splitext(name)
    suffix=@sprintf("%06d",run.id)
    joinpath(run.dir,stem*"_"*suffix*ext)
end
