# God's Palette in Julia, step 1: rebuild every place on the map from the raw angles.
# Reads only the frozen data folder (cards/release/v...). No packages needed.
module Palette
using SHA, Printf, LinearAlgebra
export load, rebuild!, report

# ---- small readers, so nothing has to be installed -------------------------------------------
# JSON text -> Dict, Vector, Float64, String, Bool or nothing
function json(s::AbstractString)
    b = codeunits(s); v, i = value(b, blank(b, 1)); blank(b, i) > length(b) || error("extra text after the JSON"); v
end
@inline function blank(b, i)                                    # skip spaces and line ends
    while i <= length(b) && b[i] in (0x20, 0x0a, 0x0d, 0x09); i += 1; end; i
end
function value(b, i)
    c = b[i]
    if c == UInt8('{')
        d = Dict{String,Any}(); i = blank(b, i+1); b[i] == UInt8('}') && return d, i+1
        while true
            k, i = text(b, i); i = blank(b, i); b[i] == UInt8(':') || error("JSON: expected a colon"); v, i = value(b, blank(b, i+1)); d[k] = v; i = blank(b, i)
            b[i] == UInt8('}') && return d, i+1; b[i] == UInt8(',') || error("JSON: expected a comma"); i = blank(b, i+1)
        end
    elseif c == UInt8('[')
        a = Any[]; i = blank(b, i+1); b[i] == UInt8(']') && return a, i+1
        while true
            v, i = value(b, i); push!(a, v); i = blank(b, i)
            b[i] == UInt8(']') && return a, i+1; b[i] == UInt8(',') || error("JSON: expected a comma"); i = blank(b, i+1)
        end
    elseif c == UInt8('"'); return text(b, i)
    elseif c == UInt8('t'); return true, i+4
    elseif c == UInt8('f'); return false, i+5
    elseif c == UInt8('n'); return nothing, i+4
    end
    j = i; while j <= length(b) && b[j] in b"+-.0123456789eE"; j += 1; end
    parse(Float64, String(b[i:j-1])), j
end
function text(b, i)
    b[i] == UInt8('"') || error("JSON: expected a quote"); io = IOBuffer(); i += 1
    while b[i] != UInt8('"')
        if b[i] == UInt8('\\')
            c = Char(b[i+1])
            if c == 'u'
                u = parse(UInt32, String(b[i+2:i+5]); base=16); i += 6
                if 0xd800 <= u < 0xdc00; u = 0x10000+((u-0xd800)<<10)+(parse(UInt32, String(b[i+2:i+5]); base=16)-0xdc00); i += 6; end   # two halves of one character
                print(io, Char(u))
            else
                print(io, c == 'n' ? '\n' : c == 't' ? '\t' : c == 'r' ? '\r' : c == 'b' ? '\b' : c == 'f' ? '\f' : c); i += 2
            end
        else write(io, b[i]); i += 1; end
    end
    String(take!(io)), i+1
end
# one CSV line -> fields. Our files never put a line break inside a field.
function fields(l)
    o = String[]; io = IOBuffer(); q = false; c = collect(l); i = 1
    while i <= length(c)
        if q && c[i] == '"' && i < length(c) && c[i+1] == '"'; print(io, '"'); i += 1
        elseif c[i] == '"'; q = !q
        elseif c[i] == ',' && !q; push!(o, String(take!(io)))
        else print(io, c[i]); end
        i += 1
    end
    push!(o, String(take!(io)))
end
# MD5 of a short text, first 8 hex digits as a number from 0 to 1. The map uses it to nudge look-alikes apart.
const S5 = UInt32[7,12,17,22,5,9,14,20,4,11,16,23,6,10,15,21]; const K5 = [floor(UInt32, 2.0^32*abs(sin(i))) for i in 1:64]
function md5part(s)
    m = Vector{UInt8}(codeunits(s)); n = UInt64(8length(m)); push!(m, 0x80); while length(m) % 64 != 56; push!(m, 0x00); end; append!(m, reinterpret(UInt8, [htol(n)]))
    a0, b0, c0, d0 = 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476
    for p in 1:64:length(m)
        w = ltoh.(reinterpret(UInt32, m[p:p+63])); a, b, c, d = a0, b0, c0, d0
        for i in 0:63
            f, g = i < 16 ? ((b & c) | (~b & d), i) : i < 32 ? ((d & b) | (~d & c), (5i+1) % 16) : i < 48 ? (b ⊻ c ⊻ d, (3i+5) % 16) : (c ⊻ (b | ~d), 7i % 16)
            a, d, c, b = d, c, b, b+bitrotate(a+f+K5[i+1]+w[g+1], S5[4*(i÷16)+i%4+1])
        end
        a0 += a; b0 += b; c0 += c; d0 += d
    end
    bswap(a0)/2.0^32
end

# ---- the map's own math ------------------------------------------------------------------------
mutable struct Pack
    dir::String; version::String; files::Dict{String,Any}; things::Dict{String,Dict{String,String}}; order::Vector{String}
    grid::Vector{Float64}; smear::Float64; mean::Vector{Float64}; axes::Matrix{Float64}; scale::Float64; median::Vector{Float64}; spread::Vector{Float64}
    placed::Dict{String,Vector{Float64}}; worst::Dict{String,Tuple{Float64,String}}; changed::Vector{String}; missed::Vector{String}; done::Int; total::Int; ready::Bool
end
floats(v) = Float64[x for x in v]
"Newest frozen data folder."
function newest(release)
    v = [x for x in readdir(release) if occursin(r"^v\d+\.\d+\.\d+$", x)]; isempty(v) && error("No frozen data found in $release")
    joinpath(release, last(sort(v; by=x -> VersionNumber(x[2:end]))))
end
function load(dir)
    P = json(read(joinpath(dir, "placing.json"), String)); M = json(read(joinpath(dir, "MANIFEST.json"), String)); L = readlines(joinpath(dir, "things.csv")); h = fields(L[1]); T = Dict{String,Dict{String,String}}(); O = String[]
    for l in L[2:end]; r = Dict(zip(h, fields(l))); T[r["id"]] = r; push!(O, r["id"]); end
    n = count(q -> q["placed_by"] == "formula", values(T))
    Pack(dir, M["version"], M["files"], T, O, floats(P["grid_deg"]), P["smear_deg"], floats(P["mean"]), permutedims(reduce(hcat, floats.(P["axes"]))), P["scale"], floats(P["median"]), floats(P["spread"]), Dict(), Dict(), String[], String[], 0, n, false)
end
"Angles of one corner -> a smooth curve over the grid that adds up to 1."
function curve(p, a)
    k = [sum(exp(-((g-t)/p.smear)^2/2)+exp(-((360-g-t)/p.smear)^2/2) for t in a) for g in p.grid]; k ./ sum(k)
end
"Fingerprint of a thing: the square root of the average of its corners' curves."
fingerprint(p, corners) = sqrt.(sum(curve(p, a) for a in corners) ./ length(corners))
cloud(p, f) = p.scale .* (p.axes*(f .- p.mean))
direction(p, c) = normalize((c .- p.median) ./ p.spread)
"The place that is drawn: nudged by up to about one degree, then pushed out to its layer."
function place(d, id, radius)
    a = normalize(cross(d, [.3, 1, .2])); b = cross(d, a); t, r = 2pi*md5part(id*"1"), .018*sqrt(md5part(id*"2")); normalize(d .+ r .* (cos(t) .* a .+ sin(t) .* b)) .* radius
end
xyz(r, k) = [parse(Float64, r[k*c]) for c in ("x", "y", "z")]
function worse!(p, k, v, id); (!haskey(p.worst, k) || v > p.worst[k][1]) && (p.worst[k] = (v, id)); nothing; end
const LIMIT = Dict("fingerprint" => 1e-4, "cloud" => 1e-3, "direction, degrees" => .01, "drawn place" => .001)      # set before the first run
"Rebuild everything the formula places and compare it with the frozen places. `step` is called now and then so a window can show progress."
function rebuild!(p; step=() -> nothing)
    for (n, q) in p.files
        f = joinpath(p.dir, split(n, '/')...); (!isfile(f) || bytes2hex(open(sha256, f)) != q["sha256"]) && push!(p.changed, n); step()
    end
    F = Dict{String,Vector{Float64}}(); for l in Iterators.drop(eachline(joinpath(p.dir, "fingerprints.csv")), 1); q = split(l, ','); F[q[1]] = parse.(Float64, q[2:end]); end; step()
    for l in eachline(joinpath(p.dir, "corner_angles.jsonl"))
        q = json(l); id = q["id"]; r = p.things[id]; f = fingerprint(p, [floats(c["angles_deg"]) for c in q["corners"]]); c = cloud(p, f); d = direction(p, c); v = place(d, id, parse(Float64, r["radius"]))
        e = ("fingerprint" => maximum(abs, f .- F[id]), "cloud" => maximum(abs, c .- xyz(r, "cloud_")), "direction, degrees" => rad2deg(2asin(min(1, norm(d .- xyz(r, "dir_"))/2))), "drawn place" => maximum(abs, v .- xyz(r, "")))
        for (k, x) in e; worse!(p, k, x, id); end
        any(!(x <= LIMIT[k]) for (k, x) in e) && push!(p.missed, id)                 # written this way so a broken number counts as a miss
        p.placed[id] = v; p.done += 1; p.done % 20 == 0 && step()
    end
    p.ready = true; p
end
passed(p) = p.ready && isempty(p.changed) && isempty(p.missed) && p.done == p.total
function report(p, io=stdout)
    println(io, "God's Palette data ", p.version); println(io, length(p.files), " files, ", length(p.changed), " changed since they were frozen"); for n in p.changed; println(io, "  CHANGED: ", n); end
    println(io, p.done, " of ", p.total, " crystals and molecules rebuilt from their raw angles, ", p.done-length(p.missed), " match")
    for k in ("fingerprint", "cloud", "direction, degrees", "drawn place"); haskey(p.worst, k) && @printf(io, "  %-19s worst difference %.6f  (allowed %g)  %s\n", k, p.worst[k][1], LIMIT[k], p.things[p.worst[k][2]]["name"]); end
    for id in first(p.missed, 20); println(io, "  MISSED: ", p.things[id]["name"]); end
    println(io, passed(p) ? "PASS" : "FAIL")
end
end
