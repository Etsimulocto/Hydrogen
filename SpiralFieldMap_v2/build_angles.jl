# SPIRAL FIELD MAP | build the angle dataset from the raw NIST CCCBDB download
#
# Input : data/cccbdb_angles_raw.csv  (every experimental bond angle listed by
#         CCCBDB Release 22, one row per table row, downloaded by
#         tools/scrape_cccbdb.py; values are not edited)
# Output: data/angles_cccbdb.csv      (same rows, plus parsed atoms, bond
#         symbols, a train/test split and a status saying whether the row is
#         used and, if not, why)
#
# Rules, in order. Nothing is dropped silently: excluded rows keep a reason.
#   1. The descriptor must parse as three element symbols with optional bond
#      symbols (= double, # triple, : aromatic; none or - = single). Otherwise: unparsed.
#   2. All three symbols must be elements in ELEMENTS7.1. Otherwise:
#      non_element_symbol (e.g. D for deuterium is not remapped).
#   3. Comments containing "assumed" mark values the original authors fixed
#      rather than measured. Status: assumed_value.
#   4. Ions (charge ≠ 0) are excluded: ion.
#   5. If the two end atoms are the same element (H–O–H, C–C–C), the angle is
#      zero in any model where an element is one point: same_end_elements.
#   6. If the vertex element repeats at one end (H–C–C), one-point-per-element
#      cannot represent it, but the environment model can (its vertex is a
#      separate state): environment_only.
#   7. Everything else: used.
# Split: by molecule (CAS number), so no molecule is in both sets. A molecule is
# held out when a fixed integer hash of its CAS number falls in the lowest 30%.
# The hash never looks at the angle.

const HERE = @__DIR__

function read_quoted_csv(path)
    rows = Vector{Vector{String}}()
    for line in eachline(path)
        isempty(line) && continue
        fields, buf, inq, i = String[], IOBuffer(), false, 1
        chars = collect(line)
        while i <= length(chars)
            ch = chars[i]
            if inq
                if ch == '"' && i < length(chars) && chars[i+1] == '"'
                    write(buf, '"'); i += 1
                elseif ch == '"'
                    inq = false
                else
                    write(buf, ch)
                end
            elseif ch == '"'
                inq = true
            elseif ch == ','
                push!(fields, String(take!(buf)))
            else
                write(buf, ch)
            end
            i += 1
        end
        push!(fields, String(take!(buf)))
        push!(rows, fields)
    end
    header = rows[1]
    [Dict(zip(header, r)) for r in rows[2:end]]
end

element_symbols() = Set(split(strip(String(read(joinpath(HERE, "elements6_xyz.csv")))), '\n')[2:end] .|>
                        (l -> String(split(l, ',')[2])))

const DESCRIPTOR = r"^a([A-Z][a-z]?)([=#:\-]?)([A-Z][a-z]?)([=#:\-]?)([A-Z][a-z]?)$"
bond_name(s) = s == "=" ? "double" : s == "#" ? "triple" : s == ":" ? "aromatic" : "single"
clean(s) = replace(strip(s), ',' => ';', '\n' => ' ', '\r' => ' ')
held_out(cas) = (parse(UInt64, cas) * 0x9E3779B97F4A7C15) >> 40 < UInt64(floor(0.3 * 2^24))

function build(; input=joinpath(HERE, "data", "cccbdb_angles_raw.csv"),
                 output=joinpath(HERE, "data", "angles_cccbdb.csv"))
    raw = read_quoted_csv(input)
    symbols = element_symbols()
    counts = Dict{String,Int}()
    open(output, "w") do io
        println(io, "a,b,c,angle_deg,molecule,split,source,bond_ab,bond_bc,descriptor,casno,charge,formula,comment,status")
        for r in raw
            m = match(DESCRIPTOR, r["descriptor"])
            a = b = c = bab = bbc = ""
            status = if isnothing(m)
                "unparsed"
            else
                a, s1, b, s2, c = m.captures
                bab, bbc = bond_name(s1), bond_name(s2)
                if !(a in symbols && b in symbols && c in symbols)
                    "non_element_symbol"
                elseif occursin("assumed", lowercase(r["comment"]))
                    "assumed_value"
                elseif r["charge"] != "0"
                    "ion"
                elseif a == c
                    "same_end_elements"
                elseif a == b || b == c
                    "environment_only"
                else
                    "used"
                end
            end
            counts[status] = get(counts, status, 0) + 1
            split = held_out(r["casno"]) ? "test" : "train"
            println(io, join([a, b, c, r["angle_deg"], clean(r["name"]), split, r["source"], bab, bbc,
                              r["descriptor"], r["casno"], r["charge"], clean(r["formula"]),
                              clean(r["comment"]), status], ","))
        end
    end
    (; output, total=length(raw), counts)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    result = build()
    println("Wrote ", result.output, " (", result.total, " rows)")
    for (k, v) in sort(collect(result.counts); by=last, rev=true)
        println(rpad(k, 22), v)
    end
end
