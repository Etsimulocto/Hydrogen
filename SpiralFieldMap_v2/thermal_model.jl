const THERMAL_EARTH_K = 288.15
const THERMAL_PRESSURE_PA = 101325.0
const THERMAL_HOT_K = 1.0e11
const THERMAL_PHASE_MAX_K = 6000.0
const THERMAL_SPACING_MAX_K = 2000.0
const THERMAL_BOLTZMANN = 1.380649e-23
const THERMAL_AVOGADRO = 6.02214076e23
const THERMAL_SPECIAL_CASES = ("C", "As")
# Ambient melting points used in the published density models (see tools/metal_density.py).
const THERMAL_METAL_MELT_K = Dict("Al" => 933.473, "Pb" => 600.612)

function thermal_temperature(position)
    x = clamp(position, 0, 1)
    x <= .5 && return 2x * THERMAL_EARTH_K
    THERMAL_EARTH_K * (THERMAL_HOT_K / THERMAL_EARTH_K)^(2x - 1)
end

function thermal_position(kelvin)
    kelvin <= THERMAL_EARTH_K && return kelvin / (2THERMAL_EARTH_K)
    .5 + .5 * log(kelvin / THERMAL_EARTH_K) / log(THERMAL_HOT_K / THERMAL_EARTH_K)
end

function thermal_thresholds(row)
    melt, boil = row["melting_point_K"], row["boiling_point_K"]
    melt = get(THERMAL_METAL_MELT_K, row["symbol"], melt)
    row["symbol"] == "He" && return (nothing, boil)
    # The source does not supply phase diagrams for these special cases.
    if row["symbol"] in THERMAL_SPECIAL_CASES || isnothing(melt) || isnothing(boil) ||
       !(0 < melt < boil) || row["standard_state_status"] == "predicted"
        return (nothing, nothing)
    end
    (melt, boil)
end

function thermal_phase(row, kelvin)
    kelvin > THERMAL_PHASE_MAX_K && return :unknown
    melt, boil = thermal_thresholds(row)
    isnothing(boil) && return :unknown
    (isapprox(kelvin, boil; atol=1e-8, rtol=0) ||
        (!isnothing(melt) && isapprox(kelvin, melt; atol=1e-8, rtol=0))) && return :transition
    kelvin > boil && return :gas
    !isnothing(melt) && kelvin < melt && return :solid
    :liquid
end

thermal_gas_spacing(kelvin) = cbrt(THERMAL_BOLTZMANN * kelvin / THERMAL_PRESSURE_PA)

# ---- density-by-phase table (data/density_by_phase.csv) ----
# Rules:
#  * Only rows marked used=yes are read. Every row carries its own source.
#  * Density is interpolated linearly in T between neighbouring rows of the same
#    phase. Never across a phase change, and never outside the rows.
#  * A phase with a single sourced row is held constant over the ELEMENTS7.1
#    interval for that phase (only solid H₂ today; flagged in its note).
#  * Outside the data, the answer is "no estimate" (nothing), never a guess.
# Spacing = cube root of volume per particle. Particles are molecules for the
# diatomic gases (H₂ N₂ O₂ F₂) and atoms otherwise; the map uses the ratio to the
# 59 °F value, where the particle mass cancels.
const THERMAL_DIATOMIC = ("H", "N", "O", "F")

function load_density_table(path)
    lines = readlines(path)
    header = thermal_split_csv(lines[1])
    col = Dict(h => i for (i, h) in enumerate(header))
    table = Dict{String,Vector{NamedTuple}}()
    for line in lines[2:end]
        f = thermal_split_csv(line)
        f[col["used"]] == "yes" || continue
        push!(get!(table, f[col["symbol"]], NamedTuple[]),
              (; T=parse(Float64, f[col["temperature_K"]]), phase=Symbol(f[col["phase"]]),
                 density=parse(Float64, f[col["density_kg_m3"]]), source=f[col["source"]],
                 method=f[col["method"]], review=f[col["review_status"]]))
    end
    foreach(v -> sort!(v; by=r -> r.T), values(table))
    table
end

function thermal_split_csv(line)
    out, buf, inq = String[], IOBuffer(), false
    for ch in line
        if ch == '"'
            inq = !inq
        elseif ch == ',' && !inq
            push!(out, String(take!(buf)))
        else
            write(buf, ch)
        end
    end
    push!(out, String(take!(buf)))
    out
end

function thermal_density(rows, row, kelvin)
    isnothing(rows) && return nothing
    reported = thermal_phase(row, kelvin)
    options = NamedTuple[]
    for phase in unique(r.phase for r in rows)
        pts = [r for r in rows if r.phase == phase]
        if length(pts) == 1
            # Single sourced point: constant across the ELEMENTS7.1 interval of that phase.
            reported == phase && push!(options, (; phase, density=pts[1].density, rows=pts))
            continue
        end
        lo = findlast(r -> r.T <= kelvin, pts); hi = findfirst(r -> r.T >= kelvin, pts)
        (isnothing(lo) || isnothing(hi)) && continue
        a, b = pts[lo], pts[hi]
        w = b.T == a.T ? 0.0 : (kelvin - a.T) / (b.T - a.T)
        push!(options, (; phase, density=a.density + w * (b.density - a.density), rows=[a, b]))
    end
    isempty(options) && return nothing
    # At a boundary with two eligible densities, spacing depends on phase fractions.
    reported == :transition && length(options) > 1 && return nothing
    # Otherwise prefer the phase from the reference thresholds when available.
    i = findfirst(o -> o.phase == reported, options)
    options[something(i, 1)]
end

function thermal_spacing(row, kelvin, table, molar_mass)
    d = thermal_density(get(table, row["symbol"], nothing), row, kelvin)
    isnothing(d) && return nothing
    (; spacing=cbrt(molar_mass / (THERMAL_AVOGADRO * d.density)), d.phase, d.rows)
end

thermal_molar_mass(element) =
    (element["symbol"] in THERMAL_DIATOMIC ? 2 : 1) * element["atomic_weight_pubchem"] / 1000
