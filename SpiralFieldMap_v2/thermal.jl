include("thermal_model.jl")

const THERMAL_COLORS = Dict(:solid => "#8fc4ff", :liquid => "#47dcc1", :gas => "#ffb468",
                            :transition => "#f5e381", :unknown => "#657689")
const THERMAL_COMPARE_METALS = ("Cu", "Al", "Pb")

function build_thermal(grid, refs, selected)
    table = load_density_table(joinpath(@__DIR__, "data", "density_by_phase.csv"))
    elements = refs.elements
    symbols = [r["symbol"] for r in elements]
    phases = [refs.phases[r["element_id"]] for r in elements]
    masses = [thermal_molar_mass(r) for r in elements]
    # Earth reference spacing per element, from the same table (nothing if no data at 288.15 K).
    earth = [let s = thermal_spacing(row, THERMAL_EARTH_K, table, m)
                 isnothing(s) ? nothing : s.spacing
             end for (row, m) in zip(phases, masses)]
    tabulated = [symbols[i] for i in eachindex(symbols) if haskey(table, symbols[i])]
    positions = [let p = refs.coordinates[r["element_id"]]
                     Point3f(p["x_assigned"], p["y_assigned"], p["z_assigned"])
                 end for r in elements]
    temperature = Observable(THERMAL_EARTH_K)
    state = lift(temperature) do kelvin
        [let phase = thermal_phase(row, kelvin), s = thermal_spacing(row, kelvin, table, masses[i])
             spacing = (isnothing(s) || isnothing(earth[i])) ? nothing : s.spacing
             (; phase, spacing, scale=isnothing(spacing) ? nothing : spacing / earth[i],
                basis=isnothing(spacing) ? nothing : s.rows)
         end for (i, row) in enumerate(phases)]
    end
    points = lift(state) do values
        [isnothing(v.scale) ? p : Point3f(p .* v.scale) for (p, v) in zip(positions, values)]
    end

    Label(grid[1, 1:2], "Thermal View", fontsize=21, color=INK, halign=:left)
    controls = GridLayout(grid[2, 1:2]; default_rowgap=5, default_colgap=8)
    readout = lift(temperature) do t
        t < 1e5 ? @sprintf("%.2f K  /  %.2f °F", t, t * 1.8 - 459.67) : @sprintf("%.3g K", t)
    end
    Label(controls[1, 1:3], readout, fontsize=19, halign=:left, color=INK)
    Label(controls[1, 4:6], "Pure elements at 1 atm (101.325 kPa)", color=DIM, halign=:right)
    slider = Slider(controls[2, 1:6]; range=0:.0001:1, startvalue=.5)
    on(x -> (temperature[] = thermal_temperature(x)), slider.value)
    function set_temperature!(kelvin)
        set_close_to!(slider, thermal_position(kelvin))
        temperature[] = Float64(kelvin)
    end
    for (i, (label, kelvin)) in enumerate((("0 K", 0), ("10 K", 10), ("Earth · 59 °F", THERMAL_EARTH_K),
                                            ("1,500 °F", (1500 + 459.67) / 1.8),
                                            ("Stellar fusion · 3 GK", 3e9), ("Core collapse · 100 GK", THERMAL_HOT_K)))
        button = Button(controls[3, i]; label)
        on(_ -> set_temperature!(kelvin), button.clicks)
    end

    ax = Axis3(grid[3, 1]; title="Assigned map with thermal displacement", xlabel="X", ylabel="Y",
               zlabel="Z", aspect=:data, viewmode=:fitzoom, protrusions=54)
    # A marker with no spacing estimate is drawn at its Earth position but faded,
    # so "not modelled" is not mistaken for "did not move". This also covers
    # temperatures beyond an element's sourced density range. At the 59 °F
    # reference every marker is at its own position by definition, so none fade.
    faded(c, a) = (cc = Makie.to_color(c); RGBAf(cc.r, cc.g, cc.b, a))
    colors = lift(state) do values
        at_earth = temperature[] == THERMAL_EARTH_K
        [faded(THERMAL_COLORS[v.phase], isnothing(v.scale) && !at_earth ? 0.35 : 1.0) for v in values]
    end
    scatter!(ax, positions; color=(:white, .19), markersize=5)
    origin_halo = lift(state) do values
        scale = values[1].scale
        isnothing(scale) ? 0.0 : 44scale
    end
    scatter!(ax, [first(positions)]; color=(:white, .09), markersize=origin_halo)
    graph = scatter!(ax, points; color=colors, markersize=10)
    indicator = lift(points, selected) do coords, symbol
        [coords[findfirst(==(symbol), symbols)]]
    end
    scatter!(ax, indicator; color=:transparent, strokecolor=:white, strokewidth=1.4, markersize=16)
    # Keep the Earth reference and displaced markers inside the same frame.
    earth_bounds = ntuple(i -> extrema(p[i] for p in positions), 3)
    on(points; update=true) do coords
        ax.limits[] = ntuple(3) do i
            lo, hi = extrema(p[i] for p in coords)
            lo = min(lo, earth_bounds[i][1])
            hi = max(hi, earth_bounds[i][2])
            pad = max(0.10 * (hi - lo), 0.25)
            (lo - pad, hi + pad)
        end
    end
    on(events(ax).mousebutton; priority=2) do event
        if event.button == Mouse.left && event.action == Mouse.press && is_mouseinside(ax.scene)
            plot, index = pick(ax.scene)
            plot === graph && index in eachindex(symbols) && (selected[] = symbols[index])
        end
        Consume(false)
    end

    panel = GridLayout(grid[3:4, 2]; default_rowgap=5, valign=:top)
    Label(panel[1, 1], "Element inspector", fontsize=17, halign=:left)
    menu = Menu(panel[2, 1]; options=[(r["symbol"] * " · " * r["name"], r["symbol"]) for r in elements],
                default=findfirst(==(selected[]), symbols), width=300)
    on(menu.selection) do symbol
        selected[] == symbol || (selected[] = symbol)
    end
    on(selected) do symbol
        menu.selection[] == symbol || (menu.i_selected[] = findfirst(==(symbol), symbols))
    end
    details = lift(state, selected) do values, symbol
        index = findfirst(==(symbol), symbols)
        row, v = phases[index], values[index]
        melt, boil = thermal_thresholds(row)
        text = "$(titlecase(string(v.phase))) · Melt $(show_value(melt)) K · Boil $(show_value(boil)) K\n"
        if isnothing(v.spacing)
            text *= v.phase == :transition ?
                "No single spacing estimate at the phase boundary." :
                "Spacing estimate unavailable. Shown faded at its Earth position."
            haskey(table, symbol) || (text *= "\nSee density_gaps.csv for source needs.")
        else
            text *= @sprintf("%.3f nm · %.1f%% of 59 °F spacing", v.spacing * 1e9, v.scale * 100)
            text *= "\nBasis: " * join(unique(r.source for r in v.basis), " / ")
            text *= "\nRows: " * join([@sprintf("%.6g K · %.4g kg/m³", r.T, r.density) for r in unique(v.basis)], " / ")
            any(r -> r.review != "verified", v.basis) && (text *= "\nReview flag: " * join(unique(r.review for r in v.basis), ", "))
        end
        if haskey(table, symbol) && (symbol == "Cu" || isnothing(v.spacing))
            rows = table[symbol]
            ranges = [let (lo, hi) = extrema(r.T for r in rows if r.phase == phase)
                          lo == hi ? "$phase $lo K" : "$phase $(lo)–$hi K"
                      end for phase in unique(r.phase for r in rows)]
            text *= "\n" * join(ranges, " · ")
        end
        if symbol == "H"
            text *= "\nH is pinned at the origin. Its halo scales."
        elseif symbol == "He"
            text *= "\nHe moves along its original radial direction."
        end
        text
    end
    Label(panel[3, 1], details, fontsize=12, halign=:left, tellwidth=false, word_wrap=true)
    Label(panel[4, 1], "Metal comparison · relative to 59 °F", fontsize=16, halign=:left)
    comparison = GridLayout(panel[5, 1]; default_rowgap=3, default_colgap=8)
    metal_labels = map(enumerate(THERMAL_COMPARE_METALS)) do (column, symbol)
        index = findfirst(==(symbol), symbols)
        Label(comparison[1, column], "$symbol · $(elements[index]["name"])", fontsize=13, halign=:left)
        value = lift(state) do values
            v = values[index]
            percent = isnothing(v.scale) ? "—" : @sprintf("%.1f%%", v.scale * 100)
            "$(titlecase(string(v.phase)))\n$percent"
        end
        color = lift(values -> THERMAL_COLORS[values[index].phase], state)
        Label(comparison[2, column], value; color, fontsize=13, halign=:left, justification=:left)
        value
    end
    Label(panel[6, 1], "Spacing · $(length(tabulated)) elements with data", fontsize=16, halign=:left)
    tab_index = [findfirst(==(s), symbols) for s in tabulated]
    ratio = lift(state) do values
        Point2f[(isnothing(values[j].scale) ? NaN : values[j].scale, k) for (k, j) in enumerate(tab_index)]
    end
    chart = Axis(panel[7, 1]; yticks=(1:length(tabulated), tabulated), xlabel="× Earth spacing",
                 yticklabelsize=10, ygridvisible=false, xscale=log10, xticks=[0.1, 0.3, 1, 3])
    vlines!(chart, [1.0]; color=DIM, linestyle=:dash)
    ratio_colors = lift(values -> [THERMAL_COLORS[values[j].phase] for j in tab_index], state)
    scatter!(chart, ratio; color=ratio_colors, markersize=10)
    limits!(chart, 0.05, 3, .3, length(tabulated) + .7)
    rowsize!(panel, 7, Fixed(120))

    events_at = sort!([(temperature=k, label=row["symbol"] * " " * transition) for row in phases
                       for (k, transition) in zip(thermal_thresholds(row), ("melts", "boils"))
                       if !isnothing(k)]; by=e -> e.temperature)
    temperatures = getproperty.(events_at, :temperature)
    timeline = GridLayout(grid[4, 1]; default_colgap=10)
    previous = Button(timeline[1, 1], label="Previous transition")
    next = Button(timeline[1, 3], label="Next transition")
    transition_text = lift(temperature) do t
        t > THERMAL_PHASE_MAX_K && return "Stellar range · phase and spacing models unavailable"
        first_at, last_at = searchsortedfirst(temperatures, t), searchsortedlast(temperatures, t)
        describe(i) = i in eachindex(events_at) ?
            @sprintf("%s at %.2f K", events_at[i].label, events_at[i].temperature) : "—"
        at = first_at <= last_at ? "At: $(describe(first_at))   |   " : ""
        at * "Previous: $(describe(first_at - 1))   |   Next: $(describe(last_at + 1))"
    end
    Label(timeline[1, 2], transition_text, tellwidth=false)
    on(previous.clicks) do _
        i = searchsortedfirst(temperatures, temperature[]) - 1
        i >= 1 && set_temperature!(temperatures[i])
    end
    on(next.clicks) do _
        i = searchsortedlast(temperatures, temperature[]) + 1
        i <= length(temperatures) && set_temperature!(temperatures[i])
    end
    legend = GridLayout(grid[5, 1:2]; default_colgap=8)
    for (i, phase) in enumerate((:solid, :liquid, :gas, :transition, :unknown))
        Label(legend[1, i], "● " * titlecase(string(phase)); color=THERMAL_COLORS[phase])
    end
    Label(legend[1, 6], "Faded: no spacing data, shown at Earth position. Ghost dots mark Earth positions.",
          color=DIM, halign=:left)
    colsize!(grid, 2, Fixed(355))
    rowsize!(grid, 3, Auto(false))
    (; temperature, slider, state, points, positions, set_temperature!, ax, menu, details,
       metal_labels, previous, next)
end
