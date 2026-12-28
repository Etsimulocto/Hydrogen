using GLMakie, Random, Printf

include("palette.jl")
include("references.jl")
include("lab.jl")
include("thermal.jl")

show_value(value) = isnothing(value) || value == "" ? "unavailable" : string(value)

const DESKTOP_MARGIN = 24
const NAV_HEIGHT = 60
const TABS = ("Spiral Field Map", "Hydrogen Lab", "God's Palette", "Research", "Thermal View")
const CONTROL = RGBf(.105, .15, .21)
const HOVER = RGBf(.16, .24, .32)
const HIGHLIGHT = RGBf(.09, .36, .43)
const BORDER = RGBf(.19, .27, .35)

function desktop_grid(fig, area; rowgap=8, colgap=16)
    width = lift(r -> r.widths[1], area)
    height = lift(r -> r.widths[2], area)
    # Outside() keeps tick labels and titles inside the panel instead of letting
    # them protrude past the window margin, where they were being clipped.
    GridLayout(; parent=fig, bbox=area, width, height, default_rowgap=rowgap, default_colgap=colgap,
               alignmode=Outside())
end

function desktop_theme()
    merge(Theme(
        textcolor=INK, fontsize=14,
        Label=(; justification=:left),
        Button=(; height=32, padding=(12, 12, 5, 5), buttoncolor=CONTROL, buttoncolor_hover=HOVER,
                 buttoncolor_active=HIGHLIGHT, labelcolor=INK, labelcolor_hover=:white,
                 strokewidth=1, strokecolor=BORDER),
        Menu=(; textpadding=(10, 10, 6, 6), textcolor=INK, textcolor_hover=:white,
               selection_cell_color_inactive=CONTROL, cell_color_inactive_even=PANEL,
               cell_color_inactive_odd=CONTROL, cell_color_hover=HOVER, cell_color_active=HIGHLIGHT,
               dropdown_arrow_color=DIM),
        Axis=(; backgroundcolor=PANEL, titlegap=10, titlesize=16, xgridcolor=BORDER, ygridcolor=BORDER),
        Axis3=(; backgroundcolor=PANEL, titlesize=16, titlegap=10, protrusions=42),
    ), theme_dark())
end

function build_map(grid, refs, selected, active)
    header = GridLayout(grid[1, 1]; halign=:left)
    Label(header[1, 1:4], "Element map", fontsize=21, color=INK, halign=:left)
    symbols = [r["symbol"] for r in refs.elements]
    element = Menu(header[2, 1], options=[(r["symbol"] * "  ·  " * r["name"], r["symbol"]) for r in refs.elements],
                   default=1, width=230)
    layouts = ["Assigned 3D map", "Historical Reynolds Curve"]
    layout = Menu(header[2, 2], options=layouts, default=first(layouts))
    open_lab = Button(header[2, 3], label="Open in Hydrogen Lab")
    colsize!(header, 1, Fixed(230))
    colsize!(header, 2, Fixed(230))
    colsize!(header, 3, Fixed(190))
    on(element.selection) do symbol
        selected[] == symbol || (selected[] = symbol)
    end
    on(selected) do symbol
        element.selection[] == symbol || (element.i_selected[] = findfirst(==(symbol), symbols))
    end
    on(open_lab.clicks) do _
        selected[] in ("H", "He") && (active[] = "Hydrogen Lab")
    end
    on(selected; update=true) do symbol
        open_lab.label[] = symbol in ("H", "He") ? "Open $(symbol) in Lab" : "Lab supports H / He"
    end
    xyz = [let r = refs.coordinates[e["element_id"]]
               Point3f(r["x_assigned"], r["y_assigned"], r["z_assigned"])
           end for e in refs.elements]
    inner = GridLayout(grid[2, 1])
    assigned = Axis3(inner[1, 1], title="ELEMENTS7.1 assigned coordinates", xlabel="X", ylabel="Y", zlabel="Z", aspect=:data)
    graph = scatter!(assigned, xyz, markersize=9, color=:deepskyblue)
    maplabels = Toggle(header[2, 4], active=true)
    Label(header[2, 5], "Symbols", color=INK, halign=:left)
    text!(assigned, xyz; text=symbols, fontsize=10, color=(:white, 0.8), offset=(4, 4),
          visible=maplabels.active)
    highlight = lift(s -> [xyz[findfirst(==(s), symbols)]], selected)
    scatter!(assigned, highlight; markersize=18, color=:gold)
    on(events(assigned).mousebutton; priority=2) do event
        if layout.selection[] == first(layouts) && event.button == Mouse.left && event.action == Mouse.press
            plot, i = pick(assigned.scene)
            plot === graph && i in eachindex(symbols) && (selected[] = symbols[i])
        end
        return Consume(false)
    end

    historical = Axis(inner[1, 1], title="Historical Reynolds Curve", xlabel="Historical atomic weight", ylabel="Signed class")
    rows = [split(l, ','; limit=5) for l in readlines(joinpath(@__DIR__, "reynolds.csv"))[2:end] if !isempty(l)]
    points = [Point2f(parse(Float64, r[2]), parse(Float64, r[3])) for r in rows]
    for i in 2:length(rows)
        lines!(historical, points[i-1:i]; color=:cyan, linestyle=rows[i][4] == "1" ? :dash : :solid)
    end
    trace = scatter!(historical, points; color=:deepskyblue, markersize=9)
    text!(historical, points; text=[String(r[1]) for r in rows], fontsize=10, color=(:white, 0.8),
          offset=(4, 4), visible=maplabels.active)
    trace_selection = lift(selected) do s
        i = findfirst(r -> r[1] == s, rows)
        isnothing(i) ? Point2f[] : [points[i]]
    end
    scatter!(historical, trace_selection; color=:gold, markersize=15)
    on(events(historical).mousebutton; priority=2) do event
        if layout.selection[] == last(layouts) && event.button == Mouse.left && event.action == Mouse.press
            plot, i = pick(historical.scene)
            if plot === trace && i in eachindex(rows) && rows[i][1] in symbols
                selected[] = rows[i][1]
            end
        end
        return Consume(false)
    end
    on(layout.selection; update=true) do name
        assigned.blockscene.visible[] = assigned.scene.visible[] = name == first(layouts)
        historical.blockscene.visible[] = historical.scene.visible[] = name == last(layouts)
    end

    note = lift(selected, layout.selection) do symbol, mode
        i = findfirst(==(symbol), symbols)
        record = refs.elements[i]
        id = record["element_id"]
        c, chem, sfm = refs.coordinates[id], refs.chemistry[id], refs.classifications[id]
        xyz_text = join((show_value(c[k]) for k in ("x_assigned", "y_assigned", "z_assigned")), ", ")
        match = findfirst(r -> r[1] == symbol, rows)
        historical_note = isnothing(match) ? "Absent from the historical trace." : "Historical mass $(rows[match][2])  |  Signed class $(rows[match][3])"
        display_note = mode == first(layouts) ? "Assigned XYZ ($(xyz_text))  |  Legacy phasing $(show_value(sfm["phasing_class"]))" : historical_note
        "$(record["name"]) ($(symbol))  |  $(id)  |  Z = $(record["z"])\n" *
        display_note * "\nVan der Waals radius: $(show_value(c["physical_scale_vdw_radius_pm"])) pm  |  First ionization: $(show_value(chem["ionization_energy_1_eV"])) eV"
    end
    Label(grid[3, 1], note, fontsize=15, halign=:left, tellwidth=false)
    Label(grid[4, 1], "Map coordinates describe the display. Overlapping placements can be selected by element from the menu.",
          color=DIM, halign=:left, tellwidth=false)
    rowsize!(grid, 2, Auto(false))
    colsize!(grid, 1, Relative(1))
    (; element, open_lab, layout, assigned, historical)
end

function build_research(grid, refs, selected)
    Label(grid[1, 1:2], "Boundary atlas and open questions", fontsize=21, color=INK, halign=:left)
    # Each column is its own stack, so the detail text starts under its menu
    # instead of floating in a shared row.
    left = GridLayout(grid[2, 1]; default_rowgap=8, valign=:top, halign=:left)
    right = GridLayout(grid[2, 2]; default_rowgap=8, valign=:top, halign=:left)
    # Makie's word_wrap re-centres short text in wide cells, so wrap by hand.
    function wrap(s; width=82)
        join(map(split(s, '\n')) do line
            out, len = String[], 0
            for word in split(line, ' ')
                if len > 0 && len + 1 + length(word) > width
                    push!(out, "\n"); len = 0
                elseif len > 0
                    push!(out, " "); len += 1
                end
                push!(out, word); len += length(word)
            end
            join(out)
        end, '\n')
    end
    detail(cell, text) = Label(cell, lift(wrap, text); tellwidth=false, halign=:left, valign=:top,
                               justification=:left, lineheight=1.15)
    Label(left[1, 1], "Physical boundaries", fontsize=16, halign=:left)
    Label(left[2, 1], "$(length(refs.boundaries)) entries in $(SNAPSHOT) boundary_atlas", color=DIM, halign=:left)
    boundary = Menu(left[3, 1], options=[(r["name"], i) for (i, r) in enumerate(refs.boundaries)], width=520, halign=:left)
    boundary_text = lift(boundary.selection) do i
        r = refs.boundaries[i]
        "$(r["name"])\n$(show_value(r["value"])) $(r["unit"])\n\nEvidence: $(r["evidence_class"])\nFormula: $(show_value(r["formula"]))\nSource: $(show_value(r["source_id"]))"
    end
    detail(left[4, 1], boundary_text)

    Label(right[1, 1], "Tracked unknowns", fontsize=16, halign=:left)
    counts = Label(right[2, 1], "", color=DIM, halign=:left)
    filters = GridLayout(right[3, 1]; default_colgap=8, halign=:left)
    scope = Menu(filters[1, 1], options=["All entries", "Selected element", "Eighth Field"], width=200)
    unknown = Menu(filters[1, 2], options=[("No matching entries", 0)], width=420)
    unknown_text = lift(unknown.selection) do i
        (isnothing(i) || i == 0) && return "No matching entries in the tracked unknowns."
        r = refs.unknowns[i]
        "$(r["sheet"]) · $(r["record_id"])\n$(r["field"])  |  $(r["status"])\n\n$(r["reason"])\n\nNeeded source: $(show_value(r["needed_source"]))"
    end
    detail(right[4, 1], unknown_text)
    function filter_unknowns()
        mode = scope.selection[]
        i = findfirst(r -> r["symbol"] == selected[], refs.elements)
        id = refs.elements[i]["element_id"]
        current = [("$(r["record_id"]) · $(r["field"])", i) for (i, r) in enumerate(refs.unknowns)
                    if mode == "All entries" || r["record_id"] == (mode == "Eighth Field" ? "EIGHTH_FIELD" : id)]
        element_count = count(r -> r["record_id"] == id, refs.unknowns)
        counts.text[] = "$(length(refs.unknowns)) entries in $(SNAPSHOT) unknowns  |  $(element_count) for $(selected[])  |  showing $(length(current))"
        unknown.options[] = isempty(current) ? [("No matching entries", 0)] : current
        unknown.i_selected[] = 1
    end
    on(_ -> filter_unknowns(), scope.selection; update=true)
    on(_ -> filter_unknowns(), selected)
    Label(grid[3, 1:2], "Eighth Field remains an open hypothesis. Solvers use independent model inputs.",
          halign=:left, valign=:bottom, tellwidth=false, color=DIM)
    colsize!(grid, 1, Relative(0.5))
    colsize!(grid, 2, Relative(0.5))
    rowsize!(grid, 2, Auto(false))
    (; boundary, scope, unknown)
end

function build_app(refs=load_references(); size=(1600, 900))
    set_theme!(desktop_theme())
    fig = Figure(; size, backgroundcolor=BG, fontsize=14)
    active = Observable(first(TABS))
    selected = Observable("H")
    window = GLMakie.Makie.viewport(fig.scene)
    nav_area = lift(window) do rect
        width, height = rect.widths
        Rect2f(DESKTOP_MARGIN, height - NAV_HEIGHT, max(1, width - 2DESKTOP_MARGIN), NAV_HEIGHT)
    end
    header = desktop_grid(fig, nav_area; colgap=8)
    navigation = map(enumerate(TABS)) do (i, tab)
        color = lift(a -> a == tab ? HIGHLIGHT : PANEL, active)
        button = Button(header[1, i], label=tab, height=36, buttoncolor=color, tellwidth=false)
        on(_ -> (active[] = tab), button.clicks)
        button
    end
    context = lift(s -> "$(SNAPSHOT)   |   Selected $(s)", selected)
    Label(header[1, length(TABS) + 1], context, color=DIM, halign=:right, tellwidth=false)
    for i in eachindex(TABS)
        colsize!(header, i, Fixed(146))
    end
    panels = map(TABS) do tab
        # Layout follows the actual desktop viewport and reserves the navigation strip.
        area = lift(window, active) do rect, current
            width, height = rect.widths
            x = tab == current ? DESKTOP_MARGIN : -width - 2048
            Rect2f(x, DESKTOP_MARGIN, max(1, width - 2DESKTOP_MARGIN),
                   max(1, height - NAV_HEIGHT - DESKTOP_MARGIN - 10))
        end
        desktop_grid(fig, area)
    end
    fieldmap = build_map(panels[1], refs, selected, active)
    lab = build_lab(panels[2], refs, selected)
    palette = build_palette(panels[3], selected)
    research = build_research(panels[4], refs, selected)
    thermal = build_thermal(panels[5], refs, selected)
    (; fig, selected, active, fieldmap, lab, palette, research, thermal, panels, navigation)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    app = build_app()
    screen = display(app.fig)
    wait(screen)
end
