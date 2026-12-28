include(joinpath(@__DIR__, "hydrogen.jl"))

# Second-order finite differences have error ∝ h². Solving on a grid and on the
# grid with half the spacing (N → 2N+1 interior points, same Rmax) and combining
# (4E_fine − E_coarse)/3 cancels the h² term (Richardson extrapolation).
# This is a rule applied to the solver output; no reference value enters it.
function richardson_energies(l, n, domain)
    coarse = solve_radial(l; N=n, Rmax=domain, states=2)
    fine = solve_radial(l; N=2n + 1, Rmax=domain, states=2)
    (; energies=(4 .* fine.energies .- coarse.energies) ./ 3, raw=fine.energies, fine)
end

function hydrogen_run(n; domain=100.0, mass_multiplier=1.0)
    mass = ME * mass_multiplier
    reduced_mass = mass * MP / (mass + MP)
    length_pm = HBAR^2 / (reduced_mass * K) * 1e12
    energy = K / (length_pm * 1e-12)
    s = richardson_energies(0, n, domain)
    p = richardson_energies(1, n, domain)
    # Independent check of the extrapolation: repeat it from a grid half as fine.
    s_half = richardson_energies(0, n ÷ 2, domain)
    wavelength(delta) = 2pi * HBAR * C * 1e9 / (delta * energy)
    # Closed-form nonrelativistic Coulomb levels, E_n = −1/(2n²) in these units,
    # from the same constants. Separates numerical error (Julia vs exact model)
    # from model error (exact model vs NIST).
    (; ionization=-s.energies[1] * energy / Q,
       lyman=wavelength(p.energies[1] - s.energies[1]),
       balmer=wavelength(p.energies[2] - s.energies[2]),
       raw_ionization=-s.raw[1] * energy / Q,
       grid_difference=abs(s.energies[1] - s_half.energies[1]) * energy / Q,
       analytic_ionization=0.5 * energy / Q,
       analytic_lyman=wavelength(0.5 - 0.125),
       analytic_balmer=wavelength(0.125 - 1 / 18),
       mass_multiplier, length_pm, s=s.fine, p=p.fine)
end

function orbital_cloud(result, orbital)
    sol, i = orbital == "2p" ? (result.p, 1) : (result.s, orbital == "1s" ? 1 : 2)
    cdf = cumsum(abs2.(sol.u[:, i]))
    rng = MersenneTwister(7)
    [begin
         r = result.length_pm * sol.r[searchsortedfirst(cdf, rand(rng) * last(cdf))]
         u = 2rand(rng) - 1
         orbital == "2p" && (u = cbrt(u))
         angle = 2pi * rand(rng)
         xy = r * sqrt(1 - u^2)
         Point3f(xy * cos(angle), xy * sin(angle), r * u)
     end for _ in 1:5000]
end

function build_lab(grid, refs, selected)
    control = GridLayout(grid[1, 1:2]; default_rowgap=6)
    Label(control[1, 1:6], "Hydrogen model", fontsize=21, color=INK, halign=:left)
    Label(control[2, 1], "Radial samples")
    nmenu = Menu(control[2, 2], options=[(string(n), n) for n in (3000, 6000, 12000, 24000)], default=2, width=112)
    Label(control[2, 3], "Electron mass multiplier")
    mass = Menu(control[2, 4], options=[(string(m), m) for m in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0)], default=3, width=112)
    run = Button(control[2, 5], label="Run Julia")
    status = Label(control[2, 6], "Ready to solve", halign=:left, tellwidth=false, color=DIM)

    radial = Axis(grid[2, 1], title="Radial probability", xlabel="Radius (pm)", ylabel="Density (pm⁻¹)")
    cloudgrid = GridLayout(grid[2, 2]; tellwidth=false)
    orbital = Menu(cloudgrid[1, 1], options=["1s", "2s", "2p"], default="1s", width=130, halign=:left)
    cloud = Axis3(cloudgrid[2, 1], title="Orbital probability samples", aspect=:equal,
                  xlabel="x (pm)", ylabel="y (pm)", zlabel="z (pm)")
    colsize!(cloudgrid, 1, Auto(false))
    result = Observable{Any}(nothing)
    points = Observable(Point3f[])
    scatter!(cloud, points; color=(:cyan, 0.24), markersize=3)
    for (label, color) in zip(("1s", "2s", "2p"), (:deepskyblue, :gold, :mediumpurple))
        curve = lift(result) do value
            isnothing(value) && return Point2f[]
            sol, i = label == "2p" ? (value.p, 1) : (value.s, label == "1s" ? 1 : 2)
            ii = findall(r -> r <= 24, sol.r)
            Point2f.(sol.r[ii] .* value.length_pm, abs2.(sol.u[ii, i]) ./ value.length_pm)
        end
        lines!(radial, curve; color, label, linewidth=2)
    end
    axislegend(radial; position=:rt)
    function update_cloud()
        isnothing(result[]) && return
        points[] = orbital_cloud(result[], orbital.selection[])
        autolimits!(cloud)
    end
    on(_ -> update_cloud(), orbital.selection)
    format_span(ref) = @sprintf("%.6f to %.6f nm (%d components)", ref.span..., ref.components)
    bench = lift(result) do value
        reference = "NIST ionization: $(refs.ionization["ionization_energy_eV_text"]) eV ($(refs.ionization["value_status"]))\n" *
                    "Lyman α vacuum: $(format_span(refs.lyman))   |   Balmer α vacuum: $(format_span(refs.balmer))"
        isnothing(value) && return reference
        value.mass_multiplier != 1 && return reference * "\nReference comparison paused for modified electron mass."
        reference * @sprintf("\nJulia (Richardson): %.9f eV   |   Ly α %.6f nm   |   H α %.6f nm (3p → 2s)   |   Extrapolation check %.1e eV   |   Before extrapolation %.6f eV",
                             value.ionization, value.lyman, value.balmer, value.grid_difference, value.raw_ionization) *
            @sprintf("\nExact Coulomb model (same constants): %.9f eV   |   Ly α %.6f nm   |   H α %.6f nm   |   Model − NIST %+.2e eV (fine structure, QED, nuclear size not modelled)",
                     value.analytic_ionization, value.analytic_lyman, value.analytic_balmer,
                     value.analytic_ionization - refs.ionization["ionization_energy_eV"])
    end
    Label(grid[3, 1:2], bench, halign=:left, tellwidth=false, fontsize=14)
    on(run.clicks) do _
        try
            result[] = hydrogen_run(nmenu.selection[]; mass_multiplier=mass.selection[])
            update_cloud()
            autolimits!(radial)
            status.text[] = result[].mass_multiplier == 1 ? "Run complete" :
                @sprintf("Modified model ionization: %.8f eV", result[].ionization)
        catch error
            status.text[] = sprint(showerror, error)
        end
    end

    spec = GridLayout(grid[4, 1:2]; default_rowgap=6)
    Label(spec[1, 1], "Reference spectra")
    species = Menu(spec[1, 2], options=["H I", "He I"], default="H I", width=100)
    row_menu = Menu(spec[1, 3], options=[""], width=420)
    spectral_line = Label(spec[2, 1:3], "", halign=:left, tellwidth=false)
    function update_line()
        idx = row_menu.i_selected[]
        idx < 1 && return
        line = refs.spectra[species.selection[]][idx]
        text(key) = show_value(line[key])
        spectral_line.text[] = "$(SNAPSHOT)/$(line["line_id"])  |  $(line["wavelength_medium"])\n" *
            "Observed: $(text("obs_wavelength_nm_text")) nm   |   Ritz: $(text("ritz_wavelength_nm_text")) nm\n" *
            "Frequency: $(text("frequency_Hz")) Hz   |   $(line["frequency_status"])"
    end
    function update_spectrum(name)
        row_menu.options[] = ["$(l["line_id"])   $(l["conf_k"]) → $(l["conf_i"])   $(l["wavelength_nm"]) nm"
                              for l in refs.spectra[name]]
        row_menu.i_selected[] = 1
        update_line()
    end
    on(_ -> update_line(), row_menu.selection)
    on(update_spectrum, species.selection)
    on(selected) do symbol
        symbol in ("H", "He") || return
        species.i_selected[] = symbol == "H" ? 1 : 2
    end
    update_spectrum("H I")
    Label(grid[5, 1:2], "The solver models hydrogen. Helium spectra are reference data. Fine structure and QED are outside the Coulomb model.",
          color=DIM, tellwidth=false, halign=:left)
    colsize!(grid, 1, Auto(false))
    colsize!(grid, 2, Auto(false))
    rowsize!(grid, 2, Auto(false))
    return (; result, run, species, radial, cloud)
end
