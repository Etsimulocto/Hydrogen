using JSON

const SNAPSHOT = "ELEMENTS7.1"
reference_table(name) = JSON.parsefile(joinpath(@__DIR__, SNAPSHOT, name * ".json"))
by_element(rows) = Dict(row["element_id"] => row for row in rows)

function load_references()
    elements = sort!(reference_table("elements"); by=row -> row["z"])
    coordinates = by_element(reference_table("mapping_coordinates"))
    chemistry = by_element(reference_table("chemical_properties"))
    classifications = by_element(reference_table("sfm_classifications"))
    spectra = Dict("H I" => [], "He I" => [])
    for row in reference_table("spectral_lines")
        push!(spectra[row["spectrum"]], row)
    end
    ionization = only(filter(r -> r["element_id"] == "E001" && r["ion_charge"] == 0,
                             reference_table("ionization_energies")))
    constants = Dict(row["quantity"] => row["value"] for row in reference_table("constants"))
    hc = constants["speed of light in vacuum"] * constants["Planck constant in eV/Hz"] * 1e9
    function wavelength_reference(transitions)
        wavelengths = [hc / (parse(Float64, row["E_upper_eV"]) - parse(Float64, row["E_lower_eV"]))
                       for row in spectra["H I"] if (row["conf_i"], row["conf_k"]) in transitions]
        (; span=extrema(wavelengths), components=length(wavelengths))
    end
    lyman = wavelength_reference((("1s", "2p"),))
    balmer = wavelength_reference((("2s", "3p"), ("2p", "3s"), ("2p", "3d")))
    (; elements, coordinates, chemistry, classifications, spectra, ionization, lyman, balmer,
       phases=by_element(reference_table("phase_transitions")),
       boundaries=reference_table("boundary_atlas"), unknowns=reference_table("unknowns"))
end
