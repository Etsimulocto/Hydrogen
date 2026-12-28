include("app.jl")
using Test

@testset "Unified Julia app" begin
    refs = load_references()
    @test length(refs.elements) == 118
    @test length(refs.spectra["H I"]) == 568
    @test length(refs.spectra["He I"]) == 2300
    @test refs.lyman.components == 2
    @test refs.balmer.components == 7
    app = build_app(refs)
    @test app.active[] == "Spiral Field Map"
    app.fieldmap.layout.i_selected[] = 2
    @test app.fieldmap.historical.scene.visible[]
    app.fieldmap.layout.i_selected[] = 1
    app.fieldmap.open_lab.clicks[] += 1
    @test app.active[] == "Hydrogen Lab"
    app.lab.run.clicks[] += 1
    @test abs(app.lab.result[].ionization - refs.ionization["ionization_energy_eV"]) < 0.005
    @test 121 < app.lab.result[].lyman < 122
    @test 655 < app.lab.result[].balmer < 657
    # v0.3: numerics agree with the exact Coulomb model far below the model's
    # own gap to NIST, so what remains is physics the model leaves out.
    lab = app.lab.result[]
    @test abs(lab.ionization - lab.analytic_ionization) < 1e-6
    @test abs(lab.lyman - lab.analytic_lyman) < 1e-6
    @test abs(lab.balmer - lab.analytic_balmer) < 1e-5
    @test lab.grid_difference < 1e-5
    app.fieldmap.element.i_selected[] = 2
    @test app.selected[] == "He"
    @test app.lab.species.selection[] == "He I"
    @test app.palette.element.selection[] == "He"
    @test isfinite(app.palette.result[].cost)
    app.research.scope.i_selected[] = 3
    @test refs.unknowns[app.research.unknown.selection[]]["record_id"] == "EIGHTH_FIELD"
    @testset "Thermal View" begin
        thermal = app.thermal
        @test length(refs.phases) == 118
        @test thermal_temperature(0) == 0
        @test thermal_temperature(.5) == THERMAL_EARTH_K
        @test thermal_temperature(1) ≈ THERMAL_HOT_K
        @test thermal.points[] == thermal.positions
        thermal.set_temperature!(0)
        cold = thermal.state[]
        @test cold[1].phase == :solid
        @test cold[2].phase == :liquid
        @test cold[1].scale ≈ .10 atol=.006
        @test cold[2].scale ≈ .11 atol=.006
        @test thermal.points[][1] == thermal.positions[1]
        @test 0 < thermal.points[][2][1] < thermal.positions[2][1]
        thermal.next.clicks[] += 1
        @test thermal.temperature[] == 4.22
        @test thermal.state[][2].phase == :transition
        thermal.set_temperature!(10)
        @test thermal.state[][1].phase == :solid
        @test thermal.state[][2].phase == :gas
        @test thermal.state[][2].scale > cold[2].scale
        thermal.set_temperature!(THERMAL_EARTH_K)
        @test thermal.state[][1].phase == thermal.state[][2].phase == :gas
        @test thermal.points[] == thermal.positions
        @test thermal.state[][6].phase == :unknown
        app.selected[] = "H"
        @test thermal.menu.selection[] == "H"
        thermal.set_temperature!(THERMAL_HOT_K)
        @test all(v -> v.phase == :unknown && isnothing(v.spacing), thermal.state[])
        # Density-by-phase table: every used row is sourced; tabulated elements move.
        lines = readlines(joinpath(@__DIR__, "data", "density_by_phase.csv"))
        hdr = thermal_split_csv(lines[1]); col = Dict(h => i for (i, h) in enumerate(hdr))
        used = [f for f in thermal_split_csv.(lines[2:end]) if f[col["used"]] == "yes"]
        @test all(f -> !isempty(f[col["source"]]) && !isempty(f[col["url"]]), used)
        idx(s) = findfirst(r -> r["symbol"] == s, refs.elements)
        thermal.set_temperature!(77.0)          # N₂ boils at 77.355 K at 1 atm
        @test thermal.state[][idx("N")].scale < 0.2
        thermal.set_temperature!(700.0)
        for s in ("H", "He", "N", "O", "Ne", "Ar", "Kr", "Xe")
            @test 1.25 < thermal.state[][idx(s)].scale < 1.45   # ≈ (700/288.15)^(1/3) = 1.34 for a near-ideal gas
        end
        @test isnothing(thermal.state[][idx("F")].scale)    # WebBook F₂ data end at 300 K
        thermal.set_temperature!(1000.0)
        @test isnothing(thermal.state[][idx("Xe")].scale)   # WebBook Xe data end at 740 K
        @test !isnothing(thermal.state[][idx("Ar")].scale)  # Ar data reach 2000 K
        @test isnothing(thermal.state[][idx("Fe")].scale)   # no sourced curve: stays put, faded
        for (symbol, melt, maximum_kelvin) in (("Al", 933.473, 2360), ("Pb", 600.612, 1600))
            i = idx(symbol)
            thermal.set_temperature!(melt - 0.1)
            solid = thermal.state[][i]
            @test solid.phase == :solid && solid.scale > 1
            thermal.set_temperature!(melt)
            @test thermal.state[][i].phase == :transition && isnothing(thermal.state[][i].scale)
            thermal.set_temperature!(melt + 0.1)
            liquid = thermal.state[][i]
            @test liquid.phase == :liquid && liquid.scale > solid.scale
            @test thermal.points[][i] != thermal.positions[i]
            thermal.set_temperature!(maximum_kelvin + 1)
            @test isnothing(thermal.state[][i].scale)
        end
        thermal.set_temperature!(1600)
        # Rounded coefficients differ slightly from the paper's reported density.
        @test only(unique(r.density for r in thermal.state[][idx("Pb")].basis)) ≈ 9412 rtol=.002
        al_rows = load_density_table(joinpath(@__DIR__, "data", "density_by_phase.csv"))["Al"]
        @test thermal_density(al_rows, refs.phases["E013"], 293.15).density ≈ 2699.2 atol=2
        cu = idx("Cu")
        app.selected[] = "Cu"
        thermal.set_temperature!(THERMAL_EARTH_K)
        @test thermal.state[][cu].scale == 1
        @test all(label -> label[] == "Solid\n100.0%", thermal.metal_labels)
        for kelvin in (224.15, 500.0, 578.15)
            thermal.set_temperature!(kelvin)
            @test thermal.state[][cu].phase == :solid && !isnothing(thermal.state[][cu].scale)
        end
        for (kelvin, phase) in ((224.14, "Solid"), (578.16, "Solid"), (900.0, "Solid"),
                                (1357.77, "Transition"), (1399.99, "Liquid"), (2400.01, "Liquid"))
            thermal.set_temperature!(kelvin)
            @test thermal.metal_labels[1][] == "$phase\n—"
            @test thermal.points[][cu] == thermal.positions[cu]
        end
        @test occursin("solid 224.15–578.15 K · liquid 1400.0–2400.0 K", thermal.details[])
        for kelvin in (1400.0, 1600.0, 2400.0)
            thermal.set_temperature!(kelvin)
            @test thermal.state[][cu].phase == :liquid && thermal.state[][cu].scale > 1
            @test thermal.points[][cu] != thermal.positions[cu]
        end
        thermal.set_temperature!(1600)
        @test only(unique(r.density for r in thermal.state[][cu].basis)) == 7799
        @test all(label -> startswith(label[], "Liquid\n") && endswith(label[], "%"), thermal.metal_labels)
        app.selected[] = "H"
        thermal.set_temperature!(THERMAL_EARTH_K)
        earth_limits = thermal.ax.limits[]
        for kelvin in (0, 700, 1088.7, 2000, 5547.43)
            thermal.set_temperature!(kelvin)
            bounds = thermal.ax.targetlimits[]
            @test all(p -> all(i -> minimum(bounds)[i] < p[i] < maximum(bounds)[i], 1:3),
                      Iterators.flatten((thermal.positions, thermal.points[])))
        end
        thermal.set_temperature!(THERMAL_EARTH_K)
        @test thermal.ax.limits[] == earth_limits
    end
    if occursin("angles_cccbdb", INPUT)
        @testset "Angle dataset and benchmark" begin
            # Split by molecule: no CAS number on both sides.
            rows = load_angle_rows(INPUT)
            train_cas = Set(r.casno for r in rows if r.split == "train")
            @test all(r -> !(r.casno in train_cas), filter(r -> r.split == "test", rows))
            @test length(HOLD) >= 90
            # Quick benchmark (1 start, 1 shuffle, nothing written). This checks
            # that it runs and scores every model. It does not require the fit to
            # win: on the CCCBDB set it does not beat its shuffled control (see
            # CHANGES.md), and the check should not hide that.
            b = run_benchmark(; path=INPUT, starts=1, shuffles=1, write=false)
            set = "held-out, rows both fitted models cover"
            mae(name) = only(filter(s -> s.set == set && s.model == name, b.summary)).mae
            for name in ("Global median (baseline)", "Element triple median (baseline)",
                         "Element points, fitted", "Environment points, fitted",
                         "Element points, shuffled angles #1 (control)")
                @test isfinite(mae(name))
            end
            @test mae("Element points, fitted") < mae("Element points, random start (control)")
        end
    end
    @testset "Desktop viewport" begin
        area(block) = block.layoutobservables.computedbbox[]
        viewport = GLMakie.Makie.viewport(app.fig.scene)
        for (width, height) in ((1625, 955), (1280, 720))
            viewport[] = Rect2i(0, 0, width, height)
            for (i, tab) in enumerate(TABS)
                app.navigation[i].clicks[] += 1
                @test app.active[] == tab
                body = area(app.panels[i])
                @test body.widths[1] == width - 2DESKTOP_MARGIN
                @test body.origin[2] + body.widths[2] < area(app.navigation[i]).origin[2]
            end
            app.active[] = "God's Palette"
            @test area(app.palette.axis).widths[1] >= width * .45
            @test area(app.palette.axis).widths[2] >= height * .60
            app.active[] = "Hydrogen Lab"
            @test area(app.lab.radial).widths[1] >= width * .35
            @test area(app.lab.cloud).widths[1] >= width * .35
        end
    end
end

include(joinpath(@__DIR__, "qchem", "QChem.jl"))
@testset "Quantum chemistry solver" begin
    # rules, no Python needed
    @test isapprox(QCHEM_BOHR_ANGSTROM, 0.529177210544; atol=1e-12)
    @test [lowest_multiplicity(s, c) for (s, c) in ((["H", "H"], 0), (["He", "H"], 1), (["Li", "H"], 0),
                                                   (["O", "H", "H"], 0), (["O", "H"], 0))] == [1, 1, 1, 1, 2]
    h2o = qchem_ab2("O", "H"; name="H2O")
    @test [first(v) for v in h2o.variables] == ["r", "theta"]
    @test isapprox(bohr_to_angstrom(h2o.variables[1].second[1]), QCHEM_START_BOND_ANGSTROM)
    @test h2o.variables[2].second == (QCHEM_START_ANGLE_DEGREE, :degree)
    expt = qchem_experiment()
    @test expt["H2O"]["angle_degree"] == 104.4776 && expt["LiH"]["bond_angstrom"] == 1.5949
    @test expt["HeH+"]["bond_angstrom"] === nothing          # a gap stays a gap
    solver = PySCFSolver()
    if qchem_available(solver)
        dir = mktempdir()
        h2 = qchem_diatomic("H", "H"; name="H2")
        at = Dict("r" => 1.4)
        hf, cc, fc, vqe = [qchem_solve(solver, QChemTask(h2, m, "sto-3g"; task=:energy, values=at); dir)
                           for m in ("hf", "ccsd", "fci", "vqe_uccsd")]
        @test all(r.ok for r in (hf, cc, fc, vqe))
        @test fc.energy_hartree < hf.energy_hartree               # variational
        @test abs(cc.energy_hartree - fc.energy_hartree) < 1e-8   # CCSD is exact for 2 electrons
        @test abs(vqe.energy_hartree - fc.energy_hartree) < 1e-7  # statevector VQE reaches FCI
        @test abs(vqe.raw["info"]["qubit_hamiltonian_exact_energy"] - fc.energy_hartree) < 1e-9
        w = qchem_solve(solver, QChemTask(h2o, "hf", "sto-3g"; task=:energy,
                                          values=Dict("r" => 1.8, "theta" => 104.5)); dir)
        @test w.ok
        @test isapprox(qchem_measured_angle(w, 2, 1, 3), 104.5; atol=1e-8)
        @test isapprox(qchem_measured_distance(w, 1, 2), 1.8; atol=1e-10)
        @test isapprox(qchem_measured_distance(w, 1, 3), 1.8; atol=1e-10)
        bad = qchem_solve(solver, QChemTask(h2, "hf", "no-such-basis"; task=:energy); dir)
        @test !bad.ok && !isempty(bad.error) && isfile(bad.path)   # failures are kept
    else
        @info "PySCF environment not found at $(solver.python); run qchem/setup_qchem.ps1 to enable the solver checks"
    end
end

if "--render" in ARGS
    app = build_app()
    screen = GLMakie.Screen(; visible=false, start_renderloop=false)
    try
        display(screen, app.fig)
        for tab in TABS
            app.active[] = tab
            GLMakie.colorbuffer(screen)
            println("Rendered ", tab)
        end
    finally
        close(screen)
    end
end
