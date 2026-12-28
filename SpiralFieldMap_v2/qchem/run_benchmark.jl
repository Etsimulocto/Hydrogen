# SPIRAL FIELD MAP v2 | first-principles benchmark: H2, HeH+, LiH, H2O
#
#   julia --project=. qchem/run_benchmark.jl            full set (includes cc-pVQZ)
#   julia --project=. qchem/run_benchmark.jl --quick    STO-3G and cc-pVDZ only
#
# Every job is written to qchem/runs/run_NNNNNN_benchmark/ as a request and a
# result JSON, failed ones included. results.csv and summary.md are rebuilt
# from those files, compared with CCCBDB experimental geometries and with the
# God's Palette vertex-environment median lookup for the H-O-H angle.
include(joinpath(@__DIR__, "QChem.jl"))
isdefined(@__MODULE__, :bench_lookup) || include(joinpath(QCHEM_APP_ROOT, "angle_benchmark.jl"))
using Statistics

const QUICK = "--quick" in ARGS
const BASES = QUICK ? ["sto-3g", "cc-pvdz"] : ["sto-3g", "cc-pvdz", "cc-pvtz", "cc-pvqz"]

function benchmark_jobs()
    H2, HeH, LiH, H2O = qchem_diatomic("H", "H"; name="H2"), qchem_diatomic("He", "H"; charge=1, name="HeH+"),
                        qchem_diatomic("Li", "H"; name="LiH"), qchem_ab2("O", "H"; name="H2O")
    jobs = QChemTask[]
    for m in (H2, HeH), b in BASES, meth in ("hf", "ccsd", "fci")
        push!(jobs, QChemTask(m, meth, b))
    end
    for b in BASES
        push!(jobs, QChemTask(LiH, "hf", b))
        for meth in ("ccsd", "ccsd(t)", "fci")
            push!(jobs, QChemTask(LiH, meth, b; frozen_core=true))
        end
        b == "cc-pvqz" || push!(jobs, QChemTask(LiH, "fci", b))   # all-electron FCI
    end
    for b in (QUICK ? BASES : [BASES[1], "6-31g", BASES[2:end]...])
        push!(jobs, QChemTask(H2O, "hf", b))
        for meth in ("ccsd", "ccsd(t)")
            push!(jobs, QChemTask(H2O, meth, b; frozen_core=true))
        end
        b in ("sto-3g", "6-31g") && push!(jobs, QChemTask(H2O, "fci", b; frozen_core=true))
    end
    push!(jobs, QChemTask(H2, "vqe_uccsd", "sto-3g"), QChemTask(HeH, "vqe_uccsd", "sto-3g"),
          QChemTask(LiH, "vqe_uccsd", "sto-3g"; frozen_core=true))
    jobs
end

# H2O VQE: one energy at the FCI/STO-3G optimum (a 12-qubit geometry search is
# left for later), compared with FCI at the same point.
function h2o_vqe_jobs(results)
    i = findfirst(((t, r),) -> t.molecule.name == "H2O" && t.method == "fci" && t.basis == "sto-3g" && r.ok, results)
    i === nothing && return QChemTask[]
    t, r = results[i]
    [QChemTask(t.molecule, "vqe_uccsd", "sto-3g"; task=:energy, frozen_core=true, values=r.variables),
     QChemTask(t.molecule, "fci", "sto-3g"; task=:energy, frozen_core=true, values=r.variables)]
end

function angle_baseline()
    rows = load_angle_rows()
    train = [r for r in rows if r.split == "train"]
    test = [r for r in rows if r.split == "test"]
    globalmed = median([r.angle for r in train])
    vmed = with_fallback(bench_lookup(train, r -> r.b), r -> globalmed)
    emed = with_fallback(bench_lookup(train, r -> r.env), vmed)
    water = (; a="H", b="O", c="H", env="O[single,single]")
    n_env = count(r -> r.env == water.env, train)
    s = bench_scores([emed(r) for r in test], [r.angle for r in test])
    used = [r for r in test if r.status == "used"]
    u = bench_scores([emed(r) for r in used], [r.angle for r in used])
    (; water=emed(water), n_env, mae=s.mae, n_test=s.n, mae_used=u.mae, n_used=u.n)
end

fmt(x, d) = x isa Number && isfinite(x) ? @sprintf("%.*f", d, x) : ""

function summarize(dir, results, baseline)
    exp = qchem_experiment()
    fcikey(t) = (t.molecule.name, t.basis, t.frozen_core, t.task, get(t.values, "r", NaN))
    fci = Dict(fcikey(t) => r.energy_hartree for (t, r) in results if r.ok && t.method == "fci")
    rows = []
    for (t, r) in results
        e = get(exp, t.molecule.name, Dict())
        rA = r.ok && haskey(r.variables, "r") ? bond_angstrom(r) : NaN
        th = r.ok ? get(r.variables, "theta", NaN) : NaN
        rexp = something(get(e, "bond_angstrom", nothing), NaN)
        texp = something(get(e, "angle_degree", nothing), NaN)
        k = fcikey(t)
        efci = t.method == "hf" ? get(fci, k, get(fci, (k[1], k[2], true, k[4], k[5]), NaN)) : get(fci, k, NaN)
        info = r.ok ? r.raw["info"] : Dict()
        push!(rows, (; molecule=t.molecule.name, method=t.method, basis=t.basis,
                     core=t.frozen_core ? "frozen 1s" : "all electrons", task=String(t.task),
                     status=r.ok ? "ok" : "failed", energy=r.energy_hartree, r=rA, theta=th,
                     dr=rA - rexp, dtheta=th - texp, de_fci=1000 * (r.energy_hartree - efci),
                     nao=get(info, "nao", missing), evals=r.ok ? r.raw["energy_evaluations"] : missing,
                     seconds=get(r.raw, "wall_seconds", missing), error=r.error, file=basename(r.path),
                     qubits=get(info, "vqe_qubits", missing), params=get(info, "vqe_parameters", missing)))
    end
    open(joinpath(dir, "results.csv"), "w") do io
        println(io, "molecule,method,basis,core,task,status,energy_hartree,r_angstrom,theta_degree,",
                "r_minus_exp_angstrom,theta_minus_exp_degree,e_minus_fci_millihartree,basis_functions,",
                "energy_evaluations,wall_seconds,vqe_qubits,vqe_parameters,result_file,error")
        for x in rows
            println(io, join((x.molecule, x.method, x.basis, x.core, x.task, x.status, fmt(x.energy, 10), fmt(x.r, 5),
                              fmt(x.theta, 3), fmt(x.dr, 5), fmt(x.dtheta, 3), fmt(x.de_fci, 4),
                              coalesce(x.nao, ""), coalesce(x.evals, ""), coalesce(x.seconds, ""),
                              coalesce(x.qubits, ""), coalesce(x.params, ""), x.file,
                              replace(x.error, r"[\r\n,]+" => " ")), ","))
        end
    end
    open(joinpath(dir, "summary.md"), "w") do io
        println(io, "# First-principles benchmark: H2, HeH+, LiH, H2O\n")
        println(io, "Run on ", Dates.format(now(), "yyyy-mm-dd HH:MM"), ". Every geometry starts at 1.0 Å bonds and a 90° angle. ",
                "Experimental values come from `qchem/experimental_geometries.json` (NIST CCCBDB). ",
                "Unit conversion uses the ELEMENTS7.1 Bohr radius, $(QCHEM_BOHR_ANGSTROM) Å.\n")
        println(io, "| Molecule | Method | Basis | Core | Energy (Eh) | E − FCI (mEh) | r (Å) | r − exp (Å) | θ (°) | θ − exp (°) | Status |")
        println(io, "|---|---|---|---|---:|---:|---:|---:|---:|---:|---|")
        for x in rows
            println(io, "| ", join((x.molecule, x.method, x.basis, x.core, fmt(x.energy, 6), fmt(x.de_fci, 3),
                                    fmt(x.r, 4), fmt(x.dr, 4), fmt(x.theta, 2), fmt(x.dtheta, 2),
                                    x.status == "ok" ? (x.task == "energy" ? "single point" : "ok") : "FAILED: " * x.error), " | "), " |")
        end
        println(io, "\n## H–O–H angle against the God's Palette baseline\n")
        @printf(io, "Vertex-environment median lookup for O[single,single] (%d training angles): %.2f°, which is %.2f° from experiment (104.4776°).\n",
                baseline.n_env, baseline.water, baseline.water - 104.4776)
        @printf(io, "Recomputed here, the same lookup has a held-out MAE of %.2f° over the %d test angles with status `used`, and %.2f° over all %d test angles. ",
                baseline.mae_used, baseline.n_used, baseline.mae, baseline.n_test)
        println(io, "CHANGES.md reports 3.30° on the 94 held-out rows both fitted point models can place. The water row itself is excluded from that benchmark (status `same_end_elements`), so the lookup never trained on it.")
        println(io, "\nE − FCI compares each method's minimum with the FCI minimum in the same basis (each at its own optimized geometry). HF rows are compared with all-electron FCI when it exists, otherwise with frozen-core FCI.")
        println(io, "\nHeH+ has no experimental bond length in CCCBDB, so its r − exp column is empty on purpose.")
    end
    rows
end

function main()
    solver = PySCFSolver()
    qchem_available(solver) || error("No PySCF environment at $(solver.python). Run qchem/setup_qchem.ps1 first.")
    dir = qchem_new_run(; label=QUICK ? "quick" : "benchmark")
    println("Writing to ", dir)
    results = Tuple{QChemTask,QChemResult}[]
    jobs = benchmark_jobs()
    k = 0
    for queue in (jobs, nothing)
        queue === nothing && (queue = h2o_vqe_jobs(results))
        for t in queue
            k += 1
            t0 = time()
            r = qchem_solve(solver, t; dir)
            push!(results, (t, r))
            @printf("%3d  %-5s %-10s %-8s %-3s  %s  %.1f s\n", k, t.molecule.name, t.method, t.basis,
                    t.frozen_core ? "fc" : "ae", r.ok ? @sprintf("E=%.8f", r.energy_hartree) : "FAILED " * r.error, time() - t0)
            flush(stdout)
        end
    end
    summarize(dir, results, angle_baseline())
    println("Done: ", joinpath(dir, "summary.md"))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
