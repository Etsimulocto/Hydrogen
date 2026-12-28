# SPIRAL FIELD MAP v2 | headless quantum-chemistry solver interface
#
# A solver takes a QChemTask (molecule + method + basis + task) and returns a
# QChemResult. Nothing here draws anything, so the GUI, scripts and checks can
# all call the same thing, and a later solver (another package, a real quantum
# device) plugs in by adding one `qchem_solve` method.
#
# Molecules are built from rules: element symbols, a Z-matrix with named
# variables, a charge, and the lowest multiplicity the electron count allows.
# Start geometries are generic (every bond 1.0 Å, every angle 90°) so that no
# experimental value enters a calculation.
using JSON, Dates, Printf

const QCHEM_ROOT = @__DIR__
const QCHEM_APP_ROOT = dirname(QCHEM_ROOT)
const QCHEM_SNAPSHOT = joinpath(QCHEM_APP_ROOT, "ELEMENTS7.1")

# ---------- reference data from ELEMENTS7.1 ----------
qchem_constants() = Dict(r["quantity"] => r for r in JSON.parsefile(joinpath(QCHEM_SNAPSHOT, "constants.json")))
const QCHEM_BOHR_ANGSTROM = Float64(qchem_constants()["Bohr radius"]["value"]) * 1e10
const QCHEM_HARTREE_EV = Float64(qchem_constants()["Hartree energy in eV"]["value"])
const QCHEM_Z = Dict(String(r["symbol"]) => Int(r["z"]) for r in JSON.parsefile(joinpath(QCHEM_SNAPSHOT, "elements.json")))

angstrom_to_bohr(x) = x / QCHEM_BOHR_ANGSTROM
bohr_to_angstrom(x) = x * QCHEM_BOHR_ANGSTROM

# ---------- molecules ----------
struct QChemMolecule
    name::String
    zmatrix::Vector{Vector{Any}}               # [[sym], [sym, i, var], [sym, i, var, j, var], ...]
    variables::Vector{Pair{String,Tuple{Float64,Symbol}}}  # name => (start, :bohr | :degree)
    charge::Int
    multiplicity::Int
end

qchem_symbols(m::QChemMolecule) = [String(row[1]) for row in m.zmatrix]
qchem_electrons(symbols, charge) = sum(QCHEM_Z[s] for s in symbols) - charge
lowest_multiplicity(symbols, charge) = isodd(qchem_electrons(symbols, charge)) ? 2 : 1

const QCHEM_START_BOND_ANGSTROM = 1.0
const QCHEM_START_ANGLE_DEGREE = 90.0

function qchem_molecule(name, zmatrix; charge=0, multiplicity=nothing)
    symbols = [String(row[1]) for row in zmatrix]
    vars = Pair{String,Tuple{Float64,Symbol}}[]
    seen = Set{String}()
    for row in zmatrix, (k, x) in enumerate(row)
        x isa AbstractString && k > 1 && !(x in seen) || continue
        push!(seen, x)
        # odd positions after the symbol are distances, even ones angles
        isbond = k == 3
        push!(vars, x => (isbond ? angstrom_to_bohr(QCHEM_START_BOND_ANGSTROM) : QCHEM_START_ANGLE_DEGREE,
                          isbond ? :bohr : :degree))
    end
    QChemMolecule(name, zmatrix, vars, charge, something(multiplicity, lowest_multiplicity(symbols, charge)))
end

qchem_diatomic(a, b; charge=0, name=a * b * (charge > 0 ? "+"^charge : "")) =
    qchem_molecule(name, Any[Any[a], Any[b, 1, "r"]]; charge)
# AB2 with equal A-B bonds; "r" is shared, so symmetry is a rule, not a fit.
qchem_ab2(center, ligand; charge=0, name=ligand * "2" * center) =
    qchem_molecule(name, Any[Any[center], Any[ligand, 1, "r"], Any[ligand, 1, "r", 2, "theta"]]; charge)

# ---------- tasks and results ----------
struct QChemTask
    molecule::QChemMolecule
    method::String          # hf, mp2, ccsd, ccsd(t), fci, vqe_uccsd
    basis::String
    task::Symbol            # :energy or :optimize
    frozen_core::Bool
    values::Dict{String,Float64}  # overrides of start values (bohr / degree)
end
QChemTask(m, method, basis; task=:optimize, frozen_core=false, values=Dict{String,Float64}()) =
    QChemTask(m, method, basis, task, frozen_core, Dict{String,Float64}(values))

struct QChemResult
    ok::Bool
    energy_hartree::Float64
    variables::Dict{String,Float64}   # bohr / degree
    error::String
    raw::Dict{String,Any}
    path::String
end

bond_angstrom(r::QChemResult, name="r") = bohr_to_angstrom(r.variables[name])
qchem_xyz(r::QChemResult) = [Float64.(p[2]) for p in r.raw["cartesian_bohr"]]
"Angle i-j-k in degrees measured on the Cartesian geometry the backend actually used."
function qchem_measured_angle(r::QChemResult, i, j, k)
    x = qchem_xyz(r); u = x[i] - x[j]; v = x[k] - x[j]
    acosd(clamp(sum(u .* v) / sqrt(sum(abs2, u) * sum(abs2, v)), -1, 1))
end
qchem_measured_distance(r::QChemResult, i, j) = (x = qchem_xyz(r); sqrt(sum(abs2, x[i] - x[j])))

function qchem_request(t::QChemTask)
    vars = Dict(n => Dict("start" => get(t.values, n, s), "unit" => String(u)) for (n, (s, u)) in t.molecule.variables)
    Dict("molecule" => Dict("name" => t.molecule.name, "charge" => t.molecule.charge,
                            "multiplicity" => t.molecule.multiplicity, "zmatrix" => t.molecule.zmatrix,
                            "variables" => vars),
         "method" => t.method, "basis" => t.basis, "task" => String(t.task),
         "frozen_core" => t.frozen_core, "geometry_tolerance" => 1e-5)
end

# ---------- solvers ----------
abstract type QChemSolver end
qchem_name(s::QChemSolver) = string(typeof(s))

"PySCF backend in its own Python environment. Also hosts the statevector VQE."
struct PySCFSolver <: QChemSolver
    python::String
    script::String
end
function qchem_default_python()
    haskey(ENV, "SFM_QCHEM_PYTHON") && return ENV["SFM_QCHEM_PYTHON"]
    joinpath(homedir(), ".spiralfieldmap", "qchem-venv", Sys.iswindows() ? "Scripts" : "bin",
             Sys.iswindows() ? "python.exe" : "python")
end
PySCFSolver(; python=qchem_default_python()) = PySCFSolver(python, joinpath(QCHEM_ROOT, "pyscf_backend.py"))
qchem_available(s::PySCFSolver) = isfile(s.python) && isfile(s.script)
qchem_methods(::PySCFSolver) = ("hf", "mp2", "ccsd", "ccsd(t)", "fci", "vqe_uccsd")

function qchem_new_run(root=joinpath(QCHEM_ROOT, "runs"); label="")
    mkpath(root)
    ids = [parse(Int, m.captures[1]) for m in (match(r"^run_(\d+)", n) for n in readdir(root)) if m !== nothing]
    id = isempty(ids) ? 1 : maximum(ids) + 1
    while true
        dir = joinpath(root, @sprintf("run_%06d", id) * (isempty(label) ? "" : "_" * label))
        try
            mkdir(dir); return dir
        catch
            isdir(dir) || rethrow(); id += 1
        end
    end
end

qchem_job_name(t::QChemTask) = replace(lowercase(join((t.molecule.name, t.method, t.basis,
                                       t.frozen_core ? "fc" : "ae", String(t.task)), "_")),
                                       r"[^a-z0-9_]+" => s -> s == "+" ? "plus" : "")

function qchem_solve(s::PySCFSolver, t::QChemTask; dir=mktempdir())
    t.method in qchem_methods(s) || error("PySCFSolver has no method $(t.method)")
    mkpath(dir)
    stem = joinpath(dir, qchem_job_name(t))
    req, out = stem * "_request.json", stem * "_result.json"
    open(io -> JSON.print(io, qchem_request(t), 1), req, "w")
    log = IOBuffer()
    proc = run(pipeline(ignorestatus(`$(s.python) -I $(s.script) $req $out`); stdout=log, stderr=log))
    if !isfile(out)
        msg = "backend exited with code $(proc.exitcode): " * String(take!(log))
        raw = Dict{String,Any}("status" => "failed", "error" => msg, "request" => qchem_request(t))
        open(io -> JSON.print(io, raw, 1), out, "w")   # keep the failure
        return QChemResult(false, NaN, Dict{String,Float64}(), msg, raw, out)
    end
    raw = JSON.parsefile(out)
    ok = raw["status"] == "ok"
    QChemResult(ok, ok ? Float64(raw["energy_hartree"]) : NaN,
                ok ? Dict{String,Float64}(k => Float64(v) for (k, v) in raw["variables"]) : Dict{String,Float64}(),
                get(raw, "error", ""), raw, out)
end

# ---------- experimental references ----------
qchem_experiment() = JSON.parsefile(joinpath(QCHEM_ROOT, "experimental_geometries.json"))["molecules"]
