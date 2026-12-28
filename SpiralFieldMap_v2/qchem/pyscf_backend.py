"""Spiral Field Map v2 | classical quantum-chemistry backend (PySCF).

Headless. Called by qchem/QChem.jl as

    python -I pyscf_backend.py request.json result.json

The request names a molecule as a Z-matrix with named variables, a method,
a basis and a task ("energy" or "optimize"). Nothing about the answer is
put in: geometries start from the values in the request and every energy
comes from solving the electronic Schrodinger equation in the chosen basis.

The result is always written, also when the calculation fails, so failed
runs are kept with their error text.

Methods
  hf          restricted (closed shell) or unrestricted Hartree-Fock
  mp2         second-order perturbation theory on HF
  ccsd        coupled cluster singles and doubles
  ccsd(t)     CCSD plus perturbative triples
  fci         full configuration interaction (exact within the basis)
  vqe_uccsd   variational quantum eigensolver, UCCSD ansatz, run on an exact
              statevector simulator written here (Jordan-Wigner mapping)
"""
import json, math, platform, sys, time, traceback

import numpy as np
import scipy
from scipy.optimize import minimize, minimize_scalar

import pyscf
from pyscf import gto, scf, mp, cc, fci, mcscf, ao2mo

BACKEND_VERSION = "0.1.0"


# ---------------------------------------------------------------- geometry
def zmatrix_to_cartesian(zmat, values):
    """Z-matrix rows: [sym], [sym, i, r], [sym, i, r, j, a], [sym, i, r, j, a, k, d].
    Atom indices are 1-based. r is a variable name or a number (bohr),
    a and d are variable names or numbers (degrees). Returns bohr."""
    def val(x):
        return float(values[x]) if isinstance(x, str) else float(x)

    xyz = []
    for n, row in enumerate(zmat):
        if n == 0:
            xyz.append(np.zeros(3))
        elif n == 1:
            xyz.append(xyz[row[1] - 1] + np.array([0.0, 0.0, val(row[2])]))
        else:
            r = val(row[2]); a = math.radians(val(row[4]))
            b = xyz[row[1] - 1]; c = xyz[row[3] - 1]
            d = math.radians(val(row[6])) if len(row) > 6 else 0.0
            if len(row) > 6:
                e = xyz[row[5] - 1]
            else:  # any reference not collinear with b-c fixes the plane
                u = (c - b) / np.linalg.norm(c - b)
                for trial in (np.array([1.0, 0, 0]), np.array([0, 1.0, 0])):
                    if np.linalg.norm(np.cross(u, trial)) > 1e-6:
                        e = c + trial
                        break
            bc = c - b; bc /= np.linalg.norm(bc)
            nvec = np.cross(e - c, bc); nvec /= np.linalg.norm(nvec)
            m = np.cross(nvec, bc)
            local = np.array([r * math.cos(a), r * math.sin(a) * math.cos(d), r * math.sin(a) * math.sin(d)])
            xyz.append(b + local[0] * bc + local[1] * m + local[2] * nvec)
    return [(row[0], tuple(p)) for row, p in zip(zmat, xyz)]


def build_mol(req, values):
    atoms = zmatrix_to_cartesian(req["molecule"]["zmatrix"], values)
    mol = gto.M(atom=[[s, p] for s, p in atoms], unit="Bohr", basis=req["basis"],
                charge=req["molecule"]["charge"], spin=req["molecule"]["multiplicity"] - 1,
                verbose=0, max_memory=req.get("max_memory_mb", 4000))
    return mol, atoms


# ---------------------------------------------------------------- energies
def n_frozen(mol, req):
    if not req.get("frozen_core", False):
        return 0
    # chemical core: 1s for Li-Ne, [Ne] for Na-Ar, as a rule on Z
    core = 0
    for z in mol.atom_charges():
        core += 0 if z <= 2 else 1 if z <= 10 else 5 if z <= 18 else 9
    return core


def run_hf(mol):
    mf = scf.RHF(mol) if mol.spin == 0 else scf.UHF(mol)
    mf.conv_tol = 1e-11
    mf.max_cycle = 200
    mf.kernel()
    if not mf.converged:
        mf = scf.newton(mf).run()
    return mf


def energy(req, values, info):
    mol, atoms = build_mol(req, values)
    method = req["method"].lower()
    mf = run_hf(mol)
    info["hf_converged"] = bool(mf.converged)
    info["nao"] = int(mol.nao_nr())
    info["nelectron"] = int(mol.nelectron)
    info["e_hf"] = float(mf.e_tot)
    ncore = n_frozen(mol, req)
    info["frozen_core_orbitals"] = ncore
    if method == "hf":
        return float(mf.e_tot)
    if method == "mp2":
        m = mp.MP2(mf, frozen=ncore or None).run()
        return float(m.e_tot)
    if method in ("ccsd", "ccsd(t)"):
        c = cc.CCSD(mf, frozen=ncore or None)
        c.conv_tol = 1e-10
        c.conv_tol_normt = 1e-8
        c.kernel()
        info["ccsd_converged"] = bool(c.converged)
        info["e_ccsd"] = float(c.e_tot)
        if method == "ccsd":
            return float(c.e_tot)
        et = c.ccsd_t()
        info["e_t"] = float(et)
        return float(c.e_tot + et)
    if method == "fci":
        nmo = mf.mo_coeff.shape[-1]
        if ncore:
            mc = mcscf.CASCI(mf, nmo - ncore, mol.nelectron - 2 * ncore)
            mc.fcisolver.conv_tol = 1e-12
            e = mc.kernel()[0]
        else:
            s = fci.FCI(mf)
            s.conv_tol = 1e-12
            e = s.kernel()[0]
        return float(e)
    if method == "vqe_uccsd":
        return vqe_uccsd(mf, ncore, info)
    raise ValueError("unknown method " + method)


# ---------------------------------------------------------------- VQE
def jw_annihilators(nq):
    """Sparse Jordan-Wigner a_p on nq qubits; qubit p = spin orbital p,
    ordering (0a,0b,1a,1b,...). Basis index bit p = occupation of p."""
    from scipy import sparse
    dim = 2 ** nq
    ops = []
    idx = np.arange(dim)
    for p in range(nq):
        occ = (idx >> p) & 1
        rows = idx[occ == 1] ^ (1 << p)
        cols = idx[occ == 1]
        # parity of occupied orbitals below p
        lower = cols & ((1 << p) - 1)
        sign = np.array([(-1) ** bin(int(x)).count("1") for x in lower], dtype=float)
        ops.append(sparse.csr_matrix((sign, (rows, cols)), shape=(dim, dim)))
    return ops


def vqe_uccsd(mf, ncore, info):
    from scipy import sparse
    from scipy.sparse.linalg import expm_multiply, eigsh
    mol = mf.mol
    if mol.spin != 0:
        raise ValueError("vqe_uccsd here supports closed-shell molecules only")
    C = mf.mo_coeff
    nmo = C.shape[1]
    nact = nmo - ncore
    nq = 2 * nact
    if nq > 14:
        raise ValueError(f"{nq} qubits is beyond this statevector simulator's limit (14)")
    nel = mol.nelectron - 2 * ncore
    # active-space integrals with frozen core folded into h and a constant
    hcore = mf.get_hcore()
    Cc, Ca = C[:, :ncore], C[:, ncore:]
    ecore = mol.energy_nuc()
    h = Ca.T @ hcore @ Ca
    if ncore:
        dm = 2 * Cc @ Cc.T
        vj, vk = mf.get_jk(mol, dm)
        ecore += np.einsum("ij,ji", dm, hcore + 0.5 * (vj - 0.5 * vk))
        h += Ca.T @ (vj - 0.5 * vk) @ Ca
    eri = ao2mo.restore(1, ao2mo.kernel(mol, Ca), nact)  # chemist (pq|rs)
    a = jw_annihilators(nq)
    ad = [x.T.tocsr() for x in a]
    dim = 2 ** nq
    H = sparse.identity(dim, format="csr") * ecore
    so = lambda p, s: 2 * p + s
    for p in range(nact):
        for q in range(nact):
            if abs(h[p, q]) > 1e-14:
                for s in (0, 1):
                    H = H + h[p, q] * (ad[so(p, s)] @ a[so(q, s)])
    for p in range(nact):
        for q in range(nact):
            for r in range(nact):
                for t in range(nact):
                    v = eri[p, q, r, t]
                    if abs(v) < 1e-14:
                        continue
                    for s1 in (0, 1):
                        for s2 in (0, 1):
                            H = H + 0.5 * v * (ad[so(p, s1)] @ ad[so(r, s2)] @ a[so(t, s2)] @ a[so(q, s1)])
    H = H.tocsr()
    # Hartree-Fock reference: lowest nel/2 spatial orbitals doubly occupied
    nocc = nel // 2
    ref = 0
    for p in range(nocc):
        ref |= 1 << so(p, 0)
        ref |= 1 << so(p, 1)
    psi0 = np.zeros(dim); psi0[ref] = 1.0
    occ = [so(p, s) for p in range(nocc) for s in (0, 1)]
    vir = [so(p, s) for p in range(nocc, nact) for s in (0, 1)]
    spin = lambda x: x % 2
    gens = []
    for i in occ:
        for k in vir:
            if spin(i) == spin(k):
                gens.append(((k,), (i,)))
    for x, i in enumerate(occ):
        for j in occ[x + 1:]:
            for y, k in enumerate(vir):
                for l in vir[y + 1:]:
                    if sorted((spin(i), spin(j))) == sorted((spin(k), spin(l))):
                        gens.append(((k, l), (i, j)))
    G = []
    for (cr, an) in gens:
        T = ad[cr[0]] @ a[an[0]] if len(cr) == 1 else ad[cr[0]] @ ad[cr[1]] @ a[an[1]] @ a[an[0]]
        G.append((T - T.T).tocsr())

    def state(theta):
        psi = psi0.copy()
        for t, g in zip(theta, G):  # one exponential per excitation (first-order Trotter)
            if t != 0.0:
                psi = expm_multiply(t * g, psi)
        return psi

    def cost(theta):
        psi = state(theta)
        return float(psi @ (H @ psi))

    def grad(theta):  # exact parameter-shift-free gradient via adjoint propagation
        psis = [psi0.copy()]
        for t, g in zip(theta, G):
            psis.append(expm_multiply(t * g, psis[-1]))
        lam = H @ psis[-1]
        out = np.zeros(len(theta))
        for n in range(len(theta) - 1, -1, -1):
            out[n] = 2.0 * float(lam @ (G[n] @ psis[n + 1]))
            lam = expm_multiply(-theta[n] * G[n], lam)
        return out

    nevals = [0]
    def f(theta):
        nevals[0] += 1
        return cost(theta)
    res = minimize(f, np.zeros(len(G)), jac=grad, method="BFGS", options={"gtol": 1e-8, "maxiter": 2000})
    # exact ground state of the qubit Hamiltonian in the same electron-number sector
    nmask = np.array([bin(i).count("1") for i in range(dim)]) == nel
    sub = H[nmask][:, nmask]
    exact = float(np.linalg.eigvalsh(sub.toarray())[0]) if sub.shape[0] <= 4096 else float(eigsh(sub, 1, which="SA")[0][0])
    info.update(vqe_qubits=nq, vqe_parameters=len(G), vqe_iterations=int(res.nit), vqe_energy_evaluations=nevals[0],
                vqe_converged=bool(res.success), vqe_message=str(res.message),
                vqe_reference_energy=float(psi0 @ (H @ psi0)),
                qubit_hamiltonian_exact_energy=exact,
                simulator="exact statevector (scipy sparse, no shot noise)")
    return float(res.fun)


# ---------------------------------------------------------------- tasks
def run(req):
    info = {}
    vars_ = req["molecule"]["variables"]  # name -> {"start": x, "unit": "bohr"|"degree"}
    names = list(vars_)
    start = np.array([float(vars_[n]["start"]) for n in names])
    trajectory = []

    def e_of(x):
        vals = dict(zip(names, x))
        local = {}
        t0 = time.time()
        e = energy(req, vals, local)
        trajectory.append({"values": {n: float(v) for n, v in vals.items()}, "energy": e,
                           "seconds": round(time.time() - t0, 3)})
        info.update(local)
        return e

    if req["task"] == "energy":
        e = e_of(start)
        final = start
        opt = None
    elif req["task"] == "optimize":
        tol = req.get("geometry_tolerance", 1e-5)
        if len(names) == 1:
            x0 = start[0]
            r = minimize_scalar(lambda x: e_of([x]), bracket=(x0, 1.1 * x0),
                                method="brent", tol=1e-10, options={"xtol": tol, "maxiter": 200})
            final = np.array([r.x]); e = float(r.fun)
            opt = {"method": "brent", "converged": bool(r.success), "iterations": int(r.nit)}
        else:
            scale = np.array([0.1 if vars_[n]["unit"] == "bohr" else 5.0 for n in names])
            simplex = [start] + [start + np.eye(len(names))[k] * scale[k] for k in range(len(names))]
            r = minimize(lambda x: e_of(x), start, method="Nelder-Mead",
                         options={"xatol": tol, "fatol": 1e-11, "initial_simplex": np.array(simplex),
                                  "maxiter": 600, "maxfev": 900})
            final = r.x; e = float(r.fun)
            opt = {"method": "nelder-mead", "converged": bool(r.success), "iterations": int(r.nit),
                   "message": str(r.message)}
        # record the info of the final geometry
        e = e_of(final)
    else:
        raise ValueError("unknown task " + req["task"])

    mol, atoms = build_mol(req, dict(zip(names, final)))
    return {"status": "ok", "energy_hartree": e,
            "variables": {n: float(v) for n, v in zip(names, final)},
            "cartesian_bohr": [[s, list(map(float, p))] for s, p in atoms],
            "info": info, "optimizer": opt, "energy_evaluations": len(trajectory),
            "trajectory": trajectory}


def main():
    req_path, out_path = sys.argv[1], sys.argv[2]
    with open(req_path, encoding="utf-8") as f:
        req = json.load(f)
    t0 = time.time()
    env = {"backend": "pyscf_backend.py " + BACKEND_VERSION, "pyscf": pyscf.__version__,
           "numpy": np.__version__, "scipy": scipy.__version__, "python": platform.python_version(),
           "platform": platform.platform()}
    try:
        out = run(req)
    except Exception as e:
        out = {"status": "failed", "error": f"{type(e).__name__}: {e}", "traceback": traceback.format_exc()}
    out["request"] = req
    out["environment"] = env
    out["wall_seconds"] = round(time.time() - t0, 3)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({"status": out["status"], "energy_hartree": out.get("energy_hartree"),
                      "wall_seconds": out["wall_seconds"], "error": out.get("error")}))


if __name__ == "__main__":
    main()
