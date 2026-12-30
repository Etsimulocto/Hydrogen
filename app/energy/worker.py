"""Works out the energy of molecules, one at a time. Julia starts this and reads what it prints.

  python worker.py job.json [threads]      job = {"molecules": [{"id", "sym", "X" in angstrom, "charge", "unpaired"}], "shake": 0}

Same recipe as cards/energy_test.py, which passed on 60 measured reactions:
  shape and zero-point energy: GFN2-xTB (tblite) | energy: M06-2X/def2-TZVP with density fitting, grid 3 (PySCF)
"shake" moves every atom a little first, so a check really has to find the shape again. Prints one JSON line per step. Energies in kJ/mol.
"""
import json, os, sys, time
TH = sys.argv[2] if len(sys.argv) > 2 else str(max(1, (os.cpu_count() or 2)//2))
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = TH
if sys.platform == "win32":       # tell Windows where the kit keeps its libraries
    os.environ["MKL_THREADING_LAYER"] = "SEQUENTIAL"        # PySCF already spreads the work over the cores; two layers of that would fight
    for d in (("Library", "bin"), ("Library", "mingw-w64", "bin"), ("Lib", "site-packages", "pyscf", "lib")):
        d = os.path.join(sys.prefix, *d); os.path.isdir(d) and os.add_dll_directory(d)
import numpy as np
from scipy.optimize import minimize
from tblite.interface import Calculator
from pyscf import dft, gto, lib; from pyscf.data import elements
A, KJ = .529177210903, 2625.4996; lib.num_threads(int(TH)); lib.param.MAX_MEMORY = 6000
def say(**k): print(json.dumps(k), flush=True)
def xtb(Z, x, q, u, acc=.1):
    """Energy (hartree) and slope (hartree/bohr) at x (bohr)."""
    c = Calculator("GFN2-xTB", Z, x.reshape(-1, 3), charge=q, uhf=u); c.set("verbosity", 0); c.set("accuracy", acc); r = c.singlepoint(); return float(r.get("energy")), np.array(r.get("gradient")).ravel()
def relax(Z, x, q, u):
    if len(Z) == 1: return x, True
    for _ in range(6):       # start over a few times, because the search can stop early
        r = minimize(lambda v: xtb(Z, v, q, u), x, jac=True, method="L-BFGS-B", options=dict(maxiter=500, gtol=5e-5, ftol=1e-14)); x = r.x; g = np.linalg.norm(xtb(Z, x, q, u)[1].reshape(-1, 3), axis=1).max()
        if g < 9.7e-5: return x, True        # 0.005 eV per angstrom
    return x, False
def zero_point(Z, x, q, u):
    """Zero-point energy, how many ways the shape could still slide downhill (0 for a settled molecule, 1 for the top of a hump), and the heat it holds at 25 C on top of that."""
    RT = .0083144626*298.15
    n = len(Z)
    if n == 1: return 0., 0, 2.5*RT
    h = .005/A; H = np.zeros((3*n, 3*n))
    for i in range(3*n):
        p, m = x.copy(), x.copy(); p[i] += h; m[i] -= h; H[i] = (xtb(Z, p, q, u)[1]-xtb(Z, m, q, u)[1])/(2*h)
    m = np.repeat([elements.MASSES[z] for z in Z], 3)*1822.888486; w = np.linalg.eigvalsh((H+H.T)/2/np.sqrt(np.outer(m, m))); X = x.reshape(-1, 3)
    line = np.linalg.matrix_rank(X-X.mean(0), tol=.04) == 1; w = w[np.argsort(abs(w))][5 if line else 6:]; f = np.sqrt(abs(w)); v = f[w > 0]*KJ
    return float(v.sum()/2), int((f[w < 0]*219474.63 > 30).sum()), float((v/np.expm1(np.minimum(v/RT, 500))).sum()+(3.5 if line else 4)*RT)
def strong(sym, x, q, u, basis="def2-tzvp"):
    mol = gto.M(atom=list(zip(sym, x.reshape(-1, 3)*A)), basis=basis, charge=q, spin=u, verbose=0); mf = (dft.UKS if u else dft.RKS)(mol).density_fit(); mf.xc = "m062x"; mf.grids.level = 3; mf.conv_tol = 1e-8; mf.max_cycle = 100; e = mf.kernel()
    if not mf.converged: mf = mf.newton(); e = mf.kernel()
    return float(e*KJ) if mf.converged else None, mol.nao
if __name__ == "__main__":
    J = json.load(open(sys.argv[1], encoding="utf-8")); say(kind="start", molecules=len(J["molecules"]), threads=int(TH), python=sys.version.split()[0], system=sys.platform)
    for k, m in enumerate(J["molecules"]):
        if "hump" in m:
            t = time.time()
            try: sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hump; r = hump.whole(m["hump"]["in"], m["hump"]["out"], lambda **a: say(kind="step", id=m["id"], step=a["step"])); say(kind="done", id=m["id"], ok=r["ok"], hump=r.get("hump"), X=r.get("X"), sym=r["sym"], problem=r.get("why") or "", seconds=round(time.time()-t, 1))
            except Exception as err: say(kind="done", id=m["id"], ok=False, problem=f"{type(err).__name__}: {err}"[:300], seconds=round(time.time()-t, 1))
            continue
        t = time.time(); q, u = m.get("charge", 0), m.get("unpaired", 0)
        try:
            Z = np.array([gto.charge(s) for s in m["sym"]]); x = np.array(m["X"], float).ravel()/A
            if J.get("shake"): x = x+np.random.default_rng(k).normal(size=x.shape)*J["shake"]/A
            say(kind="step", id=m["id"], step="shape"); x, ok = relax(Z, x, q, u); say(kind="step", id=m["id"], step="wiggle"); z, down, warm = zero_point(Z, x, q, u); say(kind="step", id=m["id"], step="energy"); e, n = strong(m["sym"], x, q, u)
            say(kind="done", id=m["id"], ok=bool(ok and down == 0 and e is not None), settled=bool(ok), downhill=down, energy=e, zero_point=z, warm=warm, functions=int(n), X=np.round(x.reshape(-1, 3)*A, 5).tolist(), seconds=round(time.time()-t, 1))
        except Exception as err: say(kind="done", id=m["id"], ok=False, problem=f"{type(err).__name__}: {err}"[:300], seconds=round(time.time()-t, 1))
    say(kind="end")
