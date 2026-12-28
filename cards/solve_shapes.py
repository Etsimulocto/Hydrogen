"""Solve small molecules from the electron wave, starting from crooked random positions.

    python solve_shapes.py            quick pass, then the careful pass
    python solve_shapes.py --quick    quick pass only

Told to it: which atoms, and the laws (Schroedinger equation, Coulomb forces).
Not told: any bond length, angle or shape. Measured values are only printed next to the answer.

Quick:   MP2, cc-pVDZ basis.   Careful: CCSD(T), cc-pVTZ basis (same as the November water run).
Both were picked before seeing results. Needs pyscf, numpy, scipy.
"""
import csv, itertools, os, sys, time
import numpy as np
from scipy.optimize import minimize
from pyscf import gto, scf, mp, cc
from pyscf.lib import logger
logger.warn = logger.Logger.warn = lambda *a, **k: None   # warnings about digits far smaller than we print; settling is checked below

SEED = 2027
MOL = [  # name, centre, outer atoms, start distance (angstrom), shape, measured angle
    ("Water", "O", "HH", 1.1, "bent", 104.48), ("Ammonia", "N", "HHH", 1.1, "pyramid", 106.67), ("Methane", "C", "HHHH", 1.2, "tetrahedron", 109.47),
    ("Carbon dioxide", "C", "OO", 1.3, "line", 180.0), ("Borane (BH3)", "B", "HHH", 1.3, "flat three", 120.0)]
ANG = 0.529177210903

def crooked(n, r, rng):
    """Random directions, no two closer than 60 degrees."""
    while True:
        v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
        if all(v[i] @ v[j] < .5 for i, j in itertools.combinations(range(n), 2)):
            return np.vstack([np.zeros(3), v*r*rng.uniform(.95, 1.05, n)[:, None]])

def solver(sym, basis, method):
    mol0 = [None]
    def f(x):
        m = gto.M(atom=[(s, p) for s, p in zip(sym, x.reshape(-1, 3))], unit="Bohr", basis=basis, verbose=0)
        mf = scf.RHF(m).run(conv_tol=1e-11, dm0=mol0[0])
        if not mf.converged: raise RuntimeError('electron wave did not settle')
        mol0[0] = mf.make_rdm1()
        core = sum(s != "H" for s in sym)
        if method == "mp2":
            c = mp.MP2(mf, frozen=core).run(); e = c.e_tot; g = c.nuc_grad_method().kernel()
        else:
            from pyscf.grad import ccsd_t as gt
            c = cc.CCSD(mf, frozen=core).run(conv_tol=1e-9, conv_tol_normt=1e-7)
            if not c.converged: raise RuntimeError('electron pairing did not settle')
            e = c.e_tot+c.ccsd_t(); c.solve_lambda()
            g = gt.Gradients(c).kernel()
        f.calls += 1; print(".", end="", flush=True)
        return e, np.asarray(g).ravel()
    f.calls = 0
    return f

def angles(x):
    v = x.reshape(-1, 3)[1:]-x.reshape(-1, 3)[0]; r = np.linalg.norm(v, axis=1)
    return [float(np.degrees(np.arccos(np.clip(v[i] @ v[j]/r[i]/r[j], -1, 1)))) for i, j in itertools.combinations(range(len(v)), 2)], r*ANG

rng = np.random.default_rng(SEED); rows = []
steps = [("quick", "mp2", "cc-pvdz")]+([] if "--quick" in sys.argv else [("careful", "ccsd(t)", "cc-pvtz")])
for name, a, outer, r, shape, exp in MOL:
    sym = [a, *outer]; x = crooked(len(outer), r, rng).ravel()/ANG; start = angles(x)[0]
    print(f"\n{name}: starts crooked at "+", ".join(f"{t:.0f}" for t in start)+" degrees")
    for label, method, basis in steps:
        t = time.time(); f = solver(sym, basis, method)
        o = minimize(f, x, jac=True, method="BFGS", options=dict(gtol=1e-4, maxiter=80)); x = o.x
        A, R = angles(x); ok = np.abs(o.jac).max() < 5e-4
        print(f" {label}: "+", ".join(f"{q:.1f}" for q in A)+f" degrees, bonds {R.mean():.3f} A, {time.time()-t:.0f} s"+("" if ok else "  NOT SETTLED"))
        rows.append([name, shape, label, method, basis, " ".join(f"{q:.1f}" for q in start), round(np.mean(A), 2), round(max(A)-min(A), 2), exp, round(np.mean(A)-exp, 2), round(R.mean(), 4), int(ok), f.calls, round(time.time()-t, 1)])
    print(f" measured: {exp}")
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "solve_shapes_quick.csv" if "--quick" in sys.argv else "solve_shapes.csv")
with open(out, "w", newline="") as h:
    w = csv.writer(h); w.writerow("molecule,shape,pass,method,basis,start_angles,solved_angle_mean,spread_deg,measured_angle,off_by_deg,bond_angstrom,settled,steps,seconds".split(",")); w.writerows(rows)
print("\nSaved", out)
