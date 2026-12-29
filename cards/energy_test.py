"""Can a calculation tell how much energy a reaction gives off, and how high its hump is? Rules locked first in data/energy_test_locked.json.

python3 energy_test.py <folder of BH76> [--strong]
BH76 is a folder of github.com/grimme-lab/GMTKN55, branch v2, commit ccabc16c. The quick method takes about a minute; --strong (M06-2X) takes
about 40 minutes on two processor cores. Finished energies are kept in .energy_cache.json, so it can be stopped and started again.
Writes data/energy_test.csv and data/hump_test.csv. Needs ase, rdkit, tblite, pyscf.
"""
import csv, json, os, re, sys
import numpy as np
from ase import Atoms, units; from ase.data import covalent_radii as CR; from ase.io import read; from ase.optimize import LBFGS
from rdkit import Chem, RDLogger; from rdkit.Chem import AllChem
from tblite.ase import TBLite; from tblite.interface import Calculator
RDLogger.DisableLog("rdApp.*"); HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); GB = sys.argv[1]; STRONG = "--strong" in sys.argv; CF = os.path.join(HERE, ".energy_cache.json")
SEL = json.load(open(os.path.join(DATA, "energy_test_locked.json"), encoding="utf-8"))["reactions"]; KEEP = json.load(open(CF)) if os.path.exists(CF) else {"mol": {}, "sp": {}}; MOL, SP = KEEP["mol"], KEEP["sp"]; save = lambda: json.dump(KEEP, open(CF, "w"))
def quick(at, q=0, u=0):
    c = Calculator("GFN2-xTB", at.numbers, at.positions/.529177210903, charge=q, uhf=u); c.set("verbosity", 0); return float(c.singlepoint().get("energy")*2625.4996)
def strong(s, basis, q=0, u=0):
    from pyscf import dft, gto
    mf = (dft.UKS if u else dft.RKS)(gto.M(atom=list(zip(s["sym"], s["X"])), basis=basis, charge=q, spin=u, verbose=0)).density_fit(); mf.xc = "m062x"; mf.grids.level = 3; mf.conv_tol = 1e-8; mf.max_cycle = 100; e = mf.kernel()
    if not mf.converged: mf = mf.newton(); e = mf.kernel()
    return float(e*2625.4996) if mf.converged else None
def zero_point(at):
    """Zero-point energy, kJ/mol, from a numerical Hessian."""
    at = at.copy(); at.calc = TBLite(method="GFN2-xTB", verbosity=0, accuracy=.1); n = len(at); X = at.positions.copy(); H = np.zeros((3*n, 3*n))
    for i in range(3*n):
        f = []
        for s in (.005, -.005): P = X.copy(); P.flat[i] += s; at.positions = P; f.append(at.get_forces().ravel())
        H[i] = (f[1]-f[0])/.01
    m = np.repeat(at.get_masses(), 3); w = np.linalg.eigvalsh((H+H.T)/2/np.sqrt(np.outer(m, m))); w = w[-(3*n-(5 if n == 2 or np.linalg.matrix_rank(X-X.mean(0), tol=.02) == 1 else 6)):]
    return float((units._hbar*1e10/np.sqrt(units._e*units._amu)*np.sqrt(np.abs(w)))[w > 0].sum()/2*96.48533), int((w < -1e-4).sum())
def molecule(s):
    m = Chem.AddHs(Chem.MolFromSmiles(s)); want = sorted((max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), min(b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in m.GetBonds()); best = None
    for i in AllChem.EmbedMultipleConfs(m, 10, randomSeed=7):
        a = Atoms([q.GetSymbol() for q in m.GetAtoms()], m.GetConformer(i).GetPositions()); a.calc = TBLite(method="GFN2-xTB", verbosity=0, accuracy=.1)
        try: ok = LBFGS(a, logfile=None).run(fmax=.005, steps=500)
        except Exception: continue
        e = quick(a)
        if best is None or e < best[0]-1e-3: best = e, a.copy(), bool(ok)
    e, a, ok = best; D = a.get_all_distances(); z, im = zero_point(a); return dict(sym=a.get_chemical_symbols(), X=a.positions.tolist(), quick=e, zpe=z, ok=ok and not im and sorted((i, j) for i in range(len(a)) for j in range(i) if D[i, j] < 1.3*(CR[a.numbers[i]]+CR[a.numbers[j]])) == want)
for s in sorted({x for r in SEL for x in r["left"]+r["right"]}):
    if s not in MOL: MOL[s] = molecule(s); save()
    if STRONG and "strong" not in MOL[s]: MOL[s]["strong"] = strong(MOL[s], "def2-tzvp"); save()
U, seen = [], set()
for ln in open(os.path.join(GB, ".res")):
    m = re.match(r"\$tmer\s+(.*?)\s+x\s+([-\d\s]+?)\s+\$w\s+([-\d.]+)", ln)
    if m:
        r = tuple(zip([x.split("/")[0] for x in m[1].split()], map(int, m[2].split()))); k = tuple(sorted(r)), m[3]
        if k not in seen: seen.add(k); U.append((r, float(m[3])*4.184))
num = lambda p: int(open(p).read().split()[0]) if os.path.exists(p) else 0
for n in sorted({n for r, _ in U for n, _ in r}):
    if n not in SP: a = read(os.path.join(GB, n, "struc.xyz")); q, u = num(os.path.join(GB, n, ".CHRG")), num(os.path.join(GB, n, ".UHF")); SP[n] = dict(sym=a.get_chemical_symbols(), X=a.positions.tolist(), q=q, u=u, quick=quick(a, q, u)); save()
    if STRONG and "strong" not in SP[n]: SP[n]["strong"] = strong(SP[n], "def2-tzvpd", SP[n]["q"], SP[n]["u"]); save()
y1, y2 = np.array([r["measured_kJ"] for r in SEL]), np.array([v for _, v in U]); out = {}
for k in ("quick", "strong"):
    if not all(MOL[s].get(k) for s in MOL) or not all(SP[s].get(k) for s in SP): continue
    side = lambda L: sum(MOL[s][k]+MOL[s]["zpe"] for s in L); a = np.array([side(r["right"])-side(r["left"]) for r in SEL]); b = np.array([sum(c*SP[n][k] for n, c in r) for r, _ in U]); out[k] = a, b
    right, e1, e2 = np.mean(np.sign(a) == np.sign(y1)), np.median(abs(a-y1)), np.median(abs(b-y2)); print(f"{k}: energy given off: direction right {right:.0%}, median error {e1:.1f} kJ/mol, {'PASS' if right >= .9 and e1 <= 20 else 'FAIL'} | hump: median error {e2:.1f} kJ/mol, {'PASS' if e2 <= 20 else 'FAIL'}")
print("always guessing the middle hump:", round(float(np.median(abs(y2-np.median(y2)))), 1), "| left out:", [s for s in MOL if not MOL[s]["ok"]])
for f, L, y, j in (("energy_test.csv", [[r["kind"], r["text"]] for r in SEL], y1, 0), ("hump_test.csv", [["hump", " + ".join(n for n, c in r if c < 0)+" -> "+" ".join(n for n, c in r if c > 0)] for r, _ in U], y2, 1)):
    with open(os.path.join(DATA, f), "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["kind", "reaction", "published_kJ"]+[k+"_method_kJ" for k in out])
        for i, l in enumerate(L): w.writerow(l+[round(float(y[i]), 1)]+[round(float(v[j][i]), 1) for v in out.values()])
