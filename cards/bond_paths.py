"""Watch a corner bend while a bond forms. Writes data/bond_paths.json.

The new partner is held at each distance and everything else relaxes (GFN2-xTB). Each angle at the corner
counts by how real both of its bonds are (calculated bond order, capped at 1), so a new neighbor fades in by itself.
"""
import json, os
import numpy as np
from ase import Atoms; from ase.constraints import FixBondLength; from ase.optimize import LBFGS; from tblite.ase import TBLite; from tblite.interface import Calculator
H = os.path.dirname(os.path.abspath(__file__))
def run(name, note, sym, X, c, new, dists, charge=0):
    a = Atoms(sym, X); out = []
    for d in dists:
        a.set_constraint(); v = a.positions[new]-a.positions[c]; mv = [i for i in range(len(a)) if i >= new]; a.positions[mv] += v/np.linalg.norm(v)*(d-np.linalg.norm(v))
        a.set_constraint(FixBondLength(c, new)); a.calc = TBLite(method="GFN2-xTB", verbosity=0, charge=charge); LBFGS(a, logfile=None).run(fmax=.03, steps=400)
        q = Calculator("GFN2-xTB", a.numbers, a.positions/.529177, charge=charge); q.set("verbosity", 0); r = q.singlepoint(); B = np.array(r.get("bond-orders")); B = B[..., 0] if B.ndim == 3 else B
        n = [i for i in range(len(a)) if i != c and B[c, i] > .02]; ang, w = [], []
        for i in range(len(n)):
            for j in range(i):
                u, v = a.positions[n[i]]-a.positions[c], a.positions[n[j]]-a.positions[c]; ang.append(float(np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v), -1, 1))))); w.append(float(min(1, B[c, n[i]])*min(1, B[c, n[j]])))
        old = [x for x, (i, j) in zip(ang, [(n[i], n[j]) for i in range(len(n)) for j in range(i)]) if new not in (i, j)]
        out.append(dict(distance_A=round(d, 2), bond=round(float(B[c, new]), 2), energy_kJ=float(r.get("energy")*2625.5), old_angle=round(float(np.mean(old)), 1), angles=np.round(ang, 1).tolist(), weights=np.round(w, 3).tolist()))
        print(name, out[-1]["distance_A"], "bond", out[-1]["bond"], "angle", out[-1]["old_angle"], round(out[-1]["energy_kJ"]-out[0]["energy_kJ"]))
    return dict(name=name, note=note, steps=out)
r3 = np.sqrt(3)/2; D = [3.6, 3.2, 2.9, 2.7, 2.5, 2.35, 2.2, 2.1, 2.0, 1.9, 1.8, 1.7]
P = [run("Boron trifluoride meets ammonia", "The flat boron corner gets pushed into a tent as nitrogen moves in.", "BF3NH3", [[0, 0, 0], [1.31, 0, 0], [-.655, 1.31*r3, 0], [-.655, -1.31*r3, 0], [0, 0, 3.6], [.94, 0, 3.98], [-.47, .81, 3.98], [-.47, -.81, 3.98]], 0, 4, D),
     run("Carbon dioxide turns to baking soda", "Straight carbon dioxide bends as hydroxide lands on it. The result, bicarbonate, is half of baking soda.", "CO2OH", [[0, 0, 0], [1.16, .05, 0], [-1.16, .05, 0], [0, -3.4, 0], [.3, -4.3, 0]], 0, 3, [3.4, 3.0, 2.7, 2.5, 2.3, 2.15, 2.0, 1.85, 1.7, 1.58, 1.48, 1.43], -1)]
json.dump(P, open(os.path.join(H, "data", "bond_paths.json"), "w"), separators=(",", ":"))
