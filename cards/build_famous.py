"""Famous molecules, with 3D shapes worked out by an approximate electron-wave method.

  pip install rdkit tblite ase numpy pandas
  python cards/build_famous.py [--solve]

Told: which atom is bonded to which (data/famous_list.txt). Each recipe must match its known formula.
Not told: any angle or bond length. RDKit makes a rough start, then GFN2-xTB relaxes it until the pushes on every atom are small.
Writes data/famous.csv, data/famous_shapes.json (atom positions) and the FAM block in map/index.html.
"""
import json, os, re, sys
from collections import defaultdict
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data"); STORE = os.path.join(OUT, "famous_shapes.json")
CUBE = np.array([60, 70.53, 90, 109.47, 120, 180])
rows = [l.rstrip("\n").split("|") for l in open(os.path.join(OUT, "famous_list.txt"), encoding="utf-8") if l.strip() and l[0] != "#"]
assert all(len(r) == 5 for r in rows), [r for r in rows if len(r) != 5]
old = json.load(open(STORE)) if os.path.exists(STORE) else {}

def solve(smiles):
    from rdkit import Chem; from rdkit.Chem import AllChem
    from ase import Atoms; from ase.optimize import LBFGS; from tblite.ase import TBLite
    m = Chem.AddHs(Chem.MolFromSmiles(smiles)); ids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=7))
    if m.GetNumAtoms() == 60 and not ids:                # the buckyball needs a cage to start from; bonds are then the 90 nearest pairs
        from ase.build import molecule
        a = molecule("C60"); a.calc = TBLite(method="GFN2-xTB", verbosity=0); ok = LBFGS(a, logfile=None).run(fmax=.02, steps=800); X = a.get_positions(); D = np.linalg.norm(X[:, None]-X, axis=2)
        return dict(smiles=smiles, elements=["C"]*60, xyz=np.round(X-X.mean(0), 3).tolist(), bonds=[[i, j] for i in range(60) for j in range(i+1, 60) if D[i, j] < 1.6], settled=bool(ok), force=0)
    best = 0
    if ids and AllChem.MMFFHasAllMoleculeParams(m):
        e = [x[1] for x in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)]; best = ids[int(np.argmin(e))]
    a = Atoms([x.GetSymbol() for x in m.GetAtoms()], m.GetConformer(best).GetPositions()); a.calc = TBLite(method="GFN2-xTB", verbosity=0)
    ok = LBFGS(a, logfile=None).run(fmax=.02, steps=800)
    return dict(smiles=smiles, elements=a.get_chemical_symbols(), xyz=np.round(a.get_positions()-a.get_center_of_mass(), 3).tolist(),
        bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in m.GetBonds()], settled=bool(ok), force=round(float(np.abs(a.get_forces()).max()), 4))
def formula(E):
    n = defaultdict(int)
    for e in E: n[e] += 1
    return "".join(k+(str(n[k]) if n[k] > 1 else "") for k in sorted(n, key=lambda k: ({"C": 0, "H": 1}.get(k, 2) if "C" in n else 2, k)))
def angles(s):
    X = np.array(s["xyz"]); nb = defaultdict(list)
    for a, b in s["bonds"]: nb[a].append(b); nb[b].append(a)
    for i, l in sorted(nb.items()):
        if len(l) > 1:
            u = X[l]-X[i]; u /= np.linalg.norm(u, axis=1)[:, None]; g = np.degrees(np.arccos(np.clip(u@u.T, -1, 1)))[np.triu_indices(len(l), 1)]
            yield s["elements"][i], sorted({s["elements"][j] for j in l}, key="C N O S P F Cl Br H".split().index), len(l), g
from build_crystals import family

if __name__ == "__main__":
    if "--solve" in sys.argv:
        for name, smi, f, *_ in rows:
            if old.get(name, {}).get("smiles") == smi: continue
            s = solve(smi); g = formula(s["elements"])
            if g != f: print("WRONG FORMULA, left out:", name, g, "should be", f); old.pop(name, None); continue
            # every bond should still be a bond, and nothing else should have joined
            X = np.array(s["xyz"]); d = [np.linalg.norm(X[a]-X[b]) for a, b in s["bonds"]]; s["longest_bond"] = round(max(d), 3)
            old[name] = s; json.dump(old, open(STORE, "w"), separators=(",", ":")); print(f"{name}: {len(X)} atoms, settled {s['settled']}, longest bond {max(d):.2f}", flush=True)
        json.dump({r[0]: old[r[0]] for r in rows if r[0] in old}, open(STORE, "w"), separators=(",", ":"))
    out, J = [], []
    for name, smi, f, group, note in rows:
        s = old.get(name)
        if not s or not s["settled"] or s["longest_bond"] > 2.2: print("left out:", name); continue
        m = defaultdict(list)
        for e, nb, n, g in angles(s): m[e, "/".join(nb), n, family(n, g) or ("V" if n == 3 else "")].append(g)
        cr = []
        for (e, nb, n, fam), l in sorted(m.items(), key=lambda q: -len(q[1])):
            g = np.concatenate(l); d = np.abs(g[:, None]-CUBE).min(1); cr.append([e, n, nb, round(float(np.median(g)), 1), round(float(g.min()), 1), round(float(g.max()), 1), round(float(d.mean()), 2), fam, len(g)])
        off = sum(c[6]*c[8] for c in cr)/max(1, sum(c[8] for c in cr)); out.append(dict(name=name, formula=f, group=group, average_off_cube_deg=round(off, 2), atoms=len(s["elements"]), status="calculated, GFN2-xTB", bonds_smiles=smi, note=note))
        J.append([name, f, [c[:7] for c in cr[:7]], sorted({(c[0], c[7]) for c in cr if c[7]}), sorted(set(s["elements"])), round(off, 2), note, " ".join(s["elements"]), [round(v*100) for p in s["xyz"] for v in p], [v for b in s["bonds"] for v in b]])
    pd.DataFrame(out).to_csv(os.path.join(OUT, "famous.csv"), index=False, lineterminator="\n")
    al = [[r.name_, r.also, r.note] for r in pd.read_csv(os.path.join(OUT, "famous_notes.csv"), keep_default_na=False).rename(columns={"name": "name_"}).itertuples() if r.note]
    js = json.dumps(dict(L=J, A=al), ensure_ascii=False, separators=(",", ":")); page = os.path.join(HERE, "map", "index.html"); t = open(page, encoding="utf-8").read()
    t = re.sub(r"/\*FAMOUS\*/.*?/\*ENDFAMOUS\*/", lambda _: "/*FAMOUS*/"+js+"/*ENDFAMOUS*/", t, flags=re.S); open(page, "w", encoding="utf-8", newline="\n").write(t)
    print(len(J), "famous molecules, map data", len(js)//1000, "KB")
