"""3D pictures for the small molecules whose angles were measured (NIST CCCBDB). Those tables give angles only, so the shape is calculated and then checked against them.

  pip install rdkit tblite ase chemicals
  python cards/build_small.py             writes data/small_shapes.json and data/small_shapes.csv

Which atoms join: the chemicals package, by CAS number, or data/small_smiles.txt (typed by hand) where that has none or the wrong formula.
Shape: GFN2-xTB. Rule set before running: a picture is shown only if every measured angle is within 8 degrees of the picture's.
Three-atom molecules are bent to the measured angle itself, so for them only the bond lengths are calculated.
"""
import json, os, re, sys
from collections import Counter, defaultdict
import numpy as np, pandas as pd
from chemicals.identifiers import search_chemical
from rdkit import Chem, RDLogger; from rdkit.Chem import AllChem
from ase import Atoms; from ase.data import covalent_radii as CR; from ase.optimize import LBFGS; from tblite.ase import TBLite
from build_crystals import composition
RDLogger.DisableLog("rdApp.*"); HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data"); LIMIT = 8
mol = pd.read_csv(os.path.join(OUT, "molecules.csv")); ang = pd.read_csv(os.path.join(OUT, "angles.csv")); ang = ang[ang.check.isna()]
hand = dict(l.strip().split("|")[:2] for l in open(os.path.join(OUT, "small_smiles.txt"), encoding="utf-8") if "|" in l and l[0] != "#")
def count(f): return {k: int(v) for k, v in composition(f).items()}
def smiles(id):
    if id in hand: return hand[id], "typed by hand"
    s = str(id)[2:]; s = f"{s[:-3]}-{s[-3:-1]}-{s[-1]}"
    try: c = search_chemical(s)
    except Exception: return None, "not in the list"
    return (c.smiles, "chemicals package") if c.CASs == s and c.smiles else (None, "not in the list")
def build(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:       # more bonds than the usual count, like chlorine trifluoride
        m = Chem.MolFromSmiles(smi, sanitize=False)
        if m is None: return None
        for a in m.GetAtoms(): a.SetNoImplicit(True)
        m.UpdatePropertyCache(strict=False); Chem.FastFindRings(m); return m
    return Chem.AddHs(m)
def loose(m):       # double bonds with no side given
    Chem.FindPotentialStereoBonds(m); return any(b.GetStereo() == Chem.BondStereo.STEREOANY for b in m.GetBonds())
def settle(E, X, spin):
    a = Atoms(E, X); a.calc = TBLite(method="GFN2-xTB", verbosity=0, multiplicity=spin+1); ok = LBFGS(a, logfile=None).run(fmax=.02, steps=600)
    return a.get_chemical_symbols(), a.get_positions(), bool(ok), float(a.get_potential_energy()), a.numbers
def star(m, j, spin):       # one middle atom: start from ten random even spreads and keep the lowest energy
    E = [x.GetSymbol() for x in m.GetAtoms()]; Z = [x.GetAtomicNum() for x in m.GetAtoms()]; rng = np.random.default_rng(7); best = None
    for _ in range(10):
        U = rng.normal(size=(len(E), 3)); U /= np.linalg.norm(U, axis=1)[:, None]
        for _ in range(200):
            v = U[:, None]-U[None]; l = np.linalg.norm(v, axis=2)+1e-6; F = v/l[..., None]**3; F[j] = 0; F[:, j] = 0; U = U+.05*F.sum(1); U /= np.linalg.norm(U, axis=1)[:, None]
        U = U+rng.normal(size=U.shape)*.15; X = np.array([U[i]*(CR[Z[i]]+CR[Z[j]]) for i in range(len(E))]); X[j] = 0
        try: q = settle(E, X, spin)
        except Exception: continue
        if q[2] and (best is None or q[3] < best[3]): best = q
    return best
def bent(m, j, t, spin):    # three atoms: start at the measured bend
    Z = [x.GetAtomicNum() for x in m.GetAtoms()]; a, b = [i for i in range(3) if i != j]; X = np.zeros((3, 3)); X[a] = [CR[Z[a]]+CR[Z[j]], 0, 0]; l = CR[Z[b]]+CR[Z[j]]; X[b] = [l*np.cos(t), l*np.sin(t), 0]; return settle([x.GetSymbol() for x in m.GetAtoms()], X, spin)
def relax(m, spin):
    ids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=7)) or list(AllChem.EmbedMultipleConfs(m, 4, randomSeed=7, useRandomCoords=True))
    if not ids: return None
    best = ids[0]
    if AllChem.MMFFHasAllMoleculeParams(m): best = ids[int(np.argmin([x[1] for x in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)]))]
    return settle([x.GetSymbol() for x in m.GetAtoms()], m.GetConformer(best).GetPositions(), spin)
def fits(E, X, B, rows):
    """For each measured angle, the picture's closest angle of the same kind."""
    nb = defaultdict(set); [(nb[a].add(b), nb[b].add(a)) for a, b in B]; o = []
    for r in rows:
        q = [np.degrees(np.arccos(np.clip(np.dot(u := X[i]-X[j], v := X[k]-X[j])/np.linalg.norm(u)/np.linalg.norm(v), -1, 1))) for j in nb if E[j] == r.b for i in nb[j] for k in nb[j] if i != k and E[i] == r.a and E[k] == r.c]
        o.append(None if not q else round(float(min((x-r.angle_deg for x in q), key=abs)), 2))
    return o
if __name__ == "__main__":
    S, log = {}, []
    for r in mol.itertuples():
        id = r.card_id; rows = list(ang[ang.casno.astype(str) == str(id)[2:]].itertuples()); smi, how = smiles(id); why = ""; miss = []
        try:
            m = build(smi) if smi else None
            if m is None: why = "no structure listed"
            elif Counter(a.GetSymbol() for a in m.GetAtoms()) != Counter(count(r.formula)): why = "listed structure has the wrong formula"
            elif loose(m): why = "structure does not say which side"
            else:
                rad = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()); e = sum(a.GetAtomicNum() for a in m.GetAtoms()); got = []; mid = [a.GetIdx() for a in m.GetAtoms() if a.GetDegree() == m.GetNumAtoms()-1 == m.GetNumBonds()]
                for s in ([0, 2] if rad == 2 else [e % 2]):
                    q = bent(m, mid[0], np.radians(rows[0].angle_deg), s) if len(mid) == 1 and m.GetNumAtoms() == 3 and len(rows) == 1 else star(m, mid[0], s) if len(mid) == 1 and m.GetNumAtoms() > 3 else relax(Chem.Mol(m), s)
                    if q: got.append((q, s))
                if not got: why = "no starting shape"
                else:
                    (E, X, ok, _, Z), s = min(got, key=lambda g: g[0][3]); B = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in m.GetBonds()]; D = np.linalg.norm(X[:, None]-X, axis=2); R = CR[Z][:, None]+CR[Z]
                    joined = {tuple(sorted(b)) for b in B}; broke = any(D[a, b] > 1.35*R[a, b] for a, b in joined); extra = any(D[i, j] < 1.12*R[i, j] for i in range(len(E)) for j in range(i) if (j, i) not in joined and len(E) > 3)
                    if not ok: why = "did not settle"
                    elif broke or extra: why = "bonds changed while it settled"
                    else:
                        miss = fits(E, X, B, rows); set_ = False
                        if len(E) == 3 and len(B) == 2 and len(rows) == 1 and miss[0] is not None and abs(miss[0]) <= 30:
                            j = next(i for i in range(3) if sum(i in b for b in B) == 2); a, b = [i for i in range(3) if i != j]; t = np.radians(rows[0].angle_deg); la, lb = D[a, j], D[b, j]; X = np.zeros((3, 3)); X[a] = [la, 0, 0]; X[b] = [lb*np.cos(t), lb*np.sin(t), 0]; set_ = True
                        known = [abs(v) for v in miss if v is not None]
                        if not set_ and not known: why = "nothing measured to check it with"
                        elif not set_ and max(known) > LIMIT: why = f"off by {max(known):.1f} degrees"
                        else: X = X-X.mean(0); S[id] = dict(smiles=smi, elements=E, xyz=np.round(X, 3).tolist(), bonds=B, exact=set_, off=None if set_ else round(max(known), 1), checked=len(known), of=len(rows))
        except Exception as x: why = f"stopped: {type(x).__name__} {x}"[:90]
        log.append(dict(card_id=id, name=r.name, formula=r.formula, bonds_smiles=smi or "", bonds_from=how, picture="yes" if id in S else "no", why_not=why, measured_angles=len(rows), calculated_minus_measured_deg=";".join("" if v is None else str(v) for v in miss)))
        if len(log) % 75 == 0: print(len(log), len(S), flush=True)
    json.dump(S, open(os.path.join(OUT, "small_shapes.json"), "w"), separators=(",", ":")); L = pd.DataFrame(log); L.to_csv(os.path.join(OUT, "small_shapes.csv"), index=False, lineterminator="\n")
    print(len(S), "pictures of", len(L)); print(L[L.picture == "no"][["card_id", "name", "formula", "bonds_smiles", "why_not"]].to_string())
    o = [v["off"] for v in S.values() if v["off"] is not None]; print("three-atom, bent to the measured angle:", sum(v["exact"] for v in S.values()), "| others, biggest miss per molecule: median", np.median(o), "90%", np.percentile(o, 90))
