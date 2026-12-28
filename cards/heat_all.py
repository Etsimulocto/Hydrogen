"""How things shake and when they let go, for the "Heat everything" view.

Wobble = how far atoms sit from their average spot: square root of the average measured displacement (U) in the crystal's own study.
Letting go: elements from their melting and boiling points, crystals from data/crystal_heat.csv (typed in by hand, rounded, not individually sourced),
molecules from their weakest bond, k = 1e13 exp(-D/RT) = 1/s with rounded average bond energies.
"""
import csv, math, os, re, json
from base64 import b64decode
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def _num(s):
    if s in (None, "", "0"): return np.zeros(0)
    try: return np.frombuffer(b64decode(s), dtype="<i4")/4e6
    except Exception: return np.zeros(0)
def wobble(db, cid):
    """Typical atom displacement in Å, or None. Prefers whichever form covers more atoms; drops zero, negative and absurd values."""
    r = db.execute("select atoms_u_iso, atoms_aniso_u11, atoms_aniso_u22, atoms_aniso_u33 from cif where id=?", (cid,)).fetchone()
    a = _num(r[0]); u = [_num(x) for x in r[1:]]; b = (u[0]+u[1]+u[2])/3 if len(u[0]) and len({len(x) for x in u}) == 1 else np.zeros(0)
    a, b = [x[(x > 5e-4) & (x < .2)] for x in (a, b)]; x = a if len(a) >= len(b) else b
    return float(np.sqrt(x.mean())) if len(x) else None
LIMIT = {r["mineral"]: (int(r["lets_go_K"]), r["what"]) for r in csv.DictReader(open(os.path.join(HERE, "data", "crystal_heat.csv"), encoding="utf-8"))}
# Average bond energies, kJ/mol, rounded textbook values: single, double, triple, aromatic
BE = {k: dict(zip(("single", "double", "triple", "aromatic"), v)) for k, v in {
 "C-H": (413,), "H-N": (391,), "H-O": (463,), "H-S": (363,), "H-P": (322,), "H-Si": (318,), "B-H": (389,), "Ge-H": (288,), "C-C": (347, 614, 839, 518), "C-N": (305, 615, 891, 460), "C-O": (358, 745, 1072, 460),
 "C-F": (485,), "C-Cl": (339,), "Br-C": (276,), "C-I": (240,), "C-S": (272, 573, None, 420), "C-Si": (301,), "C-P": (264,), "B-C": (356,), "N-N": (163, 418, 945, 350), "N-O": (201, 607, None, 350), "F-N": (272,), "Cl-N": (200,),
 "O-O": (146, 498), "F-O": (190,), "Cl-O": (203,), "O-Si": (452,), "O-P": (335, 544), "O-S": (265, 523), "B-O": (536,), "F-S": (327,), "F-P": (490,), "F-Si": (565,), "B-F": (613,), "Cl-S": (253,), "Cl-P": (326,), "Cl-Si": (381,),
 "B-Cl": (456,), "S-S": (266,), "F-Xe": (130,), "F-Kr": (50,), "Cl-F": (253,), "Br-P": (264,), "B-B": (293,), "Si-Si": (222,), "Cl-Ge": (349,), "B-Br": (377,), "Br-Si": (310,), "Br-F": (237,)}.items()}

apart = lambda d: round(d/(0.008314*29.93))
def snaps(smiles):
    """Heat where the weakest bond of a drawn molecule breaks, or None if a bond type has no energy in the table."""
    from rdkit import Chem
    e = []
    for q in Chem.MolFromSmiles(smiles).GetBonds():
        o = str(q.GetBondType()).lower(); v = BE.get("-".join(sorted((q.GetBeginAtom().GetSymbol(), q.GetEndAtom().GetSymbol()))), {}).get(o)
        if v is None: return None
        e.append(v)
    return apart(min(e)) if e else None
