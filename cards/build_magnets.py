"""Places the sampled magnets on the map: writes data/magnets.json. python cards/build_magnets.py FOLDER (holds sample.json, sample2.json and the .mcif files)."""
import json, os, re, sys
from collections import Counter, defaultdict
from fractions import Fraction
import gemmi, numpy as np
from build_crystals import corners, operation, OUT
from fair_test import blueprint, pack
from mag_test import METAL, bridges, column
AX = json.load(open(os.path.join(OUT, "axes.json"))); A, M = np.array(AX["axes"]), np.array(AX["mean"])
def aim(b): v = ((b-M)@A.T*AX["scale"]-AX["median"])/np.array(AX["spread"]); return v/np.linalg.norm(v)
def text(R, s):
    o = []
    for i in range(3):
        f = Fraction(float(s[i])).limit_denominator(24) % 1; o.append("".join(("+" if R[i, j] > 0 else "-")+"xyz"[j] for j in range(3) if abs(R[i, j]) > .5)+(f"+{f.numerator}/{f.denominator}" if f else ""))
    return ",".join(o)
def where(path, name):
    b = gemmi.cif.read(path).sole_block(); lab = column(b, "_atom_site_label"); typ = column(b, "_atom_site_type_symbol") or lab; n = Counter(); L = []; el = [re.match(r"[A-Z][a-z]?", t.capitalize() if len(t) < 3 else t)[0] for t in typ]; el = ["H" if e == "D" else e for e in el]
    for e in el: n[e] += 1; L.append(e+str(n[e]))
    cen = column(b, "_space_group_symop_magn_centering.xyz", "_space_group_symop.magn_centering_xyz") or ["x,y,z,+1"]; cut = lambda t: operation(",".join(t.split(",")[:3])); ops = [text(R, s+cut(c)[1]) for R, s in map(cut, column(b, "_space_group_symop_magn_operation.xyz", "_space_group_symop.magn_operation_xyz")) for c in cen]
    v = lambda k: gemmi.cif.as_number(b.find_value(k)); occ = [gemmi.cif.as_number(x) for x in (column(b, "_atom_site_occupancy") or ["1"]*len(L))]
    row = dict(name=name, atoms_sites=json.dumps(L), symmetry_xyz=json.dumps(ops), **{k: v("_cell_length_"+k) for k in "abc"}, **{k: v("_cell_angle_"+k) for k in ("alpha", "beta", "gamma")}, atoms_occupancy=pack([1 if x != x else x for x in occ]), **{"atoms_"+k: pack([gemmi.cif.as_number(x) for x in column(b, "_atom_site_fract_"+k)]) for k in "xyz"})
    r = corners(row, {e: 1 for e in el}, True)[0]; return None if not r else aim(blueprint([x[3] for x in r]))
J = []
for s in ("sample.json", "sample2.json"):
    for f, k in json.load(open(os.path.join(sys.argv[1], s))):
        p = os.path.join(sys.argv[1], k+".mcif")
        try: o, T = bridges(p, f)
        except Exception as e: print("left out", f, str(e)[:60]); continue
        if not o: continue
        try: d = where(p, f)
        except Exception as e: d = None; print("no place", f, str(e)[:60])
        if d is None: continue
        G = defaultdict(list)
        for x in o: G["same" if x[2] > .5 else "opposite" if x[2] < -.5 else "tilted"].append(x[1])
        el = Counter(e for x in o for e in x[4:6] if e is not None)
        J.append(dict(f=f, k=k, d=np.round(d, 4).tolist(), share={a: round(len(v)/len(o), 2) for a, v in G.items()}, bend={a: round(float(np.mean(v))) for a, v in G.items()}, T=None if T != T else round(float(T), 1), e=sorted(el), metal=next(m for m in METAL if re.search(m+r"(?![a-z])", f))))
json.dump(J, open(os.path.join(OUT, "magnets.json"), "w"), separators=(",", ":")); print(len(J), "magnets placed")
