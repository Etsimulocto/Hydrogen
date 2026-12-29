"""Do the bends at oxygen and fluorine sort the magnets? Reads MAGNDATA .mcif files (Bilbao Crystallographic Server, cite Gallego et al. 2016, J. Appl. Cryst. 49, 1750).

The files are not in this repo: single entries can be downloaded from https://cryst.ehu.es/magndata, the whole set only with an academic account there.
bridges(path) gives every metal - anion - metal bridge: angle, cosine between the two moments, the anion. Bonds use the map's rule: within 1.2 x the nearest anion and 1.35 x summed radii.
"""
import itertools, json, math, os, sys
import gemmi, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_crystals import RAD, SHIFT, composition, operation
PULLERS = {"F", "O", "N", "Cl", "Br", "I", "S", "Se", "Te"}; METAL = {"Cr", "Mn", "Fe", "Co", "Ni", "Cu"}
num = lambda s: gemmi.cif.as_number(s) if s not in (None, "", "?", ".") else math.nan
def column(b, *names):
    for n in names:
        c = [gemmi.cif.as_string(x) for x in b.find_values(n)]
        if c: return c
    return []
def load(path):
    b = gemmi.cif.read(path).sole_block(); q = lambda k: num(b.find_value(k)); a, bb, c = (q("_cell_length_"+k) for k in "abc"); al, be, ga = (math.radians(q("_cell_angle_"+k)) for k in ("alpha", "beta", "gamma"))
    cx = math.cos(be); cy = (math.cos(al)-math.cos(be)*math.cos(ga))/math.sin(ga); L = np.array([[a, 0, 0], [bb*math.cos(ga), bb*math.sin(ga), 0], [c*cx, c*cy, c*math.sqrt(max(0, 1-cx*cx-cy*cy))]]); ln = np.array([a, bb, c])
    ops = column(b, "_space_group_symop_magn_operation.xyz", "_space_group_symop.magn_operation_xyz", "_space_group_symop_magn_operation_xyz"); cen = column(b, "_space_group_symop_magn_centering.xyz", "_space_group_symop.magn_centering_xyz", "_space_group_symop_magn_centering_xyz") or ["x,y,z,+1"]
    if not ops: raise ValueError("no magnetic symmetry list (wave-like magnet)")
    if b.find_values("_atom_site_moment_Fourier.atom_site_label") or b.find_values("_atom_site_moment_Fourier_atom_site_label"): raise ValueError("wave-like magnet")
    cut = lambda t: (operation(",".join(t.split(",")[:3])), int(float(t.split(",")[3]))); G = []
    for (R, s), h in map(cut, ops):
        for (_, s2), h2 in map(cut, cen): G.append((R, s+s2, h*h2))
    lab = column(b, "_atom_site_label"); typ = column(b, "_atom_site_type_symbol") or lab; X = np.array([[num(v) for v in column(b, "_atom_site_fract_"+k)] for k in "xyz"]).T
    ml = column(b, "_atom_site_moment.label", "_atom_site_moment_label"); mv = np.array([[num(v) for v in column(b, "_atom_site_moment.crystalaxis_"+k, "_atom_site_moment_crystalaxis_"+k)] for k in "xyz"]).T; mom = dict(zip(ml, mv))
    E, P, M = [], [], []
    for l, t, x in zip(lab, typ, X):
        e = "".join(ch for ch in t if ch.isalpha())[:2].capitalize(); e = e if e in RAD else e[:1]; e = "H" if e == "D" else e; m = mom.get(l, np.zeros(3))/ln; got = []
        for R, s, h in G:
            y = (R@x+s) % 1
            if any(np.linalg.norm(((y-z+.5) % 1-.5)@L) < .1 for z in got): continue
            got.append(y); E.append(e); P.append(y); M.append((h*round(np.linalg.det(R))*(R@m))@L)      # moments are axial vectors
    return np.array(E), np.array(P), np.array(M), L, q("_transition_temperature")
BV = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "bond_valence.json")))      # O'Keeffe and Brese 1991, as packaged in pymatgen
FULL = dict(Cr=6, Mn=7, Fe=8, Co=9, Ni=10, Cu=11)                        # outer electrons of the bare metal atom
CHARGE = {**{e: [1] for e in "Li Na K Rb Cs Ag H D".split()}, **{e: [2] for e in "Be Mg Ca Sr Ba Zn Cd Pb".split()}, **{e: [3] for e in "Sc Y La Lu Al Ga In B Bi".split()}, **{e: [4] for e in "Si Ge Sn Ti Zr Hf".split()},
    "P": [5], "Nb": [5], "Ta": [5], "W": [6], "As": [5, 3], "Sb": [5, 3], "Te": [4, 6], "Se": [4, 6, -2], "S": [6, 4, -2], "C": [4, 3, 2], "N": [-3, 5], "Tl": [1, 3], "Cl": [-1], "O": [-2], "F": [-1]}
def strength(a, b, d):
    """Bond valence: how many electrons' worth of bond a length d means."""
    (r, c), (q, e) = BV[a], BV[b]; return math.exp((r+q-r*q*(math.sqrt(c)-math.sqrt(e))**2/(c*r+e*q)-d)/.37)
def charges(formula, metal, sums):
    """Charge of each metal site. The recipe's total must balance; among the allowed charges for the other elements, take the one closest to what the bond lengths say. Uneven totals are shared by bond strength."""
    p = composition(formula); mean = float(np.mean(sums)); best = None
    for t in itertools.product(*[CHARGE[e] for e in p if e != metal]):
        q = -sum(c*p[e] for c, e in zip(t, [e for e in p if e != metal]))/p[metal]
        if 1 <= q <= 5 and (best is None or abs(q-mean) < abs(best-mean)): best = q
    if best is None: return None
    if abs(best-round(best)) < .02: return [int(round(best))]*len(sums)
    lo = math.floor(best); hi = lo+1; o = np.argsort(np.argsort(-np.asarray(sums), kind="stable"), kind="stable"); return [hi if k < round((best-lo)*len(sums)) else lo for k in o]
def bridges(path, formula=None):
    E, P, M, L, T = load(path); n = len(E)
    if n > 1500: raise ValueError("cell too large")
    A = (P[None]+SHIFT[:, None]).reshape(-1, 3)@L; Ea = np.tile(E, 27); id_ = np.tile(np.arange(n), 27); C = P@L; size = np.linalg.norm(M, axis=1); an = np.isin(Ea, list(PULLERS)); reach, vs, el = {}, {}, {}
    for i in np.where(np.isin(E, list(METAL)))[0]:
        d = np.linalg.norm(A-C[i], axis=1); lim = np.array([1.35*(RAD[E[i]]+RAD.get(e, 1.5)) for e in Ea]); ok = an & (d > .3) & (d < lim)
        if ok.any(): reach[i] = 1.2*d[ok].min()
        if formula and ok.any(): near = an & (d > .3) & (d < 3.2); vs[i] = sum(strength(str(E[i]), str(e), x) for e, x in zip(Ea[near], d[near]))
    if formula and vs:
        at = sorted(vs); m = str(E[at[0]]); c = charges(formula, m, [vs[i] for i in at]); el = {i: FULL[m]-q for i, q in zip(at, c)} if c else {}
    out = []; isM = np.isin(Ea, list(METAL)); far = np.array([min(reach.get(k, 0), 1.35*(RAD[E[k]]+.7)) for k in id_])
    for x in np.where(np.isin(E, ["O", "F"]))[0]:
        v = A-C[x]; d = np.linalg.norm(v, axis=1); k = np.where(isM & (d > .3) & (d <= far))[0]
        for a in range(len(k)):
            for b in range(a):
                i, j = id_[k[a]], id_[k[b]]
                if min(size[i], size[j]) < .3: continue
                out.append((E[x], float(np.degrees(np.arccos(np.clip(v[k[a]]@v[k[b]]/d[k[a]]/d[k[b]], -1, 1)))), float(M[i]@M[j]/size[i]/size[j]), float(d[k[a]]+d[k[b]]), el.get(i), el.get(j)))
    return out, T
