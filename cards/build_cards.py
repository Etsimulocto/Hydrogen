"""Build the God's Palette info cards.

  python cards/build_cards.py ELEMENTS7.1_export/csv SpiralFieldMap_v2/data/angles_cccbdb.csv

Needs pandas and mendeleev (pip install pandas mendeleev). Writes cards/data/*.csv
and refreshes the card data inside cards/map/index.html.
"""
import json, os, re, sys
from collections import defaultdict
import pandas as pd
from mendeleev.fetch import fetch_table

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data")
src, angle_file = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
E7 = lambda n: pd.read_csv(os.path.join(src, n+".csv"))
el, ch, cf, nu, ph, st, sf, mg = map(E7, "elements chemical_properties electron_configurations nuclear_properties phase_transitions stability_decay sfm_classifications magnetic_properties".split())
wave = pd.read_csv(os.path.join(HERE, "wave", "root_wave_reference.csv"))
mv = fetch_table("elements").sort_values("atomic_number").reset_index(drop=True)
NG = [0, 2, 10, 18, 36, 54, 86, 118]

def step(z):
    """Place on Reynolds' wave: 16 steps per full swing, 0/8/16 are the zero crossings."""
    if z == 1: return 15
    p = next(i for i, v in enumerate(NG) if v >= z); i = z-NG[p-1]
    if p == 1: return 16
    if p == 2: return i
    if p == 3: return 8+i
    if 58 <= z <= 71 or 90 <= z <= 103: return None       # side loop
    if p > 5 and i > 3: i -= 14
    return i if i < 8 else 8+(i-9)*.5 if i < 11 else i-2
def side(k):
    if k is None: return None
    k %= 16
    return k if k <= 4 else 8-k if k <= 12 else k-16

# ---- bonding angles: keep measured rows only
a = pd.read_csv(angle_file, keep_default_na=False)
a = a[~a.status.isin(["assumed_value", "non_element_symbol", "ion"]) & ~a.comment.str.contains("fixed|assumed", case=False)].copy()
a["check"] = a.angle_deg.lt(40).map({True: "suspiciously small, check source", False: ""})
a["bonds"] = ["-".join(sorted(x)) for x in zip(a.bond_ab, a.bond_bc)]
CUBE = [60, 70.53, 90, 109.47, 120, 180]   # angles between a cube's like directions (corners, edges, faces)
a["cube_angle"] = [min(CUBE, key=lambda c: abs(c-min(v, 180))) for v in a.angle_deg]
a["off_by_deg"] = (a.angle_deg.clip(upper=180)-a.cube_angle).round(2)
good = a[a.check == ""]
def family(t): return "line" if t >= 170 else "flat" if t >= 114 else "tetrahedron" if t >= 107.5 else "bent" if t >= 97 else "tight"
Z = dict(zip(el.symbol, el.z))
shapes = []
for (b, o), g in good.groupby(["b", "bonds"]):
    m = g.angle_deg.median()
    shapes.append(dict(card_id=f"S-{b}-{o}", band=4, kind="shape", element_id=f"E{Z[b]:03d}", symbol=b, bonds=o, family=family(m), typical_angle_deg=round(m, 2),
        lowest_deg=g.angle_deg.min(), highest_deg=g.angle_deg.max(), measurements=len(g), molecules=g.casno.nunique(), status="measured", source="NIST CCCBDB"))
CRY = {"FCC": ("60;90;120;180", 12), "BCC": ("70.53;109.47;180", 8), "HEX": ("60;90;109.47;120;146.44;180", 12)}
for i, r in el.iterrows():
    k = mv.lattice_structure[i]
    if k == "DIA": ang, n = "109.47", 4
    elif k in CRY and "metal" in r.category_pubchem.lower() and "non" not in r.category_pubchem.lower() and r.symbol not in ("Te",): ang, n = CRY[k]
    elif r.category_pubchem in ("Lanthanide", "Actinide") and k in CRY: ang, n = CRY[k]
    else: continue
    shapes.append(dict(card_id=f"S-{r.symbol}-crystal", band=4, kind="shape", element_id=r.element_id, symbol=r.symbol, bonds="crystal, "+k, family="packed" if n > 4 else "tetrahedron",
        typical_angle_deg=ang, neighbours=n, status="calculated from ideal crystal", source="lattice type: mendeleev package"))
shapes = pd.DataFrame(shapes)

# ---- molecules and what they are made of
def atoms(f):
    f = re.sub(r"[+-]", "", f); stack = [defaultdict(int)]
    for t, n, o, c, m in re.findall(r"([A-Z][a-z]?)(\d*)|(\()|(\))(\d*)", f):
        if t: stack[-1][t] += int(n or 1)
        elif o: stack.append(defaultdict(int))
        elif c and len(stack) > 1:
            for k, v in stack.pop().items(): stack[-1][k] += v*int(m or 1)
    return dict(stack[0])
# Average bond energies, kJ/mol, rounded textbook values: single, double, triple, aromatic
BE = {k: dict(zip(("single", "double", "triple", "aromatic"), v)) for k, v in {
 "C-H": (413,), "H-N": (391,), "H-O": (463,), "H-S": (363,), "H-P": (322,), "H-Si": (318,), "B-H": (389,), "Ge-H": (288,), "C-C": (347, 614, 839, 518), "C-N": (305, 615, 891, 460), "C-O": (358, 745, 1072, 460),
 "C-F": (485,), "C-Cl": (339,), "Br-C": (276,), "C-I": (240,), "C-S": (272, 573, None, 420), "C-Si": (301,), "C-P": (264,), "B-C": (356,), "N-N": (163, 418, 945, 350), "N-O": (201, 607, None, 350), "F-N": (272,), "Cl-N": (200,),
 "O-O": (146, 498), "F-O": (190,), "Cl-O": (203,), "O-Si": (452,), "O-P": (335, 544), "O-S": (265, 523), "B-O": (536,), "F-S": (327,), "F-P": (490,), "F-Si": (565,), "B-F": (613,), "Cl-S": (253,), "Cl-P": (326,), "Cl-Si": (381,),
 "B-Cl": (456,), "S-S": (266,), "F-Xe": (130,), "F-Kr": (50,), "Cl-F": (253,), "Br-P": (264,), "B-B": (293,), "Si-Si": (222,), "Cl-Ge": (349,), "B-Br": (377,), "Br-Si": (310,), "Br-F": (237,)}.items()}
def weakest(g):
    """Weakest bond in the listed angles, or None if any bond type is not in the table."""
    e = [BE.get("-".join(sorted((x, y))), {}).get(o) for q in g.itertuples() for x, y, o in ((q.a, q.b, q.bond_ab), (q.b, q.c, q.bond_bc))]
    return None if None in e else min(e)
# Heat at which that bond breaks about once a second: k = 1e13 exp(-D/RT) = 1/s. Rough: ignores easier routes.
apart = lambda d: None if d is None else round(d/(0.008314*29.93))
mols, links = [], []
for cas, g in good.groupby("casno"):
    f = g.formula.iloc[0]; parts = atoms(f); seen = set(g.a) | set(g.b) | set(g.c)
    ok = seen <= set(parts) and set(parts) <= set(Z)
    mid = f"M-{cas}"
    mols.append(dict(card_id=mid, band=5, kind="molecule", name=g.molecule.iloc[0], formula=f, angles_measured=len(g), status="measured", weakest_bond_kJ=weakest(g), comes_apart_K_rough=apart(weakest(g)), most_off_cube_deg=g.off_by_deg.abs().max(),
        composition_check="ok" if ok else "formula needs a look", source=g.source.iloc[0]))
    for k in sorted(set(parts) if ok else seen & set(Z)): links.append((f"E{Z[k]:03d}", mid, parts.get(k, "") if ok else "", "is part of"))
    for s in sorted({f"S-{b}-{o}" for b, o in zip(g.b, g.bonds)}): links.append((s, mid, "", "is bonded this way in"))
for s in shapes.itertuples(): links.append((s.element_id, s.card_id, "", "bonds as"))

# ---- element cards
cards = []
for i, r in el.iterrows():
    k = step(r.z); s = shapes[shapes.symbol == r.symbol]; c = ch.iloc[i]; p = ph.iloc[i]; t = st.iloc[i]; m = mv.iloc[i]
    top = nu.most_abundant_nuclide_id[i]
    cards.append(dict(card_id=r.element_id, band=3, kind="element", z=r.z, symbol=r.symbol, name=r["name"],
        wave_step=k, wave_side=side(k), wave_shape=r.block, period=r.period, group=r.group, solved_last_wave=wave.last_wave_filled[i], solved_closes=int(wave.all_waves_full[i] and wave.gap_to_next_wave_eV[i] > 4),
        electrons=cf.electron_configuration[i], first_ionization_eV=c.ionization_energy_1_eV, electronegativity=c.electronegativity_pauling, electron_affinity_eV=c.electron_affinity_eV,
        shapes=len(s), shape_ids=";".join(s.card_id), charges=c.oxidation_states, bond_radius_pm=m.covalent_radius_cordero, outer_radius_pm=c.atomic_radius_vdw_pm,
        state=p.standard_state, crystal=m.lattice_structure, melts_K=p.melting_point_K, boils_K=p.boiling_point_K, density_g_cm3=p.density_g_cm3,
        weight=r.atomic_weight_pubchem, commonest_mass_number=int(str(top).split("_")[1]) if isinstance(top, str) else None, stable_forms=t.stable_nuclide_count, longest_half_life=None if t.has_stable_isotope else t.longest_lived_half_life_text,
        found=r.year_discovered, phasing=sf.phasing_class[i], magnetic_original=mg.magnetic_class_original[i]))
cards = pd.DataFrame(cards)
for n in ("group", "wave_step", "commonest_mass_number"): cards[n] = cards[n].astype("Float64")

# ---- gaps: what is still missing or needs checking
gaps = []
for f in "first_ionization_eV electronegativity electron_affinity_eV bond_radius_pm outer_radius_pm crystal melts_K boils_K density_g_cm3 charges".split():
    for r in cards[cards[f].isna()].itertuples(): gaps.append((r.card_id, r.symbol, f, "missing"))
for r in cards[cards.shapes == 0].itertuples(): gaps.append((r.card_id, r.symbol, "shapes", "no bonding angle yet"))
for s in ("Fe", "Co", "Ni", "Gd"): gaps.append((f"E{Z[s]:03d}", s, "magnetic_original", "listed as "+mg.magnetic_class_original[Z[s]-1]+", but ferromagnetic at or near room temperature"))
for r in a[a.check != ""].itertuples(): gaps.append((f"M-{r.casno}", r.molecule, "angle", f"{r.a}-{r.b}-{r.c} {r.angle_deg}: {r.check}"))
for m in mols:
    if m["composition_check"] != "ok": gaps.append((m["card_id"], m["name"], "formula", "does not match the atoms in its own angles"))

mols = pd.DataFrame(mols)
P = E7("particles_elementary")
index = pd.concat([pd.DataFrame([dict(card_id="ZERO", band=0, kind="zero", name="Zero point", file="")]),
    pd.DataFrame([dict(card_id=x, band=1, kind="particle", name=y, file="") for x, y in (("P-u", "Up quark"), ("P-d", "Down quark"), ("P-e", "Electron"))]),
    pd.DataFrame([dict(card_id=x, band=2, kind="nucleon", name=y, file="") for x, y in (("N-p", "Proton"), ("N-n", "Neutron"))]),
    cards[["card_id", "band", "kind", "name"]].assign(file="elements.csv"),
    shapes.assign(name=shapes.symbol+" "+shapes.bonds)[["card_id", "band", "kind", "name"]].assign(file="shapes.csv"),
    mols[["card_id", "band", "kind", "name"]].assign(file="molecules.csv")])
w = lambda d, n: d.to_csv(os.path.join(OUT, n), index=False, lineterminator="\n")
w(index, "index.csv"); w(cards, "elements.csv"); w(shapes, "shapes.csv"); w(mols, "molecules.csv")
w(pd.DataFrame(links, columns=["from_id", "to_id", "count", "relation"]), "links.csv")
w(a[["casno", "molecule", "formula", "a", "b", "c", "angle_deg", "bond_ab", "bond_bc", "cube_angle", "off_by_deg", "comment", "check", "source"]], "angles.csv")
w(pd.DataFrame(gaps, columns=["card_id", "name", "field", "issue"]), "gaps.csv")

# ---- data for the map
nn = lambda v: None if pd.isna(v) else (int(v) if isinstance(v, float) and v == int(v) else v)
E = {r.symbol: [nn(x) for x in (r.wave_side, r.wave_shape, r.solved_closes, r.electrons, r.first_ionization_eV, r.electronegativity, r.charges, r.bond_radius_pm, r.state, r.melts_K, r.boils_K, r.density_g_cm3, r.weight, r.commonest_mass_number, r.stable_forms, r.longest_half_life, r.found)] for r in cards.itertuples()}
S = defaultdict(list); MAPF = dict(line="L", flat="P", tetrahedron="T", bent="V", tight="V")
for s in shapes.itertuples():
    if s.status == "measured": S[s.symbol].append([s.bonds, s.typical_angle_deg, s.lowest_deg, s.highest_deg, int(s.measurements)])
M = []
for cas, g in good.groupby("casno"):
    q = g.drop_duplicates(["a", "b", "c"]); f = g.formula.iloc[0]
    M.append([g.molecule.iloc[0], f, [f"{r.a}–{r.b}–{r.c} {r.angle_deg:g}°" for r in q.head(5).itertuples()], sorted({(b, MAPF[family(t)]) for b, t in zip(g.b, g.angle_deg)}), sorted((set(atoms(f)) & set(Z)) | set(g.a) | set(g.b) | set(g.c)), apart(weakest(g)), float(g.off_by_deg.abs().max())])
HT = {q.map_id: [q.low_K, q.high_K, q.when_cold, q.when_hot] for q in pd.read_csv(os.path.join(OUT, 'heat.csv')).itertuples()}
Q = [len(good), round(100*float((good.off_by_deg.abs() <= 5).mean()))]
js = json.dumps(dict(E=E, S=S, M=M, H=HT, Q=Q), ensure_ascii=False, separators=(",", ":"), default=lambda o: o.item())
page = os.path.join(HERE, "map", "index.html")
if os.path.exists(page):
    t = open(page, encoding="utf-8").read()
    t2 = re.sub(r"/\*CARDS\*/.*?/\*END\*/", lambda _: "/*CARDS*/"+js+"/*END*/", t, flags=re.S)
    open(page, "w", encoding="utf-8", newline="\n").write(t2)
print("cards:", index.groupby("band").size().to_dict(), "| links", len(links), "| angles", len(a), "| gaps", len(gaps), "| map data", len(js)//1000, "KB")
print("elements with a shape:", int((cards.shapes > 0).sum()), "| elements with a measured molecule angle:", len(S))
print(pd.DataFrame(gaps, columns=["c", "n", "f", "i"]).groupby("f").size().to_dict())
