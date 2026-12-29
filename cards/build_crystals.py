"""Info cards for minerals and crystals, from measured atom positions.

  pip install larixite numpy pandas
  python cards/build_crystals.py            (or give the path to amcsd_cif1.db)

Source: American Mineralogist Crystal Structure Database, the copy packaged with larixite.
Left out by hand: Baryte (another spelling of Barite) and record 17448 (Celestine, 1925), which lists strontium and sulfur but no oxygen.
One measured structure is kept per named mineral: room conditions first, then the cleanest recipe, then the most recent.
For every atom, find the neighbours it bonds to and measure the angles between them.
Writes data/crystals.csv, data/crystal_corners.csv, data/crystal_test.csv and the CRY block in map/index.html.
"""
import json, os, re, sqlite3, sys
from base64 import b64decode
from collections import defaultdict
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data")
el = pd.read_csv(os.path.join(OUT, "elements.csv"), keep_default_na=False)
RAD = {s: float(r)/100 for s, r in zip(el.symbol, el.bond_radius_pm) if r != ""}; SYM = set(el.symbol)
CUBE = np.array([60, 70.53, 90, 109.47, 120, 180])

# Which atom of a bond is the corner's neighbour: the one that pulls electrons harder. Second list only when no first-list element is in the crystal.
PULL = {s: i for i, s in enumerate("F O N Cl Br I S Se Te".split())}; PULL2 = {s: 20+i for i, s in enumerate("C P As Sb Bi Si B Ge".split())}
SKIP = re.compile(r"theoret|hypothet|possible 3D|calculated|ab initio|simulat|first[- ]principles|density functional|least[- ]squares structure|DLS|predicted", re.I)
PRESS = re.compile(r"P\s*=\s*(?!1 ?atm|0\.?0* ?(GPa|kbar)|0\.0001|1 ?bar)[\d.]+|\bGPa\b|kbar", re.I); HEAT = re.compile(r"T\s*=\s*(-?[\d.]+)\s*(?:deg\s*)?([CK])\b", re.I)

def numbers(s, n):
    if s in (None, "0", "None"): return np.zeros(n)
    return np.frombuffer(b64decode(s), dtype="<i4")/4e6 if n else np.zeros(0)
def composition(f):
    st = [defaultdict(float)]
    for t, n, o, c, m in re.findall(r"([A-Z][a-z]?)([\d.]*)|(\()|(\))([\d.]*)", f):
        if t: st[-1][t] += float(n) if n not in ("", ".") else 1
        elif o: st.append(defaultdict(float))
        elif c and len(st) > 1:
            for k, v in st.pop().items(): st[-1][k] += v*(float(m) if m not in ("", ".") else 1)
    d = dict(st[0])
    if "D" in d: d["H"] = d.get("H", 0)+d.pop("D")
    return d
def element(label, parts):
    if re.match(r"(Wat|H2O|OH|O-H|H3O)", label): return "O"
    if re.match(r"D(?![a-z])", label): return "H"
    for k in (2, 1):
        s = re.sub("[^A-Za-z]", "", label[:k])
        if len(s) == k and s in parts: return s
    return None
def operation(t):
    """'1/2-x,y,z+1/4' -> rotation rows and shift."""
    R, s = np.zeros((3, 3)), np.zeros(3)
    for i, q in enumerate(t.lower().replace(" ", "").split(",")):
        for sg, num, den, ax in re.findall(r"([+-]?)(?:(\d+(?:\.\d+)?)(?:/(\d+))?|([xyz]))", q):
            v = -1 if sg == "-" else 1
            if ax: R[i, "xyz".index(ax)] += v
            else: s[i] += v*float(num)/float(den or 1)
    return R, s
SHIFT = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])

def corners(row, parts, linkers=False, geo=None):
    """Every distinct atom's bonded neighbours: (element, neighbour elements, count, angles, nearest). linkers=True adds the bends at oxygen-like atoms, using the same bonds."""
    names = json.loads(row["atoms_sites"]); n = len(names); E = [element(x, parts) for x in names]
    if None in E: return None, "atom label not understood"
    xyz = np.stack([numbers(row["atoms_"+q], n) for q in "xyz"], 1) if n else None
    if xyz is None or len(xyz) != n: return None, "positions missing"
    a, b, c = (float(row[k]) for k in "abc"); al, be, ga = (np.radians(float(row[k])) for k in ("alpha", "beta", "gamma"))
    cx = np.cos(be); cy = (np.cos(al)-np.cos(be)*np.cos(ga))/np.sin(ga)
    L = np.array([[a, 0, 0], [b*np.cos(ga), b*np.sin(ga), 0], [c*cx, c*cy, c*np.sqrt(max(0, 1-cx*cx-cy*cy))]])
    occ = numbers(row["atoms_occupancy"], n); occ = np.where((occ <= 0) | (occ > 1), 1, occ) if row["atoms_occupancy"] not in (None, "0") and len(occ) == n else np.ones(n)
    keep = []                                       # where several elements share one spot, the commonest stands for it
    for i in sorted(range(n), key=lambda i: -occ[i]):
        if E[i] != "H" and not any(np.abs((xyz[i]-xyz[j]+.5) % 1-.5).max() < .012 for j in keep): keep.append(i)
    ops = [operation(t) for t in json.loads(row["symmetry_xyz"])]
    P, W = [], []
    for i in keep:
        q = np.array([R@xyz[i]+s for R, s in ops]) % 1; u = []
        for p in q:
            if not any(np.linalg.norm(((p-v+.5) % 1-.5)@L) < .12 for v in u): u.append(p)
        P += u; W += [i]*len(u)
    if len(P) > 900: return None, "cell too large"
    P = np.array(P); allP = (P[None]+SHIFT[:, None]).reshape(-1, 3)@L; allE = np.array([E[i] for i in W]*27)
    head = [e for e in parts if e in PULL]; pull = PULL if head else {**PULL2}
    res, reach, done, hyd = [], {}, set(), None
    for i in keep:
        e = E[i]; d = np.linalg.norm(allP-(xyz[i] % 1)@L, axis=1)
        ok = np.array([(x in pull and pull[x] < pull.get(e, 99)) for x in allE]); metal = not any(x in pull for x in parts) or len(set(E)-{"H"}) == 1
        if metal: ok[:] = True
        elif not ok.any() or e in pull and pull is PULL and e in ("O", "F", "Cl", "Br", "I") : continue
        ok &= d > .3
        ice = str(row.get("name", "")).startswith("Ice")      # frozen water: oxygens hold on to each other through the hydrogen between them
        lim = np.full(len(allE), 3.1) if ice else np.array([1.35*(RAD.get(e, 1.5)+RAD.get(x, 1.5)) for x in allE]); ok &= d < lim
        if ice and "H" in E:                             # where the hydrogens were seen, one must sit on the line between the two oxygens
            if hyd is None: hyd = np.concatenate([(np.array([R@xyz[j]+s for R, s in ops]) % 1+t)@L for j in range(n) if E[j] == "H" for t in SHIFT])
            hd = np.linalg.norm(hyd-(xyz[i] % 1)@L, axis=1)
            for k in np.where(ok)[0]: ok[k] = (hd+np.linalg.norm(hyd-allP[k], axis=1)).min() < d[k]+.25
        if ok.sum() < 2: continue
        near = d[ok].min(); ok &= d <= near*(1.12 if metal and not ice else 1.2); reach[i] = d[ok].max()+1e-6; bondto = set(allE[ok]) if not metal else set()
        reach[i, 'to'] = bondto
        v = allP[ok]-(xyz[i] % 1)@L
        if len(v) < 2 or len(v) > 16: continue
        u = v/np.linalg.norm(v, axis=1)[:, None]; g = np.degrees(np.arccos(np.clip(u@u.T, -1, 1)))[np.triu_indices(len(u), 1)]
        if g.min() < 38: continue                   # half-filled spots too close together to both be real
        res.append((e, sorted(set(map(str, allE[ok])), key=lambda x: (pull.get(x, 99), x)), len(v), g, near)); done.add(i)
    if geo is not None: geo.update(allP=allP, allE=allE, site=np.array(W*27), hyd=hyd, reach=reach, home=[(i, E[i], (xyz[i] % 1)@L) for i in keep], cell_atoms=len(P))
    if linkers:
        S = np.array(W*27)
        for i in keep:
            if i in done: continue
            d = np.linalg.norm(allP-(xyz[i] % 1)@L, axis=1); ok = np.array([j in reach and E[i] in reach[j, "to"] for j in S]) & (d > .3) & (d <= np.array([reach.get(j, 0) for j in S]))
            if not 2 <= ok.sum() <= 16: continue
            v = allP[ok]-(xyz[i] % 1)@L; u = v/np.linalg.norm(v, axis=1)[:, None]; g = np.degrees(np.arccos(np.clip(u@u.T, -1, 1)))[np.triu_indices(len(u), 1)]
            if g.min() >= 38: res.append((E[i], sorted(set(map(str, allE[ok]))), len(v), g, d[ok].min()))
    return res, ""

def family(n, g):
    if n == 2: return "L" if g[0] >= 160 else "V"
    if n == 3: return "P" if g.sum() > 352 else "V"
    if n == 4: return "T" if np.abs(g-109.47).max() < 25 else "O" if np.minimum(abs(g-90), abs(g-180)).max() < 25 else ""
    if n == 6: return "O" if np.sort(g)[-3:].min() > 150 else ""
    return ""

if __name__ == "__main__":
    if len(sys.argv) > 1: DB = sys.argv[1]
    else:
        import importlib.util
        DB = os.path.join(os.path.dirname(importlib.util.find_spec("larixite").origin), "amcsd_cif1.db")
    db = sqlite3.connect(DB); db.row_factory = sqlite3.Row
    rows = [dict(r) for r in db.execute("""select c.*, m.name, s.symmetry_xyz, s.hm_notation, p.journalname, p.volume, p.year, p.page_first from cif c join minerals m on m.id=c.mineral_id
        join spacegroups s on s.id=c.spacegroup_id join publications p on p.id=c.publication_id where m.name not in ('<missing>', 'Ice Ih', 'Ice Ih deuterated', 'Baryte') and c.id not in (17962, 17448)""")]
    groups = defaultdict(list); why = defaultdict(int)
    for r in rows:
        if r["name"].startswith("Ice"): r["formula"] = "H2 O"
        groups[r["name"]].append(r)
    def rank(r):
        t = r["pub_title"] or ""; h = HEAT.search(t); k = None
        if h: k = float(h[1])+(273 if h[2].upper() == "C" else 0)
        return (bool(PRESS.search(t)), k is not None and not 270 <= k <= 310, r["formula"].count("."), len(composition(r["formula"])), -int(r["year"]), int(r["id"]))
    cards, cor, every, taken = [], [], [], 0
    for name in sorted(groups):
        last = "theory only"
        for r in sorted(groups[name], key=rank):
            if SKIP.search((r["pub_title"] or "")+(r["compound"] or "")): continue
            parts = composition(r["formula"])
            if not parts or not set(parts) <= SYM: last = "formula not understood"; continue
            try: res, last = corners(r, parts)
            except (ValueError, TypeError): res, last = None, "record could not be read"
            if res is None: continue
            if not res: last = "no angles found"; continue
            break
        else: why[last] += 1; continue
        cond = "high pressure" if name.startswith("Ice ") else "room" if not any(rank(r)[:2]) else "high pressure" if rank(r)[0] else "not room temperature"
        merged = defaultdict(list)
        for e, nb, n, g, near in res: merged[e, "/".join(nb), n, family(n, g)].append((g, near))
        offs = []
        for (e, nb, n, f), l in merged.items():
            g = np.concatenate([x[0] for x in l]); d = np.abs(g[:, None]-CUBE).min(1); offs += list(d); every += [(name, e, nb, n, x) for x in g]
            s = g[g < 135] if f == "O" else g
            cor.append(dict(card_id=f"C-{r['id']}", mineral=name, corner=e, neighbours=n, neighbour_elements=nb, family=f, typical_angle_deg=round(float(np.median(s)), 1), lowest_deg=round(float(g.min()), 1),
                highest_deg=round(float(g.max()), 1), average_off_cube_deg=round(float(d.mean()), 2), shortest_bond_A=round(min(x[1] for x in l), 3), spots=len(l)))
        cards.append(dict(card_id=f"C-{r['id']}", band=6, kind="crystal", name=name, formula=r["formula"], space_group=r["hm_notation"].split("%")[0].strip(), a=r["a"], b=r["b"], c=r["c"], alpha=r["alpha"], beta=r["beta"], gamma=r["gamma"],
            average_off_cube_deg=round(float(np.mean(offs)), 2), conditions=cond, status="measured positions, angles worked out from them", source=f"{r['journalname']} {r['volume']} ({r['year']}) {r['page_first']}"))
    C = pd.DataFrame(cards); K = pd.DataFrame(cor)
    C.to_csv(os.path.join(OUT, "crystals.csv"), index=False, lineterminator="\n"); K.to_csv(os.path.join(OUT, "crystal_corners.csv"), index=False, lineterminator="\n")
    print(len(C), "crystals of", len(groups), "names | left out:", dict(why)); print(C.conditions.value_counts().to_dict())

    # ---- the cube test again, on data that played no part in choosing the cube
    rng = np.random.default_rng(0); dev = lambda s, x: np.abs(x[:, None]-s[None]).min(1); out = []
    A = pd.DataFrame(every, columns=["mineral", "corner", "nb", "n", "deg"])
    for t, q in [("all corners", A)]+[(f"{n} neighbours", A[A.n == n]) for n in (2, 3, 4, 5, 6, 7, 8, 9, 12)]+[("7 or more", A[A.n >= 7])]:
        x = q.deg.to_numpy(); d = dev(CUBE, x); y = x if len(x) < 4000 else rng.choice(x, 4000, replace=False)
        null = np.array([dev(np.append(rng.uniform(50, 180, 5), 180), y).mean() for _ in range(4000)])
        out.append(dict(test=t, crystals=q.mineral.nunique(), angles=len(x), within_5deg=(d <= 5).mean(), mean_off_deg=d.mean(), random_sets_mean_off_deg=np.median(null), share_of_random_sets_as_good=(null <= dev(CUBE, y).mean()).mean()))
    T = pd.DataFrame(out).round(4); T.to_csv(os.path.join(OUT, "crystal_test.csv"), index=False, lineterminator="\n"); print(T.to_string())

    # ---- data for the map: [name, formula, corners, shape links, elements, off cube, source, note]
    note = {q.mineral: q.note for q in pd.read_csv(os.path.join(OUT, "crystal_notes.csv")).itertuples()} if os.path.exists(os.path.join(OUT, "crystal_notes.csv")) else {}
    KG = dict(list(K.groupby("card_id"))); J = []
    for r in C.itertuples():
        k = KG[r.card_id].sort_values(["spots", "neighbours"], ascending=[False, True])
        J.append([r.name, r.formula, [[q.corner, q.neighbours, q.neighbour_elements, q.typical_angle_deg, q.lowest_deg, q.highest_deg, q.average_off_cube_deg] for q in k.head(6).itertuples()],
            sorted({(q.corner, q.family) for q in k.itertuples() if q.family}), sorted(composition(r.formula)), r.average_off_cube_deg, r.source+("" if r.conditions == "room" else ", "+r.conditions), note.get(r.name, "")])
    miss = set(note)-set(C.name)
    if miss: print("notes with no crystal:", sorted(miss))
    js = json.dumps(J, ensure_ascii=False, separators=(",", ":"), default=lambda o: o.item()); page = os.path.join(HERE, "map", "index.html")
    t = open(page, encoding="utf-8").read(); t = re.sub(r"/\*CRY\*/.*?/\*ENDCRY\*/", lambda _: "/*CRY*/"+js+"/*ENDCRY*/", t, flags=re.S)
    t = re.sub(r"/\*CQ\*/.*?/\*ENDCQ\*/", f"/*CQ*/[{len(A)},{round(100*T.within_5deg[0])}]/*ENDCQ*/", t)
    open(page, "w", encoding="utf-8", newline="\n").write(t); print("map data", len(js)//1000, "KB")
