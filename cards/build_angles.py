"""The structure map: nothing is placed by hand, the angles draw it.

  pip install larixite numpy pandas scikit-learn
  python cards/build_angles.py [amcsd_cif1.db]

1. Blueprint: every corner's angles become a smooth curve from 40 to 180 degrees; a thing's blueprint is the average over its corners.
   Crystals include the bends at oxygen-like atoms. No element names, bond lengths or recipes go in.
2. Map: the three directions that spread the blueprints out the most (PCA on their square roots) become the three axes.
   It is a fixed formula, so new things, or the same thing at another heat, drop in without moving the rest.
3. Paths: the same mineral measured in one paper at several heats or pressures, and two calculated bonding events.
Writes data/structure_map.csv, data/structure_paths.csv, data/structure_test.csv and the MAP block in angles/index.html.
"""
import json, math, os, re, sqlite3, sys
from collections import defaultdict
import numpy as np, pandas as pd
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from build_crystals import corners, composition, SKIP, SYM, PRESS, HERE, OUT
from build_famous import angles as famous_angles
if len(sys.argv) > 1: DB = sys.argv[1]
else:
    import importlib.util; DB = os.path.join(os.path.dirname(importlib.util.find_spec("larixite").origin), "amcsd_cif1.db")
rd = lambda n: pd.read_csv(os.path.join(OUT, n), keep_default_na=False)
GRID = np.arange(40, 181, 2.); SMEAR = 9
def curve(g, w=None):
    g = np.asarray(g, float); w = np.ones(len(g)) if w is None else np.asarray(w)
    k = (w*(np.exp(-.5*((GRID[:, None]-g)/SMEAR)**2)+np.exp(-.5*((360-GRID[:, None]-g)/SMEAR)**2))).sum(1); return k/k.sum()
def blueprint(cs): return np.sqrt(np.mean([curve(g) for g in cs], 0))

# ---- everything with angles
db = sqlite3.connect(DB); db.row_factory = sqlite3.Row
recs = {r["id"]: dict(r) for r in db.execute("""select c.*, m.name, s.symmetry_xyz, s.hm_notation, p.journalname, p.volume, p.year, p.page_first from cif c join minerals m on m.id=c.mineral_id
    join spacegroups s on s.id=c.spacegroup_id join publications p on p.id=c.publication_id where m.name != '<missing>'""")}
def full(r):
    p = composition(r["formula"])
    if not p or not set(p) <= SYM: return None
    try: return corners(r, p, True)[0]
    except (ValueError, TypeError): return None
items = []
notes = {q.mineral: q.note for q in rd("crystal_notes.csv").itertuples()}; names2 = {q.mineral: q.also for q in rd("crystal_notes.csv").itertuples()}
for c in rd("crystals.csv").itertuples():
    r = recs[int(c.card_id[2:])]; res = full(r); items.append(dict(id=c.card_id, name=c.name, f=c.formula, kind="c", cs=[x[3] for x in res], sh=[(x[0], x[2], "/".join(x[1]), x[3]) for x in res], sg=c.space_group, src=c.source, note=notes.get(c.name, ""), also=names2.get(c.name, "")))
a = rd("angles.csv"); a = a[a.check == ""]; al = {q._1 if hasattr(q, "_1") else q[1]: (q[2], q[3]) for q in rd("famous_notes.csv").itertuples()}
for cas, g in a.groupby("casno"):
    sh = [(b, 0, "", q.angle_deg.to_numpy()) for b, q in g.groupby("b")]; n = g.molecule.iloc[0]
    items.append(dict(id="M-"+str(cas), name=n, f=g.formula.iloc[0], kind="m", cs=[s[3] for s in sh], sh=sh, sg="", src="NIST CCCBDB", note=al.get(n, ("", ""))[1], also=al.get(n, ("", ""))[0]))
fs = json.load(open(os.path.join(OUT, "famous_shapes.json")))
for i, r in enumerate(rd("famous.csv").itertuples()):
    sh = [(e, n, "/".join(nb), g) for e, nb, n, g in famous_angles(fs[r.name])]; items.append(dict(id="F-"+re.sub(r"[^a-z0-9]+", "-", r.name.lower()).strip("-"), name=r.name, f=r.formula, kind="f", cs=[s[3] for s in sh], sh=sh, sg="", src="calculated, GFN2-xTB", note=r.note))
X = np.array([blueprint(i["cs"]) for i in items])
# The axes are frozen in data/axes.json, so adding things never moves the old ones. --refit fits them again and moves everything.
AXES = os.path.join(OUT, "axes.json")
if "--refit" in sys.argv or not os.path.exists(AXES):
    p_ = PCA(3).fit(X); y_ = p_.transform(X); k_ = 9/np.percentile(np.linalg.norm(y_, axis=1), 98); y_ = y_*k_
    json.dump(dict(fitted_on=len(X), crystals=sum(i["kind"] == "c" for i in items), kept=p_.explained_variance_ratio_.tolist(), mean=p_.mean_.tolist(), axes=p_.components_.tolist(), scale=float(k_), median=np.median(y_, 0).tolist(), spread=y_.std(0).tolist()), open(AXES, "w", newline="\n"))
AX = json.load(open(AXES)); A_, M_, SC = np.array(AX["axes"]), np.array(AX["mean"]), AX["scale"]
Y = (X-M_)@A_.T*SC; place = lambda b: (np.asarray(b)-M_)@A_.T*SC
print(len(items), "things | axes frozen on", AX["fitted_on"], "| three axes keep", (100*Y.var(0)/SC**2/X.var(0).sum()).round(0), "% of the differences")

# ---- where the live map puts the same things, for the switch
SEAT = [None]
for t in range(1, 9):
    for l in range(3, -1, -1):
        if t-l > l: SEAT += [(l, k) for k in range(1, 4*l+3)]
def seat(z):
    l, k = SEAT[z]; c = 1-(l*l+(l+1)**2)/16; an = 2*math.pi*(k-1)/(4*l+2)+[.5, .2, 0, .1][l]; s = math.sqrt(max(0, 1-c*c)); return np.array([s*math.cos(an), c, s*math.sin(an)])
Z = {s: int(z) for s, z in zip(rd("elements.csv").symbol, rd("elements.csv").z)}; M = []
for i in items:
    p = composition(i["f"]); v = sum((seat(Z[e])*n for e, n in p.items() if e in Z), np.zeros(3)); M.append(v/np.linalg.norm(v)*({"c": 9.6, "m": 8, "f": 8.4}[i["kind"]]))
M = np.array(M)

# ---- does it hold together? Symmetry was not used to build it.
cr = np.array([k for k, i in enumerate(items) if i["kind"] == "c"]); sg = np.array([items[k]["sg"] for k in cr]); rng = np.random.default_rng(0)
def near(A, k=5):
    I = NearestNeighbors(n_neighbors=k+1).fit(A).kneighbors(A)[1]; return np.array([[j for j in r if j != i][:k] for i, r in enumerate(I)])      # exact twins can push a thing off the front of its own list
def share(A): I = near(A+1e-9*rng.normal(size=A.shape)); return np.mean(sg[I] == sg[:, None])
T = [dict(map=n, neighbors_sharing_symmetry=round(share(A), 3)) for n, A in (("angles, full blueprint", X[cr]), ("angles, 3D map", Y[cr]), ("recipe, live map", M[cr]))]
T.append(dict(map="chance", neighbors_sharing_symmetry=round(np.mean([np.mean(sg == rng.permutation(sg)) for _ in range(200)]), 3)))
pd.DataFrame(T).to_csv(os.path.join(OUT, "structure_test.csv"), index=False, lineterminator="\n"); print(pd.DataFrame(T).to_string())

# ---- the same thing changing
TR = re.compile(r"T\s*=\s*(-?[\d.]+)\s*(?:deg(?:rees)?\s*)?([CK])\b", re.I); PR = re.compile(r"P\s*=\s*([\d.]+)\s*(GPa|kbar|kb|MPa|atm|bar)", re.I); U = dict(gpa=1, kbar=.1, kb=.1, mpa=.001, atm=1e-4, bar=1e-4)
G = defaultdict(list)
for r in recs.values():
    t, p = TR.search(r["pub_title"] or ""), PR.search(r["pub_title"] or "")
    if SKIP.search(r["pub_title"] or "") or t and p: continue
    k = (r["name"], r["journalname"], r["volume"], r["year"], r["page_first"])
    if t: G[k, "T"].append((float(t[1])+(273.15 if t[2].upper() == "C" else 0), r))
    if p: G[k, "P"].append((float(p[1])*U[p[2].lower()], r))
paths = []
for (k, w), l in G.items():
    pts = {}
    for v, r in l:
        if round(v, 3) in pts: continue
        s = full(r)
        if s: pts[round(v, 3)] = (r, s)
    if len(pts) < 4: continue
    V = sorted(pts); B = np.array([blueprint([x[3] for x in pts[v][1]]) for v in V]); q = np.array([place(b) for b in B]); st = np.linalg.norm(np.diff(q, axis=0), axis=1); go = np.linalg.norm(q[-1]-q[0])
    # the corner that changes most, among corners present all the way through
    best = None; key = lambda x: (x[0], x[2], "/".join(x[1]))
    for c in sorted({key(x) for x in pts[V[0]][1]}):
        m = [[np.median(np.concatenate([x[3][x[3] < 135] if x[2] == 6 and (x[3] < 135).any() else x[3] for x in pts[v][1] if key(x) == c])) if any(key(x) == c for x in pts[v][1]) else None for v in V]][0]
        if None not in m and (best is None or abs(m[-1]-m[0]) > abs(best[1][-1]-best[1][0])): best = (c, [round(float(x), 1) for x in m])
    paths.append(dict(name=k[0], kind=w, source=f"{k[1]} {k[2]} ({k[3]}) {k[4]}", V=V, q=q, B=B, cs=[pts[v][1] for v in V], moved=go, straight=go/max(st.sum(), 1e-9), corner=best, same=len({tuple(sorted(key(x) for x in pts[v][1])) for v in V}) == 1, sg=[pts[v][0]["hm_notation"].split("%")[0].strip() for v in V]))
paths.sort(key=lambda p: -p["moved"]*p["straight"])
pd.DataFrame([dict(name=p["name"], changes="temperature_K" if p["kind"] == "T" else "pressure_GPa", low=p["V"][0], high=p["V"][-1], steps=len(p["V"]), moved=round(p["moved"], 2), straightness=round(p["straight"], 2), corner=p["corner"] and "-".join(map(str, p["corner"][0])), corner_from=p["corner"] and p["corner"][1][0], corner_to=p["corner"] and p["corner"][1][-1], same_neighbors=p["same"], source=p["source"]) for p in paths]).to_csv(os.path.join(OUT, "structure_paths.csv"), index=False, lineterminator="\n")
if __name__ == "__main__" and "--look" in sys.argv:
    for p in paths[:45]: print(p["name"], p["kind"], p["V"][0], p["V"][-1], len(p["V"]), "moved", round(p["moved"], 2), "straight", round(p["straight"], 2), p["corner"], p["same"], len(set(p["sg"])))
    print("median moved", np.median([p["moved"] for p in paths]), len(paths))
    import pickle; pickle.dump((items, X, Y, M), open("/tmp/ang.pkl", "wb"))

# ---- data for the page
def words(cs):
    """The corner that appears most often at a metal-like atom, in plain numbers."""
    c = max(cs, key=lambda x: (x[2] > 2, x[2])); g = np.asarray(c[3]); g = g[g < 135] if c[2] == 6 and (g < 135).any() else g; return [str(c[0]), int(c[2]), round(float(np.median(g)), 1)]
rnd = lambda v: [round(float(x), 2) for x in v]
code = lambda b: "".join("0123456789abcdefghijklmnopqrstuvwxyz"[int(round(35*v))] for v in (lambda q: q/q.max())((b**2)[::2]))
PICK = [("Miersite", "P", "Silver iodide", "Squeeze it and it snaps from one building into another: 4 neighbors become 6, the salt pattern."),
        ("Potassium", "P", "Potassium metal", "A soft metal, squeezed. The atoms repack from 8 close neighbors to 12."),
        ("Cobalt", "T", "Cobalt metal", "Heated. The layers restack, but every atom keeps 12 neighbors, so it only takes a small step."),
        ("Quartz", "P", "Quartz", "Squeezed. The tetrahedrons stay stiff and the hinges between them fold."),
        ("Cristobalite", "P", "Cristobalite", "Quartz's cousin, squeezed. Same folding hinges."),
        ("Pyrope", "T", "Garnet", "Heated from far below freezing to red hot. It barely moves.")]
J = []
for n, w, t, note in PICK:
    p = next(p for p in paths if p["name"] == n and p["kind"] == w); G_ = next(l for (k, ww), l in G.items() if ww == w and k[0] == n and f"{k[1]} {k[2]} ({k[3]}) {k[4]}" == p["source"])
    R = {}
    for v, r in G_: R.setdefault(round(v, 3), full(r))
    S = []
    for v, q, b, s in zip(p["V"], p["q"], p["B"], p["sg"]):
        cs = [x for x in R[v]]; hinge = next((x for x in cs if x[0] == "O" and x[2] == 2), None); m = words([x for x in cs if x[0] != "O"] or cs)
        txt = f"{m[0]}: {m[1]} neighbors, {"60° and 90°" if m[1] == 12 else str(m[2])+"°"}"+(f"<br>Hinge at oxygen: {np.median(np.concatenate([x[3] for x in cs if x[0] == 'O' and x[2] == 2])):.0f}°" if hinge and n in ("Quartz", "Cristobalite") else "")
        S.append([round(v-273.15) if w == "T" else v, *rnd(q), code(b), txt])
    J.append(dict(n=t, id=next(i["id"] for i in items if i["name"] == n), u="C" if w == "T" else "GPa", k="Measured", note=note, src=p["source"], s=S))
    if "--look" in sys.argv: print(t, [(x[0], x[5]) for x in S], p["sg"])
for b in json.load(open(os.path.join(OUT, "bond_paths.json"))):
    S = []
    if "dioxide" in b["name"]: b["steps"].insert(0, dict(distance_A=None, bond=0, old_angle=180, angles=[180], weights=[1]))
    for s in b["steps"]:
        z = np.sqrt(curve(s["angles"], s["weights"])); S.append([s["bond"], *rnd(place(z)), code(z), f"Corner angle: {s['old_angle']}°"])
    J.append(dict(n=b["name"], id="", u="bond", k="Calculated", note=b["note"], src="GFN2-xTB, this project", s=S))
DX = near(X, 7); norm = lambda f: (lambda p: tuple(sorted((k, round(v/sum(p.values()), 3)) for k, v in p.items())))(composition(f)); same = defaultdict(list)
for k, i in enumerate(items): same[norm(i["f"])].append(k)
L = []
for k, i in enumerate(items):
    sib = sorted((j for j in same[norm(i["f"])] if j != k and np.linalg.norm(X[j]-X[k]) > .12), key=lambda j: -np.linalg.norm(X[j]-X[k]))[:6]; seen = {}
    for e, n, nb, g in i["sh"]:
        if (e, n, nb) not in seen and len(seen) < 6: q = np.asarray(g); q2 = q[q < 135] if n == 6 and (q < 135).any() else q; seen[e, n, nb] = [e, int(n), nb, round(float(np.median(q2)), 1)]
    L.append([i["id"], i["name"], i["f"], "cmf".index(i["kind"]), rnd(Y[k]), rnd(M[k]), code(X[k]), [int(j) for j in DX[k]], [int(j) for j in sib], list(seen.values()), i["src"], i["note"], i.get("also", "")])
RIM = [[int(t), *rnd(place(np.sqrt(curve([t]))))] for t in range(50, 181, 2)]
t = {x["map"]: x["neighbors_sharing_symmetry"] for x in T}
js = json.dumps(dict(L=L, P=J, R=RIM, T=[t["angles, 3D map"], t["recipe, live map"], t["chance"]], K=round(float(sum(AX["kept"])), 2)), ensure_ascii=False, separators=(",", ":"))
pd.DataFrame([dict(card_id=i["id"], name=i["name"], formula=i["f"], x=y[0], y=y[1], z=y[2]) for i, y in zip(items, Y.round(3))]).to_csv(os.path.join(OUT, "structure_map.csv"), index=False, lineterminator="\n")
page = os.path.join(HERE, "angles", "index.html")
if os.path.exists(page):
    h = open(page, encoding="utf-8").read(); h = re.sub(r"/\*MAP\*/.*?/\*ENDMAP\*/", lambda _: "/*MAP*/"+js+"/*ENDMAP*/", h, flags=re.S); open(page, "w", encoding="utf-8", newline="\n").write(h)
assert len({i["id"] for i in items}) == len(items); print("map data", len(js)//1000, "KB |", sum(1 for x in L if x[8]), "things have a same-recipe sibling with a different blueprint")
