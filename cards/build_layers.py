"""The layered structure map: distance from the center is the layer, direction is the blueprint.

  python cards/build_layers.py [amcsd_cif1.db]

Uses everything build_angles.py makes. Direction = the 3D angle map seen from its middle (medians removed, axes evened): one fixed formula.
Corners point along the average of all their measured angles, elements along the average of their corners.
Haze = fair random crystals from fair_test.py: a real crystal's box, symmetry and recipe with the free atom positions scrambled. Writes data/layer_map.csv and layers/index.html.
"""
from build_angles import *
import gzip, hashlib
MED, STD = np.array(AX["median"]), np.array(AX["spread"]); unit = lambda v: v/np.linalg.norm(v); aim = lambda b: unit((place(b)-MED)/STD)
LR = [0, 1.2, 2.1, 3.6, 6.0, 8.2, 11.0]; N_ = []; at = {}; PER = lambda z: next(i for i, v in enumerate([2, 10, 18, 36, 54, 86, 118]) if v >= z)
def add(id, name, f, layer, d, r, cloud, z="", par=(), cr=(), src="", note="", kind=3, also="", nn=(), sib=()):
    at[id] = len(N_); N_.append(dict(id=id, name=name, f=f, layer=layer, p=np.asarray(d, float)*r, cloud=cloud, z=z, par=list(par), cr=list(cr), src=src, note=note, kind=kind, also=also, nn=list(nn), sib=list(sib)))
def spread(D, gap, it=300):
    """Push overlapping neighbors apart on the sphere, just enough to see them."""
    H, D = D.copy(), D.copy()
    for _ in range(it):
        v = D[:, None]-D[None]; l = np.linalg.norm(v, axis=2)+1e-6; w = np.clip(gap-l, 0, None)/l; np.fill_diagonal(w, 0); D = D+.3*(v*w[..., None]).sum(1)+.04*(H-D); D /= np.linalg.norm(D, axis=1)[:, None]
    return D
hsh = lambda s, k: int(hashlib.md5(f"{s}{k}".encode()).hexdigest()[:8], 16)/2**32
def jitter(d, s):                                  # exact twins would hide each other: a fixed nudge of up to one degree, from the name
    a = unit(np.cross(d, [.3, 1, .2])); b = np.cross(d, a); t, r = 2*math.pi*hsh(s, 1), .018*math.sqrt(hsh(s, 2)); return unit(d+r*(math.cos(t)*a+math.sin(t)*b))
# corners seen in crystals and calculated molecules
C = defaultdict(list)
for i in items:
    for e, n, nb, g in i["sh"]:
        if n: C[e, n].append((g, nb))
C = {k: v for k, v in C.items() if len(v) > 1}; cb = {k: np.sqrt(np.mean([curve(g) for g, _ in v], 0)) for k, v in C.items()}
E = rd("elements.csv"); EB = {}
for s in E.symbol:
    ks = [k for k in cb if k[0] == s]; one = [curve(q) for i in items for e, n, nb, q in i["sh"] if e == s and (e, n) not in cb]
    w = [(len(C[k]), cb[k]**2) for k in ks]+[(1, q) for q in one]
    if w: EB[s] = np.sqrt(sum(a*b for a, b in w)/sum(a for a, _ in w))
# Elements and corners are pushed apart a little, and one changed average can ripple through all of them. So their places are frozen in data/seats.json.
# New ones get their own place and nobody moves. --reseat works them all out again.
SEATS = os.path.join(HERE, "data", "seats.json"); cK = list(cb); old_ = json.load(open(SEATS)) if os.path.exists(SEATS) and "--reseat" not in sys.argv else {}
def seats(kind, B, gap):
    have = old_.get(kind, {}); return {k: unit(np.array(have[k])) if k in have else v for k, v in zip(B, spread(np.array([aim(b) for b in B.values()]), gap))}
eD = seats("elements", EB, .3); cD = seats("corners", {f"{e}-{n}": cb[e, n] for e, n in cK}, .085); json.dump(dict(elements={k: rnd(v) for k, v in eD.items()}, corners={k: rnd(v) for k, v in cD.items()}), open(SEATS, "w", newline="\n"), separators=(",", ":")); cD = {k: cD[f"{k[0]}-{k[1]}"] for k in cK}
O = np.zeros(3); none = [s for s in E.symbol if s not in EB]
add("ZERO", "Zero point", "", 0, O, 0, None, note="Everything on this map grows out of here.")
for k, (i, n) in enumerate((("u", "Up quark"), ("d", "Down quark"), ("e", "Electron"))): add(i, n, "", 1, unit([math.cos(k*2.094), .2, math.sin(k*2.094)]), LR[1], None, par=[0], note="No angles down here. Placed evenly, by hand.")
for k, (i, n) in enumerate((("p", "Proton"), ("n", "Neutron"))): add("N-"+i, n, "", 2, unit([math.cos(k*3.14+.5), -.2, math.sin(k*3.14+.5)]), LR[2], None, par=[at["u"], at["d"]], note="No angles down here. Placed evenly, by hand.")
for r in E.itertuples():
    s, z = r.symbol, int(r.z); par = [at["N-p"], at["e"]]+([at["N-n"]] if z > 1 else [])
    if s in EB: add("E-"+s, r.name if isinstance(r.name, str) else s, s, 3, eD[s], LR[3]+.17*PER(z), place(EB[s]), code(EB[s]), par, note="Points along the average of every corner it makes here.")
    else: k = none.index(s); a = 2*math.pi*k/len(none); add("E-"+s, r.name if isinstance(r.name, str) else s, s, 3, unit([.42*math.cos(a), -1, .42*math.sin(a)]), LR[3]+.17*PER(z), None, "", par, note="No angles for this one in our data, so it waits in a ring at the bottom.")
nm = dict(zip(E.symbol, E.name))
for k in cK:
    e, n = k; q = np.concatenate([g for g, _ in C[k]]); q = q[q < 135] if n == 6 and (q < 135).any() else q
    add(f"K-{e}-{n}", f"{nm[e]}, {n} neighbors", "", 4, cD[k], LR[4]+.05*min(n, 12), place(cb[k]), code(cb[k]), [at["E-"+e]], note=f"Seen in {len(C[k])} things on this map. Typical angle {np.median(q):.1f}°.", src="Average of its measured and calculated corners")
base = len(N_)
for k, i in enumerate(items):
    par, seen = [], {}
    for e, n, nb, g in i["sh"]:
        j = at.get(f"K-{e}-{n}")
        if j is None:
            o = [q for q in cK if q[0] == e]; j = at[f"K-{e}-{min(o, key=lambda q: np.linalg.norm(cb[q]**2-curve(g)))[1]}"] if o and not n else at["E-"+e]
        if j not in par: par.append(j)
    P_ = composition(i["f"]); have = {i2[0] for i2 in i["sh"]}; par += [at["E-"+e] for e in P_ if e not in have and "E-"+e in at]
    lay = 6 if i["kind"] == "c" else 5; r = LR[6]+.42*(min(8, len(P_))-1) if lay == 6 else LR[5]+.22*math.log2(max(2, sum(P_.values())))
    x = L[k]; add(i["id"], i["name"], i["f"], lay, jitter(aim(X[k]), i["id"]), r, Y[k], x[6], par, x[9], x[10], x[11], x[3], x[12], [base+j for j in x[7]], [base+j for j in x[8]])
# blends: things that are a mix of molecules. No angles of their own, so they sit at the average direction of their parts.
BLD = {}
for b in rd("blends.csv").itertuples():
    q = [at[next(i["id"] for i in items if i["name"] == x)] for x in b.parts.split(";")]; add(b.id, b.name, "", 5, unit(sum(unit(N_[j]["p"]) for j in q)), 9.3, None, "", q, note=b.note, kind=4, also=b.also, sib=q); BLD[b.id] = b.story
# alloys and mixes with a recipe (data/mixes.txt). An alloy whose metal keeps a crystal pattern sits where that pattern points; the rest sit between their parts, weighted by share.
MIX_, WT_ = {}, {x.symbol: float(x.weight) for x in E.itertuples() if x.weight == x.weight}; first = {}
for n in N_:
    if n["kind"] != 4 and n["layer"] in (3, 5, 6): first.setdefault(n["name"].lower(), n["id"])
cry = {n["name"]: n["id"] for n in N_ if n["layer"] == 6}
for ln in open(os.path.join(HERE, "data", "mixes.txt"), encoding="utf-8"):
    if ln[0] == "#" or not ln.strip(): continue
    kind, name, also, like, by, parts, note, story = [x.strip() for x in ln.rstrip("\n").split("|")]; q = []
    for x in parts.split(";"):
        x, _, v = x.partition(":"); off = x[0] == "~"; pid = None if off else first.get(x.lower()); assert off or pid, (name, x); q.append([None if off else at[pid], x.strip("~"), float(v) if v else None])
    if q[0][2] is not None: assert all(v[2] is not None for v in q) and abs(sum(v[2] for v in q)-100) < .7, (name, sum(v[2] for v in q))
    if kind == "alloy":            # a recipe by weight, counted in atoms
        k = [v[2]/WT_[N_[v[0]]["f"]] for v in q]; q = [v+[round(100*w/sum(k), 2)] for v, w in zip(q, k)]
    par = [v[0] for v in q if v[0] is not None]; w = [(v[3] if len(v) > 3 else v[2]) or 1 for v in q if v[0] is not None]; id = "A-"+re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")
    h = N_[at[cry[like]]] if like else None; metal = kind == "alloy"; lay = 6 if metal else 5; r = LR[6]+.42*(min(8, len(q))-1) if metal else 9.3
    add(id, name, "", lay, jitter(unit(h["p"]), id) if h else jitter(unit(sum(unit(N_[j]["p"])*math.sqrt(x) for j, x in zip(par, w))), id), r, h["cloud"] if h else None, "", par, note=note, kind=4, also=also.replace(",", ", "), sib=par)
    MIX_[id] = [story, kind, by, q, at[cry[like]] if like else None]
print("mixes:", len(MIX_), "| alloys", sum(m[1] == "alloy" for m in MIX_.values()), "| placed by their own pattern", sum(m[4] is not None for m in MIX_.values()))
# random corners with a real smallest gap, for the corner builder's sense of scale
rng = np.random.default_rng(1)
def rand(n, m):
    while True:
        m *= .995; P = []
        for _ in range(4000):
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if all(np.degrees(np.arccos(np.clip(v@u, -1, 1))) >= m for u in P): P.append(v)
            if len(P) == n: P = np.array(P); return np.degrees(np.arccos(np.clip(P@P.T, -1, 1)))[np.triu_indices(n, 1)]
far_ = {i["id"]: LR[6]+.42*(min(8, len(composition(i["f"])))-1) for i in items if i["kind"] == "c"}
hz = [np.array([q.x, q.y, q.z], float)*far_[q.copies] for q in rd("fair_haze.csv").itertuples() if q.copies in far_]      # haze, made by fair_test.py
SPIN = {int(q.z): [int(q.unpaired_electrons_lone_atom), int(q.natural_forms), [f.split("|") for f in q.forms_with_spin.split(";") if f][:4], float(q.polarizability_au), float(q.polarizability_unc), q.stops_being_a_magnet_K or None] for q in rd("element_spin.csv").itertuples()}
D6 = np.array([unit(n["p"]) for n in N_ if n["layer"] == 6 and n["kind"] != 4]); s3 = share(D6); print("neighbors sharing symmetry with layers:", round(s3, 3), "|", {l: sum(n["layer"] == l for n in N_) for l in range(7)}, "| no angle data:", " ".join(none))
# ---- for the corner builder: the placing formula, finer blueprints, and every distinct real corner
C36 = "0123456789abcdefghijklmnopqrstuvwxyz"
def fine(b): v = np.sqrt((b**2)[::2]/(b**2)[::2].sum()); return v
def code2(v): return "".join(C36[q//36]+C36[q % 36] for q in np.minimum(1295, np.round(v/.7*1295)).astype(int))
reps, rv, rn, rmin = [], np.zeros((0, 36)), np.zeros(0, int), []
for k, i in sorted(enumerate(items), key=lambda q: (not q[1]["note"], q[1]["kind"] != "c", q[0])):      # things people know stand for their look-alikes
    for e, n, nb, g in i["sh"]:
        if not n: continue
        v = fine(np.sqrt(curve(g))); same_n = rv[rn == n]; rmin.append((n, float(np.min(g))))
        if len(same_n) and np.linalg.norm(same_n-v, axis=1).min() < .03: continue
        rv = np.vstack([rv, v]); rn = np.append(rn, n); reps.append([base+k, e, int(n), code2(v)])
FX = np.array([fine(x) for x in X]); sig = lambda a: [float(f"{x:.5g}") for x in np.ravel(a)]
B_ = dict(m=sig(M_), c=[sig(q*SC) for q in A_], med=sig(MED), std=sig(STD), z=[code2(v) for v in FX], k=reps)
# how close is close? the usual gap from a random corner to its nearest real one
rr = np.random.default_rng(5); gaps = {n: np.percentile([np.linalg.norm(rv[rn == n]-fine(np.sqrt(curve(rand(n, 60 if n < 9 else 50)))), axis=1).min() for _ in range(200)], [10, 25, 50]).round(3).tolist() for n in (3, 4, 5, 6, 8)} if "--look" in sys.argv else None
if gaps: print("distinct corners", len(reps), {int(n): int((rn == n).sum()) for n in sorted(set(rn))}, "| random corner to nearest real one, 10/25/50%:", gaps, "| smallest real gap between neighbors, 1% and 5%:", np.percentile([q for _, q in rmin], [1, 5]).round(1))
fam = lambda q: rnd(aim(np.sqrt(curve([q])))); PP = [{**p, "s": [[s[0], *rnd(unit((np.array(s[1:4])-MED)/STD)), s[4], s[5], *s[1:4]] for s in p["s"]]} for p in J]
# ---- heat and squeeze: every clean measured series. Left out: a corner that changes while the symmetry does not (a neighbor slipped past
# the distance cut-off), a corner lost to half-filled spots, and second studies of the same mineral.
ser, left = {}, []
for p in paths:
    kc = [{(x[0], x[2]) for x in s} for s in p["cs"]]; bad = any(a != b and g == h for a, b, g, h in zip(kc, kc[1:], p["sg"], p["sg"][1:])) or any({e for e, _ in a} != {e for e, _ in kc[0]} for a in kc)
    if bad: left.append(f"{p['name']} {p['kind']}"); continue
    k = (p["name"], p["kind"])
    if k not in ser or (len(p["V"]), p["V"][-1]-p["V"][0]) > (len(ser[k]["V"]), ser[k]["V"][-1]-ser[k]["V"][0]): ser[k] = p
AX = lambda c, v: f"{nm[c[0]]} with {c[1]}: {v:g}°"
HS = []
for (n, k), p in sorted(ser.items()):
    u = [unit((q-MED)/STD) for q in p["q"]]; tx = []
    for v, c in enumerate(p["cs"]):
        w = words([x for x in c if x[0] not in "O F Cl Br I S Se Te N".split()] or c); tx.append(f"{nm[w[0]]}: {w[1]} neighbors" if any(a != b for a, b in zip(p["sg"], p["sg"][1:])) else AX(p["corner"][0], p["corner"][1][v]) if p["corner"] else "")
    HS.append([at[next(i["id"] for i in items if i["name"] == n)], k, [round(float(v), 2) for v in p["V"]], [round(float(x), 4) for q in u for x in q], tx, p["source"], [p["sg"][j] != p["sg"][j-1] for j in range(1, len(u))], round(max(float(np.degrees(np.arccos(np.clip(a@b, -1, 1)))) for a in u for b in u), 1)])
print("heat and squeeze:", sum(h[1] == "T" for h in HS), "heated,", sum(h[1] == "P" for h in HS), "squeezed | left out:", left, "| widest turn, degrees:", np.percentile([h[7] for h in HS], [25, 50, 75, 90]).round(1), "| hold still (<1 degree):", sum(h[7] < 1 for h in HS))
# ---- everything that can be watched moving, in one format: the clean series above and the calculated bonding events
KNOWN = {(n, k): (t, note) for n, k, t, note in PICK}; KNOWN["Marshite", "P"] = ("Copper iodide (marshite)", "Silver iodide's cousin. It takes a few extra stops on the way."); MV = []
for (n, k), h in zip(sorted(ser), HS):
    p = ser[n, k]; t, note = KNOWN.get((n, k), (n, notes.get(n, ""))); t = "Silver iodide (miersite)" if n == "Miersite" else t
    MV.append(dict(n=t, i=h[0], u=k, k="Measured", note=note, src=h[5], br=h[6], s=[[h[2][j], *h[3][3*j:3*j+3], code(p["B"][j]), h[4][j]] for j in range(len(h[2]))]))
for p in PP:
    if p["u"] == "bond": MV.append(dict(n=p["n"], i=-1, u="bond", k=p["k"], note=p["note"], src=p["src"], br=[False]*(len(p["s"])-1), s=[x[:6] for x in p["s"]]))
RG = {"carbon, 2 to 3 partners": ("c2", "A straight carbon bends flat as a new partner joins."), "carbon, 3 to 4 partners": ("c3", "A flat carbon lifts into a tent as a new partner joins."), "boron, 3 to 4 partners": ("b", "A flat boron lifts into a tent as a new partner joins."), "aluminum, 3 to 4 partners": ("al", "A flat aluminum lifts into a tent as a new partner joins."), "silicon, 4 to 5 partners": ("si", "Silicon makes room for a fifth partner.")}
for m in MV:                             # the two roads that were here before the reactions test
    if m["u"] == "bond": m["g"] = "c2" if "dioxide" in m["n"] else "b"
for p in json.load(open(os.path.join(HERE, "data", "reaction_paths.json"), encoding="utf-8")):       # made with reaction_test.py
    if p["name"] in ("Carbon dioxide + hydroxide", "Boron trifluoride + ammonia"): continue
    ZP = [np.sqrt(curve(s["angles"], s["weights"])) for s in p["steps"]]; g, note = RG[p["group"]]
    MV.append(dict(n=p["name"], i=-1, u="bond", k="Calculated", g=g, note=note, src="GFN2-xTB, this project", br=[False]*(len(ZP)-1), s=[[s["bond"], *rnd(aim(v)), code(v), f"Average corner angle: {s['old_angle']}°"] for s, v in zip(p["steps"], ZP)]))
print("can be watched:", len(MV))
# ---- the info sheets
def system(h):
    """Crystal family from the space group symbol."""
    t = [x for x in h.split("%")[0].replace("*", "").split()[1:] if x]; f = t[0] if t else "1"
    if len(t) > 1 and t[1] in ("3", "-3"): return "cubic"
    if f.startswith(("3", "-3")): return "trigonal"
    if f.startswith(("6", "-6")): return "hexagonal"
    if f.startswith(("4", "-4")): return "tetragonal"
    q = [x for x in t if x != "1"]
    if not q or q[0] in ("-1",): return "triclinic"
    return "orthorhombic" if len(q) == 3 else "monoclinic"
A64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+-"; two = lambda v: (lambda q: A64[q//64]+A64[q % 64])(int(min(4095, max(0, round((v+20)/40*4095)))))
def bridged(g, p, d):
    """Ice only: pairs of oxygens with no hydrogen between them do not count as linked."""
    if g.get("hyd") is None: return d
    h = np.linalg.norm(g["hyd"]-p, axis=1); d = d.copy()
    for k in np.where((d > .3) & (d < 3.1))[0]:
        if (h+np.linalg.norm(g["hyd"]-g["allP"][k], axis=1)).min() >= d[k]+.25: d[k] = 99
    return d
def chunk(g, start, big=30, cap=46):
    """A piece of the crystal: walk outward along bonds from one atom."""
    P3, E3, S3, reach = g["allP"], g["allE"], g["site"], g["reach"]; to = lambda i: reach.get((i, "to"), set())
    def near(k):
        d = bridged(g, P3[k], np.linalg.norm(P3-P3[k], axis=1)); i = S3[k]; o = np.zeros(len(d), bool)
        if i in reach: o |= (d > .3) & (d <= reach[i]) & (np.array([e in to(i) for e in E3]) if to(i) else True)
        o |= (d > .3) & (d <= np.array([reach.get(j, 0) if (not to(j) or E3[k] in to(j)) else 0 for j in S3])); return [int(x) for x in np.argsort(d) if o[x]]
    c = int(np.argmin(np.linalg.norm(P3-start, axis=1))); got, B, line_ = [c], [], [c]
    while line_ and len(got) < big:
        k = line_.pop(0); nb_ = near(k)
        if len(got)+len([x for x in nb_ if x not in got]) > cap: break
        for x in nb_:
            if x not in got: got.append(x); line_.append(x)
    ix = {k: q for q, k in enumerate(got)}
    for k in got:
        for x in near(k):
            if x in ix and ix[x] > ix[k]: B.append((ix[k], ix[x]))
    return [str(E3[k]) for k in got], P3[got]-P3[c], sorted(set(B))
def pack(E_, P_, B): els = sorted(set(E_)); return [" ".join(els), "".join(A64[els.index(e)]+two(p[0])+two(p[1])+two(p[2]) for e, p in zip(E_, P_)), "".join(A64[a]+A64[b] for a, b in B)]
per = defaultdict(int)
for q in recs.values(): per[q["name"]] += 1
cc = rd("crystals.csv").set_index("card_id"); INF, vec = {}, defaultdict(list); fail = 0; r1 = lambda v: round(float(v), 1)
for k, i in enumerate(items):
    if i["kind"] != "c": continue
    q = recs[int(i["id"][2:])]; g = {}; res = corners(q, composition(q["formula"]), True, g)[0]; m = {}
    for e, nb, n, a, d in res: m.setdefault((e, n, "/".join(nb)), []).append((a, d))
    rows_ = [[e, int(n), nb, r1(np.median((lambda x: x[x < 135] if n == 6 and (x < 135).any() else x)(np.concatenate([x[0] for x in l])))), r1(min(x[0].min() for x in l)), r1(max(x[0].max() for x in l)), round(float(min(x[1] for x in l)), 2)] for (e, n, nb), l in m.items()]
    mid = max((h for h in g["home"] if h[0] in g["reach"]), key=lambda h: (h[1] not in "O F Cl Br I S Se Te N H".split(), -g["reach"][h[0]]), default=g["home"][0])
    try: ch = pack(*chunk(g, mid[2]))
    except Exception: ch = None; fail += 1
    for h in g["home"]:                               # real neighbor directions, for the corner cards
        if h[0] in g["reach"]:
            d = bridged(g, h[2], np.linalg.norm(g["allP"]-h[2], axis=1)); to = g["reach"].get((h[0], "to")); o = (d > .3) & (d <= g["reach"][h[0]]) & (np.array([e in to for e in g["allE"]]) if to else True); v = g["allP"][o]-h[2]
            if (h[1], len(v)) in cb: u = v/np.linalg.norm(v, axis=1)[:, None]; a = np.degrees(np.arccos(np.clip(u@u.T, -1, 1)))[np.triu_indices(len(u), 1)]; vec[h[1], len(v)].append((float(np.linalg.norm(np.sqrt(curve(a))-cb[h[1], len(v)]))+(0 if i["note"] else .06), i["name"], [h[1]]+[str(e) for e in g["allE"][o]], np.vstack([[0, 0, 0], v]), float(d[o].min()), float(d[o].max())))
    c = cc.loc[i["id"]]; dn = q["crystal_density"]; tt = re.sub(r"\s+", " ", re.sub(r"_cod_database_code\s*\d+|_database_code\S*\s*\d*|<missing>", "", q["pub_title"] or "")).strip()
    INF[at[i["id"]]] = [system(q["hm_notation"]), c.space_group, [float(q[x]) for x in ("a", "b", "c", "alpha", "beta", "gamma")], None if dn in (None, "None", "") else float(dn), g["cell_atoms"], rows_, c.conditions, tt[:170], per[i["name"]]-1, ch, float(c.average_off_cube_deg)]
SMALL = json.load(open(os.path.join(HERE, "data", "small_shapes.json")))      # pictures for the small molecules, made by build_small.py
mol = rd("molecules.csv").set_index("card_id"); ag = rd("angles.csv"); ag = ag[ag.check == ""]
for i in items:
    if i["kind"] == "m":
        a_ = ag[ag.casno.astype(str) == i["id"][2:]]; mm = mol.loc[i["id"]] if i["id"] in mol.index else None; num = lambda v: None if v in ("", None) else float(v)
        INF[at[i["id"]]] = [[[f"{x.a}–{x.b}–{x.c}", round(float(x.angle_deg), 2)] for x in a_.itertuples()], num(mm.weakest_bond_kJ) if mm is not None else None, None, a_.source.iloc[0] if len(a_) else "", num(mm.most_off_cube_deg) if mm is not None else None]
        q = SMALL.get(i["id"])
        if q: INF[at[i["id"]]] += [pack(q["elements"], np.array(q["xyz"]), [tuple(b) for b in q["bonds"]]), int(q["exact"]), q["off"], q["checked"]]
    if i["kind"] == "f":
        f_ = fs[i["name"]]; m = {}
        for e, n, nb, a in i["sh"]: m.setdefault((e, n, nb), []).append(a)
        INF[at[i["id"]]] = [[[e, int(n), nb, r1(np.median(np.concatenate(l))), r1(min(x.min() for x in l)), r1(max(x.max() for x in l)), None] for (e, n, nb), l in m.items()], " ".join(f_["elements"]), [round(v*100) for p_ in f_["xyz"] for v in p_], [v for b in f_["bonds"] for v in b]]
for k_ in cK:
    v = sorted(vec.get(k_, []), key=lambda x: x[0]); n_ = defaultdict(int)
    for _, nb in C[k_]:
        for e in nb.split("/"): n_[e] += 1
    q = np.concatenate([g for g, _ in C[k_]]); INF[at[f"K-{k_[0]}-{k_[1]}"]] = [r1(np.median(q)), r1(q.min()), r1(q.max()), len(C[k_]), sorted(n_.items(), key=lambda x: -x[1])[:6], [r1(100*min(x[4] for x in v)), r1(100*max(x[5] for x in v))] if v else None, v[0][1] if v else None, pack(v[0][2], v[0][3], [(0, j) for j in range(1, len(v[0][2]))]) if v else None]
sh_ = rd("shapes.csv"); sh_ = sh_[sh_.source.str.contains("CCCBDB")]; nn_ = lambda v: None if v in ("", None) or v != v else float(v)
for x in E.itertuples():
    INF[at["E-"+x.symbol]] = [int(x.z), x.wave_shape, int(x.solved_closes), x.electrons, nn_(x.first_ionization_eV), nn_(x.electronegativity), nn_(x.electron_affinity_eV), x.charges, nn_(x.bond_radius_pm), nn_(x.outer_radius_pm), x.state, nn_(x.melts_K), nn_(x.boils_K), nn_(x.density_g_cm3), nn_(x.weight), nn_(x.commonest_mass_number), x.stable_forms, x.longest_half_life, str(x.found), [[q.bonds, float(q.typical_angle_deg), float(q.lowest_deg), float(q.highest_deg), int(float(q.measurements))] for q in sh_[sh_.symbol == x.symbol].itertuples()]]
print("sheets:", len(INF), "| no 3D chunk:", fail, "| crystal families:", {k: sum(1 for n in N_ if n["layer"] == 6 and n["kind"] != 4 and INF[at[n["id"]]][0] == k) for k in ("cubic", "hexagonal", "trigonal", "tetragonal", "orthorhombic", "monoclinic", "triclinic")})
for b, t in BLD.items(): INF[at[b]] = [t]
for b, t in MIX_.items(): INF[at[b]] = t
# ---- heat everything: [wobble in Å, lets go at K, what happens, boils at K]
from heat_all import wobble, LIMIT
HW = {}; MP = rd("melting.csv").set_index("card_id"); HS_ = {"OPEN_NTBKM": "Bradley open melting point set", "CRC_ORG": "CRC Handbook", "CRC_INORG": "CRC Handbook", "WEBBOOK": "NIST WebBook", "COMMON_CHEMISTRY": "CAS Common Chemistry", "WIKIDATA": "Wikidata", "HEOS": "CoolProp equations of state", "YAWS": "Yaws handbook"}
for i in items:
    j = at[i["id"]]; w = snap = None; src = ""; k, what, boil = None, "", None; mp = MP.loc[i["id"]] if i["id"] in MP.index else None
    if i["kind"] == "c":
        w = wobble(db, int(i["id"][2:])); one = re.fullmatch(r"([A-Z][a-z]?)[\d.]*", i["f"].strip())
        if i["name"] in LIMIT: k, what = LIMIT[i["name"]]; src = "hand"
        elif one and i["name"] != "Graphite nitrate": q = INF[at["E-"+one[1]]]; k, what, boil = q[11], "melts", q[12]; src = "element"
        if mp is not None and what in ("", "melts") and src != "element": k, what, src = float(mp.melts_K), "melts", HS_[mp.melt_source]; boil = float(mp.boils_K) if mp.boils_K not in ("", None) else None
    else:
        if mp is not None:
            k = float(mp.melts_K) if mp.melts_K not in ("", None) else None; boil = float(mp.boils_K) if mp.boils_K not in ("", None) else None; src = " and ".join(dict.fromkeys(HS_[q] for q in (mp.melt_source, mp.boil_source) if q)); what = "melts"
            if k is None: k, boil, what = boil, None, "boils"
    HW[j] = [None if w is None else round(w, 3), k, what, boil, None if snap is None else round(snap), src]
for x in E.itertuples(): q = INF[at["E-"+x.symbol]]; HW[at["E-"+x.symbol]] = [None, q[11], "melts", q[12], None, "element"]
print("heat everything:", {l: (sum(N_[j]["layer"] == l for j in HW), sum(N_[j]["layer"] == l and v[1] is not None for j, v in HW.items())) for l in (3, 5, 6)}, "(all, limit known) | measured wobble:", sum(v[0] is not None for v in HW.values()))
GR = dict(zip(rd('famous.csv')['name'], rd('famous.csv')['group']))
MAG = json.load(open(os.path.join(HERE, "data", "magnets.json"), encoding="utf-8"))      # made with mag_test.py
js = json.dumps(dict(G=[[m["f"], m["k"], m["d"], [m["share"].get(k, 0) for k in ("opposite", "same", "tilted")], [m["bend"].get(k) for k in ("opposite", "same", "tilted")], m["T"], m["e"]] for m in sorted(MAG, key=lambda m: m["f"])], M=SPIN, I=INF, W=HW, B=B_, S=HS, Q={**{i['id']: GR[i['name']] for i in items if i['kind'] == 'f'}, **{b: 'stuff' for b in BLD}}, L=[[n["id"], n["name"], n["f"], n["layer"], n["kind"], rnd(n["p"]), None if n["cloud"] is None else rnd(n["cloud"]), n["z"], n["par"], n["nn"], n["sib"], n["cr"], n["src"], n["note"], n["also"]] for n in N_], P=MV, R=[[t, *fam(t), *rnd(place(np.sqrt(curve([t]))))] for t in range(50, 181, 2)], H=[round(float(v), 1) for p in hz for v in p], T=[round(float(s3), 3), T[1]["neighbors_sharing_symmetry"], T[3]["neighbors_sharing_symmetry"]]), ensure_ascii=False, separators=(",", ":"), default=lambda o: o.item())
pd.DataFrame([dict(card_id=n["id"], name=n["name"], layer=n["layer"], x=round(n["p"][0], 3), y=round(n["p"][1], 3), z=round(n["p"][2], 3)) for n in N_]).to_csv(os.path.join(OUT, "layer_map.csv"), index=False, lineterminator="\n")
page = os.path.join(HERE, "layers", "index.html"); h = open(page, encoding="utf-8").read(); h = re.sub(r"/\*MAP\*/.*?/\*ENDMAP\*/", lambda _: "/*MAP*/"+js+"/*ENDMAP*/", h, flags=re.S); open(page, "w", encoding="utf-8", newline="\n").write(h); print("layer page data", len(js)//1000, "KB")
z_ = len(gzip.compress(open(os.path.join(HERE, "layers", "index.html"), "rb").read()))/1e6; r_ = os.path.getsize(os.path.join(HERE, "layers", "index.html"))/1e6
print(f"ROOM: page {r_:.1f} MB of the 16 MB one page may hold; {z_:.1f} MB to download, aim to stay under 5 for phones ({100*z_/5:.0f}% used)"+("  <<< TIME TO SPLIT IT OR MOVE TO THE APP" if z_ > 4 or r_ > 12 else ""))
