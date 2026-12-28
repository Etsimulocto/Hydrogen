"""The layered structure map: distance from the center is the layer, direction is the blueprint.

  python cards/build_layers.py [amcsd_cif1.db]

Uses everything build_angles.py makes. Direction = the 3D angle map seen from its middle (medians removed, axes evened): one fixed formula.
Corners point along the average of all their measured angles, elements along the average of their corners.
Haze = made-up crystals with real neighbor counts and gaps but random directions. Writes data/layer_map.csv and layers/index.html.
"""
from build_angles import *
import hashlib
MED, STD = np.median(Y, 0), Y.std(0); unit = lambda v: v/np.linalg.norm(v); aim = lambda b: unit((place(b)-MED)/STD)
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
eD = dict(zip(EB, spread(np.array([aim(b) for b in EB.values()]), .3))); cK = list(cb); cD = dict(zip(cK, spread(np.array([aim(cb[k]) for k in cK]), .085)))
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
# haze: room for it, but random
rng = np.random.default_rng(1)
def rand(n, m):
    while True:
        m *= .995; P = []
        for _ in range(4000):
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if all(np.degrees(np.arccos(np.clip(v@u, -1, 1))) >= m for u in P): P.append(v)
            if len(P) == n: P = np.array(P); return np.degrees(np.arccos(np.clip(P@P.T, -1, 1)))[np.triu_indices(n, 1)]
hz = []
for t in range(2):
    for i in items:
        if i["kind"] == "c": hz.append(aim(blueprint([rand(s[1], min(60 if s[1] < 9 else 45, float(np.min(s[3])))) for s in i["sh"]]))*(LR[6]+.42*(min(8, len(composition(i["f"])))-1)))
D6 = np.array([unit(n["p"]) for n in N_ if n["layer"] == 6]); s3 = share(D6); print("neighbors sharing symmetry with layers:", round(s3, 3), "|", {l: sum(n["layer"] == l for n in N_) for l in range(7)}, "| no angle data:", " ".join(none))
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
B_ = dict(m=sig(pca.mean_), c=[sig(q*SC) for q in pca.components_], med=sig(MED), std=sig(STD), z=[code2(v) for v in FX], k=reps)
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
print("can be watched:", len(MV))
GR = dict(zip(rd('famous.csv')['name'], rd('famous.csv')['group']))
js = json.dumps(dict(B=B_, S=HS, Q={i['id']: GR[i['name']] for i in items if i['kind'] == 'f'}, L=[[n["id"], n["name"], n["f"], n["layer"], n["kind"], rnd(n["p"]), None if n["cloud"] is None else rnd(n["cloud"]), n["z"], n["par"], n["nn"], n["sib"], n["cr"], n["src"], n["note"], n["also"]] for n in N_], P=MV, R=[[t, *fam(t), *rnd(place(np.sqrt(curve([t]))))] for t in range(50, 181, 2)], H=[round(float(v), 1) for p in hz for v in p], T=[round(float(s3), 3), T[1]["neighbors_sharing_symmetry"], T[3]["neighbors_sharing_symmetry"]]), ensure_ascii=False, separators=(",", ":"))
pd.DataFrame([dict(card_id=n["id"], name=n["name"], layer=n["layer"], x=round(n["p"][0], 3), y=round(n["p"][1], 3), z=round(n["p"][2], 3)) for n in N_]).to_csv(os.path.join(OUT, "layer_map.csv"), index=False, lineterminator="\n")
page = os.path.join(HERE, "layers", "index.html"); h = open(page, encoding="utf-8").read(); h = re.sub(r"/\*MAP\*/.*?/\*ENDMAP\*/", lambda _: "/*MAP*/"+js+"/*ENDMAP*/", h, flags=re.S); open(page, "w", encoding="utf-8", newline="\n").write(h); print("layer page data", len(js)//1000, "KB")
