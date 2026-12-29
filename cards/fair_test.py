"""Fair random crystals: does the map's empty space, and its sorting by symmetry, survive when the made-up crystals obey real crystal rules?

  python cards/build_angles.py merged.db --look      (makes /tmp/ang.pkl)
  python cards/fair_test.py merged.db OUTFOLDER [batches, default 10]   (about 8 minutes on 2 cores)

Each made-up crystal copies one real crystal's box, space group, recipe and kinds of sites. Only the free parts of the atom positions are drawn at random,
then atoms are pushed apart until no pair is closer than 90% of the closest such pair in the real crystal. Bonds, corners and blueprints come from the same code as the real ones.
Axes are frozen (data/axes.json). Settings were fixed before looking at results: 90% gap, 8 tries, far = more than 10% of the map radius.
"""
import json, os, pickle, sqlite3, sys, time
from base64 import b64encode
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_crystals import corners, composition, element, operation, numbers, SHIFT, OUT
GRID = np.arange(40, 181, 2.)
def curve(g): g = np.asarray(g, float); k = (np.exp(-.5*((GRID[:, None]-g)/9)**2)+np.exp(-.5*((360-GRID[:, None]-g)/9)**2)).sum(1); return k/k.sum()
blueprint = lambda cs: np.sqrt(np.mean([curve(g) for g in cs], 0))
pack = lambda a: b64encode(np.round(np.asarray(a, float)*4e6).astype("<i4").tobytes()).decode()
def setup(r):
    """Kept sites, symmetry, which way each site is free to move, and the real closest distance for every pair of elements."""
    parts = composition(r["formula"]); names = json.loads(r["atoms_sites"]); n = len(names); E = [element(x, parts) for x in names]
    xyz = np.stack([numbers(r["atoms_"+q], n) for q in "xyz"], 1); occ = numbers(r["atoms_occupancy"], n) if r["atoms_occupancy"] not in (None, "0") else np.ones(n)
    occ = np.where((occ <= 0) | (occ > 1), 1, occ) if len(occ) == n else np.ones(n); keep = []
    for i in sorted(range(n), key=lambda i: -occ[i]):
        if E[i] != "H" and not any(np.abs((xyz[i]-xyz[j]+.5) % 1-.5).max() < .012 for j in keep): keep.append(i)
    a, b, c = (float(r[k]) for k in "abc"); al, be, ga = (np.radians(float(r[k])) for k in ("alpha", "beta", "gamma")); cx = np.cos(be); cy = (np.cos(al)-np.cos(be)*np.cos(ga))/np.sin(ga)
    L = np.array([[a, 0, 0], [b*np.cos(ga), b*np.sin(ga), 0], [c*cx, c*cy, c*np.sqrt(max(0, 1-cx*cx-cy*cy))]])
    ops = [operation(t) for t in json.loads(r["symmetry_xyz"])]; R = np.array([o[0] for o in ops]); S = np.array([o[1] for o in ops]); sites = []
    for i in keep:
        q = np.einsum("nij,j->ni", R, xyz[i])+S; still = [k for k in range(len(R)) if np.linalg.norm(((q[k]-xyz[i]+.5) % 1-.5)@L) < .12]
        P = R[still].mean(0); T = np.mean([S[k]-np.round(q[k]-xyz[i]) for k in still], 0)      # x -> P x + T lands on the same kind of site
        u, first = [], []
        for k in range(len(R)):
            if not any(np.linalg.norm(((q[k]-v+.5) % 1-.5)@L) < .12 for v in u): u.append(q[k]); first.append(k)
        sites.append((E[i], P, T, first, xyz[i], int(np.linalg.matrix_rank(P, tol=1e-6))))
    return parts, sites, R, S, L, [names[i] for i in keep]
def dist(X, sites, R, S, L):
    """Vectors from each kept site to every atom around it."""
    P = np.concatenate([(np.einsum("nij,j->ni", R[s[3]], x)+S[s[3]]) for x, s in zip(X, sites)]); own = np.concatenate([[k]*len(s[3]) for k, s in enumerate(sites)])
    d = P[None]-X[:, None]; d -= np.round(d); return ((d[:, :, None]+SHIFT[None, None])@L).reshape(len(X), -1, 3), np.repeat(own, 27)
def one(a):
    r, seed = a; t0 = time.time()
    try: parts, sites, R, S, L, lab = setup(r)
    except Exception as e: return r["id"], "unreadable", None
    free = sum(s[5] for s in sites); el = np.array([s[0] for s in sites]); X0 = np.array([s[4] for s in sites]); cell = sum(len(s[3]) for s in sites)
    if not free: return r["id"], "fixed", None
    if cell > 400: return r["id"], "big", None
    v, own = dist(X0, sites, R, S, L); l = np.linalg.norm(v, axis=2); l[l < .05] = 99; key = lambda a, b: a+"|"+b if a < b else b+"|"+a; gap = {}
    for i in range(len(el)):
        for e in set(el): k = key(el[i], e); gap[k] = min(gap.get(k, 99), l[i][el[own] == e].min())
    if min(gap.values()) < .9: return r["id"], "disordered", None
    G = np.array([[gap[key(a, b)] for b in el] for a in el]); Li = np.linalg.inv(L); rng = np.random.default_rng([int(r["id"]), seed]); why = "crowded"
    for _ in range(8):
        X = np.array([s[1]@rng.random(3)+s[2] for s in sites])
        for it in range(250):
            v, own = dist(X, sites, R, S, L); l = np.linalg.norm(v, axis=2); l[np.arange(len(X))[:, None] == own] += np.where(l[np.arange(len(X))[:, None] == own] < 1e-6, 99, 0)
            lack = np.clip(G[:, own]*.95-l, 0, None); lack[l > 50] = 0
            if (l >= .9*G[:, own]).all(): break
            if it < 249:
                step = -(v/np.maximum(l, .05)[:, :, None]*lack[:, :, None]).sum(1)*.5; m = np.linalg.norm(step, axis=1, keepdims=True); step *= np.minimum(1, .6/np.maximum(m, 1e-9)); step += rng.normal(size=step.shape)*.03*(lack.max(1, keepdims=True) > 0)
                X = np.array([s[1]@(x+t@Li)+s[2] for x, t, s in zip(X, step, sites)])
            if time.time()-t0 > 12: return r["id"], "crowded", None
        else: continue
        q = dict(r); q["atoms_sites"] = json.dumps(lab); q["atoms_occupancy"] = "0"
        for k, c in enumerate("xyz"): q["atoms_"+c] = pack(X[:, k] % 1)
        try: res = corners(q, parts, True)[0]
        except Exception: res = None
        if res: return r["id"], "ok", blueprint([x[3] for x in res])
        why = "no corners"
    return r["id"], why, None
def run(rows, seed, n=2):
    with Pool(n) as p: return p.map(one, [(r, seed) for r in rows], chunksize=8)
if __name__ == "__main__":
    from scipy.spatial import cKDTree
    DB, TO, NB = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 10
    items = pickle.load(open("/tmp/ang.pkl", "rb"))[0]; cr = [i for i in items if i["kind"] == "c"]; db = sqlite3.connect(DB); db.row_factory = sqlite3.Row
    recs = {r["id"]: dict(r) for r in db.execute("select c.*, m.name, s.symmetry_xyz from cif c join minerals m on m.id=c.mineral_id join spacegroups s on s.id=c.spacegroup_id")}
    rows = [dict(recs[int(i["id"][2:])], name=i["name"], **({"formula": "H2 O"} if i["name"].startswith("Ice") else {})) for i in cr]
    runs = [run(rows, s) for s in range(1, NB+1)]; st = np.array([[o[1] for o in r] for r in runs]); use = np.where((st == "ok").all(0))[0]; fixed = np.where(st[0] == "fixed")[0]
    print({k: int((st[0] == k).sum()) for k in set(st[0])}, "| scrambled in every batch", len(use))
    AX = json.load(open(os.path.join(OUT, "axes.json"))); A, M = np.array(AX["axes"]), np.array(AX["mean"]); place = lambda B: (np.asarray(B)-M)@A.T*AX["scale"]; aim = lambda Y: (lambda v: v/np.linalg.norm(v, axis=1, keepdims=True))((Y-AX["median"])/np.array(AX["spread"]))
    XR = np.array([blueprint(i["cs"]) for i in cr]); sg = np.array([i["sg"] for i in cr]); g = sg[use]; XF = np.array([[r[k][2] for k in use] for r in runs]); YF = [place(x) for x in XF]; YR = place(XR)
    far = lambda a, b: np.mean(cKDTree(b).query(a)[0]/9 > .1)
    def score(X, g, k=5):
        X = X+1e-9*np.random.default_rng(0).normal(size=X.shape); I = cKDTree(X).query(X, k=k+1)[1]; I = np.array([[j for j in r if j != i][:k] for i, r in enumerate(I)]); return np.mean(g[I] == g[:, None])
    def dedupe(X, g, t):
        keep = []
        for i in range(len(X)):
            if not any(g[j] == g[i] and np.linalg.norm(X[i]-X[j]) < t for j in keep): keep.append(i)
        return np.array(keep)
    n = np.arange(3000)+.5; ph, th = np.arccos(1-2*n/3000), np.pi*(1+5**.5)*n; SP = np.c_[np.cos(th)*np.sin(ph), np.sin(th)*np.sin(ph), np.cos(ph)]; hit = lambda D: cKDTree(D).query(SP)[0] <= 2*np.sin(np.radians(2.5)); rb = hit(aim(YR))
    T = [("farther than 10% of the map from any fair random crystal (second number: random against another batch)", np.mean([far(YR[use], y) for y in YF]), np.mean([far(a, b) for i, a in enumerate(YF) for j, b in enumerate(YF) if i != j])),
        ("nearest five share the space group, full blueprint", score(XR[use], g), np.mean([score(x, g) for x in XF])), ("nearest five share the space group, 3D cloud", score(YR[use], g), np.mean([score(y, g) for y in YF]))]
    for t in (.02, .05, .1): k = dedupe(XR[use], g, t); T.append((f"same, full blueprint, near-twins removed (same group, gap under {t})", score(XR[use][k], g[k]), np.mean([score(x[q], g[q]) for x in XF for q in [dedupe(x, g, t)]])))
    T += [("share of directions with a crystal within 5 degrees", rb.mean(), np.mean([hit(aim(np.concatenate([y, YR[fixed]]))).mean() for y in YF])), ("blank directions that all fair batches together reach", np.nan, (hit(np.concatenate([aim(y) for y in YF])) & ~rb).sum()/(~rb).sum())]
    T = pd.DataFrame(T, columns=["check", "real", "fair_random"]).round(3); print(T.to_string()); os.makedirs(TO, exist_ok=True); T.to_csv(os.path.join(TO, "fair_test.csv"), index=False, lineterminator="\n")
    pd.DataFrame([[cr[k]["id"], s+1, o[1], *(np.round(aim(place(o[2][None]))[0], 4) if o[1] == "ok" else (0, 0, 0))] for s in range(NB) for k, o in enumerate(runs[s])], columns="copies batch how x y z".split()).to_csv(os.path.join(TO, "fair_all.csv"), index=False, lineterminator="\n")      # every batch, for constellation_test.py (not kept in the repo)
    pd.DataFrame([[cr[k]["id"], s+1, *np.round(aim(place(o[2][None]))[0], 4)] for s in range(min(2, NB)) for k, o in enumerate(runs[s]) if o[1] == "ok"], columns="copies batch x y z".split()).to_csv(os.path.join(TO, "fair_haze.csv"), index=False, lineterminator="\n")
