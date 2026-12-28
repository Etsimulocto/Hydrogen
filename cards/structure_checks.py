"""Two checks on the structure map. Needs /tmp/ang.pkl from: build_angles.py <db> --look
1. Does the spiral survive changing the blur?   2. Is the empty space impossible, or just unused?"""
import os, pickle
import numpy as np, pandas as pd
from scipy.optimize import minimize
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
H = os.path.dirname(os.path.abspath(__file__)); items = pickle.load(open("/tmp/ang.pkl", "rb"))[0]; G = np.arange(40, 181, 2.); rng = np.random.default_rng(1)
def curve(g, s): k = (np.exp(-.5*((G[:, None]-g)/s)**2)+np.exp(-.5*((360-G[:, None]-g)/s)**2)).sum(1); return k/k.sum()
bp = lambda cs, s: np.sqrt(np.mean([curve(np.asarray(c, float), s) for c in cs], 0))
def spiral(P):
    c = P.mean(0); _, sv, vt = np.linalg.svd(P-c); q = (P-c)@vt[:2].T; R = np.abs(q).max()
    def f(o, full=False):
        v = q-o; r = np.hypot(*v.T); a = np.unwrap(np.arctan2(v[:, 1], v[:, 0]))
        if r.min() < 1e-4*R or abs(a[-1]-a[0]) < 1: return 9
        k = np.polyfit(a, np.log(r), 1); e = np.std(np.log(r)-np.polyval(k, a)); return (e, np.exp(abs(k[0])*np.pi/2)) if full else e
    b = min((minimize(f, [x*R, y*R], method="Nelder-Mead") for x in np.linspace(-.9, .9, 7) for y in np.linspace(-.9, .9, 7)), key=lambda m: m.fun); return ((sv[:2]**2).sum()/(sv**2).sum(), *f(b.x, True))
cr = [k for k, i in enumerate(items) if i["kind"] == "c"]; sg = np.array([items[k]["sg"] for k in cr]); nn = lambda A, k=5: NearestNeighbors(n_neighbors=k+1).fit(A).kneighbors(A)[1][:, 1:]
rows, base = [], None
for s in (3, 5, 7, 9, 12, 16, 22):
    X = np.array([bp(i["cs"], s) for i in items]); p = PCA(3).fit(X); Y = p.transform(X); I = nn(X, 10)
    if s == 9: keep = (p, Y)
    rim = p.transform(np.array([bp([[t]], s) for t in range(60, 131, 2)])); fl, e, g = spiral(rim); J = nn(Y[cr]+1e-9*rng.normal(size=(len(cr), 3)))
    rows.append([s, fl, 100*e, g, np.mean(sg[J] == sg[:, None]), I])
ref = next(r[5] for r in rows if r[0] == 9)
T = pd.DataFrame([[*r[:5], np.mean([len(set(a) & set(b))/10 for a, b in zip(r[5], ref)])] for r in rows], columns="blur_deg flatness spiral_misfit_pct growth_per_quarter_turn neighbors_sharing_symmetry same_10_neighbors_as_blur_9".split()).round(3); print(T.to_string()); T.to_csv(os.path.join(H, "data", "structure_blur_test.csv"), index=False)

# 2. made-up things: random neighbor directions that keep a real minimum gap, with as many corners and neighbors as real crystals have
p, Y = keep; Y = Y[cr]; shapes = [[x[1] for x in items[k]["sh"]] for k in cr]; gap = [[np.min(x[3]) for x in items[k]["sh"]] for k in cr]
def rand(n, m):
    while True:
        m *= .995; P = []
        for _ in range(4000):
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if all(np.degrees(np.arccos(np.clip(v@u, -1, 1))) >= m for u in P): P.append(v)
            if len(P) == n: P = np.array(P); return np.degrees(np.arccos(np.clip(P@P.T, -1, 1)))[np.triu_indices(n, 1)]
FAKE = p.transform(np.array([bp([rand(n, min(m, 60 if n < 9 else 45)) for n, m in zip(a, b)], 9) for a, b in zip(shapes, gap)]))
FAKE2 = p.transform(np.array([bp([rand(n, min(m, 60 if n < 9 else 45)) for n, m in zip(a, b)], 9) for a, b in zip(shapes, gap)]))
R = np.percentile(np.linalg.norm(Y, axis=1), 98)
for size in (.12, .2):
    c = lambda A: set(map(tuple, np.floor(A/(R*size)).astype(int))); a, b = c(Y), c(FAKE); print("cell", size, "real fills", len(a), "random fills", len(b), "shared", len(a & b), "random cells no real thing uses", round(1-len(a & b)/len(b), 2), "real cells random never hit", round(1-len(a & b)/len(a), 2))
d = lambda A, B: NearestNeighbors(n_neighbors=1).fit(B).kneighbors(A)[0][:, 0]/R
print("share of real crystals farther than 10% of the map from any random one", np.mean(d(Y, FAKE) > .1).round(3), "| the reverse", np.mean(d(FAKE, Y) > .1).round(3)); print("typical distance from center: real", np.median(np.linalg.norm(Y, axis=1)/R).round(2), "random", np.median(np.linalg.norm(FAKE, axis=1)/R).round(2), "| real beyond 0.6:", np.mean(np.linalg.norm(Y, axis=1)/R > .6).round(3), "random:", np.mean(np.linalg.norm(FAKE, axis=1)/R > .6).round(3))
o = lambda A: np.mean(nn(A, 1).size and NearestNeighbors(n_neighbors=2).fit(A).kneighbors(A)[0][:, 1]/R); print("average gap to nearest dot: real", o(Y).round(3), "random", o(FAKE).round(3))

c = lambda A: set(map(tuple, np.floor(A/(R*.12)).astype(int))); a, b, b2 = c(Y), c(FAKE), c(FAKE2)
S = pd.DataFrame([("random crystals farther than 10% from any other random batch", np.mean(d(FAKE, FAKE2) > .1)), ("random crystals farther than 10% from any real one", np.mean(d(FAKE, Y) > .1)), ("real crystals farther than 10% from any random one", np.mean(d(Y, FAKE) > .1)),
    ("map cells random batch 1 fills that batch 2 misses", 1-len(b & b2)/len(b)), ("map cells random fills that real crystals miss", 1-len(b & a)/len(b)), ("map cells real crystals fill that random misses", 1-len(a & b)/len(a))], columns=["check", "share"]).round(3)
print(S.to_string()); S.to_csv(os.path.join(H, "data", "structure_space_test.csv"), index=False)
far = np.argsort(-d(Y, FAKE)); print([items[cr[k]]["name"] for k in far[:25]])
