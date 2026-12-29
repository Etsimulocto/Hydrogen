"""Which clumps in the sky seen from the zero point are real? Rules locked first in data/constellation_test_locked.json.

  python3 fair_test.py merged.db OUTFOLDER 20         (about 16 minutes; writes OUTFOLDER/fair_all.csv)
  python3 constellation_test.py OUTFOLDER/fair_all.csv
Writes data/constellations_raw.json (members and numbers) for build_sky.py.
"""
import json, os, re, sys
from collections import Counter
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CAP, SAME = np.cos(np.radians(4)), np.cos(np.radians(2)); U = lambda v: v/np.linalg.norm(v, axis=1)[:, None]
C = pd.read_csv(os.path.join(HERE, "data", "crystals.csv")).set_index("card_id"); A = pd.read_csv(sys.argv[1]); LM = pd.read_csv(os.path.join(HERE, "data", "layer_map.csv")).set_index("card_id"); NB = A.batch.max()
def recipe(f):
    st = [Counter()]
    for e, c, o, m in re.findall(r"([A-Z][a-z]?)([\d.]*)|(\()|\)([\d.]*)", str(f)):
        if e: st[-1][e] += float(c or 1)
        elif o: st.append(Counter())
        elif len(st) > 1:
            for k, v in st.pop().items(): st[-1][k] += v*float(m or 1)
    c = st[0]; low = min(c.values(), default=1); return tuple(sorted((k, round(v/low, 1)) for k, v in c.items()))
how = A.pivot(index="copies", columns="batch", values="how"); free = how.index[(how == "ok").all(axis=1)]; pinned = how.index[(how[1] == "fixed")]; print("crystals in every scrambled sky", len(free), "| pinned by symmetry", len(pinned), "| left out", len(how)-len(free)-len(pinned))
rec = {k: recipe(C.formula[k]) for k in how.index}
def stars(ids, D):
    """One star per recipe within 2 degrees."""
    keep = []; by = {}
    for i, k in enumerate(ids):
        if all(D[i]@D[j] < SAME for j in by.get(rec[k], [])): keep.append(i); by.setdefault(rec[k], []).append(i)
    return [ids[i] for i in keep], D[keep]
G = lambda ids: U(LM.loc[ids, ["x", "y", "z"]].to_numpy(float)); real = stars(list(free), G(list(free)))
S = []
for b in range(1, NB+1):
    q = A[(A.batch == b) & A.copies.isin(free)]; S.append(stars(list(q.copies), U(q[["x", "y", "z"]].to_numpy(float))))
print("stars: real", len(real[0]), "| scrambled", [len(s[0]) for s in S])
def find(sky, others):
    ids, D = sky; n = (D@D.T > CAP).sum(1); m = np.max([(D@o[1].T > CAP).sum(1) for o in others], axis=0); core = np.where((n >= 8) & (n > m))[0]; left = set(core); out = []
    while left:
        st = [left.pop()]; g = []
        while st: i = st.pop(); g.append(i); t = [j for j in left if D[i]@D[j] > CAP]; left -= set(t); st += t
        mem = np.where((D@D[g].T > CAP).any(1))[0]
        if len({rec[ids[i]] for i in mem}) >= 8: k = max(g, key=lambda i: n[i]-m[i]); out.append(dict(ids=[ids[i] for i in mem], cores=len(g), peak=int(n[k]), luck=int(m[k]), at=D[k].round(4).tolist()))
    return sorted(out, key=lambda c: -len(c["ids"]))
R = find(real, S); L = [len(find(s, S[:i]+S[i+1:])) for i, s in enumerate(S)]; luck = float(np.mean(L)); ok = len(R) >= 5 and len(R) >= 5*luck
print(f"real sky: {len(R)} constellations | by luck: {luck:.2f} on average, {L} | {'PASS' if ok else 'FAIL'}")
fx, FD = stars(list(pinned), G(list(pinned))); P = []; left = set(range(len(fx)))
n = (FD@FD.T > CAP).sum(1)
for i in np.argsort(-n):
    if i in left and n[i] >= 8:
        g = [j for j in left if FD[i]@FD[j] > CAP]
        if len(g) >= 8: left -= set(g); P.append(dict(ids=[fx[j] for j in g], peak=len(g), at=FD[i].round(4).tolist()))
for t, X in (("tested", R), ("set by symmetry", P)):
    for c in X: print(t, len(c["ids"]), "peak", c["peak"], "luck", c.get("luck"), "|", ", ".join(C.name[k] for k in c["ids"][:400] )[:420], "|", Counter(C.space_group[k] for k in c["ids"]).most_common(3))
json.dump(dict(real=len(real[0]), luck=luck, luck_each=L, passed=bool(ok), tested=R, pinned=P), open(os.path.join(HERE, "data", "constellations_raw.json"), "w"), separators=(",", ":"))
