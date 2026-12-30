"""Runs the second locked hump test (hump_locked2.json; the first is hump_locked.json with hump_test.csv). python hump_test.py <GMTKN55 folder>   Needs PySCF, tblite, geometric, rdkit. Writes hump_test2.csv and hump_tops2.json."""
import csv, glob, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); G = sys.argv[1]; sys.argv = ["x", "j", str(os.cpu_count())]; sys.path.insert(0, HERE)
import numpy as np, hump as H
from rdkit import Chem
NOH = Chem.SmilesParserParams(); NOH.removeHs = False
def xyz(d): l = [q.split() for q in open(os.path.join(G, d, "struc.xyz")).read().split("\n")[2:]]; l = [q for q in l if len(q) >= 4]; return [q[0].capitalize() for q in l], np.array([[float(v) for v in q[1:4]] for q in l])
def task(r):
    S, X, P, B, o = [], [], [], [], 0
    for d in r["into"]:
        s, x = xyz(d); b = H.bonds(s, x); left = set(range(len(s)))
        while left:             # each piece on its own, also when one file holds two
            g = {min(left)}
            while True:
                n = g | {k for i, j in b for k in (i, j) if i in g or j in g}
                if n == g: break
                g = n
            left -= g; g = sorted(g); m = {a: o+k for k, a in enumerate(g)}; B += [tuple(sorted((m[i], m[j]))) for i, j in b if i in m]; P.append(list(range(o, o+len(g)))); S += [s[a] for a in g]; X.append(x[g]+[[8.*len(P), 0, 0]]); o += len(g)
    m = Chem.AddHs(Chem.MolFromSmiles(r["out"], NOH)); return dict(sym=S, X=np.vstack(X).tolist(), pieces=P, in_bonds=B, out_sym=[a.GetSymbol() for a in m.GetAtoms()], out_bonds=[tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()], unpaired=r["unpaired"])
def start(r):       # what goes in, each piece settled with the climbing method, then the big-basis energy
    e = 0
    for d, u in zip(r["into"], r["unpaired_each"]):
        s, x = xyz(d); f = H.Good(s, 0, u)
        if len(s) > 1: y, ok = H.geo(s, x, f, None, False, 60); x = y if ok else x
        e += H.strong(s, x.ravel()/H.A, 0, u)[0]
    return e
if __name__ == "__main__":
    F = os.path.join(HERE, ".hump_done2.json"); L = json.load(open(os.path.join(HERE, "hump_locked2.json"))); D = json.load(open(F)) if os.path.exists(F) else {}
    for r in L["reactions"]:
        if r["name"] in D: continue
        t = time.time()
        try: q = H.find(task(r), say=lambda **k: print("   ", k, round(time.time()-t), flush=True)); q["hump"] = (q["energy"]-start(r)) if q["ok"] else None
        except Exception as e: q = dict(ok=False, why=f"{type(e).__name__}: {e}"[:200], hump=None)
        q["total_seconds"] = round(time.time()-t); D[r["name"]] = q; json.dump(D, open(F, "w")); print("##", r["name"], "|", q.get("hump") and round(q["hump"], 1), "| published", r["published_kJ"], "|", q.get("log"), q.get("why"), q["total_seconds"], "s", flush=True)
    R = [(r, D[r["name"]]) for r in L["reactions"]]; C = [(r, q) for r, q in R if r["counts"]]; miss = np.array([abs(q["hump"]-r["published_kJ"]) for r, q in C if q["ok"]]); right, wrong = int((miss <= 20).sum()), int((miss > 20).sum()); good = right >= 10 and wrong <= 1 and np.median(miss) <= 10
    with open(os.path.join(HERE, "hump_test2.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(["reaction", "counts", "published_kJ", "found_kJ", "miss_kJ", "way_down_cm-1", "seconds", "why_not"]); [w.writerow([r["name"], "yes" if r["counts"] else "no", r["published_kJ"], round(q["hump"], 1) if q["ok"] else "", round(q["hump"]-r["published_kJ"], 1) if q["ok"] else "", q.get("way_down_cm", ""), q["total_seconds"], q.get("why") or ""]) for r, q in R]
    json.dump({r["name"]: dict(X=q["X"], sym=task(r)["sym"], changed=q["changed"]) for r, q in R if q["ok"]}, open(os.path.join(HERE, "hump_tops2.json"), "w"), separators=(",", ":"))
    print("RESULT", right, "right,", wrong, "wrong,", len(C)-right-wrong, "not found, of", len(C), "| middle miss", np.median(miss).round(1), "|", "PASS" if good else "FAIL")
