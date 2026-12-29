"""Rebuild every position from the raw angles, using only the files in this folder, and compare. Needs numpy.

  python check.py
"""
import csv, hashlib, json, math, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); J = lambda n: json.load(open(os.path.join(H, n), encoding="utf-8")); P = J("placing.json"); M = J("MANIFEST.json"); bad = 0
for n, q in M["files"].items():
    if hashlib.sha256(open(os.path.join(H, n), "rb").read()).hexdigest() != q["sha256"]: bad += 1; print("CHANGED:", n)
print(len(M["files"]), "files,", bad, "changed since they were frozen")
G = np.array(P["grid_deg"]); s = P["smear_deg"]; unit = lambda v: v/np.linalg.norm(v)
def curve(a): a = np.array(a); k = (np.exp(-.5*((G[:, None]-a)/s)**2)+np.exp(-.5*((360-G[:, None]-a)/s)**2)).sum(1); return k/k.sum()
T = {r["id"]: r for r in csv.DictReader(open(os.path.join(H, "things.csv"), encoding="utf-8"))}; F = {r[0]: np.array(r[1:], float) for r in list(csv.reader(open(os.path.join(H, "fingerprints.csv"))))[1:]}
xyz = lambda r, k: np.array([float(r[f"{k}{c}"]) for c in "xyz"]); h = lambda i, k: int(hashlib.md5(f"{i}{k}".encode()).hexdigest()[:8], 16)/2**32; e = dict(fingerprint=[], cloud=[], direction_deg=[], drawn=[])
for l in open(os.path.join(H, "corner_angles.jsonl"), encoding="utf-8"):
    q = json.loads(l); i = q["id"]; r = T[i]; f = np.sqrt(np.mean([curve(c["angles_deg"]) for c in q["corners"]], 0)); e["fingerprint"].append(np.abs(f-F[i]).max())
    c = P["scale"]*np.array(P["axes"])@(f-np.array(P["mean"])); d = unit((c-np.array(P["median"]))/np.array(P["spread"])); e["cloud"].append(np.abs(c-xyz(r, "cloud_")).max()); e["direction_deg"].append(math.degrees(2*math.asin(np.linalg.norm(d-xyz(r, "dir_"))/2)))
    a = unit(np.cross(d, [.3, 1, .2])); b = np.cross(d, a); t, z = 2*math.pi*h(i, 1), .018*math.sqrt(h(i, 2)); e["drawn"].append(np.abs(unit(d+z*(math.cos(t)*a+math.sin(t)*b))*float(r["radius"])-xyz(r, "")).max())
for k, v in e.items(): print(f"{k}: {len(v)} rebuilt, worst difference {max(v):.6f}")
ok = not bad and max(e["fingerprint"]) < 1e-4 and max(e["direction_deg"]) < .1 and max(e["drawn"]) < .01; print("PASS" if ok else "FAIL"); raise SystemExit(not ok)
