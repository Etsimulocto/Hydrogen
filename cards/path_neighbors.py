"""What does a molecule pass on the map while a bond forms? Compares full blueprints, not map positions.
Needs /tmp/ang.pkl from: build_angles.py <db> --look. Writes data/path_neighbors.csv (0 = same blueprint, about 0.57 = two random things)."""
import json, os, pickle
import numpy as np, pandas as pd
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); items, X, *_ = pickle.load(open("/tmp/ang.pkl", "rb")); G = np.arange(40, 181, 2.); out = []
def curve(g, w): g = np.asarray(g, float); k = (np.asarray(w)*(np.exp(-.5*((G[:, None]-g)/9)**2)+np.exp(-.5*((360-G[:, None]-g)/9)**2))).sum(1); return k/k.sum()
for b in json.load(open(os.path.join(D, "bond_paths.json"))):
    for s in b["steps"]:
        d = np.linalg.norm(X-np.sqrt(curve(s["angles"], s["weights"])), axis=1)
        for r, k in enumerate(np.argsort(d)[:5]): out.append(dict(path=b["name"], bond_formed=s["bond"], corner_angle=s["old_angle"], rank=r+1, passes=items[k]["name"], formula=items[k]["f"], card_id=items[k]["id"], blueprint_gap=round(float(d[k]), 3)))
pd.DataFrame(out).to_csv(os.path.join(D, "path_neighbors.csv"), index=False, lineterminator="\n")
