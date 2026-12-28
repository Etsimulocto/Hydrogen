"""Refresh the molecule names and ring-test totals inside cards/snap/index.html."""
import json, os, re
import pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); page = os.path.join(H, "snap", "index.html")
L = pd.read_csv(os.path.join(H, "data", "links.csv")); L = L[L.relation == "is part of"]
E = pd.read_csv(os.path.join(H, "data", "elements.csv"), keep_default_na=False).set_index("card_id").symbol
M = pd.read_csv(os.path.join(H, "data", "molecules.csv")).set_index("card_id")["name"]
known = {}
for m, g in L.groupby("to_id"):
    c = {E[a]: int(n) for a, n in zip(g.from_id, g["count"])}
    if set(c) <= set("CHNO"): known.setdefault("".join(e+(str(c[e]) if c[e] > 1 else "") for e in "CHNO" if e in c), []).append(M[m])
known = {k: [min(v, key=len), len(v)] for k, v in known.items()}
r = pd.read_csv(os.path.join(H, "snap", "ring_test.csv")); label = {"measured": "Real angles", "all 90": "All 90°", "all 140": "All 140°"}
rings = [[label[k], [int(x) for x in r[r.angle_rule == k][[c for c in r if c.startswith("ring")]].sum()]] for k in label]
t = open(page, encoding="utf-8").read()
for tag, d in (("KNOWN", known), ("RINGS", rings)):
    t = re.sub(rf"/\*{tag}\*/.*?/\*END\*/", lambda _: f"/*{tag}*/"+json.dumps(d, ensure_ascii=False, separators=(",", ":"))+"/*END*/", t, count=1, flags=re.S)
open(page, "w", encoding="utf-8", newline="\n").write(t); print(len(known), "formulas;", rings)
