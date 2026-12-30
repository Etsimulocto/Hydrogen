"""Makes molecules.json: for each thing in the Reactions list, its shape if the energy method can handle it, or why not.

  python app/energy/build_molecules.py     (needs rdkit, ase, tblite, chemicals, pandas)

Handled: single molecules made only of H, C, N, O, F, Cl, S and P. The method was tested on H, C, N, O, F and Cl, with a little S and P; those last two are marked.
Shapes come from cards/data; the few that have none there are typed below and settled with GFN2-xTB.
"""
import csv, json, os, re, sys
import numpy as np, pandas as pd, chemicals
from chemicals import search_chemical
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "cards")); from build_small import relax, build
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "cards", "data"); J = lambda n: json.load(open(os.path.join(DATA, n), encoding="utf-8"))
SMALL, FAM = J("small_shapes.json"), {"F-"+re.sub(r"[^a-z0-9]+", "-", k.lower()).strip("-"): v for k, v in J("famous_shapes.json").items()}; MP = pd.read_csv(os.path.join(DATA, "melting.csv")).set_index("card_id")
B = os.path.dirname(chemicals.__file__); CRC = pd.read_csv(os.path.join(B, "Heat Capacity", "CRC Standard Thermodynamic Properties of Chemical Substances.tsv"), sep="\t").set_index("CAS"); AT = pd.read_csv(os.path.join(B, "Reactions", "ATcT 1.112 (g).tsv"), sep="\t").drop_duplicates("CAS").set_index("CAS")
# name: which atoms join, CAS number, unpaired electrons
EXTRA = {"Hydrogen": ("[H][H]", "1333-74-0", 0), "Nitrogen": ("N#N", "7727-37-9", 0), "Oxygen": ("O=O", "7782-44-7", 2), "Fluorine": ("FF", "7782-41-4", 0), "Chlorine": ("ClCl", "7782-50-5", 0), "Carbon monoxide": ("[C-]#[O+]", "630-08-0", 0), "Nitric oxide": ("[N]=O", "10102-43-9", 1), "Hydrogen chloride": ("Cl", "7647-01-0", 0), "Hydrogen fluoride": ("F", "7664-39-3", 0),
    "Cyclobutane": ("C1CCC1", "287-23-0", 0), "Ethylenediamine": ("NCCN", "107-15-3", 0), "Nitric acid": ("O[N+](=O)[O-]", "7697-37-2", 0), "Nitrous acid": ("ON=O", "7782-77-6", 0), "Glucose (blood sugar)": ("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "50-99-7", 0), "Phosphoric acid": ("OP(=O)(O)O", "7664-38-2", 0)}
WHY = {"Graphite": "it’s an endless sheet, not one molecule", "Diamond": "it’s one endless crystal, not one molecule", "Sulfur": "our list has it as a solid", "Phosphorus": "our list has it as a solid", "Ammonium chloride": "it’s a salt, not one molecule", "Ammonium sulfate": "it’s a salt, not one molecule"}
OK, NAMES = set("H C N O F Cl S P".split()), {r.symbol: r.name for r in pd.read_csv(os.path.join(DATA, "elements.csv"), keep_default_na=False).itertuples(index=False)}
EL = {r["symbol"]: r["name"] for r in csv.DictReader(open(os.path.join(DATA, "elements.csv"), encoding="utf-8"))}; FN = {"H": 6, "Cl": 37, "S": 37, "P": 37}; out = {}
def gas(cas):
    if cas in AT.index and not re.search(r"[+\-]", str(AT.Formula[cas])) and AT.uncertainty[cas] <= 2500: return round(float(AT.Hfg[cas])/1000, 1), "Active Thermochemical Tables"
    v = CRC["Hfg"].get(cas); return (round(float(v)/1000, 1), "CRC Handbook") if v is not None and v == v else (None, None)
for r in csv.DictReader(open(os.path.join(DATA, "reaction_things.csv"), encoding="utf-8")):
    n, c = r["name"], r["card_id"]; bad = sorted(set(re.findall("[A-Z][a-z]?", r["formula"]))-OK)
    if n in WHY: out[n] = dict(why=WHY[n]); continue
    if bad: out[n] = dict(why="it has "+" and ".join(EL.get(e, e).lower() for e in bad)+", and we haven’t tested the math on that"); continue
    if n in EXTRA:
        smi, cas, u = EXTRA[n]; E, X, ok, *_ = relax(build(smi), u); assert ok, n; E = list(E)
    elif c in SMALL: E, X, u = SMALL[c]["elements"], SMALL[c]["xyz"], None; d = c[2:]; cas = f"{d[:-3]}-{d[-3:-1]}-{d[-1]}"
    elif c in FAM: E, X, u = FAM[c]["elements"], FAM[c]["xyz"], None; cas = str(MP.matched_by[c]).replace("CAS ", "") if c in MP.index else ""
    else: out[n] = dict(why="we don’t have its shape"); continue
    if u is None: u = 2 if False else sum({"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "Cl": 17, "S": 16, "P": 15}[e] for e in E) % 2
    h, src = gas(cas); out[n] = dict(sym=E, X=np.round(np.array(X), 4).tolist(), charge=0, unpaired=u, functions=sum(FN.get(e, 31) for e in E), little_tested=sorted(set(E) & {"S", "P"}), gas_kJ=h, gas_from=src)
json.dump(out, open(os.path.join(HERE, "molecules.json"), "w", encoding="utf-8", newline="\n"), ensure_ascii=False, separators=(",", ":")); g = [v for v in out.values() if "sym" in v]
print(len(out), "things |", len(g), "can be worked out |", sum(v["gas_kJ"] is not None for v in g), "with a measured gas value | odd electrons:", [n for n, v in out.items() if v.get("unpaired")], "| biggest:", sorted(((v["functions"], n) for n, v in out.items() if "sym" in v), reverse=True)[:12])
