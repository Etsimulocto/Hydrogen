"""Melting and boiling points for molecules and crystals, from the open `chemicals` package (pip install chemicals): writes data/melting.csv.

Run after build_layers.py when things are added, then run build_layers.py again. Every value keeps the name of the table it came from.
Left out on purpose: estimates (Joback), boiling points from lists that mix in vacuum values, plastics (our drawing is only a short piece),
and table rows whose name does not fit the formula. Crystals match by recipe, so forms of the same recipe share one value.
"""
import csv, json, os, re
from collections import Counter
import chemicals.miscdata as md
from chemicals import Tm, Tb, Tm_methods, Tb_methods, search_chemical
from rdkit import Chem
from rdkit.Chem import inchi
HERE = os.path.dirname(os.path.abspath(__file__)); D = json.loads(re.search(r"/\*MAP\*/(.*?)/\*ENDMAP\*/", open(os.path.join(HERE, "layers", "index.html"), encoding="utf-8").read(), re.S)[1])
BOIL_OK = {"HEOS", "CRC_ORG", "CRC_INORG", "WEBBOOK"}; PIECES = {"Plastic bag (polyethylene)", "Teflon", "Water bottle (PET plastic)", "Beeswax piece", "Chlorine bleach's cousin (chloramine)"}   # chloramine: no boiling point to go with it
CAS = {"Table sugar (sucrose)": "57-50-1", "Vitamin D3": "67-97-0", "Quinine": "130-95-0", "Blue jeans (indigo)": "482-89-3", "Nicotine": "54-11-5", "Rose smell (geraniol)": "106-24-1"}
YAWS_OK = {"Carbon dioxide", "Selenium dioxide", "Antimony pentachloride", "Xenon difluoride", "Xenon tetrafluoride"}   # checked by eye: normal-pressure values
WRONG = {"Calcium metasilicate", "Bismuth tetroxide", "Nickel(II,III) sulfide"}
def value(f, methods, cas, ok):
    for m in methods(cas) or []:
        if m != "JOBACK" and (ok is None or m in ok):
            v = f(cas, method=m)
            if v: return round(v, 2), m
    return "", ""
def recipe(f):
    st = [Counter()]
    for e, c, o, m in re.findall(r"([A-Z][a-z]?)([\d.]*)|(\()|\)([\d.]*)", f):
        if e: st[-1]["H" if e == "D" else e] += float(c or 1)
        elif o: st.append(Counter())
        elif len(st) > 1:
            for k, v in st.pop().items(): st[-1][k] += v*float(m or 1)
    c = st[0]; low = min(c.values(), default=1); return tuple(sorted((k, round(v/low, 2)) for k, v in c.items()))
smi = {q.split("|")[0]: q.split("|")[1] for q in open(os.path.join(HERE, "data", "famous_list.txt"), encoding="utf-8").read().splitlines() if q and q[0] != "#"}; rows = []
for n in D["L"]:
    if n[3] != 5 or n[4] not in (1, 2) or n[1] in PIECES: continue
    if n[4] == 1: d = re.sub(r"\D", "", n[0][2:]); cas = f"{d[:-3]}-{d[-3:-1]}-{d[-1]}"
    else:
        cas = CAS.get(n[1])
        if not cas:
            try: cas = search_chemical("InChIKey="+inchi.MolToInchiKey(Chem.MolFromSmiles(smi[n[1]]))).CASs
            except Exception: continue
    m, ms = value(Tm, Tm_methods, cas, None if n[4] == 2 else {"OPEN_NTBKM", "CRC_ORG", "CRC_INORG", "WEBBOOK"}); b, bs = value(Tb, Tb_methods, cas, BOIL_OK | ({"YAWS"} if n[1] in YAWS_OK else set()))
    if m and b and b < m-25: m, ms = "", ""             # a gas cannot melt far above its boiling point: that melting point belongs to something else
    if m and not b and n[4] == 1 and m < 350: m, ms = "", ""       # no boiling point, so we cannot say if it is a liquid or a gas at room temperature
    if m or b: rows.append([n[0], n[1], m, b, ms, bs, "CAS "+cas])
table = {}
for cas, r in md.CRC_inorganic_data.iterrows():
    if r.Tm != r.Tm or r.Chemical in WRONG: continue
    try: table.setdefault(recipe(search_chemical(cas).formula), []).append((r.Chemical, float(r.Tm)))
    except Exception: pass
for n in D["L"]:
    if n[3] != 6 or re.fullmatch(r"[A-Z][a-z]?[\d.]*", n[2].strip()): continue
    if n[1].startswith("Ice"):                          # only everyday ice: the squeezed kinds need pressure to exist
        if n[1] == "Ice": rows.append([n[0], n[1], 273.15, 373.12, "CRC_INORG", "CRC_INORG", "CAS 7732-18-5"])
        continue
    t = table.get(recipe(n[2]))
    if not t: continue
    same = [q for q in t if n[1].lower() in q[0].lower()]; t = same or [q for q in t if "vitreous" not in q[0]]; q = next((q for q in t if "rutile" in q[0]), t[0]) if not same else same[0]
    rows.append([n[0], n[1], round(q[1], 2), "", "CRC_INORG", "", "recipe: "+q[0]])
with open(os.path.join(HERE, "data", "melting.csv"), "w", encoding="utf-8", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow("card_id,name,melts_K,boils_K,melt_source,boil_source,matched_by".split(",")); w.writerows(rows)
print(len(rows), "rows |", Counter(r[4] for r in rows), Counter(r[5] for r in rows))
