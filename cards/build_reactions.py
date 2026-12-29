"""The Reactions section: what two things can make, and whether that gives off heat or takes it in.

Every energy is a measured heat of formation at 25 C in the form the thing has at room temperature:
gases from the Active Thermochemical Tables 1.112 where listed, everything else from the CRC Handbook, both through the `chemicals` package.
Known reactions are typed in data/reactions_known.txt and checked here: a line that does not balance, or names something we lack, stops the build.
Usage: python3 build_reactions.py   (after build_layers.py; writes data/reaction_things.csv and the RX block in layers/index.html)
"""
import csv, json, os, re, sys
from collections import Counter, defaultdict
import chemicals, pandas as pd
from chemicals import search_chemical
HERE = os.path.dirname(os.path.abspath(__file__)); PAGE = os.path.join(HERE, "layers", "index.html"); H = open(PAGE, encoding="utf-8").read(); D = json.loads((lambda m: m[m.index("{"):m.rindex("}")+1])(re.search(r"/\*MAP\*/(.*?)/\*ENDMAP\*/", H, re.S)[1])); L = D["L"]; ID = {n[0]: n for n in L}
B = os.path.dirname(chemicals.__file__); CRC = pd.read_csv(os.path.join(B, "Heat Capacity", "CRC Standard Thermodynamic Properties of Chemical Substances.tsv"), sep="\t").set_index("CAS"); AT = pd.read_csv(os.path.join(B, "Reactions", "ATcT 1.112 (g).tsv"), sep="\t").drop_duplicates("CAS").set_index("CAS"); MP = pd.read_csv(os.path.join(HERE, "data", "melting.csv")).set_index("card_id")
def atoms(f):
    st = [Counter()]
    for e, c, o, m in re.findall(r"([A-Z][a-z]?)([\d.]*)|([(\[])|[)\]]([\d.]*)", re.sub(r" \([gls]\)$", "", f)):
        if e: st[-1]["H" if e == "D" else e] += float(c or 1)
        elif o: st.append(Counter())
        elif len(st) > 1:
            for k, v in st.pop().items(): st[-1][k] += v*float(m or 1)
    return dict(st[0])
rec = lambda a: tuple(sorted((k, round(v/min(a.values()), 2)) for k, v in a.items()))
hill = lambda a: "".join(k+(f"{a[k]:g}" if a[k] != 1 else "") for k in ([k for k in ("C", "H") if k in a]+sorted(k for k in a if k not in "CH") if "C" in a else sorted(a)))
def heat(cas, st):
    """Heat of formation, kJ/mol, in state s, l or g, with its source."""
    if st == "g" and cas in AT.index and not re.search(r"[+\-]", AT.Formula[cas]) and AT.uncertainty[cas] <= 2500: return AT.Hfg[cas]/1000, "ATcT"
    v = CRC["Hf"+st].get(cas); return (v/1000, "CRC") if v == v and v is not None else (None, None)
T = []; used = set()
def put(name, f, a, st, h, src, card):
    if name in used: return
    used.add(name); T.append(dict(name=name, f=f, a={k: int(v) for k, v in a.items()}, st=st, h=round(h, 1)+0.0, src=src, card=card))
BAD = set("Methylene;Difluoromethylene;Fluoromethylene;carbon trimer;hydrogen isocyanide;Hydrogen trioxide;Nitrosyl hydride;Dioxirane;Methyl radical;Trifluoromethyl radical;Ethoxy radical;Methoxy radical;Hydroperoxy radical;Amino radical;Formyl radical;Ethynyl radical;vinyl;Carbonyl fluoride;Dioxygen monofluoride radical;Dioxymethyl radical;Nitrogen trioxide".split(";"))
# elements, in their ordinary form: zero by definition
TWO = {"H": "Hydrogen", "N": "Nitrogen", "O": "Oxygen", "F": "Fluorine", "Cl": "Chlorine", "Br": "Bromine", "I": "Iodine"}
for n in L:
    if n[3] != 3: continue
    e = n[2]
    if e in TWO: put(n[1], e+"2", {e: 2}, {"Br": "l", "I": "s"}.get(e, "g"), 0, "zero by definition", n[0]); continue
    if e == "C": continue
    s = [c for c, r in CRC[(CRC.Hfs == 0) | (CRC.Hfl == 0)].iterrows() if str(r.Chemical).split(" (")[0].lower() == n[1].lower()]
    if s: put(n[1], e, {e: 1}, "l" if e == "Hg" else "s", 0, "zero by definition", n[0])
# molecules on the map
for n in L:
    if n[3] != 5 or n[1] in BAD or n[4] == 4: continue
    row = MP.loc[n[0]] if n[0] in MP.index else None
    if n[4] == 1: d = n[0][2:]; cas = f"{d[:-3]}-{d[-3:-1]}-{d[-1]}"
    elif row is not None: cas = str(row.matched_by).replace("CAS ", "")
    else: continue
    m, b = (float(row.melts_K), float(row.boils_K)) if row is not None else (float("nan"), float("nan"))
    order = ["g"] if b == b and b < 298 else ["l", "g"] if b == b and (m != m or m < 298) else ["s"] if m == m and m >= 298 else ["g"] if cas in AT.index else []
    for st in order[:1]:
        h, src = heat(cas, st)
        if h is None: continue
        try: a = atoms(search_chemical(cas).formula)
        except Exception: continue
        if a != atoms(n[2]): continue
        put(n[1], n[2], a, st, h, src, n[0])
for name, cas in (("Carbon monoxide", "630-08-0"), ("Nitric oxide", "10102-43-9"), ("Hydrogen chloride", "7647-01-0"), ("Hydrogen fluoride", "7664-39-3"), ("Hydrogen bromide", "10035-10-6"), ("Hydrogen iodide", "10034-85-2")):
    h, src = heat(cas, "g"); a = atoms(search_chemical(cas).formula); put(name, {"630-08-0": "CO", "10102-43-9": "NO", "7647-01-0": "HCl", "7664-39-3": "HF", "10035-10-6": "HBr", "10034-85-2": "HI"}[cas], a, "g", h, src, "")
# solids, from the typed list: the formula there is checked against the card on the map (hydrogen aside, which many crystal cards leave out)
CARD = {n[1].lower(): n for n in L if n[3] >= 5}; bad = []
for ln in open(os.path.join(HERE, "data", "reaction_solids.txt"), encoding="utf-8"):
    if ln[0] == "#" or not ln.strip(): continue
    name, f, cas, card = [x.strip() for x in ln.split("|")]; h, src = heat(cas, "s"); a = atoms(f); n = None
    if h is None: bad.append(name+": no heat for "+cas); continue
    if card.startswith("*"): n = next((n for n in L if n[3] == 5 and card[1:].lower() in n[1].lower()), None)
    elif card: n = CARD.get(card.lower())
    if card and not n: bad.append(f"{name}: no card {card}")
    if n and rec({k: v for k, v in a.items() if k != "H"}) != rec({k: v for k, v in atoms(n[2]).items() if k != "H"}): bad.append(f"{name}: card {n[1]} is {n[2]}"); n = None
    used.discard(name); T = [t for t in T if t["name"] != name]; put(name, f, a, "s", h, src, n[0] if n else "")
# keep the list friendly and leave out things that are mostly explosives, poisons made on purpose, or never seen on their own
NICE = {"Methyl alcohol": "Methanol", "methyl amine": "Methylamine", "Propene": "Propylene", "Ethoxy ethane": "Ether (diethyl ether)", "Ethanedial": "Glyoxal", "Methane; nitro-": "", "1;3-Butadiene": "Butadiene", "1-Propene; 2-methyl-": "Isobutylene", "Ethene; chloro-": "Vinyl chloride", "Butane; 1-chloro-": ""}
DROP = re.compile(r";|azide|trichloride$|cyan|nitrile|^Hydrogen azide|isocyan|Phosgene|nitrate|nitrite|chlorine dioxide|Dichlorine monoxide|Perchloryl|trifluoride$|pentafluoride|thionyl|sulfuryl|Phosphoryl|oxychlor|Oxalyl|dichloride|Disulfane|tetrachloride$|arsenic|arsine|phosphine|borane|Difluorine|Difluorodiazene|Hypo|Nitrosyl|disilane|Aziridine|carbonic d|suboxide|dimethyl zinc|telluride|selenide|trifluoroacetic|spiro|thiet|cyclopropene|ketene|methanimine|Dibromide$|hydroxylamine$|amide$|Succinon|Malonon|bromide$|Tellurium Dioxide|fluoroacetyl|hydrazine|sulfur tetrafluoride", re.I); KEEPN = {"formamide", "Acetamide", "Ethanethioamide", "Hydrogen bromide", "Silver bromide", "Sodium bromide", "Potassium bromide", "Lead chloride", "Titanium trichloride", "dimethylformamide"}
SOL = {x.split("|")[0].strip() for x in open(os.path.join(HERE, "data", "reaction_solids.txt"), encoding="utf-8") if x[0] != "#"}; RADIO = set("Technetium Promethium Polonium Astatine Francium Radium Actinium Protactinium Plutonium Americium Curium Berkelium Californium Einsteinium Fermium Mendelevium Nobelium Lawrencium".split())
for t in T: t["name"] = NICE.get(t["name"], t["name"])
T = [t for t in T if t["name"] and t["name"] not in RADIO and (t["name"] in SOL or t["name"] in KEEPN or not DROP.search(t["name"]))]
for t in T: t["name"] = t["name"][0].upper()+t["name"][1:]
T.sort(key=lambda t: t["name"].lower()); IX = {t["name"]: i for i, t in enumerate(T)}
KN = []
for ln in open(os.path.join(HERE, "data", "reactions_known.txt"), encoding="utf-8"):
    if ln[0] == "#" or not ln.strip(): continue
    eq, note = [x.strip() for x in ln.split("|")]; sd = [[(int(q.split(" ", 1)[0]), q.split(" ", 1)[1].strip()) for q in s.split(" + ")] for s in eq.split(" = ")]
    miss = [n for s in sd for _, n in s if n not in IX]
    if miss: bad.append(eq+"  MISSING "+", ".join(miss)); continue
    tot = [Counter(), Counter()]
    for s, c in zip(sd, tot):
        for k, n in s:
            for e, v in T[IX[n]]["a"].items(): c[e] += k*v
    if tot[0] != tot[1]: bad.append(f"{eq}  DOES NOT BALANCE {dict(tot[0]-tot[1])} {dict(tot[1]-tot[0])}"); continue
    KN.append([[[k, IX[n]] for k, n in sd[0]], [[k, IX[n]] for k, n in sd[1]], note])
print(len(T), "things", Counter(t["st"] for t in T), Counter(t["src"] for t in T), "on the map", sum(1 for t in T if t["card"]), "|", len(KN), "known reactions")
if bad: sys.exit("\n".join(bad))
E_ = lambda r: sum(k*T[i]["h"] for k, i in r[1])-sum(k*T[i]["h"] for k, i in r[0])
if "--look" in sys.argv:
    for r in KN: print(round(E_(r)), ' + '.join(f'{k} '+T[i]['name'] for k, i in r[0]), '=', ' + '.join(f'{k} '+T[i]['name'] for k, i in r[1]))
    for k in "sgl": print(k, "; ".join(f"{t['name']} {t['f']} {t['h']}" for t in T if t["st"] == k))
    print(len(T), Counter(t["st"] for t in T), Counter(t["src"] for t in T)); sys.exit()
with open(os.path.join(HERE, "data", "reaction_things.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("name,formula,state_at_25C,heat_of_formation_kJ_mol,source,card_id".split(",")); w.writerows([t["name"], t["f"], {"s": "solid", "l": "liquid", "g": "gas"}[t["st"]], t["h"], t["src"], t["card"]] for t in T)
js = "const RXD="+json.dumps(dict(t=[[t["name"], t["f"], t["a"], t["st"], t["h"], {"ATcT": 0, "CRC": 1}.get(t["src"], 2), t["card"]] for t in T], k=KN), ensure_ascii=False, separators=(",", ":"))+";"
H = re.sub(r"/\*RX\*/.*?/\*ENDRX\*/", lambda _: "/*RX*/"+js+"/*ENDRX*/", H, flags=re.S); open(PAGE, "w", encoding="utf-8", newline="\n").write(H); print("data", len(js)//1000, "KB")
