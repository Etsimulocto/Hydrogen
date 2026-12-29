"""Puts the view from the zero point into layers/index.html. Run after build_layers.py; needs data/constellations_raw.json from constellation_test.py.

Kept: tested clumps whose lead over luck is more than 6 stars (only 1 of 20 scrambled skies ever made one), and every clump pinned by symmetry.
"""
import json, os, re
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); PG = os.path.join(HERE, "layers", "index.html"); H = open(PG, encoding="utf-8").read(); D = json.loads((lambda m: m[m.index("{"):m.rindex("}")+1])(re.search(r"/\*MAP\*/(.*?)/\*ENDMAP\*/", H, re.S)[1])); N = {n[0]: n for n in D["L"]}
R = json.load(open(os.path.join(HERE, "data", "constellations_raw.json"))); U = lambda v: np.asarray(v, float)/np.linalg.norm(v)
# keyed by one member, so names stay on the right group if the numbers move a little: name, short line, plain words, members to draw through first
SAY = {
"Pyrope": ("The Garnets", "Red gems and sandpaper", "Gem garnets come in almost every color, but they’re all the same building with different metals moved in. This is the strongest group in the whole sky.", "Pyrope Almandine Grossular Andradite Spessartine Uvarovite Kimzeyite"),
"Spinel": ("The Spinels", "The gem that fooled kings", "The famous “ruby” in the British crown is really a spinel. Its relatives include ores of chromium, cobalt and manganese.", "Spinel Gahnite Franklinite Hercynite Hausmannite Linnaeite Carrollite"),
"Brucite": ("The Stacked Sheets", "Minerals that peel", "Mostly flat sheets with a weak hold on each other. Brucite is milk of magnesia without the water, and portlandite grows inside setting cement.", "Brucite Portlandite Gibbsite Bohmite Pyrochroite Melonite Birnessite"),
"Zircon": ("The Zircons", "Earth’s oldest crystals", "Some zircons are about 4.4 billion years old, older than any rock we have. Xenotime and thorite are the same building. Lead minerals like vanadinite are a different building that lands on nearly the same angles.", "Zircon Xenotime-(Y) Thorite Vanadinite Pyromorphite Mimetite Hafnon"),
"Ice": ("The Four Arms", "Ice, zinc oxide and a rare diamond", "Every atom holds four others, like a tripod with a pole on top. Snowflakes and sunscreen share this one. The Diamonds are the same idea, stacked another way.", "Ice Zincite Lonsdaleite Chalcopyrite Greenockite Enargite Stannite"),
"Jadeite": ("The Jades", "Jade and volcano crystals", "Mostly long chains running side by side. Jadeite is the prized kind of jade, and diopside comes up in lava and meteorites.", "Jadeite Diopside Hedenbergite Omphacite Titanite Johannsenite Kosmochlor"),
"Copper": ("The Coin Metals", "Gold, silver, copper, nickel", "Atoms packed like oranges at a grocery store, 12 neighbors each. It lets the rows slide, so these metals bend instead of breaking.", "Gold Silver Copper Nickel Aluminum Lead Platinum"),
"Halite": ("The Salts", "Table salt and its many cousins", "Every atom has six neighbors at perfect right angles, like the inside of a box. That’s why salt grains are little cubes.", "Halite Galena Periclase Lime Sylvine Chlorargyrite Wustite"),
"Magnesium": ("The Light Metals", "Magnesium, titanium, zinc", "Packed like the coin metals, but every other layer lines up instead of every third. That one change usually makes them harder to bend.", "Magnesium Titanium Zinc Beryllium Zirconium Cadmium Osmium"),
"Iron-alpha": ("The Irons", "Iron, tungsten, sodium", "One atom in the middle of a cube of eight. Everyday iron does this, and so does the tungsten in old light bulbs.", "Iron-alpha Tungsten Sodium Potassium Vanadium Tantalum Niobium"),
"Diamond": ("The Diamonds", "Diamond and the chips in your phone", "Perfect 109.5° corners everywhere. Silicon builds just like diamond, and all computer chips are cut from it.", "Diamond Silicon Germanium Sphalerite Tin-alpha Ice VII Metacinnabar"),
"Fluorite": ("The Fluorites", "Glowing stones and reactor fuel", "Big atoms with eight neighbors, small ones with four. Some fluorite glows under black light. Uranium fuel and fake diamonds are built the same way.", "Fluorite Uraninite Thorianite Cubic_zirconia Cerianite-(Ce) Frankdicksonite")}
out = []; nm = lambda i: N[i][1]
for c, pin in [(c, 0) for c in R["tested"] if c["peak"]-c["luck"] > 6]+[(c, 1) for c in R["pinned"]]:
    ids = [i for i in c["ids"] if i in N]; k = next((k for k in SAY if k in map(nm, ids)), None); assert k, [nm(i) for i in ids][:12]
    name, sub, note, first = SAY[k]; at = {}
    for i in ids: at.setdefault(nm(i), i)
    A = [at[x.replace("_", " ")] for x in first.split() if x.replace("_", " ") in at]; print(f"{name}: {len(ids)} members, peak {c['peak']}, luck {c.get('luck')}, drawn through {[nm(i) for i in A]}", "MISSING" if len(A) < 5 else "")
    P = np.array([U(N[i][5]) for i in A]); T, E = {0}, []
    while len(T) < len(A):          # shortest web of lines that joins them as seen from the center
        i, j = max(((i, j) for i in T for j in range(len(A)) if j not in T), key=lambda q: P[q[0]]@P[q[1]]); T.add(j); E.append([A[i], A[j]])
    n = c["peak"]; cnt = f"{len(ids)} crystals, all pinned in place by symmetry. They’re so alike that they pile up in nearly one spot, like a star cluster." if pin else f"{len(ids)} crystals. At its thickest there are {n} in one small patch of sky. Twenty scrambled skies never put more than {c['luck']} there."
    out.append(dict(name=name, sub=sub, note=note, count=cnt, pin=pin, ids=ids, lines=E, at=U(P.sum(0)).round(4).tolist()))
C_ = np.array([o["at"] for o in out]); g = np.degrees(np.arccos(np.clip(C_@C_.T, -1, 1)))
for i in range(len(out)):
    for j in range(i):
        if g[i, j] < 14: print("close together:", out[i]["name"], out[j]["name"], round(g[i, j], 1))
sky = max(out, key=lambda o: sum(U(o["at"])@U(p["at"]) > np.cos(np.radians(38)) for p in out)); look = U(sum(U(p["at"]) for p in out if U(p["at"])@U(sky["at"]) > np.cos(np.radians(38))))
intro = f"<h2>The sky</h2><p>Real constellations only work because we look at them from Earth. Same here: from the zero point, direction means angles, so relatives line up no matter how far out they are.</p><p>{len(out)} constellations. Tap a name to look at it.</p>"
how = f"<h3>Are they real?</h3><p>We made 20 fake skies out of scrambled crystals and looked for clumps in those too. Our first rule <b>failed</b>: the real sky had {len(R['tested'])} clumps, but luck alone makes about {R['luck']:.0f}. So we threw out the weak ones and kept only the {sum(not o['pin'] for o in out)} that stood far above luck. The garnets and spinels beat every fake sky. The other {sum(not o['pin'] for o in out)-2} beat 19 of the 20.</p><p class=\"k\">We picked that stricter rule after seeing the first result, so trust the garnets and spinels most. The names are ours.</p>"
js = "const SKYD="+json.dumps(dict(c=out, look=look.round(4).tolist(), intro=intro, how=how), ensure_ascii=False, separators=(",", ":"))+";"
V = open(os.path.join(HERE, "layers", "sky.part.html"), encoding="utf-8").read().replace("/*SKY*//*ENDSKY*/", "/*SKY*/"+js+"/*ENDSKY*/")
H = re.sub(r"<!--SKY-->.*?<!--ENDSKY-->", lambda _: "<!--SKY-->"+V+"<!--ENDSKY-->", H, flags=re.S); open(PG, "w", encoding="utf-8", newline="\n").write(H)
pd.DataFrame([dict(constellation=o["name"], kind="pinned by symmetry" if o["pin"] else "tested", card_id=i, name=nm(i)) for o in out for i in o["ids"]]).to_csv(os.path.join(HERE, "data", "constellations.csv"), index=False, lineterminator="\n"); print(len(out), "constellations |", len(js)//1000, "KB")
