"""Makes the Particles view's data from the Particle Data Group's 2026 database (pip install pdg; CC BY 4.0).

Position is worked out, never typed in:
  across   = isospin I3 = charge - (baryon number + strangeness + charm + bottomness + topness)/2
  back     = strangeness
  height   = mass, on a log scale
  round the column = spin and parity, so different spins with a similar mass do not sit on each other
Usage: python3 build_particles.py      (writes data/particles.csv, then puts layers/particles.part.html and its data into layers/index.html)
"""
import csv, itertools, json, math, os, re, collections, warnings
warnings.filterwarnings("ignore")
import pdg
HERE = os.path.dirname(os.path.abspath(__file__)); api = pdg.connect()
def tr(f, d=None):
    try: return f()
    except Exception: return d
ALL = [p for g in api.get_particles() for p in g if p.name != "graviton" and "Axion" not in p.name]
GR = dict(alpha="α", gamma="γ", mu="μ", tau="τ", nu="ν", pi="π", eta="η", rho="ρ", omega="ω", phi="φ", chi="χ", psi="ψ", Lambda="Λ", Sigma="Σ", Xi="Ξ", Omega="Ω", Delta="Δ", Upsilon="Υ")
SUP = str.maketrans("+-0", "⁺⁻⁰"); SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")

import sqlite3
CC = dict(sqlite3.connect(os.path.join(os.path.dirname(pdg.__file__), "pdg.sqlite")).execute("select name, cc_type from pdgparticle"))

def root(n): return re.match(r"(J/psi|[A-Za-z]+?)(bar)?(?=[_^(+\-0']|$)", n).group(1)
def flav(p):
    """(baryon number, strangeness, charm, bottomness, topness, kind, heaviest quark, hidden pair) from the name."""
    n = p.name; s = -1 if CC[p.name] == "A" else 1; r = root(n)
    if p.is_lepton: return (0,0,0,0,0,"lepton","",0)
    if p.is_boson: return (0,0,0,0,0,"force","",0)
    if p.is_quark:
        q = r; return (s/3, -s*(q=="s"), s*(q=="c"), -s*(q=="b"), s*(q=="t"), "quark", "u" if q in "ud" else q, 0)
    sub = re.sub(r"\(.*?\)", "", n); toks = re.split(r"[_ ^+\-0'*()]+", sub)[1:]
    if r in ("T", "P"):
        Q = collections.Counter()
        for t in toks:
            for q in "csb":
                if t == q: Q[q] += 1
                if t == q+"bar": Q[q] -= 1
        h = "b" if "b" in toks or "bbar" in toks else "c"
        return (s*(r=="P"), -s*Q["s"], s*Q["c"], -s*Q["b"], 0, "exotic", h, 0)
    if p.is_baryon:
        ns = {"N":0,"n":0,"p":0,"Delta":0,"Lambda":1,"Sigma":1,"Xi":2,"Omega":3}[r]
        heavy = [t for t in "".join(t for t in toks if set(t) <= set("cb")) ]; c = heavy.count("c"); b = heavy.count("b")
        S = ns-c-b; return (s, -s*S, s*c, -s*b, 0, "baryon", "b" if b else "c" if c else "s" if S else "u", 0)
    S = C = B = 0
    if r == "K": S = 1
    if r == "D": C = 1; S = 1 if any(t.startswith("s") for t in toks) else 0
    if r == "B": B = 1; S = -1 if any(t.startswith("s") for t in toks) else 0; C = 1 if "c" in toks else 0
    hid = "c" if r in ("J/psi","psi","chi","h","eta") and (r in ("J/psi","psi") or any(t.startswith("c") for t in toks)) else "b" if r == "Upsilon" or any(re.match(r"b\d?$", t) for t in toks) and r in ("chi","eta","h") else ""
    return (0, s*S, s*C, s*B, 0, "meson", "b" if B or hid=="b" else "c" if C or hid=="c" else "s" if S else "u", hid)

def label(n):
    a = "bar" in n; n = n.replace("bar", "") if not n.startswith("T_") and not n.startswith("P_") else n.replace("cbar","c̄").replace("sbar","s̄").replace("bbar","b̄"); a = a and not n.startswith(("T","P"))
    if n in ("nu_e","nu_mu","nu_tau"): return ("anti-" if a else "")+"ν "+{"nu_e":"(electron)","nu_mu":"(muon)","nu_tau":"(tau)"}[n]
    m = re.match(r"^(.*?)([+\-]+|0)?$", n); b, q = m.group(1), m.group(2) or ""
    if b == "K(S)": b = "K short "
    if b == "K(L)": b = "K long "
    if b.startswith("J/psi"): return "J/ψ"
    r = root(n) if not b.startswith("K ") else "K"
    b = GR.get(r, r)+b[len(r):]; b = b.replace("()", "").replace("^'", "′").replace("^*", "*").replace("_", "")
    b = re.sub(r"^([^(]*)", lambda t: t.group(1).translate(SUB), b)
    return ("anti-" if a else "")+b+q.translate(SUP)
COMMON = {"p":"Proton","n":"Neutron","e-":"Electron","mu-":"Muon","tau-":"Tau","nu_e":"Electron neutrino","nu_mu":"Muon neutrino","nu_tau":"Tau neutrino","gamma":"Photon (light)","g":"Gluon","W+":"W boson","Z0":"Z boson","H":"Higgs boson","u":"Up quark","d":"Down quark","s":"Strange quark","c":"Charm quark","b":"Bottom quark","t":"Top quark",
 "pi+":"Pion, plus","pi-":"Pion, minus","pi0":"Pion, neutral","K+":"Kaon, plus","K-":"Kaon, minus","K0":"Kaon, neutral","Kbar0":"Antikaon, neutral","K(S)0":"Kaon, short-lived","K(L)0":"Kaon, long-lived","Lambda0":"Lambda","Sigma+":"Sigma, plus","Sigma0":"Sigma, neutral","Sigma-":"Sigma, minus","Xi0":"Xi, neutral","Xi-":"Xi, minus","Omega-":"Omega-minus","eta":"Eta","eta^'(958)0":"Eta prime","J/psi(1S)":"J/psi"}

F = {p.name: flav(p) for p in ALL}; BYN = {p.name: p for p in ALL}
Q = lambda p: 0 if p.charge is None else round(p.charge*3)/3
def I3(p): B,S,C,b,T,*_ = F[p.name]; return round(2*(Q(p)-(B+S+C+b+T)/2))/2
def quarks(p):
    B,S,C,b,T,k,h,hid = F[p.name]; q = Q(p)
    if k == "baryon" and B > 0:
        ns,nc,nb = -S, C, -b; l = 3-ns-nc-nb; u = round(q - (2*nc-ns-nb)/3 + l/3)
        return "u"*u+"d"*(l-u)+"s"*ns+"c"*nc+"b"*nb if 0 <= u <= l else "?"
    if k == "meson":
        if hid: return hid+" + anti-"+hid
        if not (S or C or b): return {1:"u + anti-d", -1:"d + anti-u"}.get(round(q), "a mix of matching pairs")
        pos = [x for x,v in (("c",C>0),("s",S<0),("b",b<0)) if v]; neg = [x for x,v in (("c",C<0),("s",S>0),("b",b>0)) if v]; ch = {"u":2/3,"c":2/3,"d":-1/3,"s":-1/3,"b":-1/3}
        for a in pos or "ud":
            for z in neg or "ud":
                if abs(ch[a]-ch[z]-q) < .01: return a+" + anti-"+z
        return "?"
    return ""

def mass(p):
    m = tr(lambda: p.mass)
    if isinstance(m, float) and m > 0: return m*1000, "measured"
    if p.name in ("K(S)0", "K(L)0"): return BYN["K0"].mass*1000, "measured"
    for x in tr(lambda: list(api.get_particle_by_name(p.name).masses()), []) or []:
        s = tr(x.best_summary); v = getattr(s, "value", None)
        if v and not (s.display_value_text or "").startswith("<"):
            u = {"MeV":1,"GeV":1000,"eV":1e-6,"keV":1e-3}.get(s.units)
            if u and v*u > 1: return v*u, "measured"
    m = re.search(r"\(~?(\d{3,5})\)", p.name)
    return (float(m.group(1)), "name") if m else (None, "")
HB = 6.582119569e-25
def life(p):
    if p.name in ("e-","p","gamma","nu_e","nu_mu","nu_tau"): return math.inf
    t = tr(lambda: p.lifetime)
    if isinstance(t, float) and 0 < t < math.inf: return t
    w = tr(lambda: p.width)
    if isinstance(w, float) and w > 0: return HB/w
    return None

NOMASS = {"gamma","g","nu_e","nu_mu","nu_tau"}
# which particles get a dot: every particle, but baryons, leptons and quarks share a dot with their antimatter twin. Mesons keep both, because the pattern needs both.
DOT = [p for p in ALL if CC[p.name] != "A" or F[p.name][5] == "meson"]; nm_ = [p.name for p in DOT if not mass(p)[0] and p.name not in NOMASS]; print("left out, no mass listed:", nm_); DOT = [p for p in DOT if p.name not in nm_]; IX = {p.name: i for i,p in enumerate(DOT)}
twin = {}
for p in ALL:
    if CC[p.name] == "A" and p.mcid is not None:
        for q in ALL:
            if q.mcid == -p.mcid: twin[p.name] = q.name; twin[q.name] = p.name
for p in ALL:       # the rest by listing and charge
    if CC[p.name] == "A" and p.name not in twin:
        c = [q for q in ALL if q.pdgid == p.pdgid and CC[q.name] == "P" and round(Q(q)+Q(p),3) == 0 and q.name.replace("bar","")[:3] == p.name.replace("bar","")[:3] and (I3(q) == -I3(p))]
        if len(c) == 1: twin[p.name] = c[0].name; twin.setdefault(c[0].name, p.name)
lost = [p.name for p in ALL if CC[p.name] == "A" and p.name not in twin]
def tok(n):
    if n in IX: return [IX[n], 0]
    if n in twin and twin[n] in IX: return [IX[twin[n]], 1]

def cons(p):
    B,S,C,b,T,*_ = F[p.name]; L = [0,0,0]
    if p.is_lepton:
        i = [("e",),("mu",),("tau",)].index((re.sub(r"^nu(bar)?_|[+\-]", "", p.name),)); L[i] = 1 if p.name.startswith("nu_") or p.name.endswith("-") else -1
    return Q(p), B, L, (S, C, b)
CONS = {p.name: cons(p) for p in ALL}; stats = collections.Counter()
def share(b):
    s = tr(b.best_summary)
    if s is None: return None
    t = (s.display_value_text or "").replace("+-","±"); v = s.value; lim = "U" if s.is_upper_limit else "R" if s.is_limit and not s.is_lower_limit else None
    if re.search(r"\d\s*--\s*\d|\d+ to \d+", t) or lim == "R" and re.search(r"\d-\d", t):
        n = [float(x) for x in re.findall(r"\d+\.?\d*", t)[:2]]; e = re.search(r"E-?(\d+)", t); k = 10**-int(e.group(1))*100 if e else 1
        return ("range", sum(n)/200*k, f"{n[0]*k:g} to {n[1]*k:g}%")
    if t.startswith("<") or "not seen" in t or lim == "U": return ("limit", v or 0, "")
    if re.search(r"^\(?[~≈]?\s*100", t): return ("measured", 1.0, "nearly all")
    if v is not None and v > 0: return (">" if t.startswith(">") else "measured", v, "")
    if "seen" in t or "dominant" in t: return ("seen", 0, "seen")
    return None
def resolve(p, b):
    its = []; txt = []
    for d in b.decay_products:
        if d.item.name in ("hadrons",): txt.append("hadrons"); continue
        q = [x.name for x in d.item.particles if x.name in F] if d.item.has_particles else []
        if not q: return None
        its += [q]*int(d.multiplier or 1)
    if txt: return [[["h"]]] if not its else None
    if not its or len(its) > 7 or math.prod(map(len, its)) > 60000: return None
    q0,B0,L0,H0 = CONS[p.name]; ok = {}
    for c in itertools.product(*its):
        x = [CONS[n] for n in c]
        if round(sum(a[0] for a in x)-q0, 2) or round(sum(a[1] for a in x)-B0, 2) or any(sum(a[2][i] for a in x) != L0[i] for i in range(3)): continue
        k = tuple(sorted(c)); ok[k] = sum(abs(sum(a[3][i] for a in x)-H0[i]) for i in range(3))
    if not ok: return None
    m = min(ok.values()); r = [k for k,v in ok.items() if v == m]
    r = [[tok(n) for n in k] for k in r]; r = [k for k in r if all(k)]
    return r[:3] or None
out = []; rows = []
for p in DOT:
    B,S,C,b,T,k,h,hid = F[p.name]; m, how = mass(p); t = life(p); dec = []; nlim = more = 0; seen = set()
    if not (CC[p.name] == "A") and k != "quark":
        use = {}        # a way that sits inside another counts only if the bigger one could not be drawn, so nothing is counted twice
        for x in tr(lambda: list(p.exclusive_branching_fractions(include_subdecays=True)), []) or []:
            lv = x.subdecay_level or 0; use = {a: b for a,b in use.items() if a < lv}; use[lv] = False
            if any(use.values()) or x.description.count("-->") > 1: continue
            s = share(x)
            if s is None: continue
            if s[0] == "limit": nlim += 1; continue
            r = resolve(p, x); use[lv] = bool(r)
            if not r: more += 1; continue
            key = json.dumps(sorted(json.dumps(sorted(a, key=str)) for a in r))
            if key in seen: continue
            seen.add(key); dec.append([s[1], r, s[2] or (">" if s[0] == ">" else "")])
        dec.sort(key=lambda d: -d[0]); more += max(0, len(dec)-7); dec = dec[:7]
    if p.name == "p": dec = []; more = 0
    if p.name == "K0": dec = [[.5, [[tok("K(S)0")]], "half"], [.5, [[tok("K(L)0")]], "half"]]
    for d in dec: d[0] = float(f"{d[0]:.5g}")
    jp = (p.quantum_J or "?")+(p.quantum_P or ""); tw = -1
    if CC[p.name] == "A" and p.name in twin and twin[p.name] in IX: tw = IX[twin[p.name]]
    out.append([p.name, label(p.name), COMMON.get(p.name, ""), k, h or k[0], round(Q(p),3), I3(p) if k in ("baryon","meson","quark","exotic") else 0, S, C, b, round(m, 3 if m < 10 else 1) if m else 0, 1 if how == "name" else 0, "s" if t == math.inf else float(f"{t:.3g}") if t else 0, jp, quarks(p), dec, more, nlim, tw, p.pdgid.split("/")[0]])
    rows.append(out[-1][:15]+[out[-1][19]])
# checks -------------------------------------------------------------------------------------------------
bad = good = 0
for p in DOT:       # quark make-up against the standard ID number, which spells it out
    if p.mcid is None or F[p.name][5] not in ("baryon","meson"): continue
    d = str(abs(p.mcid) % 10000).zfill(4); q = quarks(p); nm = "?dusc bt"; nm = {"1":"d","2":"u","3":"s","4":"c","5":"b"}
    if F[p.name][5] == "baryon": want = sorted(nm.get(x,"?") for x in d[:3]); have = sorted(q)
    else:
        want = sorted(nm.get(x,"?") for x in d[1:3]); have = sorted(q.replace("anti-","").split(" + ")) if "mix" not in q else want if want[0] == want[1] else ["?"]
    if p.name in ("K(S)0","K(L)0"): continue
    if want == have: good += 1
    else: bad += 1; print("  quarks differ:", p.name, q, d)
print(f"{len(DOT)} dots; quark make-up agrees with the ID number for {good}, differs for {bad}")
print("twins not found:", len(lost), lost[:8]); print("kinds", collections.Counter(o[3] for o in out))
print("mass measured", sum(1 for o in out if o[10] and not o[11]), "from the name", sum(o[11] for o in out), "none", [o[0] for o in out if not o[10]])
print("lifetime", sum(1 for o in out if o[12]), "| particles with a drawn decay", sum(1 for o in out if o[15]), "| decays drawn", sum(len(o[15]) for o in out), "| not drawn", sum(o[16] for o in out), "| looked for, not found", sum(o[17] for o in out))
# follow the commonest way down to the end
NF = {i: o for i,o in enumerate(out)}
def end(i, depth=0, acc=None):
    acc = acc if acc is not None else collections.Counter(); o = NF[i]
    if o[18] >= 0: o = NF[o[18]]
    ways = [d for d in o[15] if d[1][0][0] != ["h"]]
    if not ways or depth > 14: acc[o[0] if ways == [] else "LOOP"] += 1; return acc
    for t in ways[0][1][0]: end(t[0], depth+1, acc)
    return acc
FIN = {"e-","p","gamma","nu_e","nu_mu","nu_tau"}; hd = [i for i,o in NF.items() if (NF[o[18]] if o[18]>=0 else o)[15]]; E_ = {i: end(i) for i in hd}
ok = [i for i in hd if set(E_[i]) <= FIN]; print(f"followed to the end: {len(ok)} of {len(hd)} finish as only electrons, protons, neutrinos and light"); print("  others stop at", collections.Counter(k for i in hd for k in E_[i] if k not in FIN).most_common(14))
print("Omega-:", dict(end(IX["Omega-"]))); mD = NF[IX["Delta(1232)-"]][10]; mS = [NF[IX[f"Sigma(1385){q}"]][10] for q in "+0-"]; mX = [NF[IX[f"Xi(1530){q}"]][10] for q in "0-"]; mS = sum(mS)/3; mX = sum(mX)/2
print(f"the ten: {mD} {mS:.1f} {mX:.1f} -> next step {mX+((mS-mD)+(mX-mS))/2:.0f}, measured {NF[IX['Omega-']][10]}")
with open(os.path.join(HERE,"data","particles.csv"),"w",newline="",encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("name,label,common_name,kind,heaviest_quark,charge,isospin_3,strangeness,charm,bottomness,mass_MeV,mass_from_name,lifetime_s,spin_parity,quarks,pdg_listing".split(",")); w.writerows(rows)
js = "const PD="+json.dumps({"p":out,"end":[len(ok),len(hd)]}, ensure_ascii=False, separators=(",",":"))+";"
pg = os.path.join(HERE,"layers","index.html"); H = open(pg, encoding="utf-8").read()
V = open(os.path.join(HERE,"layers","particles.part.html"), encoding="utf-8").read().replace("/*PART*//*ENDPART*/", "/*PART*/"+js+"/*ENDPART*/")
H = re.sub(r"<!--PZ-->.*?<!--ENDPZ-->", lambda _: "<!--PZ-->"+V+"<!--ENDPZ-->", H, flags=re.S); open(pg,"w",encoding="utf-8",newline="\n").write(H)
print("data", round(len(js)/1e3), "KB")
