"""Can the map tell a real reaction from a made-up one? The plan was locked first in data/reaction_test_locked.json.

Relaxes 25 starts and 25 finishes (GFN2-xTB), runs the locked swap test, then follows each new bond from far apart to formed.
Writes data/reaction_test.csv and data/reaction_paths.json. About a minute. Needs ase, rdkit, tblite, networkx.
"""
import csv, json, os
import networkx as nx, numpy as np
from ase import Atoms; from ase.constraints import FixBondLength; from ase.optimize import LBFGS
from rdkit import Chem, RDLogger; from rdkit.Chem import AllChem
from tblite.ase import TBLite; from tblite.interface import Calculator
RDLogger.DisableLog("rdApp.*"); H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); LOCK = json.load(open(os.path.join(H, "reaction_test_locked.json"))); AX = json.load(open(os.path.join(H, "axes.json"))); GR = np.arange(40, 181, 2.)
def curve(a, w):
    a, w = np.asarray(a, float), np.asarray(w, float); k = (w[:, None]*(np.exp(-.5*((GR-a[:, None])/9)**2)+np.exp(-.5*((360-GR-a[:, None])/9)**2))).sum(0); return k/k.sum()
z = lambda s: np.sqrt(curve(s["angles"], s["weights"])); avg = lambda s: np.average(s["angles"], weights=s["weights"]); calc = lambda q, **k: TBLite(method="GFN2-xTB", verbosity=0, charge=q, **k)
def corner(at, q, c):
    k = Calculator("GFN2-xTB", at.numbers, at.positions/.529177, charge=q); k.set("verbosity", 0); r = k.singlepoint(); B = np.array(r.get("bond-orders")); B = B[..., 0] if B.ndim == 3 else B; X = at.positions
    n = [i for i in range(len(at)) if i != c and B[c, i] > .02]; a, w = [], []
    for i in range(len(n)):
        for j in range(i):
            u, v = X[n[i]]-X[c], X[n[j]]-X[c]; a.append(np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v), -1, 1)))); w.append(min(1, B[c, n[i]])*min(1, B[c, n[j]]))
    return dict(angles=np.round(a, 2).tolist(), weights=np.round(w, 4).tolist(), E=float(r.get("energy")*2625.5), partners=int((np.delete(B[c], c) > .3).sum())), B
def relax(smi, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); assert AllChem.EmbedMolecule(m, randomSeed=seed, useRandomCoords=True) == 0; ix = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}; q = Chem.GetFormalCharge(m)
    at = Atoms([a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions())
    if seed == 7: at.rattle(.03, seed=3)
    else: at.calc = calc(q, electronic_temperature=1500.); LBFGS(at, logfile=None).run(fmax=.05, steps=400)
    at.calc = calc(q); LBFGS(at, logfile=None).run(fmax=.02, steps=600); return at, ix, q
def tries(smi):
    for seed in (7, 11, 12, 13, 14, 15):        # one finish (methyltrifluorosilane) does not settle from the first two starting guesses
        try: at, ix, q = relax(smi, seed); return (at, ix, q)+corner(at, q, ix[1])
        except Exception: pass
K = []
for g, L in LOCK["groups"].items():
    a, b = int(g.split(", ")[1][0]), int(g.split(" to ")[1][0])
    for n, s, f in L:
        S, F = tries(s), tries(f); at, ix, q, c, B = F
        if S[3]["partners"] == a and c["partners"] == b and B[ix[1], ix[2]] >= .3: K.append(dict(name=n, group=g, start=S[3], finish=c, at=at, c=ix[1], new=ix[2], q=q, B=B))
        else: print("left out", n)
G = np.array([e["group"] for e in K]); ZS = np.array([z(e["start"]) for e in K]); ZF = np.array([z(e["finish"]) for e in K])
def test(D, G):
    rng = np.random.default_rng(1); s = np.zeros(100000); near = 0
    for g in dict.fromkeys(G):
        ix = np.flatnonzero(G == g); s += D[np.ix_(ix, ix)][np.arange(len(ix)), np.argsort(rng.random((len(s), len(ix))), axis=1)].sum(1); near += sum(D[i, ix].min() >= D[i, i]-1e-9 for i in ix)
    return (1+(s <= np.trace(D)+1e-12).sum())/(len(s)+1), near
D = np.linalg.norm(ZS[:, None]-ZF[None], axis=2); av = np.array([[avg(e["start"]), avg(e["finish"])] for e in K]); A = np.array(AX["axes"]); aim = lambda Z: (lambda y: y/np.linalg.norm(y, axis=1)[:, None])((((Z-np.array(AX["mean"]))@A.T)*AX["scale"]-np.array(AX["median"]))/np.array(AX["spread"]))
print(len(K), "reactions | locked test p = %.4f, real finish closest %d times" % test(D, G), "(chance: %d)" % len(set(G)))
print("average angle only p = %.4f, closest %d" % test(np.abs(av[:, :1]-av[:, 1][None]), G), "| direction on the map p = %.4f, closest %d" % test(np.degrees(np.arccos(np.clip(aim(ZS)@aim(ZF).T, -1, 1))), G))
lo = [test(np.delete(np.delete(D, i, 0), i, 1), np.delete(G, i))[0] for i in range(len(K))]; print("without one reaction:", [(K[i]["name"], round(lo[i], 3)) for i in np.argsort(lo)[::-1][:3]])
with open(os.path.join(H, "reaction_test.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("reaction,group,start_average_angle,finish_average_angle,finished_bond_order,gap_start_to_real_finish,gap_to_other_finishes_mean,real_finish_rank,out_of,p_without_this_one".split(","))
    for i, e in enumerate(K):
        ix = np.flatnonzero(G == G[i]); w.writerow([e["name"], G[i], round(av[i, 0], 1), round(av[i, 1], 1), round(e["B"][e["c"], e["new"]], 2), round(D[i, i], 3), round(np.mean([D[i, j] for j in ix if j != i]), 3), 1+int(sum(D[i, j] < D[i, i]-1e-9 for j in ix)), len(ix), round(lo[i], 3)])
# ---- the roads: start from the finished thing and pull the new partner away, letting everything else relax; then play it backwards
OUT, Q = [], []
for e in K:
    at, c, nw, q, B = e["at"], e["c"], e["new"], e["q"], e["B"]; n = len(at); r0 = at.get_distance(c, nw); P = []
    gr = nx.Graph(); gr.add_nodes_from(range(n)); gr.add_edges_from((i, j) for i in range(n) for j in range(i) if B[i, j] > .3 and {i, j} != {c, nw}); mv = list(nx.node_connected_component(gr, nw)); assert c not in mv
    for d in r0+(max(3.5, r0+1.5)-r0)*np.linspace(0, 1, 13)**1.35:
        at.set_constraint(); v = at.positions[nw]-at.positions[c]; at.positions[mv] += v/np.linalg.norm(v)*(d-np.linalg.norm(v)); at.set_constraint(FixBondLength(c, nw)); at.calc = calc(q)
        try: LBFGS(at, logfile=None).run(fmax=.04, steps=250); k, b = corner(at, q, c)
        except Exception: break            # far apart, a few negative partners stop settling; the road then jumps to the start
        P.append(dict(distance_A=round(float(d), 2), bond=round(float(b[c, nw]), 2), energy_kJ=round(k["E"], 1), **{x: k[x] for x in ("angles", "weights")}))
    P = [dict(distance_A=None, bond=0, energy_kJ=None, angles=e["start"]["angles"], weights=e["start"]["weights"])]+P[::-1]; Z = np.array([z(s) for s in P]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Z, axis=0), axis=1))]; Q.append(np.array([np.interp(np.linspace(0, s[-1], 21), s, Z[:, k]) for k in range(71)]).T); st = []
    for x in P:
        if st and x["bond"] <= st[-1]["bond"]: continue
        m = np.array(x["weights"]) > .01; st.append({**x, "old_angle": round(float(avg(x)), 1), "angles": np.round(np.array(x["angles"])[m], 1).tolist(), "weights": np.round(np.array(x["weights"])[m], 3).tolist()})
    OUT.append(dict(name=e["name"], group=e["group"], steps=st))
pairs = [(G[i] == G[j], np.linalg.norm(Q[i]-Q[j], axis=1).mean(), G[i]) for i in range(len(K)) for j in range(i)]
print("roads apart: same kind", {g: round(float(np.mean([d for s, d, h in pairs if s and h == g])), 3) for g in dict.fromkeys(G)}, "| different kinds", round(float(np.mean([d for s, d, _ in pairs if not s])), 3))
W = np.array([[np.linalg.norm(a-b, axis=1).mean() if a is not b else 9 for b in Q] for a in Q]).argmin(1); pc = [g.split(", ")[1] for g in G]
print("closest other road has the same partner count for", sum(pc[i] == pc[j] for i, j in enumerate(W)), "and the same element for", sum(G[i] == G[j] for i, j in enumerate(W)), "of", len(K))
json.dump(OUT, open(os.path.join(H, "reaction_paths.json"), "w"), separators=(",", ":"), ensure_ascii=False)
