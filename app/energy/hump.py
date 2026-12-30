"""Finds the top of the hump between what goes in and what comes out, for reactions that happen in one step.

It is never told what the top looks like. Steps:
  1. Match every atom that goes in with one that comes out, breaking and making as few bonds as possible.
  2. Make rough guesses: twist the shapes, bring the pieces together many ways, hold the changing bonds half made, let the rest settle (GFN2-xTB).
  3. For the best few, lay a string of shapes from start to finish and let it sag into the valley. The quick method draws the landscape,
     and a chart learned from a few careful measurements (PBE0/def2-SVP) corrects it.
  4. From the lowest string's top, step to the exact top, measuring at each stop. The others are tried too if they could be lower.
  5. Check: one downhill direction only, and walking down both sides must lead to what goes in and what comes out.
  6. Energy at the top and at the start with M06-2X/def2-TZVP.
"""
import contextlib, io, itertools, json, logging, os, pickle, subprocess, sys, tempfile, time
import numpy as np
from collections import Counter, defaultdict
import worker as W
from worker import A, KJ, strong
from scipy.optimize import minimize
from pyscf import dft, gto; from pyscf.data import elements
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pure.zip"))       # geomeTRIC, networkx and six, plain Python, so nothing to install
import geometric.optimize, geometric.engine, geometric.molecule, geometric.errors
RAD = dict(H=.31, C=.76, N=.71, O=.66, F=.57, Cl=1.02, S=1.05, P=1.07)
norm = np.linalg.norm
HELPER = None
def xtb(Z, x, q, u, acc=.1):
    """Quick energy and slope, from the helper in quick.py."""
    global HELPER
    if HELPER is None or HELPER.poll() is not None:
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"); HELPER = subprocess.Popen([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "quick.py")], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=env, creationflags=0x08000000 if sys.platform == "win32" else 0)
    pickle.dump((np.asarray(Z), np.asarray(x, float), q, u, acc), HELPER.stdin); HELPER.stdin.flush(); r = pickle.load(HELPER.stdout)
    if isinstance(r, str): raise RuntimeError(r)
    return r
def bonds(sym, X, f=1.3):
    D = norm(X[:, None]-X, axis=2); return {(i, j) for i in range(len(sym)) for j in range(i+1, len(sym)) if D[i, j] < f*(RAD[sym[i]]+RAD[sym[j]])}
# ---- 1. which atom becomes which -----------------------------------------------------------------
def match(sa, Ba, sb, Bb):
    """All cheapest ways to match atoms (heavy atoms exactly, hydrogens by which atom they sit on). Returns [(cost, {a: b})]."""
    n = len(sa); ha = [i for i in range(n) if sa[i] != "H"]; hb = [i for i in range(n) if sb[i] != "H"]; Na, Nb = defaultdict(set), defaultdict(set)
    for B, N in ((Ba, Na), (Bb, Nb)):
        for i, j in B: N[i].add(j); N[j].add(i)
    kinds = sorted({sa[i] for i in ha}); ca = {k: [i for i in ha if sa[i] == k] for k in kinds}; cb = {k: [i for i in hb if sb[i] == k] for k in kinds}; out = {}
    HA = [i for i in range(n) if sa[i] == "H"]; HB = [i for i in range(n) if sb[i] == "H"]; on = lambda N, h, s: next((j for j in N[h] if s[j] != "H"), None); freeA = [h for h in HA if on(Na, h, sa) is None]; freeB = [h for h in HB if on(Nb, h, sb) is None]
    for ps in itertools.product(*[itertools.permutations(cb[k]) for k in kinds]):
        m = {a: b for k, p in zip(kinds, ps) for a, b in zip(ca[k], p)}; BB = {tuple(sorted((m[i], m[j]))) for i, j in Ba if i in m and j in m}; TB = {b for b in Bb if sb[b[0]] != "H" and sb[b[1]] != "H"}; cost = len(BB ^ TB)
        moves = sum(abs(sum(sa[j] == "H" for j in Na[a])-sum(sb[j] == "H" for j in Nb[b])) for a, b in m.items())+abs(len(freeA)-len(freeB)); key = (2*cost+moves, tuple(sorted(tuple(sorted((min(i, j), max(i, j)) for i, j in ((next(a for a in m if m[a] == x), next(a for a in m if m[a] == y)) for x, y in TB))))))
        need = tuple((a, sum(sb[j] == "H" for j in Nb[b])-sum(sa[j] == "H" for j in Na[a])) for a, b in sorted(m.items())); k2 = (key, need)
        if k2 not in out: out[k2] = (2*cost+moves, m)
    if not ha: out[0] = (0, {})
    best = min(v[0] for v in out.values()); return [(c, m) for c, m in out.values() if c <= best]
def changes(sa, Ba, sb, Bb, m, X):
    """Bonds to break and make, in the numbering of what goes in. A hydrogen that moves is the one that sits closest to where it's going."""
    n = len(sa); inv = {b: a for a, b in m.items()}; heavyA = {b for b in Ba if sa[b[0]] != "H" and sa[b[1]] != "H"}; heavyB = {tuple(sorted((inv[i], inv[j]))) for i, j in Bb if i in inv and j in inv}; cut, add = heavyA-heavyB, heavyB-heavyA
    Ha = defaultdict(list); Hb = Counter(); pairsA = []; pairsB = 0; lone = []
    for h in [i for i in range(n) if sa[i] == "H"]:
        q = [j for b in Ba if h in b for j in b if j != h]; y = [j for j in q if sa[j] != "H"]
        if y: Ha[y[0]].append(h)
        elif q: pairsA.append(tuple(sorted((h, q[0]))))
        else: lone.append(h)
    pairsA = sorted(set(pairsA)); fB = 0; loneB = 0
    for h in [i for i in range(n) if sb[i] == "H"]:
        q = [j for b in Bb if h in b for j in b if j != h]; y = [j for j in q if sb[j] != "H"]
        if y: Hb[inv[y[0]]] += 1
        elif q: fB += 1
        else: loneB += 1
    pairsB = fB//2; give = [a for a in m for _ in range(max(0, len(Ha[a])-Hb[a]))]; take = [a for a in m for _ in range(max(0, Hb[a]-len(Ha[a])))]; made = pairsB-len(pairsA); pool = [(h, None) for h in lone]
    if made < 0: pool += [(h, p) for p in pairsA[:-made] for h in p]
    for a in set(give): pool += [(h, a) for h in Ha[a]]
    quota = Counter(give); near = lambda h, t: norm(X[h]-X[t]); used = set(); cut_, add_ = set(cut), set(add)
    def grab(t):
        o = [(near(h, t), h, a) for h, a in pool if h not in used and (not isinstance(a, int) or quota[a] > 0)]
        if not o: raise ValueError("no hydrogen to move")
        _, h, a = min(o); used.add(h)
        if isinstance(a, int): quota[a] -= 1; cut_.add(tuple(sorted((h, a))))
        elif a: cut_.add(a)
        return h
    for t in take: add_.add(tuple(sorted((grab(t), t))))
    for _ in range(max(0, made)):       # two hydrogens leave together, or a loose one picks one up
        h1 = grab(next((a for a in give if quota[a] > 0), 0)) if not [h for h in lone if h not in used] else next(h for h in lone if h not in used); used.add(h1); h2 = grab(h1); add_.add(tuple(sorted((h1, h2))))
    for _ in range(max(0, loneB-len(lone))):        # a hydrogen that leaves and stays alone
        if made < 0 or not [a for a in give if quota[a] > 0]: break
        grab(next(a for a in give if quota[a] > 0))
    return sorted(cut_), sorted(add_)
# ---- 2. rough guesses ------------------------------------------------------------------------------
def half(sa, b, f): return f*(RAD[sa[b[0]]]+RAD[sa[b[1]]])
def hold(Z, sym, X, cut, add, q, u, d, f=1.35, rounds=2, most=150):
    """Hold the bonds being made at f+d and the ones being broken at f-d (times their normal length, never squeezed under it) and let the rest settle."""
    T = [(i, j, half(sym, (i, j), max(1.2 if sym[i] == sym[j] == "H" else 1., f+s*d))/A) for L, s in ((cut, -1), (add, 1)) for i, j in L]
    def pull(v, k=.6):
        x = v.reshape(-1, 3); e, g = xtb(Z, v, q, u, 1.); g = g.reshape(-1, 3).copy()
        for i, j, r in T: a = x[i]-x[j]; l = norm(a); e += k*(l-r)**2; w = 2*k*(l-r)*a/l; g[i] += w; g[j] -= w
        return e, g.ravel()
    x = X.ravel()/A
    for _ in range(rounds): r = minimize(pull, x, jac=True, method="L-BFGS-B", options=dict(maxiter=most, maxfun=most+20, gtol=3e-4)); x = r.x
    return x.reshape(-1, 3)*A, float(r.fun)
def twist(sym, X, B, rng):
    """Turn every bond that can turn by a random amount, so folded and stretched shapes both get a chance."""
    n = len(sym); N = defaultdict(set); [(N[i].add(j), N[j].add(i)) for i, j in B]; X = X.copy()
    for i, j in B:
        if len(N[i]) < 2 or len(N[j]) < 2: continue
        side, todo = {j}, [j]
        while todo:
            for k in N[todo.pop()]:
                if k not in side and not (k == i): side.add(k); todo.append(k)
        if any(k in side for k in N[i] if k != j): continue        # a ring
        a = X[j]-X[i]; a /= norm(a); t = rng.uniform(0, 2*np.pi); L = sorted(side); v = X[L]-X[j]; X[L] = X[j]+v*np.cos(t)+np.cross(a, v)*np.sin(t)+np.outer(v@a, a)*(1-np.cos(t))
    return X
def guess(sym, X, frag, B, cut, add, q, u, seed, f=1.35):
    """A starting position: shapes twisted, pieces brought together, changing bonds half made."""
    rng = np.random.default_rng(seed); X = X.copy(); Z = np.array([gto.charge(s) for s in sym])
    if seed: X = twist(sym, X, B, rng)
    if len(frag) == 2:                  # bring the two pieces together, facing each other at a random turn
        a, b = frag; link = [p for p in add if (p[0] in a) != (p[1] in a)] or [(a[0], b[0])]; ia = sorted({x for p in link for x in p if x in a}); ib = sorted({x for p in link for x in p if x in b}); best = None
        for _ in range(200):
            M = np.linalg.qr(rng.normal(size=(3, 3)))[0]; M *= np.sign(np.linalg.det(M)); Y = X.copy(); Y[b] = (X[b]-X[ib].mean(0))@M; d = rng.normal(size=3); d /= norm(d); Y[b] += X[ia].mean(0)+d*2.1
            gap = np.array([[norm(Y[i]-Y[j])/(RAD[sym[i]]+RAD[sym[j]]) for j in b] for i in a]); s = sum(abs(norm(Y[i]-Y[j])-half(sym, (i, j), f)) for i, j in link)+3*np.clip(1.5-gap, 0, None).sum()
            if best is None or s < best[0]: best = (s, Y)
        X = best[1]
    else: X = X+rng.normal(size=X.shape)*(.08 if seed < 4 else .2)
    Y, e = hold(Z, sym, X, cut, add, q, u, 0., f, 1, 45); return Y, e
# ---- 3. the climb ------------------------------------------------------------------------------------
XC, GRID = "pbe0", 2
class Good:
    """PBE0/def2-SVP energy and slope, starting each time from the last answer."""
    def __init__(s, sym, q, u): s.sym, s.q, s.u, s.dm, s.n = sym, q, u, None, 0
    def mf(s, x, tight=False):
        mol = gto.M(atom=list(zip(s.sym, np.asarray(x).reshape(-1, 3))), unit="Bohr", basis="def2-svp", charge=s.q, spin=s.u, verbose=0); m = (dft.UKS if s.u else dft.RKS)(mol).density_fit(); m.xc = XC; m.grids.level = GRID; m.conv_tol = 1e-8; m.max_cycle = 80; m.kernel(s.dm)
        if not m.converged: m = m.newton(); m.kernel()
        s.dm = m.make_rdm1(); s.n += 1; return m
    def __call__(s, x): m = s.mf(x); return float(m.e_tot), m.nuc_grad_method().kernel().ravel()
class Eng(geometric.engine.Engine):
    def __init__(s, sym, X, f): M = geometric.molecule.Molecule(); M.elem = list(sym); M.xyzs = [np.array(X)]; super().__init__(M); s.f = f
    def calc_new(s, c, d): e, g = s.f(c); return dict(energy=e, gradient=g)
def geo(sym, X, f, hess=None, top=False, steps=60, loose=False):
    with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        logging.disable(logging.CRITICAL); k = dict(customengine=Eng(sym, X, f), input=os.path.join(t, "x"), maxiter=steps, check=0, qccnv=False, verbose=0, logIni=os.path.join(os.path.dirname(os.path.abspath(__file__)), "quiet.ini"))
        if hess is not None: h = os.path.join(t, "h.txt"); np.savetxt(h, hess); k["hessian"] = "file:"+h
        if top: k["transition"] = True; k["trust"] = .05; k["tmax"] = .15
        k.update(convergence_energy=5e-6, convergence_grms=6e-4, convergence_gmax=1e-3, convergence_drms=4e-3, convergence_dmax=7e-3)
        try: m = geometric.optimize.run_optimizer(**k); return m.xyzs[-1], True
        except geometric.errors.GeomOptNotConvergedError as e: return None, False
        finally: logging.disable(logging.NOTSET)
def slope_table(f, x, h=.01):
    n = len(x); H = np.zeros((n, n))
    for i in range(n): p, m = x.copy(), x.copy(); p[i] += h; m[i] -= h; H[i] = (f(p)[1]-f(m)[1])/(2*h)
    return (H+H.T)/2
def reaction_way(X, cut, add):
    v = np.zeros_like(X)
    for L, s in ((add, -1), (cut, 1)):
        for i, j in L: d = X[i]-X[j]; d = d/norm(d); v[i] += s*d; v[j] -= s*d
    return v.ravel()/norm(v)
def ways_down(sym, x, f, H0, v0, most=26):
    """The two softest directions at x, measured with f by small nudges. H0 (a quick table of slopes) only tells it where to look (Davidson's method).
    Returns their wavenumbers (negative = downhill) and the first direction."""
    n = len(sym); m = np.sqrt(np.repeat([elements.MASSES[gto.charge(s)] for s in sym], 3)*1822.888486); X = x.reshape(-1, 3); w_ = m[::3]**2; X = X-(X*w_[:, None]).sum(0)/w_.sum(); cm = lambda e: float(np.sign(e)*np.sqrt(abs(e))*219474.63)
    R = np.array([np.tile(e, n) for e in np.eye(3)]+[np.cross(e, X).ravel() for e in np.eye(3)]).T*m[:, None]; U, S, _ = np.linalg.svd(R, full_matrices=False); U = U[:, S > 1e-3*S[0]]; P = np.eye(3*n)-U@U.T      # take out moving and turning as a whole
    K0 = P@(H0/np.outer(m, m))@P; w0, V0 = np.linalg.eigh(K0); live = [k for k in np.argsort(w0) if abs(V0[:, k]@P@V0[:, k]-1) < 1e-6]; B = np.zeros((3*n, 0)); AB = B.copy(); todo = [P@(v0*m), V0[:, live[0]], V0[:, live[1]]]; old = None; used = 0; full = 3*n-U.shape[1]
    def times(b): d = b/m; h = .02/abs(d).max(); return P@((f(x+h*d)[1]-f(x-h*d)[1])/(2*h)/m)
    while True:
        for t in todo:
            t = P@t; t = t-B@(B.T@t); t = t-B@(B.T@t)
            if norm(t) < 1e-3 or B.shape[1] >= full: continue
            t = t/norm(t); B = np.column_stack([B, t]); AB = np.column_stack([AB, times(t)]); used += 1
        T = B.T@AB; e, Y = np.linalg.eigh((T+T.T)/2); k = min(2, len(e)); now = [cm(q) for q in e[:k]]
        if B.shape[1] >= full or used >= most or (old and all(abs(p-q) < 15 for p, q in zip(old, now)) and used > 5): return now, (B@Y[:, 0])/m
        old = now; todo = []
        for q in range(k):
            res = AB@Y[:, q]-e[q]*(B@Y[:, q]); c = V0.T@res; g = w0-e[q]; g = np.where(abs(g) < 2e-6, 2e-6, g); todo.append(V0@(c/g)/max(norm(c/g), 1e-12))
def same(sym, B, C, ref):          # same molecules? compare bond maps by neighbourhoods, good enough at this size
    def sig(s, B):
        N = defaultdict(list); [(N[i].append(j), N[j].append(i)) for i, j in B]; c = {i: s[i] for i in range(len(s))}
        for _ in range(4): c = {i: str(hash((c[i], tuple(sorted(c[j] for j in N[i]))))) for i in c}
        return sorted(c.values())
    return sig(sym, B) == sig(ref, C)
# ---- 4. the string --------------------------------------------------------------------------------------
def turn_onto(X, R):          # move and turn X so it lies on R as well as it can
    X, R = X.reshape(-1, 3), R.reshape(-1, 3); a, b = X.mean(0), R.mean(0); U, _, V = np.linalg.svd((X-a).T@(R-b)); D = np.diag([1, 1, np.sign(np.linalg.det(U@V))]); return ((X-a)@U@D@V+b).ravel()
class Chart:
    """The landscape as known so far: the quick method everywhere, plus a smooth correction learned from every spot measured with the good method
    (Gaussian process on one over the distances between atoms, using energies and slopes)."""
    def __init__(s, sym, q, u): s.Z = np.array([gto.charge(k) for k in sym]); s.q, s.u, s.good = q, u, Good(sym, q, u); s.I, s.J = np.triu_indices(len(sym), 1); s.P = []; s.w = None; s.L = .5
    def look(s, x):
        x = x.reshape(-1, 3); d = x[s.I]-x[s.J]; r = norm(d, axis=1); m = len(r); D = np.zeros((m, len(x), 3)); g = -d/r[:, None]**3; k = np.arange(m); D[k, s.I] = g; D[k, s.J] = -g; return 1/r, D.reshape(m, -1)
    def quick(s, x): return xtb(s.Z, x, s.q, s.u, .1)
    def measure(s, x):
        e, g = s.good(x); a, b = s.quick(x); f, D = s.look(x); s.P.append(dict(x=x.copy(), f=f, D=D, e=e, g=g, de=e-a, dg=g-b)); s.fit(); return e, g
    def table(s, l):
        n = len(s.P); c = 1+s.P[0]["D"].shape[1]; K = np.zeros((n*c, n*c))
        for i, p in enumerate(s.P):
            for j, r in enumerate(s.P[:i+1]):
                d = p["f"]-r["f"]; k = np.exp(-d@d/(2*l*l)); a, b = p["D"].T@d/l**2, r["D"].T@d/l**2; M = np.empty((c, c)); M[0, 0] = k; M[0, 1:] = k*b; M[1:, 0] = -k*a; M[1:, 1:] = k*(p["D"].T@r["D"]/l**2-np.outer(a, b)); K[i*c:i*c+c, j*c:j*c+c] = M; K[j*c:j*c+c, i*c:i*c+c] = M.T
        return K+np.diag(np.tile(np.r_[1e-7, np.full(c-1, 1e-6)], n))
    def fit(s):
        s.mean = np.mean([p["de"] for p in s.P]); y = np.concatenate([np.r_[p["de"]-s.mean, p["dg"]] for p in s.P]); best = None
        for l in ((.15, .25, .4, .6, .9) if len(s.P) < 4 or len(s.P) % 4 == 0 else (s.L,)):
            try: C = np.linalg.cholesky(s.table(l))
            except np.linalg.LinAlgError: continue
            z = np.linalg.solve(C, y); v = len(y)*np.log(z@z)+2*np.log(np.diag(C)).sum()
            if best is None or v < best[0]: best = (v, l, np.linalg.solve(C.T, z))
        if best is None: return
        _, s.L, w = best; s.w = w.reshape(len(s.P), -1); s.F = np.array([p["f"] for p in s.P]); s.a = s.w[:, 0]; s.v = np.array([p["D"]@k[1:] for p, k in zip(s.P, s.w)])
    def __call__(s, x):
        e, g = s.quick(x)
        if s.w is None: return e, g
        f, D = s.look(x); d = f-s.F; k = np.exp(-(d*d).sum(1)/(2*s.L**2)); t = k*(s.a+(d*s.v).sum(1)/s.L**2); return e+s.mean+t.sum(), g+D.T@((-d*t[:, None]+s.v*k[:, None]).sum(0)/s.L**2)
    def far(s, x): return min(norm((turn_onto(x, p["x"])-p["x"]).reshape(-1, 3), axis=1).max() for p in s.P)*A       # how far from the nearest measured spot, in angstrom
def string(f, S, turns=60, k=.03):
    """Let the string of shapes S sag into the valley (nudged elastic band, FIRE steps). The two ends stay put."""
    S = [S[0]]+[None]*0+list(S[1:])
    for i in range(1, len(S)): S[i] = turn_onto(S[i], S[i-1])
    S = np.array(S); V = np.zeros_like(S); dt, a, good = .6, .1, 0; E = np.array([f(x)[0] for x in S])
    for _ in range(turns):
        F = np.zeros_like(S)
        for i in range(1, len(S)-1):
            E[i], g = f(S[i]); up, dn = S[i+1]-S[i], S[i]-S[i-1]
            if E[i+1] > E[i] > E[i-1]: t = up
            elif E[i+1] < E[i] < E[i-1]: t = dn
            else: hi, lo = max(abs(E[i+1]-E[i]), abs(E[i-1]-E[i])), min(abs(E[i+1]-E[i]), abs(E[i-1]-E[i])); t = up*hi+dn*lo if E[i+1] > E[i-1] else up*lo+dn*hi
            t = t/max(norm(t), 1e-12); F[i] = -(g-(g@t)*t)+k*(norm(up)-norm(dn))*t
        if abs(F).max() < 2e-3: break
        p = (F*V).sum()
        if p > 0: V = (1-a)*V+a*F*norm(V)/max(norm(F), 1e-12); good += 1; (dt, a) = (min(dt*1.1, 3.), a*.99) if good > 5 else (dt, a)
        else: V[:] = 0; dt *= .5; a = .1; good = 0
        V += dt*F; step = dt*V; m = abs(step).max(); S += step*min(1, .12/max(m, 1e-12))
    return S, E
def peak(S, E):
    """The top of the string, between beads if need be, and the way the string runs there."""
    tops = [i for i in range(1, len(S)-1) if E[i] >= E[i-1] and E[i] >= E[i+1]] or list(range(1, len(S)-1)); i = max(tops, key=lambda i: E[i]); a, b, c = E[i-1], E[i], E[i+1]; t = np.clip(.5*(a-c)/min(a-2*b+c, -1e-9), -.5, .5); w = S[i+1]-S[i-1]; return S[i]+(t*(S[i+1]-S[i]) if t > 0 else -t*(S[i-1]-S[i])), w/norm(w)
def loose(x):                 # moving and turning as a whole, to be left out
    X = x.reshape(-1, 3); X = X-X.mean(0); n = len(X); R = np.array([np.tile(e, n) for e in np.eye(3)]+[np.cross(e, X).ravel() for e in np.eye(3)]).T; U, S, _ = np.linalg.svd(R, full_matrices=False); U = U[:, S > 1e-3*S[0]]; return np.eye(3*n)-U@U.T
def to_top(M, x, v, say, most=22, far=.22):
    """From near the top to the exact top: climb along v and down every other way, on the chart, measuring at each stop and redrawing the chart."""
    for k in range(most):
        e, g = M.measure(x); 
        if abs(loose(x)@g).max() < 7e-4: return x, v, True
        first = e if k == 0 else first
        if (e-first)*KJ > 80: break           # wandering off uphill
        y = x.copy(); H = None; cap = .2
        for t in range(40):
            f, h = M(y); P = loose(y); h = P@h
            if t and (abs(h).max() < 1.5e-4 or M.far(y) > far): break
            if H is None or t % 8 == 0: H = slope_table(M, y)
            else: d = y-old; r = h-oldh-H@d; dd = d@d; rd = r@d; ph = rd*rd/max((r@r)*dd, 1e-20); H = H+ph*np.outer(r, r)/(rd if abs(rd) > 1e-10 else 1e-10)+(1-ph)*((np.outer(r, d)+np.outer(d, r))/dd-rd*np.outer(d, d)/dd**2)
            K = P@H@P+(np.eye(len(y))-P)*5; w, U = np.linalg.eigh(K); m = int(np.argmax(abs(U.T@v)*(w < 4))); c = U.T@h; s = np.zeros_like(c)
            lp = .5*(w[m]+np.sqrt(w[m]**2+4*c[m]**2)); s[m] = -c[m]/(w[m]-lp) if abs(w[m]-lp) > 1e-10 else 0
            o = np.array([q for q in range(len(w)) if q != m]); B = np.zeros((len(o)+1,)*2); B[:-1, :-1] = np.diag(w[o]); B[-1, :-1] = B[:-1, -1] = c[o]; ln = np.linalg.eigvalsh(B)[0]; s[o] = -c[o]/np.maximum(w[o]-ln, 1e-4)
            d = U@s; d *= min(1, cap/max(abs(d).max(), 1e-12)); v = U[:, m]*np.sign(U[:, m]@v); old, oldh = y, h; y = y+d
        x = y
    return x, v, False
# ---- 5. all together -----------------------------------------------------------------------------------------
SPOTS = (-.5, -.32, -.16, 0., .16, .32, .5)
def find(rx, say=lambda **k: None, seeds=60, tries=3, judge=5):
    """rx: sym, X (all that goes in, one after another), pieces (atom lists), out_sym, out_bonds, charge, unpaired."""
    t0 = time.time(); sym, X = rx["sym"], np.array(rx["X"], float); q, u = rx.get("charge", 0), rx.get("unpaired", 0); Z = np.array([gto.charge(s) for s in sym]); Ba = {tuple(b) for b in rx["in_bonds"]}; Bb = {tuple(b) for b in rx["out_bonds"]}; plans = {}
    for _, m in match(sym, Ba, rx["out_sym"], Bb):
        try: c, a = changes(sym, Ba, rx["out_sym"], Bb, m, X); plans[tuple(c), tuple(a)] = 1
        except (ValueError, StopIteration): pass
    plans.pop(((), ()), None); say(step="plans", n=len(plans)); G = []; log = []
    for (cut, add) in list(plans)[:6]:
        for k in range(seeds if len(plans) < 3 else seeds//2):
            try: Y, e = guess(sym, X, rx["pieces"], Ba, cut, add, q, u, k)
            except Exception: continue
            now = bonds(sym, Y); kept = {b for b in Ba if b not in cut}
            if kept <= now and not {b for b in now if b not in Ba and b not in add}: G.append((e, Y, cut, add))        # nothing else came apart or stuck together
    G.sort(key=lambda g: g[0]); keep = []
    for g in G:
        if all(abs(g[0]-k[0]) > 3e-4 for k in keep): keep.append(g)
    if not keep: return dict(ok=False, why="no starting guess", log=log, seconds=round(time.time()-t0))
    fine = []                    # settle the best few properly, then drop doubles
    for _, Y, cut, add in keep[:12]:
        try: Y, e = hold(Z, sym, Y, cut, add, q, u, 0.); fine.append((e, Y, cut, add))
        except Exception: pass
    fine.sort(key=lambda g: g[0]); keep = []
    for g in fine:
        if all(abs(g[0]-k[0]) > 3e-4 for k in keep): keep.append(g)
    if not keep: return dict(ok=False, why="no starting guess", log=log, seconds=round(time.time()-t0))
    keep = [g for g in keep if g[0] < keep[0][0]+.04]; say(step="guesses", n=len(keep)); C = []
    for _, Y, cut, add in keep[:judge]:            # a string for each, sagged on its own chart
        try:
            S = {0.: Y}
            for D in (SPOTS[4:], SPOTS[2::-1]):
                y = Y
                for d in D: y, _ = hold(Z, sym, y, cut, add, q, u, d, rounds=1); S[d] = y
                S[d], _ = hold(Z, sym, y, () if d > 0 else cut, add if d > 0 else (), q, u, d, rounds=1)       # at the ends, whole bonds take their real length and only the open gap is held
            S = [S[d].ravel()/A for d in SPOTS]; M = Chart(sym, q, u); [M.measure(S[i]) for i in (3, 1, 5)]
            for r in range(5):
                S, E = string(M, S); x, v = peak(S, E); guess_ = M(x)[0]; e, g = M.measure(x)
                if abs(e-guess_)*KJ < 2 and r: break
            C.append((e, x, v, M, cut, add)); say(step="string", top=round((e-C[0][0])*KJ, 1), turns=r+1)
        except Exception as err: log.append(f"string: {type(err).__name__}: {err}"[:120])
    C.sort(key=lambda c: c[0]); best = None
    for e, x, v, M, cut, add in C[:tries]:
        try:
            if best is not None and e*KJ > best["low"]+12: log.append("higher than the one before"); continue
            say(step="climb"); x, v, ok = to_top(M, x, v, say)
            if not ok: log.append("the climb didn't settle"); continue
            low = M.P[-1]["e"]*KJ
            if best is not None and low > best["low"]-1: log.append("no lower than the one before"); continue
            say(step="check", measured=len(M.P)); w, d = ways_down(sym, x, M.good, slope_table(M, x), v); down = sum(k < -50 for k in w)
            if down != 1: log.append(f"{down} ways down {np.round(w)}"); continue
            d = d/norm(d.reshape(-1, 3), axis=1).max(); ends = []
            gone = lambda x: (lambda y: sum(norm(y[i]-y[j]) for i, j in add)-sum(norm(y[i]-y[j]) for i, j in cut))(x.reshape(-1, 3)*A); g0 = gone(x)        # big = back at the start, small = at the finish
            for s in (1, -1):
                f3 = Good(sym, q, u); f3.dm = M.good.dm; b = bonds(sym, walk(sym, x+s*.25/A*d, f3, lambda b, y: (gone(y) > g0+.25 and same(sym, b, Ba, sym)) or (gone(y) < g0-.25 and same(sym, b, Bb, rx["out_sym"]))), 1.25); ends.append(b)
            i_, o_ = [same(sym, b, Ba, sym) for b in ends], [same(sym, b, Bb, rx["out_sym"]) for b in ends]
            if not ((i_[0] and o_[1]) or (i_[1] and o_[0])): log.append("leads somewhere else"); continue
            say(step="energy", down=w, slopes=M.good.n); et, _ = strong(sym, x, q, u); r = dict(ok=True, energy=et, low=low, X=np.round(x.reshape(-1, 3)*A, 4).tolist(), way_down_cm=round(float(w[0]), 1), changed=[list(map(list, cut)), list(map(list, add))])
            if best is None or et < best["energy"]: best = r
            log.append("found")
        except Exception as err: log.append(f"{type(err).__name__}: {err}"[:120])
    out = best or dict(ok=False, why="; ".join(log)); out["log"] = log; out["seconds"] = round(time.time()-t0); return out
def start(mols):
    """Energy of what goes in: each molecule settled with the climbing method, then the big-basis energy."""
    e = 0
    for m in mols:
        s, x = m["sym"], np.array(m["X"], float); f = Good(s, m.get("charge", 0), m.get("unpaired", 0))
        if len(s) > 1: y, ok = geo(s, x, f); x = y if ok else x
        e += strong(s, x.ravel()/A, m.get("charge", 0), m.get("unpaired", 0))[0]
    return e
def whole(ins, outs, say):
    """What the app asks for: lists of molecules in and out -> the hump in kJ/mol."""
    def join(ms):
        S, X, P, B, o = [], [], [], [], 0
        for m in ms: x = np.array(m["X"], float); B += [(i+o, j+o) for i, j in bonds(m["sym"], x)]; P.append(list(range(o, o+len(x)))); S += m["sym"]; X.append(x-x.mean(0)+[8.*len(P), 0, 0]); o += len(x)
        return S, np.vstack(X), P, B
    S, X, P, B = join(ins); So, _, _, Bo = join(outs); r = find(dict(sym=S, X=X, pieces=P, in_bonds=B, out_sym=So, out_bonds=Bo), say)
    if r["ok"]: r["hump"] = r["energy"]-start(ins)
    r["sym"] = S; return r
def walk(sym, x, f, there, steps=45):
    """Go downhill until the bonds match one of the two ends."""
    h = .0; e, g = f(x); step = .12
    for k in range(steps):
        d = -g/max(norm(g), 1e-9); y = x+d*min(step, 6*norm(g)+.01)*np.sqrt(len(x)/3)*.7; e2, g2 = f(y)
        if e2 < e:
            x, e, g = y, e2, g2; step = min(step*1.25, .3)
            if there(bonds(sym, x.reshape(-1, 3)*A, 1.25), x): break
        else: step *= .4
        if step < .004 or norm(g)/np.sqrt(len(x)) < 4e-4: break
    return x.reshape(-1, 3)*A
