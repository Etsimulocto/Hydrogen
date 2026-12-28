"""Root wave check (Python twin of root_wave.jl).

Solves the electron wave equation for every atom Z = 1..118 and fills the lowest
waves first. The only inputs are Z and the electron capacity of each wave shape,
2(2l+1). No periodic table, period lengths or filling order is typed in.

Method: self-consistent radial Schroedinger equation with Hartree repulsion, local
(Kohn-Sham) exchange and a -1/r tail (Latter), as in Herman-Skillman atoms (1963).
Left out: relativity, correlation, electron pairing/multiplets. Heavy atoms suffer most.
"""
import csv, os, sys
import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = os.path.dirname(os.path.abspath(__file__))
N, XMIN, XMAX = 800, np.log(1e-4), np.log(60.0)   # a smaller inner radius loses the outer waves to rounding error
X = np.linspace(XMIN, XMAX, N); H = X[1]-X[0]; R = np.exp(X)
KT = 0.003            # small smearing (hartree) so near-tied waves share electrons
LETTER = "spdf"

def levels(V, l, k):
    d = (1/H**2 + (l+.5)**2/2)/R**2 + V
    e = -0.5/H**2/(R[:-1]*R[1:])
    w, v = eigh_tridiagonal(d, e, select='i', select_range=(0, k-1))
    # v is normalised so that sum(v^2)=1; u^2 dr = v^2, density of u^2 per unit r = v^2/(r h)
    return w, (v**2)/(R[:, None]*H)

def fill(E, cap, z):
    lo, hi = E.min()-1, E.max()+1
    for _ in range(80):
        mu = (lo+hi)/2
        occ = cap/(1+np.exp(np.clip((E-mu)/KT, -60, 60)))
        lo, hi = (mu, hi) if occ.sum() < z else (lo, mu)
    return occ

def atom(z, rho):
    """rho = 4 pi r^2 n(r), per unit r."""
    for it in range(1500):
        q = np.cumsum(rho*R)*H
        outer = np.cumsum((rho*H)[::-1])[::-1]
        VH = q/R + outer - rho*H
        n = rho/(4*np.pi*R**2)
        V = -z/R + VH - (3*n/np.pi)**(1/3)
        V = np.minimum(V, -1/R)
        rows = []
        for l, k in enumerate((8, 7, 5, 3)):
            w, u2 = levels(V, l, k)
            rows += [(w[i], l, i+l+1, u2[:, i]) for i in range(k)]
        E = np.array([r[0] for r in rows]); cap = np.array([2*(2*r[1]+1) for r in rows], float)
        occ = fill(E, cap, z)
        new = sum(o*r[3] for o, r in zip(occ, rows))
        err = np.sum(abs(new-rho)*R)*H
        if err < 1e-4*max(z, 5): break
        rho = rho + (0.35 if it < 40 else .08 if it < 200 else .02)*(new-rho)
    return rho, [(r[0], r[1], r[2], o) for r, o in zip(rows, occ)], err, it

def main(out):
    rho = np.exp(-2*R)*4*R**2; prev = {}; rows = []
    for z in range(1, 119):
        trial, st, err, it = atom(z, rho*z/np.sum(rho*R)/H)
        settled = err < 1e-4*max(z, 5)
        if settled: rho = trial      # start the next atom only from a settled one
        occ = {(n, l): o for e, l, n, o in st}
        gain = {l: sum(o-prev.get(k, 0) for k, o in occ.items() if k[1] == l) for l in range(4)}
        block = LETTER[max(gain, key=gain.get)]
        full = sorted(e for e, l, n, o in st if o > .5*2*(2*l+1)); empty = sorted(e for e, l, n, o in st if o <= .5*2*(2*l+1))
        gap = empty[0]-full[-1] if full else 0
        whole = all(min(o, 2*(2*l+1)-o) < .02 for e, l, n, o in st)
        conf = " ".join(f"{n}{LETTER[l]}{o:.1f}".replace(".0", "") for e, l, n, o in sorted(st, key=lambda s: (s[2], s[1])) if o > .05)
        rows.append([z, block, int(whole), round(gap*27.2114, 3), conf, int(settled), f"{err:.1e}"]); prev = occ
        print(*rows[-1], flush=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f); w.writerow("z,last_wave_filled,all_waves_full,gap_to_next_wave_eV,occupations,settled,residual_electrons".split(",")); w.writerows(rows)

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "root_wave_reference.csv"))
