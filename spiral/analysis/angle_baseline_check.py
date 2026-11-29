"""GOD'S PALETTE | independent falsification check for the angle-only embedding  v0.1
Written 2026-11-29 during the God's Palette architecture review (Claude).
Results and interpretation: spiral/STATUS_dimension_result.md

Purpose: before interpreting the 2D-8D dimension table, compare the embedding's
held-out error with trivial predictors that use NO geometry, and with a
label-permutation null. If a constant or a "same vertex element" median predicts
held-out angles as well as the embedding, the dimension result carries no
geometric information.

Faithful NumPy port of spiral/angle_solver.jl (same loss, gradient, gauge
normalisation, backtracking schedule, 1500 steps, selection by training loss).
Random starts differ from Julia's MersenneTwister, so seeds are not bit-identical.

Usage from the repository root (Python 3 + NumPy only; reads, never writes, the input CSV):
    py -3 spiral/analysis/angle_baseline_check.py spiral/angle_imported.csv --seeds 8 --perms 3
Output: printed table + a new numbered file next to this script
(baseline_check_000001.csv, ...). Nothing in the repo is modified.
"""
import argparse, csv, sys
from pathlib import Path
import numpy as np

def load(path):
    rows=[]
    with open(path,encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            a,b,c=r["a"].strip(),r["b"].strip(),r["c"].strip()
            try: t=float(r["angle_deg"])
            except ValueError: continue
            if len({a,b,c})==3 and 0<t<=180 and r["split"] in ("train","test"):
                rows.append(dict(a=a,b=b,c=c,t=t,split=r["split"],key=(min(a,c),b,max(a,c))))
    return rows

def normalize(p):
    p=p-p.mean(axis=1,keepdims=True)
    return p/max(np.sqrt((p**2).sum()/p.shape[1]),1e-8)

def lossgrad(p,A,B,C,T):
    u=p[:,A]-p[:,B]; v=p[:,C]-p[:,B]
    x=np.linalg.norm(u,axis=0); y=np.linalg.norm(v,axis=0)
    if min(x.min(),y.min())<1e-8: return np.inf,np.zeros_like(p)
    q=np.clip((u*v).sum(0)/(x*y),-1,1); d=q-np.cos(np.radians(T))
    gu=2*d*(v/(x*y)-q*u/x**2); gv=2*d*(u/(x*y)-q*v/y**2)
    g=np.zeros_like(p)
    np.add.at(g.T,A,gu.T); np.add.at(g.T,C,gv.T); np.add.at(g.T,B,-(gu+gv).T)
    n=len(T); return (d*d).sum()/n,g/n

def angles(p,A,B,C):
    u=p[:,A]-p[:,B]; v=p[:,C]-p[:,B]
    return np.degrees(np.arccos(np.clip((u*v).sum(0)/(np.linalg.norm(u,axis=0)*np.linalg.norm(v,axis=0)),-1,1)))

def solve(n,dim,fit,seed,steps=1500):
    A,B,C,T=fit
    p=normalize(np.random.default_rng(seed).standard_normal((dim,n)))
    cost,g=lossgrad(p,*fit)
    for _ in range(steps):
        rate=0.25; improved=False
        for _ in range(14):
            trial=normalize(p-rate*g); nc,ng=lossgrad(trial,*fit)
            if nc<cost: p,cost,g,improved=trial,nc,ng,True; break
            rate*=0.5
        if not improved: break
    return p,cost

def best_fit(n,dim,fit,seeds):
    return min((solve(n,dim,fit,s) for s in range(1,seeds+1)),key=lambda r:r[1])

def baselines(train,test):
    T=np.array([r["t"] for r in train]); gmed=np.median(T)
    byv={}; byvl={}
    for r in train:
        byv.setdefault(r["b"],[]).append(r["t"])
        for o in (r["a"],r["c"]): byvl.setdefault((r["b"],o),[]).append(r["t"])
    out={"constant: training median":[gmed]*len(test),
         "vertex element median":[np.median(byv.get(r["b"],[gmed])) for r in test]}
    vl=[]
    for r in test:
        pool=byvl.get((r["b"],r["a"]),[])+byvl.get((r["b"],r["c"]),[])
        vl.append(np.median(pool) if pool else np.median(byv.get(r["b"],[gmed])))
    out["vertex + shared ligand median"]=vl
    return out

def cluster_ci(err_a,err_b,keys,reps=2000,rng=None):
    """95% bootstrap CI of MAE(a)-MAE(b), resampling held-out TRIPLES (not rows)."""
    rng=rng or np.random.default_rng(0)
    groups={}
    for i,k in enumerate(keys): groups.setdefault(k,[]).append(i)
    g=list(groups.values()); diffs=[]
    for _ in range(reps):
        idx=[i for j in rng.integers(0,len(g),len(g)) for i in g[j]]
        diffs.append(np.mean(np.asarray(err_a)[idx])-np.mean(np.asarray(err_b)[idx]))
    return np.percentile(diffs,[2.5,97.5])

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("--seeds",type=int,default=8)
    ap.add_argument("--perms",type=int,default=3); ap.add_argument("--dims",default="2,3,4,5,6,7,8")
    a=ap.parse_args(); rows=load(a.csv)
    train=[r for r in rows if r["split"]=="train"]
    active=sorted({s for r in train for s in (r["a"],r["b"],r["c"])}); loc={s:i for i,s in enumerate(active)}
    test=[r for r in rows if r["split"]=="test" and all(s in loc for s in (r["a"],r["b"],r["c"]))]
    if not train or not test: sys.exit("Need train and test rows")
    enc=lambda rs:tuple(np.array(x) for x in zip(*[(loc[r["a"]],loc[r["b"]],loc[r["c"]],r["t"]) for r in rs]))
    fit,hold=enc(train),enc(test); Ty=hold[3]; keys=[r["key"] for r in test]
    groups={}
    for r in train: groups.setdefault(r["key"],[]).append(r["t"])
    floor=sum(np.abs(np.array(v)-np.median(v)).sum() for v in groups.values())/len(train)
    print(f"{len(train)} train rows / {len(groups)} triples, {len(test)} held-out rows / {len(set(keys))} triples, {len(active)} elements")
    print(f"Training context floor (best possible MAE with one angle per triple): {floor:.2f} deg\n")
    results=[]
    for name,pred in baselines(train,test).items():
        results.append((name,"-",np.nan,np.abs(np.array(pred)-Ty)))
    for d in [int(x) for x in a.dims.split(",")]:
        p,cost=best_fit(len(active),d,fit,a.seeds)
        tr=np.abs(angles(p,*fit[:3])-fit[3]).mean()
        results.append((f"embedding {d}D","%d seeds"%a.seeds,tr,np.abs(angles(p,*hold[:3])-Ty)))
        null=[]
        for k in range(a.perms):
            perm=np.random.default_rng(1000+k).permutation(fit[3])
            pn,_=best_fit(len(active),d,fit[:3]+(perm,),a.seeds)
            null.append(np.abs(angles(pn,*hold[:3])-Ty).mean())
        if null: results.append((f"  null: {d}D fit to permuted training angles","%d perms"%a.perms,np.nan,np.array([np.mean(null)]*len(Ty))))
    ref=results[1][3]  # vertex-element baseline
    print(f"{'model':48s} {'train MAE':>9s} {'held-out MAE':>12s}   95% CI of (model - vertex baseline)")
    out=[]
    for name,info,tr,err in results:
        ci=cluster_ci(err,ref,keys) if not name.startswith("  null") else (np.nan,np.nan)
        print(f"{name:48s} {tr:9.2f} {err.mean():12.2f}   [{ci[0]:+.2f}, {ci[1]:+.2f}]")
        out.append([name,info,tr,err.mean(),ci[0],ci[1]])
    here=Path(__file__).resolve().parent; n=1
    while (here/f"baseline_check_{n:06d}.csv").exists(): n+=1
    with open(here/f"baseline_check_{n:06d}.csv","x",newline="") as f:
        w=csv.writer(f); w.writerow(["input",a.csv]); w.writerow(["model","info","train_mae","heldout_mae","ci_lo_vs_vertex","ci_hi_vs_vertex"]); w.writerows(out)
    print("\nCI excludes 0 and is negative => model beats the vertex-element baseline on these held-out triples.")
    print("Wrote",here/f"baseline_check_{n:06d}.csv")

if __name__=="__main__": main()
