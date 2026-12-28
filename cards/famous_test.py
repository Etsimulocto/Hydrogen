"""How close is the famous-molecule solver to lab angles? Writes data/famous_test.csv. Where one kind of angle has several measured values, the nearest solved one is compared."""
import os, sys; H=os.path.dirname(os.path.abspath(__file__))
from build_famous import solve,angles
import pandas as pd, numpy as np
a=pd.read_csv(os.path.join(H,'data','angles.csv'),keep_default_na=False); a=a[a.check=='']
T={'Water':'O','Methane':'C','Ammonia':'N','Ethanol':'CCO','Acetone':'CC(C)=O','Benzene':'c1ccccc1','Urea':'NC(N)=O','Dimethyl sulfide':'CSC','Acetic acid':'CC(=O)O','Pyrrole':'c1cc[nH]c1','Dimethyl ether':'COC','Propane':'CCC','Cyclopropane':'C1CC1','formamide':'NC=O','Thiophene':'c1ccsc1','Pyridine':'c1ccncc1','Methyl chloride':'CCl','Ethylene':'C=C','Hydrogen sulfide':'S','Carbon dioxide':'O=C=O'}
D=[]
for n,s in T.items():
    q=solve(s); X=np.array(q['xyz']); E=q['elements']; nb={}
    for i,j in q['bonds']: nb.setdefault(i,[]).append(j); nb.setdefault(j,[]).append(i)
    got={}
    for c,l in nb.items():
        for x in range(len(l)):
            for y in range(x):
                u,v=X[l[x]]-X[c],X[l[y]]-X[c]; got.setdefault((E[c],*sorted((E[l[x]],E[l[y]]))),[]).append(np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1,1))))
    for r in a[a.molecule==n].itertuples():
        g=got.get((r.b,*sorted((r.a,r.c))))
        if g: d=min(g,key=lambda v:abs(v-r.angle_deg)); D.append((n,r.a+r.b+r.c,r.angle_deg,round(d,1),round(d-r.angle_deg,1)))
d=pd.DataFrame(D,columns='mol ang measured solved diff'.split()); print('mean abs',d['diff'].abs().mean().round(2),'worst',d['diff'].abs().max(),len(d))
d.to_csv(os.path.join(H,'data','famous_test.csv'),index=False)
