"""Does one cube hold the measured bonding angles?

Directions from a cube's centre to its 8 corners, 12 edge middles and 6 face middles.
Angles between two of the same kind: corners 70.53 109.47 180, edges 60 90 120 180, faces 90 180.
Compares measured angles (data/angles.csv) with the six distinct values, against random sets of angles.
"""
import os
import numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))
a = pd.read_csv(os.path.join(H, "data", "angles.csv"), keep_default_na=False); a = a[a.check == ""]
S = np.array([60, 70.53, 90, 109.47, 120, 180]); rng = np.random.default_rng(0)
dev = lambda s, x: np.abs(x[:, None]-s[None]).min(1)
out = []
for name, x in (("every measured angle", a.angle_deg), ("one per kind (atoms + bonds)", a.groupby(["a", "b", "c", "bond_ab", "bond_bc"]).angle_deg.median())):
    x = x.clip(upper=180).to_numpy(); d = dev(S, x)
    null = np.array([dev(np.append(rng.uniform(50, 180, 5), 180), x).mean() for _ in range(20000)])  # 180 given free
    out.append(dict(test=name, n=len(x), within_2deg=(d <= 2).mean(), within_5deg=(d <= 5).mean(), within_10deg=(d <= 10).mean(), mean_off_deg=d.mean(), random_sets_mean_off_deg=np.median(null), share_of_random_sets_as_good=(null <= d.mean()).mean()))
o = pd.DataFrame(out).round(4); o.to_csv(os.path.join(H, "data", "cube_test.csv"), index=False, lineterminator="\n"); print(o.T)
