"""gen_shaft_points.py - run ONCE (2026-12-02, cloud) to create the design-point CSVs of the shaft (design v2.5, 2.3).
The full run reads only the saved CSVs in points/; it never regenerates points.
  test.csv      200 points, Latin hypercube in (r, D, k), seed 4027, dp 1..200
  pool.csv      400 points, Latin hypercube in (r, D, k), seed 4028, dp 1001..1400
  budget12.csv  reference-mesh error budget: 12 pool points, r 3 bins x D 2 bins x 2 per cell, seed 4029
                (r bins 1-2.333-3.667-5, D bins 32-36-40; r_bin 0 = small-fillet layer, remeshed twice)
  halffull3.csv half/full reference-model comparison: the 3 pool points with the smallest r
  pilot6.csv    the 6 cloud pilot points (platform check only; never enter any test); k = 0.5
Ranges: r in [1, 5] mm, D in [32, 40] mm, k = tau_nom / sigma_nom in [0, 1]. Same LHS call as the bracket's
gen_points_v21.py (scipy qmc.LatinHypercube, optimization='random-cd'), values rounded to 4 decimals."""
import numpy as np, pandas as pd
from scipy.stats import qmc
P = "points/"
LO = np.array([1.0, 32.0, 0.0]); HI = np.array([5.0, 40.0, 1.0])


def lhs(n, seed, start):
    u = qmc.LatinHypercube(d=3, seed=seed, optimization="random-cd").random(n)
    x = np.round(LO + u * (HI - LO), 4)
    return pd.DataFrame(dict(dp=np.arange(start, start + n), r=x[:, 0], D=x[:, 1], k=x[:, 2]))


test = lhs(200, 4027, 1); pool = lhs(400, 4028, 1001)
test.to_csv(P + "test.csv", index=False); pool.to_csv(P + "pool.csv", index=False)
rb, Db = [1.0, 7 / 3, 11 / 3, 5.0001], [32.0, 36.0, 40.0001]
rng = np.random.default_rng(4029); out = []
for i in range(3):
    for j in range(2):
        c = pool[(pool.r >= rb[i]) & (pool.r < rb[i + 1]) & (pool.D >= Db[j]) & (pool.D < Db[j + 1])]
        pick = c.iloc[rng.choice(len(c), 2, replace=False)].copy()
        pick["r_bin"], pick["D_bin"] = i, j
        out.append(pick)
pd.concat(out).sort_values("dp").to_csv(P + "budget12.csv", index=False)
pool.nsmallest(3, "r").sort_values("dp").to_csv(P + "halffull3.csv", index=False)
pd.DataFrame(dict(dp=[9001, 9002, 9003, 9004, 9005, 9006], sp=[1, 2, 3, 4, 5, 6], r=[1.0, 1.0, 3.0, 3.0, 5.0, 5.0],
                  D=[32.0, 40.0, 32.0, 40.0, 32.0, 40.0], k=0.5)).to_csv(P + "pilot6.csv", index=False)
allp = pd.concat([test, pool])
assert allp.dp.is_unique
for _, p in pd.read_csv(P + "pilot6.csv").iterrows():     # pilot points are not in the test set or pool
    assert not ((allp.r == p.r) & (allp.D == p.D)).any()
print("ok", len(test), len(pool))
