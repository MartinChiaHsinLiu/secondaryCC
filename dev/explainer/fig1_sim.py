# Illustrative simulation for Figure 1 of the explainer (not real data).
import json
import numpy as np

rng = np.random.default_rng(20261205)
N = 1_000_000
x = rng.uniform(0, 1, N)
y = x + rng.normal(0, 0.5, N)
theta0, thetay = -8.2, 3.0
p = 1 / (1 + np.exp(-(theta0 + thetay * y)))
d = rng.binomial(1, p)
print("prevalence", d.mean())
cases = rng.choice(np.flatnonzero(d == 1), 300, replace=False)
ctrls = rng.choice(np.flatnonzero(d == 0), 300, replace=False)
pop = rng.choice(N, 600, replace=False)

def ols(idx):
    b = np.polyfit(x[idx], y[idx], 1)
    return float(b[1]), float(b[0])

both = np.concatenate([cases, ctrls])
fits = {"truth": ols(np.arange(N)), "pooled": ols(both), "controls": ols(ctrls),
        "cases": ols(cases)}
print(fits)
out = {"prevalence": float(d.mean()), "fits": fits,
       "pop": [[round(float(x[i]), 3), round(float(y[i]), 3)] for i in pop],
       "cases": [[round(float(x[i]), 3), round(float(y[i]), 3)] for i in cases],
       "controls": [[round(float(x[i]), 3), round(float(y[i]), 3)] for i in ctrls]}
with open("fig1_sim.json", "w") as f:
    json.dump(out, f)
