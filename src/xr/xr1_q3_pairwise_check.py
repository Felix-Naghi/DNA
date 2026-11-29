"""Does the Gaussian pairwise formula P_ij = Q(d_ij / (2 sigma_eff)) behind H3a match simulation? Fixed orientation, ML two-way decision."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import norm
from src.xr.xr_common import *

g = oww(); bits = to_bits(g["OWW-2"]); L = len(bits)
rng = np.random.default_rng(31337)
rows = []
for (w, s, e) in [(5, 1.0, 0.0), (5, 1.0, 0.1), (3, 1.0, 0.0), (3, 1.0, 0.1), (10, 0.5, 0.0), (10, 0.5, 0.1), (1, 2.0, 0.0), (1, 2.0, 0.1)]:
    pred, sim = [], []
    for _ in range(60):
        i = int(rng.integers(0, L)); j = (i + int(rng.integers(WIN, L - WIN))) % L
        wi, wj = windows(bits, [i])[0], windows(bits, [j])[0]
        ti, tj = run_mean(wi[None], w)[0], run_mean(wj[None], w)[0]
        d = np.linalg.norm(ti - tj)
        pred.append(norm.sf(d / (2 * np.sqrt(s ** 2 + e / w))))
        n = 3000
        src = np.tile(wi, (n, 1))
        y = gen_reads(rng, src, np.ones(n, int), w, s, e)
        err = (((y - ti) ** 2).sum(1) > ((y - tj) ** 2).sum(1)).mean()
        sim.append(err)
    pred, sim = np.array(pred), np.array(sim)
    rows.append(dict(w=w, sigma=s, e=e, max_abs_gap=float(np.abs(pred - sim).max()), mean_pred=float(pred.mean()), mean_sim=float(sim.mean())))
    print(rows[-1])
json.dump(rows, open(RESXR / "xr1_q3_pairwise_check.json", "w"), indent=1)
