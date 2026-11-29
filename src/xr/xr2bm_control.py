"""Control for XR2BM: can the registered metric return PASS at all? Synthetic landscapes pushed through the SAME local_barriers()."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from src.xr.xr_common import RESXR
from src.xr.xr2bm_landscape import local_barriers, CEIL, GATE_FRAC, PN_NM_KCAL, KT

M = 332
out = {}
# (i) perfectly uniform helix: every pair costs the same, every opened pair adds the same extension
G0 = np.arange(M + 1) * 1.0
nex = np.arange(M + 1) * 2.0
f, B, x, fb = local_barriers(G0, nex, 0.55, 5, 10)
out["uniform_helix"] = dict(frac_ok=float((B <= CEIL).mean()), B_max=float(B.max()), f_bar=float(fb))
# (ii) block heteropolymer: alternating 5-pair blocks of cost 1.0 and 3.4 kcal/pair (AU-like vs GC-like), same extension per pair
steps = np.tile(np.r_[np.full(5, 1.0), np.full(5, 3.4)], M // 10 + 1)[:M]
G0 = np.r_[0, np.cumsum(steps)]
f, B, x, fb = local_barriers(G0, nex, 0.55, 5, 10)
out["AU_GC_blocks_5pair"] = dict(frac_ok=float((B <= CEIL).mean()), B_median=float(np.median(B)), B_max=float(B.max()), f_bar=float(fb))
# (iii) small noise: +-0.3 kcal per pair random on a uniform helix
rng = np.random.default_rng(1)
G0 = np.r_[0, np.cumsum(2.0 + rng.normal(0, 0.3, M))]
f, B, x, fb = local_barriers(G0, nex, 0.55, 5, 10)
out["uniform_plus_0.3kcal_noise"] = dict(frac_ok=float((B <= CEIL).mean()), B_median=float(np.median(B)), B_max=float(B.max()))
json.dump(out, open(RESXR / "xr2bm_control.json", "w"), indent=1)
print(json.dumps(out, indent=1))
