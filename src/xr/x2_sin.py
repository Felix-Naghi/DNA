"""X2 SiN-BARCODE side: DERIVED verification EER from the Tier 2 endpoints (PLAN_xreader.md X2, row XR4).
Binomial(150, a_pos) vs Binomial(150, a_neg); a_neg is a CHOSEN stress range. Also a_pos* (smallest a_pos giving EER<=0.05)."""
import json
import numpy as np
from scipy.stats import binom
from src.xr.xr_common import *

A_POS = {"LOW (s_b 0.0141, boost 0.2962)": 0.27760416666666665, "HIGH (s_b 0.0266, boost 0.5598)": 0.9882486979166667}
n = WIN


def eer_binom(a_pos, a_neg):
    ks = np.arange(0, n + 2)
    # accept iff agreements >= t
    frr = binom.cdf(ks - 1, n, a_pos)            # P(pos < t)
    far = binom.sf(ks - 1, n, a_neg)             # P(neg >= t)
    i = np.argmin(np.abs(frr - far))
    return float((frr[i] + far[i]) / 2)


def main():
    g = oww(); b = to_bits(g["OWW-2"])
    # chance agreement of a composition-matched random molecule with the reference
    pS = float(b.mean())
    comp = {c: g["OWW-2"].count(c) / len(g["OWW-2"]) for c in "ACGT"}
    chance = float(sum(v * v for v in comp.values()))
    a_negs = {"chance": chance, "0.35": 0.35, "0.50": 0.50}
    R = {"genome_composition": comp, "chance_agreement": chance, "ends": {}, "a_pos_star": {}}
    for lab, ap in A_POS.items():
        R["ends"][lab] = {an: eer_binom(ap, v) for an, v in a_negs.items()}
    grid = np.linspace(0.20, 1.0, 801)
    for an, v in a_negs.items():
        ok = [float(a) for a in grid if eer_binom(float(a), v) <= 0.05]
        R["a_pos_star"][an] = min(ok) if ok else None
    json.dump(R, open(RESXR / "x2_sin_derived.json", "w"), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == "__main__":
    main()
