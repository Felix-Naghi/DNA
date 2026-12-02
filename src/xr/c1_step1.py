"""C1 Step 1 (XR13): is the A8 separation at |d| >= 120 a property of the signal or of A8's N1 construction?
Reads only existing files (results/xr/a8_n1.json, a1/vf_*_c20.json, a67_summary.json). Rule registered in PLAN_xreader.md C1 before this ran."""
import json
import numpy as np
from src.xr.xr_common import RESXR

TGT = (140, 260)          # part_q34.TARGET = slice(140, 260)
SPAN = (60, 140)          # SPAN_LO, SPAN_HI (fragment start offsets), FRAG_LEN 200
FRAG = 200


def overlap_frac(d):
    offs = np.arange(SPAN[0], SPAN[1] + 1)
    lo = np.maximum(offs + d, TGT[0]); hi = np.minimum(offs + d + FRAG, TGT[1])
    return float(np.clip(hi - lo, 0, None).mean() / (TGT[1] - TGT[0]))


def main():
    a8 = json.load(open(RESXR / "a8_n1.json"))
    n2 = {
        "protein_amp0.0023_sb0.15_live_c20": json.load(open(RESXR / "a1" / "vf_a0.0023_sb0.1500_motor_live_spec_c20.json"))["N2"]["a_neg"],
        "SiN_HIGH_sb0.0266_c20": json.load(open(RESXR / "a67_summary.json"))["sin"]["0.0266|20"]["N2"]["a_neg"],
    }
    out = dict(rule="PROPERTY OF THE SIGNAL iff (i) both far bins' a_neg within 0.10 of N2 a_neg in both configs and (ii) EER(|d|>=120) <= 0.05 in both", configs={})
    ok_all = True
    for r in a8["results"]:
        name = r["name"]
        d = np.array(r["raw"]["d"]); neg = np.array(r["raw"]["N1"]); pos = np.array(r["raw"]["pos"])
        far = [b for b in r["bins"] if b["lo"] >= 120]
        dev = [abs(b["a_neg"] - n2[name]) for b in far]
        ok_i = all(x <= 0.10 for x in dev)
        ok_ii = r["eer_ge120"] <= 0.05
        # fine profile
        edges = list(range(10, 260, 10)) + [507]
        prof = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (d >= lo) & (d < hi)
            if m.sum():
                prof.append(dict(lo=lo, hi=hi, n=int(m.sum()), a_neg=float(neg[m].mean()), geom_overlap=overlap_frac((lo + hi) / 2.0)))
        # first |d| at which a_neg (10-base bins, n>=3) is within 0.10 of the N2 floor
        trans = next((p["lo"] for p in prof if p["n"] >= 3 and abs(p["a_neg"] - n2[name]) <= 0.10), None)
        geom_zero = next((p["lo"] for p in prof if p["geom_overlap"] <= 0.0), None)
        out["configs"][name] = dict(n2_a_neg=n2[name], far_bins=[dict(lo=b["lo"], hi=b["hi"], n=b["n"], a_neg=b["a_neg"], eer=b["eer"]) for b in far],
                                    dev_from_N2=dev, eer_ge120=r["eer_ge120"], pos_mean=r["pos_mean"], pos_min=r["pos_min"],
                                    ok_i=bool(ok_i), ok_ii=bool(ok_ii), profile=prof, first_bin_within_0p10_of_N2=trans,
                                    first_bin_with_zero_geometric_overlap=geom_zero)
        ok_all &= ok_i and ok_ii
    out["verdict"] = "PROPERTY OF THE SIGNAL" if ok_all else "CONSTRUCTION ARTIFACT (C1 VOID)"
    json.dump(out, open(RESXR / "c1_step1.json", "w"), indent=1)
    for k, v in out["configs"].items():
        print(k, "N2", round(v["n2_a_neg"], 3), "dev", [round(x, 3) for x in v["dev_from_N2"]], "EER>=120", v["eer_ge120"], "ok", v["ok_i"], v["ok_ii"],
              "transition", v["first_bin_within_0p10_of_N2"], "geom-zero", v["first_bin_with_zero_geometric_overlap"])
        print("   profile", [(p["lo"], round(p["a_neg"], 2), round(p["geom_overlap"], 2)) for p in v["profile"]])
    print("VERDICT", out["verdict"])


if __name__ == "__main__":
    main()
