"""C2 (XR14) analysis: reads results/xr/a1/dn_*_c2*.json, applies the registered gate, writes results/xr/c2_summary.json and C2_UNRETARDED.md."""
import json, glob, re
from pathlib import Path
import numpy as np
from src.xr.xr_common import RESXR, ROOT

A1DIR = RESXR / "a1"
GATE_V, LOW_SB = 1.0e5, 0.0833


def load():
    rows = []
    for f in glob.glob(str(A1DIR / "dn_*_c2*.json")):
        d = json.load(open(f))
        m = re.search(r"_c2([UMF])_v([0-9.e+]+)(?:_fs([0-9.e+]+))?$", d["key"])
        if not m:
            continue
        kind, v = m.group(1), float(m.group(2))
        fs = float(m.group(3)) if m.group(3) else d["override_extra"].get("f_sample", 16000.0)
        rows.append(dict(kind=kind, v=v, fs=fs, spb=fs / v, sb=d["s_b"], c=d["c"], acc=d["acc"], single=d["single_read_acc"], n_clear=d["n_draws_clearing_090"], row_pass=d["row_pass"], key=d["key"]))
    return rows


def main():
    R = load()
    S = dict(n_rows=len(R))
    gate_rows = [r for r in R if r["kind"] == "U" and r["v"] == GATE_V and abs(r["sb"] - LOW_SB) < 1e-6 and r["c"] <= 50]
    S["gate_rows"] = sorted([(r["c"], round(r["acc"], 4), r["n_clear"], r["row_pass"]) for r in gate_rows])
    S["unbraked_survives_at_1e5"] = bool(any(r["row_pass"] for r in gate_rows))
    S["verdict"] = "A1's UNBRAKED pass SURVIVES at 1e5 b/s" if S["unbraked_survives_at_1e5"] else "A1's UNBRAKED pass does NOT survive at 1e5 b/s"
    tab = {}
    for r in R:
        tab.setdefault((r["kind"], r["v"], r["fs"], r["sb"]), {})[r["c"]] = r
    S["table"] = []
    for (kind, v, fs, sb), cs in sorted(tab.items()):
        best = max(cs.values(), key=lambda r: r["acc"])
        passing = sorted(c for c, r in cs.items() if r["row_pass"])
        S["table"].append(dict(kind=kind, v=v, fs=fs, spb=fs / v, s_b=sb, acc_by_c={c: round(cs[c]["acc"], 4) for c in sorted(cs)}, single_read={c: round(cs[c]["single"], 4) for c in sorted(cs)},
                               best_acc=round(best["acc"], 4), best_c=best["c"], pass_coverages=passing, passes=bool(passing)))
    # motor spec: fastest braked velocity that passes at the low end (at c <= 50) and at all three s_b
    M = [t for t in S["table"] if t["kind"] == "M"]
    by_v = {}
    for t in M:
        by_v.setdefault(t["v"], {})[t["s_b"]] = t
    S["motor_v_pass_low_end"] = sorted(v for v, d in by_v.items() if LOW_SB in d and d[LOW_SB]["passes"])
    S["motor_v_pass_all_sb"] = sorted(v for v, d in by_v.items() if len(d) == 3 and all(x["passes"] for x in d.values()))
    S["v_max_motor_low_end"] = max(S["motor_v_pass_low_end"]) if S["motor_v_pass_low_end"] else None
    S["spb_at_v_max"] = (16000.0 / S["v_max_motor_low_end"]) if S["v_max_motor_low_end"] else None
    U = {}
    for t in S["table"]:
        if t["kind"] == "U" and t["fs"] == 16000.0:
            U.setdefault(t["v"], {})[t["s_b"]] = t
    S["unbraked_pass_by_v"] = {str(v): {str(sb): t["pass_coverages"] for sb, t in d.items()} for v, d in sorted(U.items())}
    S["a1_reproduction_1e4_c20_sb0833"] = next((r["acc"] for r in R if r["kind"] == "U" and r["v"] == 1e4 and r["c"] == 20 and abs(r["sb"] - LOW_SB) < 1e-6 and r["fs"] == 16000.0), None)
    a1 = json.load(open(A1DIR / "dn_a0.0023_sb0.0833_no_motor_1e4_c20.json"))["acc"]
    S["a1_original_1e4_c20_sb0833"] = a1
    json.dump(S, open(RESXR / "c2_summary.json", "w"), indent=1)
    print(S["verdict"])
    for t in S["table"]:
        print(f"{t['kind']} v {t['v']:<8g} fs {t['fs']:<7g} spb {t['spb']:<7.3g} s_b {t['s_b']:.4f} acc {t['acc_by_c']} single {t['single_read'].get(1)} pass_c {t['pass_coverages']}")
    print("motor v passing at low end:", S["motor_v_pass_low_end"], "all s_b:", S["motor_v_pass_all_sb"], "v_max", S["v_max_motor_low_end"])
    print("repro", S["a1_reproduction_1e4_c20_sb0833"], "orig", a1)


if __name__ == "__main__":
    main()
