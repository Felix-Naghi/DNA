"""Dump every stored stage-1 and stage-2 number as compact markdown.

The report is written from THIS output, not from memory, so a number in
report12.md that is not in results/s12/ cannot get there by transcription.

Run:  python -m src.s12.report_numbers > results/s12/numbers_dump.md
"""
from __future__ import annotations

import json

from src.s12.common12 import RES12, read_jsonl

STORE1 = RES12 / "store"
STORE2 = RES12 / "store2"
KEYS1 = ["G0", "G1", "G2", "G3", "G4", "H1", "H2", "H3", "H4", "H5", "H6",
         "N1", "N2", "N3", "N4", "K1", "K2", "K3", "K4", "BT-K3", "S1", "S2",
         "S3", "S4", "X1", "X2", "X3", "X4", "X5", "H3b", "O1", "O2", "O3",
         "P1", "P2", "P3"]
KEYS2 = ["W0", "W1", "W2", "W3", "W4", "Y1", "Y1b", "Y2", "Y3", "Z1", "Z2",
         "Z3", "Z4", "R1", "R2", "R3", "A1", "A2", "A3", "A4", "R4"]
BIG = ("rows", "cells", "per_draw", "per_map", "hits", "code_scan", "ledger",
       "G_grid_nS", "grid", "degeneracy", "per_pool", "points", "predictors",
       "summary", "gains", "sobol", "lhs", "oat", "yield_models",
       "kill_criteria", "stages", "criteria", "arms", "cases", "draw_means",
       "seed_means", "pool_means", "distinct_rankings", "report_lines",
       "code_sites", "tables", "probe_seconds_per_read", "sd_draw_by_w",
       "sd_draw_by_d", "conductivity_S_per_m", "grid_mean",
       "grid_sd_over_draws", "collapse_test", "evi", "algebra", "components",
       "missing_term", "s10_family", "s10_family_X5", "span_family_X5",
       "required_cone_half_angle_deg", "counts_by_class", "ms", "df", "n",
       "marks", "axes", "levels", "q1c_comparison", "h5_prior", "h6_prior",
       "g3_single_map_comparison", "one_map_prior", "s12_prior")


def flat(d, prefix="", out=None, depth=0):
    out = {} if out is None else out
    if depth > 2:
        return out
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            flat(v, key + ".", out, depth + 1)
        elif isinstance(v, (int, float, bool)) or v is None:
            out[key] = v
        elif isinstance(v, str):
            out[key] = v if len(v) < 400 else v[:400] + " ..."
        elif isinstance(v, list) and v and isinstance(v[0], (int, float)):
            out[key] = [round(float(x), 6) for x in v[:16]]
    return out


def dump():
    print("# results/s12 numbers dump\n")
    fin = {}
    for r in read_jsonl(RES12 / "findings12.jsonl"):
        fin[r["id"]] = r
    print("## findings12.jsonl -- one line per scored experiment\n")
    print("| id | block | gate | metric | control | sd_pool | verdict | note |")
    print("|---|---|---|---|---|---|---|---|")
    for k in KEYS1 + KEYS2:
        r = fin.get(k)
        if not r:
            continue
        g = f"{r['gate'][0]} {r['gate'][1]}"
        m = "-" if r["metric"] is None else f"{r['metric']:.4f}"
        c = "-" if r["control"] is None else f"{r['control']:.4f}"
        s = "-" if r.get("sd_pool") is None else f"{r['sd_pool']:.4f}"
        note = (r["note"] or "").replace("|", "/").replace("\n", " ")
        print(f"| {k} | {r['block']} | {g} | {m} | {c} | {s} | "
              f"**{r['verdict']}** | {note} |")
    ids = {r["id"] for r in read_jsonl(RES12 / "findings12.jsonl")}
    extra = sorted(ids - set(KEYS1) - set(KEYS2))
    if extra:
        print(f"\nfindings not in the key list: {extra}\n")

    for store, keys, label in ((STORE1, KEYS1, "stage 1"),
                               (STORE2, KEYS2, "stage 2")):
        print(f"\n## {label} detail (scalars only, depth <= 3)\n")
        for k in keys:
            p = store / f"{k}.json"
            if not p.exists():
                continue
            try:
                d = json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                continue
            sub = {kk: vv for kk, vv in d.items()
                   if kk not in BIG} if isinstance(d, dict) else {}
            f = flat(sub)
            print(f"### {k}\n")
            for kk in sorted(f):
                v = f[kk]
                if isinstance(v, float):
                    v = round(v, 6)
                print(f"- `{kk}` = {v}")
            print()
    # the row tables that matter most, in full
    print("\n## key row tables\n")
    for store, k, cols in (
            (STORE2, "Y1", ("w", "L_eff_nm", "acc_draw_and_pool_averaged",
                            "sd_over_draws", "ctrl", "margin_over_control",
                            "screen", "frac_draws_clearing_090")),
            (STORE2, "Y1b", ("d_nm", "acc_draw_and_pool_averaged",
                             "sd_over_draws", "ctrl", "screen")),
            (STORE2, "Z2", ("boost", "s_b", "acc_draw_and_pool_averaged",
                            "sd_over_draws", "frac_draws_clearing_090")),
            (STORE2, "W3", ("factor", "class", "effect_mean_over_maps",
                            "sd_over_maps", "sem_over_maps", "min", "max")),
            (STORE2, "R1", ("architecture", "N", "n_reads",
                            "acc_draw_and_pool_averaged", "sd_over_draws",
                            "clears_090_at_lower_2sem")),
            (STORE2, "R2", ("arm", "c_molar", "acc_draw_and_pool_averaged",
                            "sd_over_draws", "dwell_cv", "sigma_S_per_m")),
            (STORE2, "A2", ("family", "acc_draw_averaged", "sd_over_draws",
                            "ctrl")),
            (STORE1, "X5", None),
    ):
        p = store / f"{k}.json"
        if not p.exists():
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        rows = d.get("rows") or (d.get("X5a", {}) or {}).get("rows") or []
        if not rows:
            continue
        cols = cols or [c for c in rows[0] if not isinstance(rows[0][c], dict)]
        print(f"### {k}\n")
        print("| " + " | ".join(cols) + " |")
        print("|" + "---|" * len(cols))
        for r in rows:
            vals = []
            for c in cols:
                v = r.get(c)
                vals.append(f"{v:.4f}" if isinstance(v, float) else str(v))
            print("| " + " | ".join(vals) + " |")
        print()


if __name__ == "__main__":
    dump()
