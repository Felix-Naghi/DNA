"""Checks for A4 (XR9) and A4-1, called from xr_check.main."""
import json, re
from src.xr.xr_common import ROOT, RESXR, OBELISK


def run(chk, H, git, pre):
    p = pre.get("XR9")
    chk("prereg XR9 carries the NEGATIVE/POSITIVE/INCONCLUSIVE rule, r0=5.0 and the OWW-2 NOT ASSESSED statement", p is not None and "NEGATIVE" in p["gate"] and "r0=5.0" in p["gate"] and "NOT ASSESSED" in p["gate"])
    rc = git("log", "--format=%H", "-S", '"id": "XR9"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR9 registration commit contains PLAN + prereg and no A4 code or result", "PLAN_xreader.md" in fin and not any(("a4_" in f) for f in fin), rc[:8])
    ra = git("log", "--format=%H", "-S", "A4-1 (2026-11-28, POST HOC", "--", "PLAN_xreader.md").split()[-1]
    fa = git("show", "--name-only", "--format=", ra).split()
    chk("A4-1 amendment commit precedes the amended result (it contains no a4_oblin.json change)", "results/xr/a4_oblin.json" not in fa, ra[:8])
    o = json.load(open(RESXR / "a4_oblin.json"))
    # independent re-scan of the two OWW sequences (own regex, own relaxed rule)
    fa_ = {}; nm = None
    for l in open(OBELISK / "OWW_oblin1.faa"):
        l = l.strip()
        if l.startswith(">"):
            nm = l[1:].split()[0]; fa_[nm] = ""
        else:
            fa_[nm] += l
    ok = True
    for k, s in fa_.items():
        n = len(s)
        a = next(i for i in range(1, n + 1) if 0.3 <= (i - 0.5) / n <= 0.6)
        b = max(i for i in range(1, n + 1) if 0.3 <= (i - 0.5) / n <= 0.6)
        win = s[a - 1:b]
        sa = [m.start() for m in re.finditer(r"(?=G.{4}GK[ST])", win)]
        sb = [m.start() for m in re.finditer(r"(?=[ILVMFAC]{4}D[DE])", win)]
        ok &= (not sa and not sb) and [a, b] == o["sequence"][k]["central_range"] and not o["sequence"][k]["central"]["WA_strict"] and not o["sequence"][k]["central"]["WB_strict"]
    chk("A4 central thirds (OWW-1 63-125, OWW-2 78-155) recomputed from the FASTA; no strict Walker A or B (independent regex)", ok)
    chk("A4 sequence controls found strict Walker A in 5P21 and 2REB", o["sequence_controls_pass"] and o["sequence"]["control_5P21"]["whole"]["WA_strict"] and o["sequence"]["control_2REB"]["whole"]["WA_strict"])
    sm = o["step1_models"]
    chk("A4 step 1: oblin1_af.pdb contains neither OWW Oblin-1 (<35% identical columns); OWW1_oblin_rank_001.pdb contains OWW-1 exactly; no OWW-2 model", (not sm["oblin1_af.pdb"]["contains_OWW-1_exactly"]) and (not sm["oblin1_af.pdb"]["contains_OWW-2_exactly"]) and sm["oblin1_af.pdb"]["identical_to_OWW-1"] / 208 < 0.35 and sm["OWW1_oblin_rank_001.pdb"]["contains_OWW-1_exactly"])
    cv = o["control_verdicts"]
    reg = "INCONCLUSIVE" if not (cv["channel_positive_7AHL"] and cv["channel_positive_1PLQ"] and cv["channel_negative_5P21"]) else None
    chk("A4 registered verdict INCONCLUSIVE follows from the failed r0=5.0 positive controls and is not edited", reg == "INCONCLUSIVE" == o["verdict"])
    A = o["amendment_A4_1"]; ca = A["control_verdicts_r4"]
    st = o["structures"]
    none_found = all(not m[f"channel_r{r}"]["found"] for m in (st["OWW-1_model"], st["OWW-1_model_plddt50"]) for r in ("4.0", "5.0", "6.0"))
    amended = "NEGATIVE" if (all(ca.values()) and none_found and not any(o["verdict_inputs"]["strict_motif_in_central_third"].values()) and not any(m["groove"]["any_groove_central"] for m in (st["OWW-1_model"], st["OWW-1_model_plddt50"]))) else "NOT NEGATIVE"
    chk("A4-1 amended verdict recomputed from the stored controls and structure results", amended == A["amended_verdict"], amended)
    chk("A4-1 the registered verdict is carried unchanged beside the amended one", A["registered_verdict_unchanged"] == o["verdict"])
    H["A4_registered_verdict"] = o["verdict"]; H["A4_amended_verdict"] = A["amended_verdict"]
    H["A4_comparators_groove_central"] = [k for k, v in A["comparators"].items() if v["groove_with_central_lining"]]
    H["A4_comparators_channel_r4"] = [k for k, v in A["comparators"].items() if v["channel_r4"]]
    from src.xr import a4_report
    chk("OBLIN_CHANNEL_CLOSURE.md equals its regeneration from a4_oblin.json (run a4_report if this fails)", (ROOT / "OBLIN_CHANNEL_CLOSURE.md").read_text(encoding="utf-8") == a4_report.block())
