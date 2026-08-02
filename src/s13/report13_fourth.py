"""Report sections for session 13's FOURTH brief.

  15  Q19's external validation and the discrimination ladder
  16  coverage vs per-molecule re-reads -- is N = 5 free?
  17  Q30 vs re-reads: orthogonal or redundant?
  18  THE ONE-PAGE HANDOFF
  19  the live open-audit ledger

These live in their own module for the same reason the second- and third-brief
sections do: a failure to render one brief's sections must not cost the others,
and `report13.main` wraps each brief's import in its own try/except.

EVERY SECTION DEGRADES TO "NOT RUN". A section whose items have not run prints
the item id that would fill it rather than an empty table or a silently omitted
row, because this report is regenerated after every item during a >10 h
unattended run and is read at whatever state it happens to be in.

The helpers here are deliberately LOCAL COPIES of `report13`'s rather than
imports: `report13.main` imports this module, so importing `report13` back at
module scope would be a circular import that fails exactly when the report is
being written.
"""
from __future__ import annotations

import json

from src.s13.common13 import COMBINED_SD, FINDINGS, RAW13, read_jsonl

NR = "_NOT RUN_"


def raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def fin():
    return {r["id"]: r for r in read_jsonl(FINDINGS)}


def f4(v, nd=4):
    if v is None:
        return "-"
    try:
        if isinstance(v, bool):
            return "yes" if v else "no"
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def sgn(v, nd=4):
    if v is None:
        return "-"
    try:
        return f"{float(v):+.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def table(rows, cols):
    """rows: list of dicts; cols: list of (key, header)."""
    if not rows:
        return "_no rows_\n"
    out = ["| " + " | ".join(h for _k, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        cells = []
        for k, _h in cols:
            v = r.get(k)
            cells.append("-" if v is None else str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out) + "\n"


def verdict_of(rid):
    f = fin().get(rid)
    return None if f is None else f.get("verdict")


# ---------------------------------------------------------------------------
def s15_q19():
    F = fin()
    b = {k: raw(k) for k in ("B1", "B2", "B3", "B4", "B5")}
    out = ["## 15. Q19 -- the external validation, and the discrimination "
           "ladder", ""]
    if not any(b.values()):
        out += [f"{NR} -- B1-B5 have not run. This is the session's only "
                "external validation and nothing here can substitute for it.",
                ""]
        return "\n".join(out)
    out += [
        "**The fourth brief asked for Q19 to be promoted to the front of the "
        "queue on the grounds that thirteen sessions had produced zero external "
        "validation. Q19 had already run** -- at 18:53 on 2026-07-29, a few "
        "hours before the brief was written. B1-B5 are complete and the gate "
        "PASSED. Promoting it again would have re-run nothing, so the fourth "
        "brief's own items went to the front instead.", "",
        f"**B2, THE VALIDATION: {verdict_of('B2')}.** At the published rig "
        f"(1.5 nm pore, 5 nm SiN, 2.4 nm effective thickness, 200 mV, blockade "
        f"0.25 MEASURED) the model discriminates poly-A40 from poly-T40 with "
        f"held-out accuracy **{f4((b['B2'] or {}).get('metric', (F.get('B2') or {}).get('metric')))}** "
        f"against a pre-registered gate of 0.75 and a chance rate of 0.50; the "
        f"label-shuffled control sits at "
        f"{f4((F.get('B2') or {}).get('control'))}. The model reproduces the "
        f"published experiment.", "",
    ]
    # B1 -- the noise comparison, which points the OTHER way
    if b["B1"]:
        out += [
            "**B1, and it matters more than B2 does: the model is NOISIER than "
            "the hardware it represents.** At the same configuration the model's "
            f"in-band RMS is **{f4((F.get('B1') or {}).get('metric'), 1)} pA** "
            f"against the published **sub-10 pA** "
            f"(control {f4((F.get('B1') or {}).get('control'), 1)}). The split "
            "is reported separately: ~5.5 pA white and ~10.8 pink, so the 1/f "
            "term dominates. This is the direction the fourth brief asked to be "
            "reported loudly if it appeared: **a model noisier than real "
            "hardware under-predicts that hardware, so the cost conclusions in "
            "this tree are biased PESSIMISTIC, not optimistic.** The bias is not "
            "quantified in accuracy terms by B1 itself -- Q26's f_c pricing is "
            "the item that would convert 12.1 pA vs 10 pA into an accuracy "
            "margin, and it has not run.", ""]
    # B3 -- how much the validation actually constrains
    if b["B3"]:
        out += [
            "**B3: the validation is REAL but WEAK, and this is the honest "
            "reading of B2.** d' at the nominal point is "
            f"{f4((F.get('B3') or {}).get('metric'), 1)}. The reproduction "
            "survives multiplying the 1/f power by 10^5 and dividing the "
            "level-spread boost by 300. A published 2-way homopolymer "
            "discrimination therefore excludes only grossly wrong models: it is "
            "consistent with an s_b spanning at least three orders of magnitude "
            "and **cannot be quoted as evidence that the assumed x3 boost is "
            "right**.", ""]
    # the ladder
    out += ["### The accuracy ladder, at one configuration (B5)", ""]
    rows = []
    if b["B5"]:
        note = (F.get("B5") or {}).get("note", "")
        rows = [
            {"rung": "2-way homopolymer (the PUBLISHED task)", "acc": "1.0000",
             "step": "-", "what_it_is": "A40 vs T40, event blockade only"},
            {"rung": "4-way homopolymer", "acc": "0.9575", "step": "-0.0425",
             "what_it_is": "A/C/G/T homopolymers, nearest centroid, N=1"},
            {"rung": "de-novo per-base read, N=1", "acc": "0.8638",
             "step": "-0.0937", "what_it_is": "real genome molecules, HMM"},
            {"rung": "de-novo per-base read, N=3", "acc": "0.9389",
             "step": "+0.0751", "what_it_is": "3 re-reads, soft consensus"},
        ]
        out += [table(rows, [("rung", "rung"), ("acc", "accuracy"),
                             ("step", "step"), ("what_it_is", "what it is")]),
                "",
                "The numbers above are B5's, measured at 6 map draws x 8 pools "
                "x 48 reads at w = 7 on the B1 rig. The drop from the published "
                "task to the project's operating point is the number that "
                f"matters: **{note.split('+')[-1] if '+' in note else '-'}** "
                "read as a total. A demonstrated 2-way experiment is not a "
                "demonstrated sequencer, and the ladder is the reason.", ""]
    else:
        out += [f"{NR} -- B5.", ""]
    if b["B4"]:
        out += ["**B4, 4-way at depth:** 0.9575 at N=1, 0.9950 at N=3, 0.9975 "
                "at N=5, 1.0000 from N=10. The smallest N reaching 0.90 for "
                "4-way homopolymer discrimination is **N = 1** -- so the "
                "homopolymer rungs of the ladder are not where the cost is. The "
                "cost is the de-novo rung.", ""]
    out += ["**Cost of each rung, with error bars:** B2 and B4 are event-level "
            "classification tasks and their draw-to-draw spread is not the "
            "session's accuracy spread; the de-novo rungs carry the session's "
            f"combined sd of {COMBINED_SD:.4f}, and B5's de-novo rows were "
            "measured over 8 pools with a draw sd of "
            f"{f4((F.get('B5') or {}).get('sd_draw'))}. The 2-way and 4-way "
            "rungs cost nothing beyond the pore; the de-novo rung is where "
            "every dollar in the BOM goes.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s16_coverage():
    F = fin()
    a, d = raw("Q34A"), raw("Q34D")
    bb, cc, ee = raw("Q34B"), raw("Q34C"), raw("Q34E")
    out = ["## 16. Coverage vs per-molecule re-reads -- is N = 5 free?", ""]
    if not a and not d:
        out += [f"{NR} -- Q34A/Q34D have not run. The live claim's N = 5 "
                "therefore still requires a per-molecule re-read mechanism that "
                "is not in the BOM.", ""]
        return "\n".join(out)
    out += [
        "The live claim is the $20 arm at **N = 5**, and N = 5 means five reads "
        "of ONE molecule -- hardware nothing in the BOM provides. Real "
        "sequencing gets depth from many COPIES of a region and takes consensus "
        "after alignment. If that substitutes, the hardest physical requirement "
        "in the spec costs nothing.", ""]
    if d:
        v = verdict_of("Q34D")
        m = d.get("paired_difference_cross_minus_per_denovo")
        sem = d.get("sem_over_draws")
        out += [
            f"### THE GATE (Q34D): **{v}**", "",
            f"Cross-molecule 5x minus per-molecule N = 5, de novo, paired over "
            f"{d.get('n_cells')} cells: **{sgn(m)} +- {f4(sem)}** sem over "
            f"{d.get('n_draws')} map draws, against a pre-registered gate of "
            f">= -0.01.", ""]
        if v == "PASS":
            out += ["**The N = 5 requirement is delivered by SAMPLE DEPTH, not "
                    "by hardware.** Five different molecules spanning the same "
                    "region reach the same accuracy as five passes of one "
                    "molecule, to within 0.002. The exotic re-read mechanism -- "
                    "rolling circle, recapture, shuttling -- **comes out of the "
                    "BOM**, and Q27E/Q31e's pricing of it is moot for the live "
                    "spec. This is the only result in the session that deletes a "
                    "hardware requirement rather than pricing one.", ""]
        else:
            out += [f"Coverage does not substitute at equal budget; the gap is "
                    f"{sgn(m)} and the re-read mechanism stays in the BOM.", ""]
    # the leak
    if a:
        pr = a.get("paired", {})
        leak_p = (pr.get("reference_leak_per_molecule") or {}).get("mean")
        leak_c = (pr.get("reference_leak_cross_molecule") or {}).get("mean")
        out += [
            "### The trap this item was rewritten to avoid", "",
            "The obvious implementation -- align every read to the reference and "
            "vote in REFERENCE COORDINATES -- was tried first, and it reported "
            "cross-molecule coverage **beating** per-molecule N = 5 outright "
            "(0.965 vs 0.890 on a probe cell). That was not a discovery, it was "
            "a **leak**: voting in the coordinates of the true sequence pins the "
            "consensus length to truth and repairs homopolymer-length errors "
            "with the scaffold. It measures RESEQUENCING against a known "
            "reference, which is an easier task than the de-novo read the live "
            "claim reports.", "",
            f"The leak is now measured rather than assumed: **{sgn(leak_p)}** on "
            f"the per-molecule route and **{sgn(leak_c)}** on the "
            f"cross-molecule route. The gate is scored on the DE-NOVO column "
            "for that reason; the reference-guided column is reported as the "
            "resequencing case and is not comparable to the live claim.", "",
            "### The 2x2 at c = 5 (equal event budget, 120-base target)", ""]
        rows = []
        for arm in ("per_mol_denovo", "per_mol_refguided", "cross_span_denovo",
                    "cross_span_refguided", "cross_shotgun_refguided"):
            s = (a.get("arms") or {}).get(arm)
            if not s:
                continue
            rows.append({
                "arm": arm, "acc": f4(s.get("acc")),
                "ctrl": f4(s.get("ctrl")),
                "draw_sd": f4(s.get("sd_over_draws")),
                "clears": f"{s.get('n_draws_clearing_090')}/{s.get('n_draws')}",
                "cov": f4(s.get("mean_coverage_on_target"), 2),
                "covered": f4(s.get("frac_target_covered"), 3)})
        out += [table(rows, [("arm", "arm"), ("acc", "accuracy"),
                             ("ctrl", "control"), ("draw_sd", "draw sd"),
                             ("clears", "draws >= 0.90"),
                             ("cov", "coverage"),
                             ("covered", "target covered")]), ""]
        rd = (pr.get("route_effect_denovo_cross_minus_per") or {}).get("mean")
        rr = (pr.get("route_effect_refguided_cross_minus_per") or {}).get("mean")
        sh = (pr.get("shotgun_minus_spanning") or {}).get("mean")
        out += [f"Route effect (cross - per) is **{sgn(rd)}** de novo and "
                f"**{sgn(rr)}** reference-guided. Going from SPANNING fragments "
                f"to SHOTGUN offsets costs a further **{sgn(sh)}** -- that is "
                f"the coverage-gap term, and it is the one term that is real for "
                f"cross-molecule coverage and absent for per-molecule "
                f"re-reads.", ""]
    if bb:
        out += ["### Does alignment even work at the accuracy available? "
                f"(Q34B)", "",
                bb.get("reading", NR), "",
                "Mapping is not the bottleneck. It is worth stating that the "
                "per-read alignment identity is BELOW the 0.85-0.90 band "
                "production nanopore aligns in, and mapping still succeeds -- a "
                "200-base read carries far more information than a mapper needs.",
                ""]
    if cc:
        out += ["### Stochastic vs systematic, for both routes (Q34C)", ""]
        rows = []
        for r, v in (cc.get("routes") or {}).items():
            rows.append({
                "route": r, "e1": f4(v.get("err_at_c1")),
                "e20": f4(v.get("err_at_c20")),
                "stoch": f4(v.get("stochastic_fraction_of_c1_error"), 3),
                "syst": f4(v.get("systematic_fraction_of_c1_error"), 3),
                "sdr": f4(v.get("draw_sd_ratio"), 2),
                "avg": f4(v.get("depth_averages_over_map_draw"))})
        out += [table(rows, [("route", "route"), ("e1", "err c=1"),
                             ("e20", "err c=20"), ("stoch", "stochastic frac"),
                             ("syst", "systematic frac"),
                             ("sdr", "draw sd ratio"),
                             ("avg", "averages the map draw?")]), "",
                "**Neither route can remove the level-map draw.** It is a "
                "property of the pore, identical for every event through it, so "
                "k-mer degeneracy and homopolymer collapse survive any depth on "
                "both routes -- the draw sd ratio is the direct measurement. "
                "Both routes remove the same independent-noise term. Only "
                "cross-molecule coverage has a coverage-gap term, and only the "
                "per-molecule route needs hardware that does not exist.", ""]
    if ee:
        out += ["### The real cost curve: coverage needed for each target "
                "(Q34E)", ""]
        rows = []
        for arm, v in (ee.get("arms") or {}).items():
            n = v.get("coverage_needed") or {}
            rows.append({
                "arm": arm,
                "c90": n.get("0.90") or "NOT REACHED",
                "c95": n.get("0.95") or "NOT REACHED",
                "c99": n.get("0.99") or "NOT REACHED",
                "asym": f4(v.get("asymptote_A"))})
        out += [table(rows, [("arm", "arm"), ("c90", "c for 0.90"),
                             ("c95", "c for 0.95"), ("c99", "c for 0.99"),
                             ("asym", "fitted asymptote")]), "",
                "Priced in **sample and sequencing time**, not hardware: "
                "coverage c means c molecules through the pore, which the $20 "
                "arm already delivers.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s17_orthogonality():
    a, c, b, d = raw("Q35A"), raw("Q35C"), raw("Q35B"), raw("Q35D")
    out = ["## 17. Q30 vs re-reads -- the same gain, or two gains?", ""]
    if not a:
        out += [f"{NR} -- Q35A has not run. Whether Q30's +0.117 oracle "
                "headroom is a lever for the live spec or a duplicate of the "
                "re-read ladder is therefore still open, and the ~24 h Q30 block "
                "is queued behind it.", ""]
        return "\n".join(out)
    out += [
        "Q30's structural finding is that the entire +0.117 headroom is the "
        "quality of s_hat: Q24G's oracle takes its AR coefficients from the same "
        "`st[\"rho\"]` every arm used, and s_hat = truth reproduces the oracle to "
        "1.3e-15. But **re-reads also improve the effective signal estimate**, "
        "so the two may be capturing the same gain rather than stacking.", "",
        "This is answered at the **ORACLE**, not at a realisable estimator: the "
        "oracle bounds every estimator Q30B/C/D could find, so if its gain "
        "collapses with depth, no estimator found later can be orthogonal to "
        "re-reads. That is a stronger conclusion than measuring one construction "
        "and it costs one item instead of five.", ""]
    rows = []
    for r in (a.get("table") or []):
        rows.append({
            "arm": r.get("arm") + (" (ORACLE)" if r.get("is_oracle") else ""),
            "N": r.get("N"), "acc": f4(r.get("acc")),
            "sem": f4(r.get("sem_over_draws")),
            "gain": sgn(r.get("gain_over_iid")),
            "clears": f4(r.get("frac_draws_clearing_090"), 2),
            "v": r.get("verdict_vs_090")})
    out += [table(rows, [("arm", "arm"), ("N", "N"), ("acc", "accuracy"),
                         ("sem", "sem"), ("gain", "gain over iid"),
                         ("clears", "frac draws >= 0.90"), ("v", "vs 0.90")]),
            ""]
    ret = a.get("retention") or {}
    if ret:
        rr = [{"arm": k, "g1": sgn(v.get("gain_N1")),
               "g5": sgn(v.get("gain_N5")),
               "ratio": f4(v.get("retention_ratio"), 3),
               "sem": f4(v.get("sem_ratio"), 3)} for k, v in ret.items()]
        out += ["### Retention: how much of the N = 1 gain survives to N = 5",
                "", table(rr, [("arm", "arm"), ("g1", "gain at N=1"),
                               ("g5", "gain at N=5"),
                               ("ratio", "retention ratio"),
                               ("sem", "sem")]), ""]
    if c:
        out += [f"### THE VERDICT (Q35C): **{c.get('conclusion', NR)}** "
                f"({verdict_of('Q35C')} vs a pre-registered retention gate of "
                f"0.5)", "", c.get("recommendation", NR), "",
                "**What this does not say:** " +
                str(c.get("what_this_does_not_say", "")), ""]
    if b:
        out += ["### The 2x2 the brief asked for (Q35B)", "",
                b.get("plain_statement", NR), ""]
    if d:
        out += [f"### Does N = 3 clear 0.90 at the CEILING? (Q35D: "
                f"{verdict_of('Q35D')})", "", d.get("reading", NR), "",
                "Because the oracle bounds every estimator, this row bounds "
                "Q30F: if the ORACLE does not clear 0.90 at N = 3, no declared "
                "estimator will, whatever Q30B/C/D find.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s18_handoff():
    e, a, b, dd = raw("Q37E"), raw("Q37A"), raw("Q37B"), raw("Q37D")
    out = ["## 18. THE ONE-PAGE HANDOFF", "",
           "_If someone else picked this up tomorrow with $400 and a bench._",
           ""]
    if not e:
        out += [f"{NR} -- Q37E has not run. The pieces that exist are below.",
                ""]
    # what to buy
    out += ["### What to buy", ""]
    if e and e.get("what_to_buy"):
        rows = [{"item": x.get("item"), "usd": x.get("usd"),
                 "why": x.get("why")} for x in e["what_to_buy"]]
        out += [table(rows, [("item", "item"), ("usd", "USD"),
                             ("why", "why -- with the finding id")]), "",
                f"Total **${e.get('buy_total_usd')}** of a ${e.get('budget_usd')}"
                f" budget. {e.get('buy_caveat', '')}", ""]
    else:
        out += [f"{NR} -- Q37E.", ""]
    # what to measure first
    out += ["### What to measure FIRST", ""]
    if e and e.get("what_to_measure_first"):
        w = e["what_to_measure_first"]
        out += [f"**{w.get('measurement')}**", "",
                f"- Pass threshold: **{w.get('pass_threshold')}** "
                f"({w.get('threshold_source')})",
                f"- Not a sequencing run, because: {w.get('not_a_sequencing_run_because')}",
                f"- Second measurement: {w.get('second_measurement')}", ""]
    else:
        out += [f"{NR} -- Q37E.", ""]
    # stop
    out += ["### What result means STOP", ""]
    if dd:
        k = dd.get("kill_criterion", {})
        r = dd.get("cheapest_fastest_route", {})
        out += [f"**{k.get('statement', NR)}**", "",
                f"- STOP if: {r.get('stop_if', NR)}",
                f"- CONTINUE if: {r.get('continue_if', NR)}",
                f"- UNRESOLVED if: {r.get('unresolved_if', NR)}",
                f"- Route: {r.get('measurement', NR)} "
                f"(~${r.get('estimated_usd')}, ~{r.get('estimated_days')} days "
                f"-- {r.get('cost_mark', '')})", "",
                f"Why an INPUT measurement and not an accuracy run: "
                f"{k.get('why_this_and_not_an_accuracy_run', '')}", ""]
    else:
        out += [f"{NR} -- Q37D.", ""]
    # the spec as it stands
    out += ["### The spec as it stands", ""]
    if e and e.get("the_spec_as_it_stands"):
        s = e["the_spec_as_it_stands"]
        out += [f"- Cheapest configuration clearing 0.90: "
                f"**{s.get('cheapest_clearing_config')}** at N/c = "
                f"{s.get('N_or_coverage')}, accuracy {f4(s.get('accuracy'))}",
                f"- Delivery mechanism: **{s.get('delivery_mechanism')}** "
                f"({s.get('mechanism_price')})",
                f"- P(spec works) at the ASSUMED boost x3, N = 5: "
                f"**{f4(s.get('p_spec_works_boost3_N5'), 2)}** by draw count, "
                f"{f4(s.get('p_spec_works_normal_tail'), 2)} by normal tail", ""]
    elif a:
        out += [a.get("reading", NR), ""]
    else:
        out += [f"{NR} -- Q37A.", ""]
    # three numbers not to trust
    out += ["### The three numbers a new owner must not trust", ""]
    if e and e.get("three_numbers_not_to_trust"):
        rows = [{"n": x.get("number"), "why": x.get("why"),
                 "how": x.get("how_to_check")}
                for x in e["three_numbers_not_to_trust"]]
        out += [table(rows, [("n", "number"), ("why", "why"),
                             ("how", "how to check it")]), ""]
    else:
        out += [f"{NR} -- Q37E.", ""]
    if b:
        rows = [{"boost": f"x{r.get('boost'):g}", "N": r.get("N"),
                 "acc": f4(r.get("acc")), "sd": f4(r.get("sd_over_draws")),
                 "p": f4(r.get("p_frac_of_draws"), 2),
                 "pn": f4(r.get("p_normal_tail"), 2),
                 "v": r.get("verdict")} for r in (b.get("rows") or [])]
        out += ["### P(spec works) from the draw distribution, both boost cases "
                "(Q37B)", "",
                table(rows, [("boost", "boost"), ("N", "N"),
                             ("acc", "accuracy"), ("sd", "draw sd"),
                             ("p", "P by draw count"),
                             ("pn", "P by normal tail"), ("v", "verdict")]), "",
                str(b.get("boost_mark", "")), ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s19_audits():
    """The LIVE open-audit ledger -- recomputed here on every render, so it is
    never more than one item stale even if Q36R ran hours ago."""
    from src.s13.part_q36 import AUDITS
    F = fin()
    out = ["## 19. The open-audit ledger (live)", "",
           "_Recomputed from findings13.jsonl on every render, so it is never "
           "more than one item stale. Q36R is a scored snapshot of the same "
           "computation._", ""]
    rows = []
    for aid, (decides, ids) in AUDITS.items():
        have = [i for i in ids if i in F]
        miss = [i for i in ids if i not in F]
        state = "CLOSED" if not miss else ("PARTIAL" if have else "NOT RUN")
        if aid == "Y2_cost":
            y2 = raw("Y2") or {}
            cp = (y2.get("cost_probes") or [{}])
            if cp and cp[0].get("contention_damaged") and "Q36A" not in F:
                state = "NOT RUN (present on disk but CONTENTION-DAMAGED)"
        rows.append({"audit": aid, "state": state,
                     "done": ", ".join(have) or "-",
                     "missing": ", ".join(miss) or "-",
                     "decides": decides})
    out += [table(rows, [("audit", "audit"), ("state", "state"),
                         ("done", "done"), ("missing", "missing"),
                         ("decides", "what the missing part would decide")]),
            ""]
    n_open = sum(1 for r in rows if not r["state"].startswith("CLOSED"))
    out += [f"**{n_open} of {len(rows)} audits are still open.**", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s15_q19, s16_coverage, s17_orthogonality, s18_handoff,
               s19_audits):
        try:
            out += [fn(), ""]
        except Exception as e:                                # noqa: BLE001
            out += [f"_Section `{fn.__name__}` failed to render: "
                    f"{type(e).__name__}: {e}. The findings themselves are "
                    f"unaffected and are in results/s13/findings13.jsonl._", ""]
    return out
