"""Report sections for session 13's FIFTH brief.

  20  s_b DERIVED from published homopolymer levels, with its interval
  21  the noise re-anchoring, and its leakage audit
  22  harder validation targets, and the parameter ranges they constrain
  23  the device spec in sample-and-time terms
  24  the Q30 redundancy verdict
  25  the close-out ledger
  26  THE ONE-PAGE HANDOFF (updated)

Own module, same reason as the second, third and fourth briefs': a failure to
render one brief's sections must not cost the others, and `report13.main` wraps
each brief's import in its own try/except.

EVERY SECTION DEGRADES TO "NOT RUN" and names the item id that would fill it.
The helpers are LOCAL COPIES of `report13`'s -- importing `report13` back at
module scope would be a circular import that fails exactly when the report is
being written.
"""
from __future__ import annotations

import json

from src.s13.common13 import FINDINGS, RAW13, read_jsonl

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
    if isinstance(v, bool):
        return "yes" if v else "no"
    try:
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


def missing(ids):
    F = fin()
    return [i for i in ids if i not in F]


def head(n, title, ids):
    miss = missing(ids)
    s = [f"## {n}. {title}", ""]
    if miss:
        s += [f"_{', '.join(miss)} {'has' if len(miss) == 1 else 'have'} "
              f"NOT RUN. What follows is whatever is on disk._", ""]
    return s


# ---------------------------------------------------------------------------
def s20_sb():
    out = head(20, "s_b, derived from published homopolymer levels",
               ["Q38A", "Q38B", "Q38C", "Q38D", "Q38E"])
    a, b, c = raw("Q38A"), raw("Q38B"), raw("Q38C")
    d, e = raw("Q38D"), raw("Q38E")
    out += [
        "**The problem.** `s_b` -- the k-mer level spread, carried as a "
        "x1.0-4.0 boost on a 0.033 base -- had 68 code sites and zero "
        "derivations, and Q19/B3 proved the existing external validation "
        "cannot speak to it (it survives boost /300). It was the project's "
        "largest CHOSEN parameter.", "",
        "**The route.** A homopolymer presents the same k-mer at every "
        "position, so its blocked current IS that k-mer's level-table entry. "
        "Any paper that discriminates homopolymers has already measured what "
        "this project only ever chose.", "",
    ]
    if a:
        nc = a.get("numeric_check", {})
        out += ["### The mapping (Q38A)", "",
                "```", "s_b = |b_x - b_y| / ((1 - bbar) * |z_xy|)",
                "z_xy = sqrt(1-rho^2) (c_x - c_y) / (sd_c sqrt(sum_j g_j^2))"
                "   +/- rho sqrt(2) per level-map draw",
                "k_hp = sqrt((1-rho^2) var(c_subset)/(sd_c^2 sum g^2) + rho^2)",
                "```", "",
                f"The effective sensing length enters through **one** scalar, "
                f"`sum_j g_j^2`. Closed form k_hp = **{f4(nc.get('k_hp_analytic'))}** "
                f"against an empirical "
                f"{f4(nc.get('k_hp_empirical_mean'))} +- "
                f"{f4(nc.get('k_hp_empirical_sd'))} over "
                f"{nc.get('n_map_draws')} level-map draws "
                f"(relative error {f4(nc.get('rel_error'), 4)}). Homopolymers "
                f"are the table's EXTREMES, so reading s_b straight off a "
                f"homopolymer pair inflates it by that factor.", ""]
    else:
        out += ["### The mapping (Q38A)", "", NR, ""]
    if b:
        rows = []
        for k, v in (b.get("upper_bounds") or {}).items():
            rows.append({"bound": f"UPPER, {k}", "s_b": f4(v.get("s_b")),
                         "boost": f4(v.get("boost_equiv"), 2)})
        for k, v in (b.get("lower_bounds") or {}).items():
            rows.append({"bound": f"LOWER, {k}", "s_b": f4(v.get("s_b")),
                         "boost": f4(v.get("boost_equiv"), 2)})
        out += ["### What the anchor paper alone can say (Q38B)", "",
                table(rows, [("bound", "bound"), ("s_b", "s_b"),
                             ("boost", "boost-equivalent")]), "",
                f"**Missing:** {b.get('single_most_valuable_missing_number')}",
                "",
                f"Run the other way, the historic x3 implies an A-vs-T "
                f"blockade difference of "
                f"**{f4(b.get('implied_delta_b_at_historic_x3'), 3)}** of the "
                f"open-pore current -- against a total measured blockade of "
                f"0.253 +- 0.033. A level split larger than the whole blockade "
                f"is not something a paper quoting one mean +- sd could have "
                f"failed to notice.", ""]
    else:
        out += ["### What the anchor paper alone can say (Q38B)", "", NR, ""]
    if c:
        cen = c.get("central_order_free") or {}
        fal = c.get("falsification") or {}
        iv = c.get("interval_boost_equiv_reported") or [None, None]
        out += ["### The pin, from three published levels (Q38C)", "",
                "Venta et al., ACS Nano 7(5):4629-4636 (2013) report "
                "poly(dA) 5.1 +- 0.4 nA, poly(dC) 4.2 +- 0.1 nA, poly(dT) "
                "4.8 +- 0.2 nA. Three levels is one more than the mapping "
                "needs, so the third is spent falsifying the model rather than "
                "fitting it.", "",
                f"- **order-free spread route: s_b = {f4(cen.get('s_b'))} of "
                f"the blocked current, boost-equivalent "
                f"**{f4(cen.get('boost_equiv'), 2)}**",
                f"- **reported interval (w in 3-6, rho in 0.30-0.80, three "
                f"profiles, surviving pairwise routes): boost "
                f"[{f4(iv[0], 2)}, {f4(iv[1], 2)}]**",
                f"- the historic x3 is "
                f"{'INSIDE' if c.get('historic_inside_reported_interval') else '**ABOVE**'} "
                f"that interval", "",
                "**Falsification.** Measured blockade order "
                f"`{fal.get('measured_order_by_blockade')}` against model order "
                f"`{fal.get('model_order_by_c_vector')}`; the (A-C)/(A-T) "
                f"separation ratio is "
                f"{f4(fal.get('ratio_(A-C)/(A-T)_measured'), 2)} measured "
                f"against {f4(fal.get('ratio_(A-C)/(A-T)_model_deterministic'), 2)} "
                f"in the model (p = "
                f"{f4(fal.get('p_ratio_this_extreme_on_level_map_draws'), 3)} "
                f"on level-map draws). Verdict: {fal.get('verdict')}.", ""]
    else:
        out += ["### The pin, from three published levels (Q38C)", "", NR, ""]
    if d:
        rows = [{"boost": f"{r['boost']:g}", "s_b": f4(r.get("s_b")),
                 "acc": f4(r.get("acc")),
                 "sem": f4(r.get("sem_over_draws")),
                 "sd_pool": f4(r.get("sd_over_pools")),
                 "draws>=0.90": f"{r.get('n_draws_clearing_090')}/"
                                f"{r.get('n_draws')}",
                 "vs 0.90": r.get("verdict_vs_090"),
                 "paired vs x3": sgn(r.get("paired_vs_x3"))}
                for r in (d.get("rows") or [])]
        out += ["### The live spec across the derived interval (Q38D)", "",
                table(rows, [("boost", "boost"), ("s_b", "s_b"),
                             ("acc", "accuracy"), ("sem", "sem/draws"),
                             ("sd_pool", "sd/pools"),
                             ("draws>=0.90", "draws >= 0.90"),
                             ("vs 0.90", "verdict"),
                             ("paired vs x3", "paired vs x3")]), ""]
    else:
        out += ["### The live spec across the derived interval (Q38D)", "",
                NR, ""]
    if e:
        out += ["### The replacement (Q38E)", "",
                f"**{e.get('reading')}**", "",
                "Still chosen INSIDE the derivation:", ""]
        out += [f"- {x}" for x in (e.get("still_chosen_inside_the_derivation")
                                   or [])]
        out += ["", f"_{e.get('what_this_does_not_do')}_", ""]
    else:
        out += ["### The replacement (Q38E)", "", NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s21_noise():
    out = head(21, "The noise re-anchoring, and its leakage audit",
               ["Q39A", "Q39B", "Q39C", "Q39D", "Q39E"])
    a, b, c, d, e = (raw("Q39A"), raw("Q39B"), raw("Q39C"), raw("Q39D"),
                     raw("Q39E"))
    out += ["The model's 12.1 pA in-band RMS against a published sub-10 pA was "
            "the first correction in thirteen sessions running in the "
            "favourable direction. It is treated with more suspicion than an "
            "unfavourable one, not less.", ""]
    if a:
        r4, l4 = a.get("rig_at_4M") or {}, a.get("live_at_4M") or {}
        rows = [{"config": "published rig config, 4.0 M",
                 "thermal": f4(r4.get("thermal_pA"), 2),
                 "amp": f4(r4.get("amplifier_pA"), 2),
                 "pink": f4(r4.get("pink_pA"), 2),
                 "total": f4(r4.get("total_pA"), 2),
                 "pink frac": f4(r4.get("pink_frac_of_variance"), 3)},
                {"config": "LIVE spec, 4.0 M",
                 "thermal": f4(l4.get("thermal_pA"), 2),
                 "amp": f4(l4.get("amplifier_pA"), 2),
                 "pink": f4(l4.get("pink_pA"), 2),
                 "total": f4(l4.get("total_pA"), 2),
                 "pink frac": f4(l4.get("pink_frac_of_variance"), 3)}]
        out += ["### Decomposition (Q39A)", "",
                table(rows, [("config", "configuration"),
                             ("thermal", "thermal pA"), ("amp", "amp pA"),
                             ("pink", "pink pA"), ("total", "total pA"),
                             ("pink frac", "pink frac of var")]), "",
                f"The term that exceeds the published budget: "
                f"**{', '.join(a.get('term_that_exceeds') or ['none'])}**. "
                f"Terms the model does NOT contain:", ""]
        out += [f"- {t}" for t in
                (a.get("terms_the_model_does_not_contain") or [])]
        out += ["", f"_{a.get('why_that_matters')}_", ""]
    else:
        out += ["### Decomposition (Q39A)", "", NR, ""]
    if b:
        rows = [{"term": t.get("term"), "mark": t.get("mark"),
                 "moved": "yes" if t.get("changed") else "no"}
                for t in (b.get("terms") or [])]
        out += ["### Re-anchoring (Q39B)", "",
                table(rows, [("term", "term"), ("mark", "mark"),
                             ("moved", "moved?")]), "",
                f"**{b.get('reading')}**", "",
                f"_{b.get('re_anchored_total_note')}_", ""]
    else:
        out += ["### Re-anchoring (Q39B)", "", NR, ""]
    if c:
        rows = [{"corner": r.get("corner"), "cov": r.get("coverage"),
                 "acc": f4(r.get("acc")), "sem": f4(r.get("sem_over_draws")),
                 "gain": sgn(r.get("paired_gain_vs_model")),
                 "verdict": r.get("verdict_vs_090")}
                for r in (c.get("rows") or [])]
        out += ["### The live spec at the re-anchored corner (Q39C)", "",
                table(rows, [("corner", "corner"), ("cov", "coverage"),
                             ("acc", "accuracy"), ("sem", "sem/draws"),
                             ("gain", "paired gain"),
                             ("verdict", "vs 0.90")]), "",
                f"Smallest coverage clearing 0.90: "
                f"**{c.get('smallest_coverage_clearing_090_re_anchored')}** "
                f"re-anchored vs {c.get('smallest_coverage_clearing_090_model')} "
                f"at the model's own corner.", "",
                f"> {c.get('conditional_warning')}", ""]
    else:
        out += ["### The live spec at the re-anchored corner (Q39C)", "",
                NR, ""]
    if d:
        rows = [{"arm": r.get("arm"), "acc": f4(r.get("acc")),
                 "gain": sgn(r.get("paired_gain_vs_matched_model")),
                 "sem": f4(r.get("paired_sem")),
                 "ctrl": f4(r.get("ctrl")),
                 "chan f_c": f4(r.get("channel_f_c_Hz"), 0),
                 "dec f_c": f4(r.get("decoder_f_c_Hz"), 0)}
                for r in (d.get("rows") or [])]
        out += ["### THE FAVOURABLE-DIRECTION AUDIT (Q39D)", "",
                table(rows, [("arm", "arm"), ("acc", "accuracy"),
                             ("gain", "paired gain"), ("sem", "sem"),
                             ("ctrl", "shuffled ctrl"),
                             ("chan f_c", "channel f_c"),
                             ("dec f_c", "decoder f_c")]), "",
                f"**{d.get('verdict')}** -- {d.get('reading')}", "",
                f"_{d.get('what_this_rules_out')}_", ""]
    else:
        out += ["### THE FAVOURABLE-DIRECTION AUDIT (Q39D)", "", NR, ""]
    if e:
        rows = [{"item": r.get("item"),
                 "usd": f"{r['cost_usd'][0]}-{r['cost_usd'][1]}",
                 "attacks": r.get("attacks"),
                 "binding": ("yes" if r.get("binding_at_operating_point")
                             else ("OPEN" if r.get("binding_at_operating_point")
                                   is None else "no")),
                 "garage": "yes" if r.get("garage_feasible") else "no"}
                for r in (e.get("rows") or [])]
        out += ["### What the insulating-substrate route costs (Q39E)", "",
                table(rows, [("item", "candidate"), ("usd", "$"),
                             ("attacks", "term it attacks"),
                             ("binding", "binding at the operating point?"),
                             ("garage", "garage?")]), "",
                f"**{e.get('the_headline')}**", ""]
    else:
        out += ["### What the insulating-substrate route costs (Q39E)", "",
                NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s22_validation():
    out = head(22, "Harder validation targets, and the ranges they constrain",
               ["Q40A", "Q40B", "Q40C", "Q40D"])
    a, b, c, d = raw("Q40A"), raw("Q40B"), raw("Q40C"), raw("Q40D")
    out += ["B3 is why this section exists: Q19/B2 PASSED at 1.0000 against a "
            "0.75 gate, and the same validation survives f_c x1e5 AND boost "
            "/300. A test that passes under any parameter value is not a "
            "test.", ""]
    if a:
        rows = [{"id": t.get("id"), "states": t.get("n_states"),
                 "task": t.get("task"),
                 "verified": "yes" if t.get("values_verified") else "**no**",
                 "runnable": "yes" if t.get("runnable_in_this_model") else "no"}
                for t in (a.get("catalogue") or [])]
        out += ["### The catalogue (Q40A)", "",
                table(rows, [("id", "target"), ("states", "# states"),
                             ("task", "task"),
                             ("verified", "numbers verified?"),
                             ("runnable", "runnable here?")]), "",
                f"_{a.get('no_network_note')}_", "",
                f"**Highest-value unread target:** "
                f"{(a.get('highest_value_unread') or {}).get('id')} -- "
                f"{(a.get('highest_value_unread') or {}).get('why')}", ""]
    else:
        out += ["### The catalogue (Q40A)", "", NR, ""]
    if b:
        rows = [{"target": t, "move": f4(m, 3)}
                for t, m in (b.get("ranking") or [])]
        out += ["### Ranking by 2x sensitivity (Q40B)", "",
                table(rows, [("target", "target"),
                             ("move", "largest fractional movement of the "
                                      "observable under a 2x change")]), ""]
    else:
        out += ["### Ranking by 2x sensitivity (Q40B)", "", NR, ""]
    if c:
        rows = [{"target": r.get("target"), "salt": f4(r.get("salt_M"), 1),
                 "min d'": f4(r.get("min_d_prime"), 2),
                 "sem": f4(r.get("min_d_prime_sem_over_draws"), 2),
                 "reported d'": f4(r.get("reported_min_d_prime"), 2),
                 "fold": f4(r.get("max_d_prime_fold_error"), 2),
                 "ratio model": f4(r.get("ratio_model"), 2),
                 "ratio reported": f4(r.get("ratio_reported"), 2)}
                for r in (c.get("rows") or [])]
        out += ["### The model against the top two (Q40C)", "",
                table(rows, [("target", "target"), ("salt", "salt M"),
                             ("min d'", "model min d'"), ("sem", "sem/draws"),
                             ("reported d'", "reported min d'"),
                             ("fold", "d' fold error"),
                             ("ratio model", "model ratio"),
                             ("ratio reported", "reported ratio")]), "",
                f"**{c.get('reading')}**", "",
                f"_{c.get('why_the_ratio_matters_more')}_", ""]
    else:
        out += ["### The model against the top two (Q40C)", "", NR, ""]
    if d:
        rows = [{"target": x.get("target"), "obs": x.get("observable"),
                 "interval": x.get("interval")}
                for x in (d.get("cells") or [])]
        out += ["### The ranges the targets actually constrain (Q40D)", "",
                table(rows, [("target", "target"), ("obs", "observable"),
                             ("interval", "s_b interval over which it still "
                                          "reproduces")]), "",
                f"_{d.get('b3_restated')}_", "",
                f"**{d.get('the_real_constraint')}**", ""]
    else:
        out += ["### The ranges the targets actually constrain (Q40D)", "",
                NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s23_device():
    out = head(23, "The device spec in sample-and-time terms",
               ["Q41A", "Q41B", "Q41C", "Q41D", "Q41E"])
    a, b, c, d, e = (raw("Q41A"), raw("Q41B"), raw("Q41C"), raw("Q41D"),
                     raw("Q41E"))
    if a:
        need_d = a.get("coverage_needed_denovo") or {}
        need_r = a.get("coverage_needed_refguided") or {}
        rows = [{"arm": "de novo (the live spec)",
                 "0.90": need_d.get("0.90"), "0.95": need_d.get("0.95"),
                 "0.99": need_d.get("0.99") or "**never**",
                 "asymptote": f4(a.get("asymptote_denovo"))},
                {"arm": "reference-guided (resequencing)",
                 "0.90": need_r.get("0.90"), "0.95": need_r.get("0.95"),
                 "0.99": need_r.get("0.99"),
                 "asymptote": f4(a.get("asymptote_refguided"))}]
        out += ["### The coverage curve (Q41A)", "",
                table(rows, [("arm", "arm"), ("0.90", "coverage for 0.90"),
                             ("0.95", "for 0.95"), ("0.99", "for 0.99"),
                             ("asymptote", "asymptote")]), "",
                f"_{a.get('saturation_reading')}_", "",
                f"_{a.get('non_monotonicity_note')}_", ""]
    else:
        out += ["### The coverage curve (Q41A)", "", NR, ""]
    if b:
        rows = []
        for g in sorted({r["genome"] for r in (b.get("rows") or [])}):
            rs = [r for r in b["rows"] if r["genome"] == g]
            rows.append({"genome": g, "reads": rs[0]["reads_needed"],
                         "hours": f"{min(r['hours_to_coverage'] for r in rs):.2f}"
                                  f"-{max(r['hours_to_coverage'] for r in rs):.2f}",
                         "binding": rs[0]["binding"]})
        out += ["### One cheap pore (Q41B)", "",
                table(rows, [("genome", "target"), ("reads", "reads needed"),
                             ("hours", "hours to coverage (capture band)"),
                             ("binding", "binding term")]), "",
                f"**{b.get('reading')}**", ""]
    else:
        out += ["### One cheap pore (Q41B)", "", NR, ""]
    if c:
        out += ["### Does an array break the garage constraint? (Q41C)", "",
                f"**{c.get('decision')}** -- {c.get('garage_constraint')}", ""]
    else:
        out += ["### Does an array break the garage constraint? (Q41C)", "",
                NR, ""]
    if d:
        ch = d.get("cheapest_row") or {}
        out += ["### The sample requirement (Q41D)", "",
                f"Lightest row: **{f4(ch.get('mass_ng'), 1)} ng** "
                f"({ch.get('genome')} at {ch.get('conc_nM')} nM in "
                f"{ch.get('chamber_uL')} uL). Utilisation "
                f"**{d.get('median_utilisation_fraction'):.2e}** -- about one "
                f"molecule in a billion.", "",
                f"_{d.get('the_real_cost')}_", "",
                f"**What this kills:** {d.get('what_this_kills')}", ""]
    else:
        out += ["### The sample requirement (Q41D)", "", NR, ""]
    if e:
        out += ["### THE SPEC (Q41E)", ""]
        for line in (e.get("honest_statement") or []):
            out += [f"- {line}"]
        out += [""]
        sp = e.get("spec") or {}
        out += [table([{"field": k, "value": str(v)} for k, v in sp.items()],
                      [("field", "field"), ("value", "value")]), ""]
    else:
        out += ["### THE SPEC (Q41E)", "", NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s24_q30():
    out = head(24, "The Q30 redundancy verdict", ["Q42A", "Q42B", "Q42C"])
    a, b, c = raw("Q42A"), raw("Q42B"), raw("Q42C")
    if a:
        out += [f"**{a.get('decision')}** -- retention "
                f"{f4(a.get('retention_ratio'))} +- {f4(a.get('sem'))} against "
                f"a pre-registered {a.get('gate')}.", "",
                f"Oracle gain falls from {f4(a.get('oracle_gain_N1'))} at N=1 "
                f"to {f4(a.get('oracle_gain_N5'))} at N=5, against a re-read "
                f"gain of {f4(a.get('reread_gain_N1_to_N5_iid'))} over the "
                f"same interval.", "",
                f"_{a.get('deprioritisation')}_", ""]
        op = a.get("OPEN_PROBLEM") or {}
        out += [f"> **OPEN PROBLEM -- {op.get('title')}** (size "
                f"{f4(op.get('size'))}). {op.get('why_it_stays_open')}", "",
                f"> {op.get('distinction')}", ""]
    else:
        out += [NR, ""]
    if b:
        rows = [{"estimator": g.get("estimator"), "depth": g.get("depth"),
                 "acc": f4(g.get("acc")), "sem": f4(g.get("sem")),
                 "oracle": ("**ORACLE**" if g.get("oracle_bound")
                            else ("-" if g.get("oracle_bound") is None
                                  else "no"))}
                for g in (b.get("grid") or [])]
        out += ["### The 2x2 (Q42B)", "",
                table(rows, [("estimator", "estimator"), ("depth", "depth"),
                             ("acc", "accuracy"), ("sem", "sem"),
                             ("oracle", "oracle-bound?")]), "",
                f"**{b.get('plain_statement')}**", ""]
    else:
        out += ["### The 2x2 (Q42B)", "", NR, ""]
    if c:
        out += ["### The stop rule (Q42C)", "",
                f"{c.get('stop_rule')}", "",
                f"**Binds now: {'yes' if c.get('binds_now') else 'no'}.** "
                f"Queue position: {c.get('queue_position')}.", "",
                f"_Reversal:_ {c.get('reversal_condition')}", "",
                f"_Second reversal:_ {c.get('second_reversal_condition')}", ""]
    else:
        out += ["### The stop rule (Q42C)", "", NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s25_closeout():
    out = head(25, "Close-out ledger", ["Q43A", "Q43B", "Q43C", "Q43D"])
    a, b, c, d = raw("Q43A"), raw("Q43B"), raw("Q43C"), raw("Q43D")
    if a:
        out += [table(a.get("rows") or [],
                      [("block", "block"), ("state", "state"),
                       ("done", "done"), ("missing", "missing"),
                       ("verdicts", "verdicts")]), ""]
    else:
        out += [NR, ""]
    if b:
        ps = b.get("p_spec_works") or {}
        rows = [{"setting": k,
                 "P": "-" if v is None else f"{v['point']:.2f}",
                 "interval": "-" if v is None
                 else f"[{v['wilson_lo']:.2f}, {v['wilson_hi']:.2f}]",
                 "draws": "-" if v is None else v["n_draws"]}
                for k, v in ps.items()]
        out += ["### P(spec works), as intervals (Q43B)", "",
                table(rows, [("setting", "parameter setting"),
                             ("P", "P(draw clears 0.90)"),
                             ("interval", "Wilson 95%"),
                             ("draws", "n draws")]), "",
                f"_{b.get('why_no_single_headline')}_", "",
                f"_{b.get('p_spec_definition')}_", ""]
        ch = b.get("cheapest_configuration") or {}
        out += [f"**Cheapest configuration clearing 0.90:** {ch.get('arm')} at "
                f"coverage {ch.get('coverage')}, ${ch.get('hardware_usd')} of "
                f"hardware, {f4(ch.get('sample_ng'), 1)} ng of sample, "
                f"{ch.get('wall_clock_h_5kb')} h for 5 kb.", "",
                f"_{ch.get('caveat')}_", ""]
    else:
        out += ["### P(spec works), as intervals (Q43B)", "", NR, ""]
    if c:
        out += ["### The BOM by EVI (Q43C)", "",
                table([{"action": r.get("action"), "usd": r.get("usd"),
                        "kind": r.get("kind"), "evi": r.get("evi")}
                       for r in (c.get("bom") or [])],
                      [("action", "action"), ("usd", "$"), ("kind", "kind"),
                       ("evi", "why")]), "",
                f"**{c.get('evi_note')}**", "", f"{c.get('s_b_status')}", "",
                "### Remaining CHOSEN parameters, by influence", "",
                table([{"p": r.get("parameter"),
                        "delta": f4(r.get("max_abs_delta_acc")),
                        "sd": f4(r.get("in_combined_sd"), 1),
                        "above": "yes" if r.get("above_noise") else "no",
                        "bench": "yes" if r.get("settleable_on_bench_rig")
                        else "no"}
                       for r in (c.get("external_check_candidates") or [])],
                      [("p", "parameter"), ("delta", "max |d acc|"),
                       ("sd", "in combined sd"),
                       ("above", "above noise?"),
                       ("bench", "settleable on the bench rig?")]), ""]
    else:
        out += ["### The BOM by EVI (Q43C)", "", NR, ""]
    if d:
        out += ["### The kill criterion, restated (Q43D)", "",
                f"**{d.get('restated_criterion')}**", "",
                f"Derived s_b interval {d.get('derived_s_b_interval')} against "
                f"a threshold of {d.get('threshold_s_b')}: "
                f"**{'STRADDLES' if d.get('straddles_kill_threshold') else 'does not straddle'}**"
                + ("" if d.get("fraction_of_interval_below_threshold") is None
                   else f", with "
                        f"{d['fraction_of_interval_below_threshold']:.0%} of "
                        f"the interval below it") + ".", "",
                f"**Second, SCALE-FREE criterion (new, from Q40C):** "
                f"{d.get('second_criterion_added_by_Q40')}", "",
                table([{"step": s.get("step"), "usd": s.get("cost_usd"),
                        "time": s.get("time"), "settles": s.get("settles")}
                       for s in (d.get("cheapest_fastest_route") or [])],
                      [("step", "step"), ("usd", "$"), ("time", "time"),
                       ("settles", "what it settles")]), "",
                f"_{d.get('what_would_NOT_kill_it')}_", ""]
    else:
        out += ["### The kill criterion, restated (Q43D)", "", NR, ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s26_handoff():
    out = head(26, "THE ONE-PAGE HANDOFF (updated)", ["Q43E"])
    # Q43F restates the closing numbers from sources that landed AFTER Q43E
    # ran. When it exists it leads, because Q43E's own numbers were honestly
    # rendered NOT RUN at the time and are stale rather than wrong.
    f = raw("Q43F")
    if f:
        out += ["> **CLOSING NUMBERS (Q43F, superseding the figures Q43E "
                "rendered as NOT RUN).**", ""]
        for line in (f.get("statement") or []):
            out += [f"> - {line}"]
        sup = ", ".join(x["id"] for x in (f.get("supersedes") or []))
        out += ["", f"_Supersedes: {sup or '-'}. "
                    f"{f.get('why_supersession_rather_than_re_scoring')}_", ""]
    e = raw("Q43E")
    if not e:
        out += [NR, "",
                "_Q37E carries the previous version; it is superseded by this "
                "section once Q43E runs._", ""]
        return "\n".join(out)
    p = e.get("page") or {}
    out += [f"**Budget: ${p.get('budget_usd')}.** Prior version: "
            f"{p.get('prior_version')}", "",
            "### Before you spend anything", ""]
    for x in (p.get("BEFORE YOU SPEND ANYTHING") or []):
        out += [f"- {x}"]
    out += ["", f"_{p.get('why_first')}_", "", "### What to buy", ""]
    buys = p.get("what_to_buy")
    if isinstance(buys, list) and buys and isinstance(buys[0], dict):
        out += [table([{"item": r.get("action"), "usd": r.get("usd"),
                        "why": r.get("evi")} for r in buys],
                      [("item", "item"), ("usd", "$"), ("why", "why")]), ""]
    else:
        out += [NR, ""]
    out += [f"**Total: ${p.get('buy_total_usd')}.** "
            f"{p.get('buy_change_from_Q37E')}", "",
            "### What to measure FIRST", "",
            f"{p.get('what_to_measure_first')}", "",
            "### What result means stop", ""]
    for x in (p.get("what_result_means_stop") or []):
        out += [f"- {x}"]
    out += ["", "### The defect to look at first", "",
            f"{p.get('the_defect_to_look_at_first')}", "",
            "### Three numbers not to trust", ""]
    for x in (p.get("three_numbers_not_to_trust") or []):
        out += [f"- {x}"]
    out += ["", "### What it is good for at each accuracy", "",
            f"{p.get('what_it_is_good_for_at_each_accuracy')}", ""]
    if e.get("degraded_fields"):
        out += [f"_Fields still NOT RUN: {', '.join(e['degraded_fields'])}._",
                ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s20_sb, s21_noise, s22_validation, s23_device, s24_q30,
               s25_closeout, s26_handoff):
        try:
            out += [fn(), ""]
        except Exception as ex:                              # noqa: BLE001
            out += [f"_Section `{fn.__name__}` failed to render: "
                    f"{type(ex).__name__}: {ex}. The findings themselves are "
                    f"unaffected and are in results/s13/findings13.jsonl._", ""]
    return out
