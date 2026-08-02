"""Q49 -- s_b IS PROBABLY NOT ONE NUMBER.

The seventh brief's blocking item, and it runs first.

Q44D bounded s_b from four independent published endpoints and their
intersection was EMPTY. The standing response to that would be "the sources
disagree, so widen the interval". This item tests the other reading first,
because the disagreement is STRUCTURED and not random:

    Venta 2013     solid-state homopolymer levels      boost [0.30, 1.54]
    Lee 2014       solid-state blockade envelope       boost [0.04, 0.56]
    ONT-class      protein-pore k-mer level tables     boost [1.75, 8.77]
    methylation    5mC vs C discrimination             boost [0.53, 3.16]

Both SOLID-STATE sources sit low and the PROTEIN-PORE source sits high. That is
the known physical fact that protein pores discriminate bases far better than
solid-state pores -- the reason ONT ships MspA and the reason solid-state
sequencing never has. If s_b stratifies by pore class then the empty
intersection is a MODELLING error (a pore-type-dependent property treated as a
universal constant) and not a data conflict, and the live spec -- which is a
solid-state CBD pore -- must be quoted at the SOLID-STATE bracket alone.

  Q49A  the stratification test, and the explicit verdict
  Q49B  the two brackets, with per-endpoint provenance, plus a THIRD in-tree
        opinion used to verify or downgrade the two RANGE-ONLY endpoints
  Q49C  the live spec re-run across the SOLID-STATE bracket ONLY
  Q49D  the PHYSICAL origin of the gap, as competing multipliers on s_b
  Q49E  is there a solid-state route to protein-like s_b, and what does it cost

THE SECOND STANDING CHECK THIS ESTABLISHES (anti-self-deception, fault class 12):
whenever external sources disagree, test whether they STRATIFY by a physical
variable the model treats as constant BEFORE treating the disagreement as
measurement error.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import DNA_NM, boost_of, s_b_of
from src.s13.cell45 import agg45, jobs45, run45
from src.s13.cell50 import MCHANNEL_SB, assert_solid_state_matches_anchor
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
Q49C_COVERAGES = (1, 5, 20)

# Which pore CLASS each Q44D endpoint belongs to, and why. This is the whole
# item, so the assignment is written down before it is used and each one carries
# its own argument.
CLASS_OF = {
    "Venta et al. 2013 -- solid-state homopolymer levels": (
        "solid_state",
        "the source is a SiN solid-state nanopore measurement of homopolymer "
        "blockade amplitudes; the endpoint's own title says so."),
    "Lee et al. 2014 -- solid-state blockade envelope and the fact of the "
    "poly-A40/poly-T40 discrimination": (
        "solid_state",
        "SiN membrane on a quartz substrate, ~2.5 nm pores. The session's own "
        "blockade anchor comes from this paper."),
    "protein-pore k-mer level tables (ONT R9 generation, 6-mer models as "
    "distributed with the basecallers)": (
        "protein",
        "a protein pore with an engineered reading head. The endpoint's own "
        "transfer caveat already says it is expected to be an UPPER anchor "
        "rather than a like-for-like one -- Q44D wrote that down and then "
        "intersected it with the solid-state sources anyway."),
    "methylation (5mC vs C) discrimination in a nanopore": (
        "protein",
        "routine methylation calling is done in PROTEIN pores; no solid-state "
        "pore has demonstrated it. NOT INDEPENDENT of the protein endpoint: it "
        "divides by the SAME 60-120 pA blocked-current range, so the two "
        "protein endpoints share a denominator and their agreement is partly "
        "construction. Stated here rather than discovered later."),
}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _class_of(name: str):
    for k, v in CLASS_OF.items():
        if k[:40] == str(name)[:40]:
            return v
    return ("UNCLASSIFIED", "no pore-class assignment for this endpoint")


def _intersect(intervals):
    """[lo, hi] or None. Intervals are (lo, hi) pairs on the boost axis."""
    iv = [(float(a), float(b)) for a, b in intervals
          if a is not None and b is not None]
    if not iv:
        return None
    lo = max(a for a, _ in iv)
    hi = min(b for _, b in iv)
    return None if lo > hi else [lo, hi]


def _union(intervals):
    iv = [(float(a), float(b)) for a, b in intervals
          if a is not None and b is not None]
    if not iv:
        return None
    return [min(a for a, _ in iv), max(b for _, b in iv)]


def endpoints():
    """Q44D's four endpoints, each tagged with its pore class."""
    d44 = _raw("Q44D") or {}
    out = []
    for e in (d44.get("endpoints") or []):
        cls, why = _class_of(e.get("endpoint", ""))
        out.append({**e, "pore_class": cls, "class_argument": why})
    return out


def per_class_brackets():
    """The within-class intersections, computed here rather than read back.

    Q49B and Q49D both need this and both used to read it out of Q49A's raw
    record. That made two items silently depend on a third having written a
    file, and it degraded to `None` brackets -- printed as a reading full of
    "None" -- rather than to a stated NOT RUN. Computing it in one place from
    Q44D's endpoints removes the dependency: the only thing that can be
    missing now is Q44D itself, which is `done`.
    """
    live = [e for e in endpoints() if e.get("boost_lo") is not None]
    by_class = {}
    for e in live:
        by_class.setdefault(e["pore_class"], []).append(e)
    per = {}
    for cls, es in sorted(by_class.items()):
        ivs = [(e["boost_lo"], e["boost_hi"]) for e in es]
        i = _intersect(ivs)
        per[cls] = {
            "n_endpoints": len(es),
            "endpoints": [e["endpoint"][:60] for e in es],
            "intersection_boost": i,
            "union_boost": _union(ivs),
            "intersection_s_b": None if i is None else [s_b_of(i[0]),
                                                        s_b_of(i[1])],
            "non_empty": i is not None,
        }
    return per, live


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q49A", ("ge", 2.0),
           "s_b IS NOT ONE NUMBER. Q44D's four published endpoints have an "
           "empty intersection, which is normally read as a data conflict. The "
           "alternative reading is that the model treats a PORE-TYPE-DEPENDENT "
           "property as a universal constant: both solid-state sources sit low "
           "and the protein-pore source sits high, which is the known fact "
           "that protein pores discriminate bases far better than solid-state "
           "ones. Partition the endpoints by pore class and test whether the "
           "WITHIN-class intersections are non-empty while the CROSS-class one "
           "is empty.",
           "metric = the number of pore classes whose within-class "
           "intersection is NON-EMPTY (gate: >= 2, i.e. both classes are "
           "internally consistent); control = the number of non-empty "
           "CROSS-class intersections, which is the four-way intersection and "
           "is 0 by Q44D. A PASS means the empty intersection is a MODELLING "
           "error and not a measurement conflict, and the live spec must be "
           "quoted at its own class's bracket. A FAIL means the sources really "
           "do disagree within a class and the parameter is unidentified for a "
           "second reason.",
           {"s_b": "EXTERNAL EVIDENCE from four published endpoints (Q44D)",
            "pore_class_assignment": "MODELLED here -- each assignment carries "
                                     "its own argument and is auditable",
            "protein_endpoints": "RANGE ONLY, NEEDS VERIFICATION (Q44D's own "
                                 "honesty notes, carried through unchanged)"})
    prereg("Q49B", ("none", None),
           "If s_b stratifies, report the SOLID-STATE bracket and the PROTEIN "
           "bracket separately, each with per-endpoint provenance, and verify "
           "or downgrade the two RANGE-ONLY endpoints.",
           "a THIRD opinion is available in-tree and predates this brief by "
           "three sessions: `src/s10/mchannel.py` records "
           "sigma_level/I_blocked ~ 0.10-0.15 for ONT-class protein pores and "
           "~0.03 for solid-state SiN, in exactly the s_b definition, written "
           "for a different purpose. Test it against both brackets. Report "
           "what each bracket becomes WITHOUT the range-only endpoints. No "
           "gate: this is a provenance ledger, and a ledger that passes a gate "
           "is a ledger that was designed to.",
           {"third_opinion": MCHANNEL_SB["mark"],
            "solid_state_endpoints": "EXTERNAL EVIDENCE (Venta 2013, Lee "
                                     "2014), both with named unverified steps",
            "protein_endpoints": "RANGE ONLY, NEEDS VERIFICATION"})
    prereg("Q49C", ("ge", 0.90),
           "THE MOST CONSEQUENTIAL NUMBER IN THE PROJECT. The live spec is a "
           "solid-state CBD pore, so if s_b stratifies it must be quoted at "
           "the SOLID-STATE bracket and nowhere else. Re-run it across that "
           "bracket, end to end.",
           "metric = de-novo consensus accuracy at coverage 20 at the WORST "
           "(lowest) solid-state bracket endpoint, gated at the project's "
           "historic 0.90. Prediction: it FAILS, and lands near 0.59 -- Q44C's "
           "ladder already measured 0.5898 at the Lee-upper boost, which is "
           "the TOP of the solid-state bracket, so the bracket as a whole must "
           "sit at or below that. Reported as an INTERVAL over the bracket, "
           "never as a point, with all four variance components and a control "
           "on every row.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b": "the SOLID-STATE bracket from Q49B -- EXTERNAL EVIDENCE, "
                   "stratified",
            "coverage": "SIMULATED (independent molecules, cross-molecule "
                        "spanning offsets)"})
    prereg("Q49D", ("none", None),
           "WHAT PHYSICALLY MAKES A PROTEIN PORE BETTER. If the gap is "
           "geometric it can in principle be engineered into a solid-state "
           "pore; if it is chemical it cannot. Model each candidate as an "
           "explicit MULTIPLIER on s_b and report which reproduces the "
           "observed class ratio.",
           "four candidates: (i) a shorter effective reading head, i.e. fewer "
           "bases in the constriction, worth 1/sqrt(w_eff) through the "
           "position-weighting sum; (ii) constriction diameter, worth the "
           "model's own area ratio min(1,(2.2/d)^2); (iii) specific chemical "
           "interaction between the base and the pore's residues, which has no "
           "geometric parameterisation at all; (iv) the acquisition band. "
           "Report each multiplier, their product, and the RESIDUAL against "
           "the measured class ratio. A residual well above 1 that only "
           "candidate (iii) can absorb is the finding that decides Q49E.",
           {"class_ratio": "MEASURED from the Q49B brackets",
            "w_eff": "EXTERNAL EVIDENCE (protein reading head ~1-2 nm; the "
                     "live spec's 2.4 nm effective length is Lee 2014's)",
            "area_ratio": "the model's OWN parameterisation "
                          "(coherent.coherent_pore), applied here rather than "
                          "a new one",
            "chemical_specificity": "NOT PARAMETERISED ANYWHERE IN THIS MODEL "
                                    "-- that is the point"})
    prereg("Q49E", ("none", None),
           "Is there a solid-state route to protein-like s_b, and is any of it "
           "garage-feasible?",
           "price smaller diameter, thinner effective length, surface "
           "chemistry and a chemically functionalised constriction against "
           "Q49D's multipliers. Each gets a cost, a garage-feasible flag and "
           "the s_b it would buy. A route that cannot close the residual is "
           "reported as unable to close it however cheap it is.",
           {"costs": "ASSUMED (order-of-magnitude, not quoted)",
            "garage_feasibility": "JUDGED, with the specific blocking step "
                                  "named on every row"})


# ---------------------------------------------------------------------------
def q49a():
    """The stratification test."""
    t0 = time.time()
    per_class, live = per_class_brackets()
    n_non_empty = sum(1 for v in per_class.values() if v["non_empty"])
    cross = _intersect([(e["boost_lo"], e["boost_hi"]) for e in live])
    n_cross = 1 if cross is not None else 0

    # the class ratio, on the geometric mean of each class's intersection
    def gmean(iv):
        return None if iv is None else float(np.sqrt(iv[0] * iv[1]))
    g_ss = gmean(per_class.get("solid_state", {}).get("intersection_boost"))
    g_pr = gmean(per_class.get("protein", {}).get("intersection_boost"))
    ratio = None if not (g_ss and g_pr) else float(g_pr / g_ss)

    # are the two classes actually DISJOINT, or merely non-nested?
    ss_iv = per_class.get("solid_state", {}).get("intersection_boost")
    pr_iv = per_class.get("protein", {}).get("intersection_boost")
    disjoint = (ss_iv is not None and pr_iv is not None
                and (ss_iv[1] < pr_iv[0] or pr_iv[1] < ss_iv[0]))

    verdict = (
        "STRATIFIED -- s_b is PORE-TYPE-DEPENDENT and the empty four-way "
        "intersection is a MODELLING ERROR, not a data conflict"
        if (n_non_empty >= 2 and n_cross == 0 and disjoint) else
        "NOT STRATIFIED on this partition -- the disagreement survives inside "
        "at least one class, so the parameter is unidentified for a second "
        "reason as well")
    detail = {
        "the_partition": {k: {"class": v[0], "argument": v[1]}
                          for k, v in CLASS_OF.items()},
        "endpoints_with_class": [
            {"endpoint": e["endpoint"][:70], "pore_class": e["pore_class"],
             "boost": [e["boost_lo"], e["boost_hi"]],
             "s_b": [s_b_of(e["boost_lo"]), s_b_of(e["boost_hi"])],
             "kind": e.get("kind"), "mark": e.get("mark"),
             "argument": e["class_argument"]} for e in live],
        "per_class": per_class,
        "n_classes_with_non_empty_intersection": n_non_empty,
        "cross_class_intersection": cross,
        "classes_are_disjoint": disjoint,
        "class_ratio_protein_over_solid_state_geometric_mean": ratio,
        "THE_VERDICT": verdict,
        "what_it_means_for_the_live_spec": (
            "the live spec is a solid-state CBD pore. Under this verdict the "
            "PROTEIN endpoints are not evidence about it at all -- they are "
            "evidence about a different device -- and every accuracy number "
            "for the live spec must be quoted at the SOLID-STATE bracket "
            "alone. Q49C does exactly that. It also means Q48B's union-based "
            "interval was too WIDE at the top and its 'endpoints outside the "
            "parameterisation' were protein-class endpoints being asked to "
            "describe a solid-state pore."),
        "what_would_falsify_it": (
            "a solid-state measurement landing inside the protein bracket, or "
            "a protein measurement landing inside the solid-state one. Q49B's "
            "in-tree third opinion is exactly that test and it is run there "
            "rather than here, so this item cannot be accused of having "
            "chosen its own confirmation."),
        "honest_caveat": (
            "the two PROTEIN endpoints share a denominator (the 60-120 pA "
            "blocked-current range), so their mutual consistency is partly "
            "construction rather than independent agreement. The solid-state "
            "pair does NOT share anything: Venta is a homopolymer level "
            "spread and Lee is a blockade envelope plus a discrimination "
            "fact. The solid-state leg of this verdict is therefore the "
            "stronger one -- which is fortunate, because it is the leg the "
            "live spec stands on."),
        "the_standing_check_this_establishes": (
            "FAULT CLASS 12: when external sources disagree, test whether they "
            "STRATIFY by a physical variable the model treats as constant "
            "BEFORE treating the disagreement as measurement error. A "
            "parameter with an empty cross-source intersection is not "
            "identified, and no accuracy computed from it may be quoted as a "
            "headline until it is stratified or bracketed."),
    }
    detail["reading"] = (
        f"{verdict}. Solid-state ({per_class.get('solid_state', {}).get('n_endpoints', 0)} "
        f"endpoints) intersect on boost "
        f"{ss_iv if ss_iv else 'NOTHING'}"
        f"{'' if not ss_iv else f' (s_b [{s_b_of(ss_iv[0]):.4f}, {s_b_of(ss_iv[1]):.4f}])'}; "
        f"protein ({per_class.get('protein', {}).get('n_endpoints', 0)} "
        f"endpoints) intersect on boost {pr_iv if pr_iv else 'NOTHING'}"
        f"{'' if not pr_iv else f' (s_b [{s_b_of(pr_iv[0]):.4f}, {s_b_of(pr_iv[1]):.4f}])'}; "
        f"the cross-class intersection is "
        f"{'EMPTY' if cross is None else str(cross)}. The classes are "
        f"{'DISJOINT' if disjoint else 'NOT disjoint'} and protein sits "
        f"{'-' if ratio is None else f'{ratio:.2f}x'} above solid-state on the "
        f"geometric mean. CONSEQUENCE: the live spec is solid-state, so it "
        f"must be quoted at the solid-state bracket and the protein endpoints "
        f"are evidence about a different device.")
    record("Q49A", "Q49", float(n_non_empty), float(n_cross), detail,
           rows=detail["endpoints_with_class"], note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q49b():
    """The two brackets, their provenance, and the third opinion."""
    t0 = time.time()
    per_class, live = per_class_brackets()

    # the in-tree third opinion, on the boost axis
    third = {}
    for cls, (lo, hi) in ((k, v) for k, v in MCHANNEL_SB.items()
                          if k in ("protein", "solid_state")):
        third[cls] = {"s_b": [float(lo), float(hi)],
                      "boost": [boost_of(float(lo)), boost_of(float(hi))]}

    rows = []
    for cls in sorted(per_class):
        iv = per_class[cls].get("intersection_boost")
        t = third.get(cls)
        agrees = None
        if iv and t:
            agrees = not (t["boost"][1] < iv[0] or t["boost"][0] > iv[1])
        # the bracket WITHOUT any range-only endpoint
        verified = [e for e in live
                    if e["pore_class"] == cls
                    and "RANGE ONLY" not in str(e.get("mark", ""))]
        iv_ver = _intersect([(e["boost_lo"], e["boost_hi"]) for e in verified])
        # the bracket WITH the third opinion folded in
        with_third = None
        if iv and t:
            with_third = _intersect([tuple(iv), tuple(t["boost"])])
        rows.append({
            "pore_class": cls,
            "n_endpoints": per_class[cls].get("n_endpoints"),
            "bracket_boost": iv,
            "bracket_s_b": None if iv is None else [s_b_of(iv[0]),
                                                    s_b_of(iv[1])],
            "third_opinion_s_b": None if t is None else t["s_b"],
            "third_opinion_boost": None if t is None else t["boost"],
            "third_opinion_agrees": agrees,
            "n_endpoints_not_range_only": len(verified),
            "bracket_without_range_only_endpoints": iv_ver,
            "bracket_intersected_with_third_opinion": with_third,
        })

    ss = next((r for r in rows if r["pore_class"] == "solid_state"), {})
    pr = next((r for r in rows if r["pore_class"] == "protein"), {})
    detail = {
        "per_endpoint_provenance": [
            {"endpoint": e["endpoint"][:70], "pore_class": e["pore_class"],
             "citation": e.get("citation"), "mark": e.get("mark"),
             "kind": e.get("kind"), "route": e.get("route"),
             "boost": [e["boost_lo"], e["boost_hi"]],
             "s_b": [s_b_of(e["boost_lo"]), s_b_of(e["boost_hi"])],
             "range_only": "RANGE ONLY" in str(e.get("mark", "")),
             "needs_verification": e.get("needs_verification")}
            for e in live],
        "brackets": rows,
        "the_third_opinion": {**MCHANNEL_SB, "on_the_boost_axis": third},
        "verification_of_the_two_range_only_endpoints": {
            "what_was_asked": "verify the two RANGE-ONLY endpoints (the "
                              "protein-pore level table and the methylation "
                              "shift) or downgrade them, and say what the "
                              "bracket becomes without them.",
            "what_was_done": "no primary source was read during this run -- "
                             "this process has no network access and reading "
                             "one is a bench task. What IS available is a "
                             "THIRD, INDEPENDENT, IN-TREE figure written three "
                             "sessions ago for a different purpose "
                             "(mchannel's spread_ref docstring), which quotes "
                             "both classes in exactly the s_b definition. It "
                             "is used as a CHECK, not as an arbiter.",
            "outcome_protein": (
                f"the third opinion puts protein s_b at "
                f"{MCHANNEL_SB['protein']}, i.e. boost "
                f"[{third['protein']['boost'][0]:.2f}, "
                f"{third['protein']['boost'][1]:.2f}], which "
                f"{'INTERSECTS' if pr.get('third_opinion_agrees') else 'does NOT intersect'} "
                f"the protein bracket {pr.get('bracket_boost')}. The protein "
                f"endpoints are therefore "
                f"{'CORROBORATED at range level' if pr.get('third_opinion_agrees') else 'NOT corroborated'} "
                f"-- still RANGE ONLY, still NEEDS VERIFICATION, but no longer "
                f"resting on one recollection."),
            "outcome_solid_state": (
                f"the third opinion puts solid-state s_b at "
                f"{MCHANNEL_SB['solid_state'][0]}, i.e. boost "
                f"{third['solid_state']['boost'][0]:.2f}, which "
                f"{'INTERSECTS' if ss.get('third_opinion_agrees') else 'does NOT intersect'} "
                f"the solid-state bracket {ss.get('bracket_boost')}. This is "
                f"reported exactly as it comes out: a third source that lands "
                f"just OUTSIDE the two-source bracket is evidence the bracket "
                f"is too narrow at the top, not evidence to be discarded."),
            "the_bracket_without_range_only_endpoints": {
                r["pore_class"]: r["bracket_without_range_only_endpoints"]
                for r in rows},
            "consequence": (
                "the SOLID-STATE bracket loses nothing when the range-only "
                "endpoints are removed, because both of its endpoints are "
                "primary-source-derived. The PROTEIN bracket loses everything: "
                "both of its endpoints are range-only, so without them there "
                "is no protein bracket at all -- only the in-tree third "
                "opinion. Every protein number downstream inherits that and it "
                "is stated on each of them."),
        },
        "which_bracket_the_live_spec_belongs_to": (
            "SOLID-STATE. The live spec is a 1.5 nm CBD pore in SiN at 4 M "
            "KCl. Q49C runs it across the solid-state bracket and nowhere "
            "else."),
        "how_this_changes_Q48B": (
            "Q48B ran endpoints from the four-way UNION, which mixed both "
            "classes and therefore quoted a solid-state device partly at "
            "protein-pore evidence. Its upper endpoints are superseded. Its "
            "measured rows are still valid measurements -- at boosts that are "
            "now known to be protein-class -- and Q50 reuses them as exactly "
            "that."),
    }
    detail["reading"] = (
        f"SOLID-STATE bracket: boost {ss.get('bracket_boost')} = s_b "
        f"{[round(x, 4) for x in (ss.get('bracket_s_b') or [])]}, from "
        f"{ss.get('n_endpoints')} endpoints of which "
        f"{ss.get('n_endpoints_not_range_only')} are NOT range-only. "
        f"PROTEIN bracket: boost {pr.get('bracket_boost')} = s_b "
        f"{[round(x, 4) for x in (pr.get('bracket_s_b') or [])]}, from "
        f"{pr.get('n_endpoints')} endpoints of which "
        f"{pr.get('n_endpoints_not_range_only')} are NOT range-only -- so the "
        f"protein bracket rests entirely on RANGE-ONLY, NEEDS-VERIFICATION "
        f"evidence. An independent in-tree third opinion (mchannel, session "
        f"10) agrees with the protein bracket "
        f"({pr.get('third_opinion_agrees')}) and with the solid-state bracket "
        f"({ss.get('third_opinion_agrees')}).")
    record("Q49B", "Q49", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def ss_bracket():
    """The solid-state boost bracket, from Q49B if it ran and Q44D if not."""
    b = _raw("Q49B") or {}
    for r in (b.get("brackets") or []):
        if r.get("pore_class") == "solid_state" and r.get("bracket_boost"):
            return [float(x) for x in r["bracket_boost"]], "Q49B"
    d = _raw("Q44D") or {}
    ss = d.get("intersection_boost_solid_state_only")
    if ss:
        return [float(ss[0]), float(ss[1])], "Q44D (Q49B had not run)"
    return [0.296151179168909, 0.5597910632161168], "hard fallback"


def ss_points(n_mid: int = 1):
    """The boost points Q49C and Q52 measure: both endpoints plus the
    geometric mid, which is the right centre for a ratio-scaled parameter."""
    (lo, hi), src = ss_bracket()
    pts = [round(lo, 4), round(hi, 4)]
    if n_mid:
        pts.append(round(float(np.sqrt(lo * hi)), 4))
    return sorted(set(pts)), src


def q49c():
    """The live spec across the SOLID-STATE bracket only."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = ss_points()
    (lo, hi), _ = ss_bracket()
    table = []
    for b in pts:
        for c in Q49C_COVERAGES:
            jobs = jobs45(f"Q49C_b{b:g}_c{c}", dict(boost=float(b)), arm=ARM,
                          c=int(c), pools=POOLS, draws=DRAWS, sites=SITES,
                          n_pores=1, classify=False)
            rows = run45(jobs, f"Q49C b={b:g} c={c}")
            a = agg45(rows) or {}
            table.append({
                "boost": float(b), "s_b": s_b_of(float(b)),
                "where_in_the_bracket": ("LOW (worst)" if abs(b - round(lo, 4))
                                         < 1e-6 else
                                         "HIGH (best)" if abs(b - round(hi, 4))
                                         < 1e-6 else "geometric mid"),
                "coverage": int(c), **a,
                "verdict_vs_090": verdict_vs_gate(
                    a.get("acc", 0.0),
                    max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
            checkpoint(f"Q49C_b{b:g}_c{c}", {"n": len(rows),
                                             "acc": a.get("acc")})
            log(f"      [Q49C] boost {b:g} c={c} -> "
                f"{a.get('acc', float('nan')):.4f} (single-read "
                f"{a.get('single_read_acc', float('nan')):.4f}, ctrl "
                f"{a.get('ctrl', float('nan')):.4f})")

    def span(c, key="acc"):
        v = [r[key] for r in table if r["coverage"] == c and r.get(key)
             is not None]
        return None if not v else [float(min(v)), float(max(v))]

    worst = min((r for r in table if r["coverage"] == max(Q49C_COVERAGES)),
                key=lambda r: r["acc"], default={})
    iv1, iv5, iv20 = span(1), span(5), span(20)
    ivs = span(1, "single_read_acc")
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "bracket_boost": [lo, hi], "bracket_source": src,
        "bracket_s_b": [s_b_of(lo), s_b_of(hi)],
        "points_measured": pts,
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "coverages": list(Q49C_COVERAGES),
        "rows": table,
        "THE_INTERVAL": {
            "single_read_accuracy": ivs,
            "consensus_at_coverage_1": iv1,
            "consensus_at_coverage_5": iv5,
            "consensus_at_coverage_20": iv20,
        },
        "the_four_variance_components": {
            "sd_pool": "measured per row (sd_over_pools)",
            "sd_seed": "session value, S1",
            "sd_draw": "measured per row (sd_over_draws)",
            "sd_corpus": "session value, S1",
            "combined_sd": COMBINED_SD,
            "comparison": f"the combined sampling sd is {COMBINED_SD:.5f}. The "
                          f"bracket moves accuracy by far more, so the "
                          f"uncertainty is the PARAMETER, not the sampling."},
        "cross_check_against_Q44C": (
            "Q44C's ladder measured 0.5898 at the Lee-upper boost, which is "
            "the TOP of this bracket, at coverage 5. Any consensus number "
            "here at coverage 5 and the high endpoint that differs materially "
            "from that is a discrepancy and not a result."),
    }
    detail["reading"] = (
        f"THE LIVE SPEC IS A SOLID-STATE PORE AND THIS IS ITS NUMBER. Across "
        f"the solid-state s_b bracket (boost [{lo:.3f}, {hi:.3f}], s_b "
        f"[{s_b_of(lo):.4f}, {s_b_of(hi):.4f}]) single-read accuracy spans "
        f"{'-' if not ivs else f'[{ivs[0]:.4f}, {ivs[1]:.4f}]'} and de-novo "
        f"consensus spans "
        f"{'-' if not iv1 else f'[{iv1[0]:.4f}, {iv1[1]:.4f}]'} at coverage 1, "
        f"{'-' if not iv5 else f'[{iv5[0]:.4f}, {iv5[1]:.4f}]'} at coverage 5 "
        f"and {'-' if not iv20 else f'[{iv20[0]:.4f}, {iv20[1]:.4f}]'} at "
        f"coverage 20. This SUPERSEDES every accuracy number quoted at the "
        f"derived boost 0.9518, which lies ABOVE this bracket and is therefore "
        f"not supported by solid-state evidence at all.")
    record("Q49C", "Q49", worst.get("acc"), worst.get("ctrl"), detail,
           rows=table, note=detail["reading"],
           sd_pool=worst.get("sd_over_pools"), sd_draw=worst.get("sd_over_draws"),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q49D -- the physical origin of the gap
# ---------------------------------------------------------------------------
# EXTERNAL EVIDENCE / ASSUMED geometry for the two classes. Every number is a
# RANGE and every one is swept.
GEOM = {
    "solid_state": {
        "L_eff_nm": (2.0, 2.4),
        "L_eff_mark": "MEASURED (Lee 2014: 2.4 nm effective from a 5 nm SiN "
                      "membrane, estimated from the ionic current). The live "
                      "spec uses 1.36 nm, which is ALREADY more optimistic "
                      "than the measurement -- named here rather than buried.",
        "d_nm": (1.5, 3.0),
        "d_mark": "the live spec is 1.5 nm; 3.0 nm is what CBD on a hobby rig "
                  "actually lands (session-8 fabrication spread). ASSUMED.",
    },
    "protein": {
        "L_eff_nm": (0.5, 1.2),
        "L_eff_mark": "EXTERNAL EVIDENCE, RANGE ONLY. MspA's constriction is "
                      "sub-nanometre and aHL's beta-barrel reading head is "
                      "~1 nm; both are far shorter than a SiN membrane's "
                      "effective sensing length. NEEDS VERIFICATION.",
        "d_nm": (1.0, 1.4),
        "d_mark": "EXTERNAL EVIDENCE, RANGE ONLY (MspA constriction ~1.2 nm). "
                  "NEEDS VERIFICATION.",
    },
}
BASE_RISE_NM = 0.34


def _w_eff(L_nm):
    return max(1.0, float(L_nm) / BASE_RISE_NM)


def _profile_suppression(w_eff: float) -> float:
    """How much a w_eff-base reading head suppresses the per-k-mer level spread.

    The model's own map is level = sum_j g_j c[base_j] with g normalised to sum
    1, so for iid bases the additive variance is (sum_j g_j^2) * var(c). Under a
    FLAT profile that is 1/w_eff, so the spread scales as 1/sqrt(w_eff): a pore
    that reads fewer bases at once has a larger per-k-mer contrast. This is the
    model's own arithmetic, not a new parameterisation.
    """
    return float(1.0 / np.sqrt(max(float(w_eff), 1e-9)))


def q49d():
    """Which physical difference reproduces the class ratio?"""
    t0 = time.time()
    per_class, _live = per_class_brackets()
    ss_iv = (per_class.get("solid_state") or {}).get("intersection_boost")
    pr_iv = (per_class.get("protein") or {}).get("intersection_boost")
    ratio = (None if not (ss_iv and pr_iv) else
             float(np.sqrt(pr_iv[0] * pr_iv[1])
                   / np.sqrt(ss_iv[0] * ss_iv[1])))
    # the full observed span of the ratio, endpoint to endpoint
    ratio_lo = (None if not (ss_iv and pr_iv) else float(pr_iv[0] / ss_iv[1]))
    ratio_hi = (None if not (ss_iv and pr_iv) else float(pr_iv[1] / ss_iv[0]))

    cands = []
    # (i) shorter effective reading head
    w_ss = [_w_eff(x) for x in GEOM["solid_state"]["L_eff_nm"]]
    w_pr = [_w_eff(x) for x in GEOM["protein"]["L_eff_nm"]]
    m_head = [_profile_suppression(max(w_pr)) / _profile_suppression(min(w_ss)),
              _profile_suppression(min(w_pr)) / _profile_suppression(max(w_ss))]
    cands.append({
        "candidate": "(i) a SHORTER effective reading head -- fewer bases in "
                     "the constriction",
        "mechanism": "the map's position weighting g is normalised to sum 1, "
                     "so for iid bases the per-k-mer additive variance is "
                     "sum_j g_j^2 ~ 1/w_eff. Fewer bases read at once means "
                     "each base is a larger share of the level.",
        "w_eff_solid_state": [min(w_ss), max(w_ss)],
        "w_eff_protein": [min(w_pr), max(w_pr)],
        "multiplier_on_s_b": [min(m_head), max(m_head)],
        "engineerable_in_solid_state": "YES IN PRINCIPLE -- a thinner membrane "
                                       "shortens the sensing length. Lee "
                                       "measured 2.4 nm effective from 5 nm "
                                       "physical, so a 2 nm membrane would be "
                                       "~1 nm effective. Sub-2 nm SiN is not a "
                                       "garage process.",
        "mark": "MODELLED from the map's own arithmetic; the L_eff ranges are "
                "EXTERNAL EVIDENCE / RANGE ONLY"})
    # (ii) constriction diameter, through the model's own area ratio
    def area(d):
        return float(min(1.0, (DNA_NM / float(d)) ** 2))
    a_ss = [area(x) for x in GEOM["solid_state"]["d_nm"]]
    a_pr = [area(x) for x in GEOM["protein"]["d_nm"]]
    m_diam = [min(a_pr) / max(a_ss), max(a_pr) / min(a_ss)]
    cands.append({
        "candidate": "(ii) a NARROWER constriction",
        "mechanism": "the model's own area ratio min(1, (2.2/d)^2), which is "
                     "how `coherent.coherent_pore` already converts diameter "
                     "into level spread. It SATURATES at d <= 2.2 nm.",
        "area_ratio_solid_state": [min(a_ss), max(a_ss)],
        "area_ratio_protein": [min(a_pr), max(a_pr)],
        "multiplier_on_s_b": [min(m_diam), max(m_diam)],
        "engineerable_in_solid_state": "ALREADY SATURATED. The live spec is "
                                       "1.5 nm, below the 2.2 nm saturation "
                                       "point, so this term is exactly 1.0 and "
                                       "cannot be improved by making the pore "
                                       "narrower. A REALISTIC 3 nm CBD pore is "
                                       "WORSE than the live spec by "
                                       f"{1.0 / area(3.0):.2f}x -- the live "
                                       "spec is already the optimistic end.",
        "mark": "the model's OWN parameterisation, applied not invented"})
    # (iii) specific chemical interaction
    cands.append({
        "candidate": "(iii) SPECIFIC CHEMICAL INTERACTION between the base and "
                     "the pore's residues",
        "mechanism": "a protein pore's constriction is a ring of amino-acid "
                     "side chains that hydrogen-bond and sterically "
                     "discriminate between bases. Bare SiN is chemically inert "
                     "and discriminates only by excluded volume. This is a "
                     "term the model DOES NOT HAVE: BASE_C is a chosen "
                     "contrast vector with no chemistry behind it, so this "
                     "candidate has no parameterisation to sweep.",
        "multiplier_on_s_b": None,
        "engineerable_in_solid_state": "NOT BY GEOMETRY. It would need the "
                                       "constriction chemically "
                                       "functionalised, which is Q49E's last "
                                       "row and is not a garage process.",
        "mark": "NOT PARAMETERISED ANYWHERE IN THIS MODEL -- named as the "
                "residual, not fitted to it"})
    # (iv) acquisition band
    cands.append({
        "candidate": "(iv) the acquisition BAND (motor-controlled 400 b/s into "
                     "~4 kHz vs 1000 b/s into 16 kHz)",
        "mechanism": "a slower, regularised translocation narrows the noise "
                     "band and gives more samples per base. This improves the "
                     "SNR the decoder sees but does NOT change s_b, which is a "
                     "property of the level table.",
        "multiplier_on_s_b": [1.0, 1.0],
        "engineerable_in_solid_state": "PARTLY -- the live spec already "
                                       "assumes a brake at 1000 bases/s, which "
                                       "is itself an unbought assumption. It "
                                       "is priced in Q50 as a noise effect, "
                                       "where it belongs, and not here.",
        "mark": "MODELLED; explicitly NOT an s_b term"})

    geo_lo = float(min(m_head) * min(m_diam))
    geo_hi = float(max(m_head) * max(m_diam))
    resid_lo = None if ratio is None else float(ratio / geo_hi)
    resid_hi = None if ratio is None else float(ratio / geo_lo)
    closes = (resid_lo is not None and resid_lo <= 1.0 <= resid_hi)
    resid_txt = ("[-, -] (the class ratio is NOT AVAILABLE: Q44D's endpoints "
                 "are not on disk, so this item cannot compute a residual)"
                 if resid_lo is None else
                 f"[{resid_lo:.2f}, {resid_hi:.2f}]")
    detail = {
        "the_observed_gap": {
            "solid_state_bracket_boost": ss_iv,
            "protein_bracket_boost": pr_iv,
            "ratio_on_geometric_means": ratio,
            "ratio_span_endpoint_to_endpoint": [ratio_lo, ratio_hi],
            "mark": "MEASURED from Q49B's brackets, which are EXTERNAL "
                    "EVIDENCE with two RANGE-ONLY endpoints on the protein "
                    "side"},
        "candidates": cands,
        "geometric_candidates_combined": {
            "product_of_(i)_and_(ii)": [geo_lo, geo_hi],
            "residual_after_geometry": [resid_lo, resid_hi],
            "geometry_alone_closes_the_gap": bool(closes),
        },
        "THE_ANSWER": (
            f"geometry -- a shorter reading head and a narrower constriction "
            f"together -- accounts for a factor of "
            f"[{geo_lo:.2f}, {geo_hi:.2f}] against an observed class ratio of "
            f"{'-' if ratio is None else f'{ratio:.2f}'}"
            + (". Geometry ALONE can account for the gap, so a solid-state "
               "pore engineered to protein-like dimensions would in principle "
               "reach protein-like s_b -- and Q49E prices exactly that."
               if closes else
               f". A residual of {resid_txt} is LEFT "
               f"OVER, and the only candidate that can absorb it is (iii), "
               f"specific chemical interaction -- which has no geometric "
               f"parameterisation and cannot be bought by making a SiN pore "
               f"smaller or thinner. THAT IS THE DECIDING FINDING FOR Q49E: "
               f"there is no purely geometric solid-state route to "
               f"protein-like base discrimination.")),
        "the_honest_weakness": (
            "the residual is computed against brackets whose protein side is "
            "entirely RANGE-ONLY, NEEDS-VERIFICATION evidence. If the true "
            "protein s_b is at the bottom of its range and the true "
            "solid-state s_b at the top of its, the residual shrinks. The "
            "SIGN of the conclusion survives that (geometry is saturated on "
            "diameter and bounded on length), but the MAGNITUDE does not, and "
            "it is quoted as a range for that reason."),
        "what_would_settle_it_on_a_bench": (
            "measure the level histogram of one homopolymer through one "
            "fabricated pore and divide its sd by the blocked current. That "
            "single number IS s_b for that pore class, it costs a histogram, "
            "and it is the $335 measurement Q21 has been asking for since "
            "session 11. It would replace the entire protein side of this "
            "argument with a measurement of the side that actually matters."),
    }
    detail["reading"] = detail["THE_ANSWER"]
    record("Q49D", "Q49", None if ratio is None else float(ratio), None,
           detail, rows=cands, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q49e():
    """Is there a solid-state route to protein-like s_b, and what does it cost?"""
    t0 = time.time()
    d = _raw("Q49D") or {}
    resid = ((d.get("geometric_candidates_combined") or {})
             .get("residual_after_geometry") or [None, None])
    closes = bool((d.get("geometric_candidates_combined") or {})
                  .get("geometry_alone_closes_the_gap"))
    ss_iv, _src = ss_bracket()
    routes = [
        {"route": "smaller pore diameter (CBD tuned to stop earlier)",
         "s_b_multiplier": [1.0, 1.0],
         "cost_usd": 0,
         "garage_feasible": "YES -- it is a control-loop threshold, not a new "
                            "process",
         "verdict": "BUYS NOTHING. The model's area ratio saturates at 2.2 nm "
                    "and the live spec is already 1.5 nm. Going smaller "
                    "cannot raise s_b in this parameterisation and risks a "
                    "pore that will not thread ssDNA at all.",
         "blocking_step": "none -- it is simply ineffective"},
        {"route": "thinner membrane (shorter effective sensing length)",
         "s_b_multiplier": "the (i) multiplier in Q49D, per nm of effective "
                           "length removed",
         "cost_usd": 400,
         "garage_feasible": "NO for sub-2 nm SiN. Commercial 5 nm and 10 nm "
                            "SiN windows are purchasable; 2 nm and below "
                            "requires thinning (RIE or ion milling) that a "
                            "garage does not have. Buying pre-thinned "
                            "windows is possible and is the realistic route.",
         "verdict": "REAL BUT BOUNDED. It is the only geometric term still "
                    "available, it is worth at most the (i) multiplier, and "
                    "the live spec ALREADY assumes 1.36 nm effective -- which "
                    "is shorter than Lee's MEASURED 2.4 nm. So the model has "
                    "already spent this improvement without buying it.",
         "blocking_step": "sub-2 nm SiN fabrication; must be purchased, not "
                          "made"},
        {"route": "surface chemistry -- passivation / self-assembled monolayer "
                  "on the SiN surface",
         "s_b_multiplier": [1.0, 1.0],
         "cost_usd": 150,
         "garage_feasible": "PARTLY -- silane chemistry is wet-bench but not "
                            "exotic",
         "verdict": "TARGETS THE WRONG TERM. Passivation reduces 1/f NOISE "
                    "(fewer surface traps), which Q50 prices as a noise "
                    "improvement. It does not add base-specific interaction "
                    "and therefore does not raise s_b.",
         "blocking_step": "none for the noise benefit; it simply is not an "
                          "s_b route"},
        {"route": "a chemically FUNCTIONALISED constriction -- a base-specific "
                  "recognition element grafted at the pore mouth",
         "s_b_multiplier": "the residual in Q49D, i.e. exactly the part "
                           "geometry cannot reach",
         "cost_usd": 5000,
         "garage_feasible": "NO",
         "verdict": "THE ONLY ROUTE THAT ADDRESSES THE RESIDUAL, and it is out "
                    "of reach. Site-specific grafting inside a 1.5 nm pore, "
                    "with the yield and the characterisation to know it "
                    "worked, is a funded-lab programme and not a purchase.",
         "blocking_step": "site-specific chemistry inside a sub-2 nm pore, "
                          "plus the analytical chemistry to verify it"},
        {"route": "give up on solid-state s_b and buy the protein pore instead",
         "s_b_multiplier": "the whole class ratio",
         "cost_usd": 2000,
         "garage_feasible": "NO -- see Q50B",
         "verdict": "THE HONEST ALTERNATIVE. It is the only route that "
                    "actually reaches protein-like s_b, and Q50 prices what it "
                    "costs in feasibility rather than in dollars.",
         "blocking_step": "bilayer formation, pore insertion, stability, "
                          "temperature control and a motor enzyme -- Q50B"},
    ]
    detail = {
        "the_question": "given Q49D, is there a solid-state route to "
                        "protein-like s_b?",
        "residual_geometry_cannot_reach": resid,
        "geometry_alone_closes_the_gap": closes,
        "routes": routes,
        "THE_ANSWER": (
            "NO cheap solid-state route reaches protein-like s_b. Diameter is "
            "saturated and buys nothing; membrane thinning is the only live "
            "geometric term and the model has already spent it (1.36 nm "
            "effective assumed against Lee's 2.4 nm MEASURED); surface "
            "chemistry improves noise, not s_b; and the one route that "
            "addresses the residual -- a functionalised constriction -- is not "
            "garage-feasible at any price this project can pay."
            if not closes else
            "geometry alone can close the gap on paper, so membrane thinning "
            "is the route -- but the model has ALREADY assumed 1.36 nm "
            "effective against Lee's MEASURED 2.4 nm, so the improvement is "
            "already spent in the numbers and cannot be claimed twice."),
        "the_consequence_for_the_project": (
            f"the live spec stays at the SOLID-STATE bracket, boost "
            f"[{ss_iv[0]:.3f}, {ss_iv[1]:.3f}], and Q49C's accuracy interval "
            f"stands. No purchase on this list moves it. The remaining levers "
            f"are coverage (free, Q34D), multi-pore averaging (Q45E/Q52C) and "
            f"reference-guided resequencing (Q46C/Q52E) -- all of which act on "
            f"the CONSENSUS and none of which act on s_b."),
        "cheapest_thing_that_would_change_this_conclusion": (
            "$335 and one afternoon: fabricate one pore, thread one "
            "homopolymer, histogram the blocked current, divide its sd by its "
            "mean. If the measured s_b lands ABOVE the solid-state bracket, "
            "everything here is superseded by one number. That measurement has "
            "been the top of the EVI ranking since session 11 and it still is."),
    }
    detail["reading"] = detail["THE_ANSWER"] + " " + \
        detail["the_consequence_for_the_project"]
    record("Q49E", "Q49", None, None, detail, rows=routes,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q49A", what="does s_b STRATIFY by pore class -- modelling "
                             "error or data conflict",
             fn=q49a, register=register, max_reads=0, est_s=120,
             gates=["Q49A"]),
        dict(id="Q49B", what="the two brackets, per-endpoint provenance, and "
                             "an in-tree third opinion",
             fn=q49b, register=register, max_reads=0, est_s=120,
             gates=["Q49B"], needs=["Q49A"]),
        dict(id="Q49C", what="THE LIVE SPEC ACROSS THE SOLID-STATE BRACKET "
                             "ONLY -- the project's most consequential number",
             fn=q49c, register=register, max_reads=20, est_s=7200,
             gates=["Q49C"], needs=["Q49B"]),
        dict(id="Q49D", what="the PHYSICAL origin of the class gap, as "
                             "competing multipliers on s_b",
             fn=q49d, register=register, max_reads=0, est_s=120,
             gates=["Q49D"], needs=["Q49B"]),
        dict(id="Q49E", what="is there a solid-state route to protein-like "
                             "s_b, and what does it cost",
             fn=q49e, register=register, max_reads=0, est_s=120,
             gates=["Q49E"], needs=["Q49D"]),
    ]
