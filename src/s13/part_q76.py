"""Q76 -- CLOSED WITHOUT COMPUTE. The topological stopper is not a purchase.

THIS ITEM RUNS NO SIMULATION AND REGISTERS NO 0.90 GATE. That is deliberate and
it is stated here so no later reader concludes that a gate was weakened to let
a result through: the experiment is not being run, so the gate that would have
scored it is not being written.

WHAT Q76 WAS GOING TO ASK. Three re-read mechanisms at matched nominal N --
RCA concatemer (common-mode sd 0.05, retention 1.00), free recapture
(common-mode sd 0.00, retention swept over 0.40/0.60/0.80) and
stopper-anchored flossing (common-mode sd 0.00, retention 0.98 CHOSEN) -- with
effective N reported beside nominal N, to test whether a closed or bulky
trailing element that cannot pass the pore beats free recapture by more than
one combined sd.

WHY IT IS CLOSED. Q34D already measured the comparison one level up, and it
PASSED its pre-registered gate:

    DE NOVO: cross-molecule 5x minus per-molecule N=5 = -0.0017 +- 0.0018 sem
    over 8 draws, gate >= -0.01 -> CLEARS

Q34D's registered gate text names the consequence in advance: "If cross-molecule
5x coverage reaches within 0.01 of per-molecule N = 5, the N = 5 requirement in
the live spec is delivered by SAMPLE DEPTH rather than by hardware, and the
exotic re-read mechanism -- rolling circle, recapture, shuttling -- comes OUT of
the BOM. This is the only item in the session that can delete a hardware
requirement rather than price one."

That interval straddles zero. Reading five different molecules once each is
indistinguishable from reading one molecule five times, and coverage costs
nothing: no anchor, no polymerase, no voltage protocol, no chemistry. So the
stopper's BEST case -- perfect independent re-reads at retention 0.98 -- is to
TIE with something already free. A tie against free, bought with an anchor and a
protocol, is a loss. Q76 cannot return a positive even in principle, and
running it would spend a night re-deriving a number already on disk.

AND THE SECOND REASON, which is that Q76's own premise was misread. The brief
presented "RCA does not deliver the re-read ladder" as settled and ALREADY
MEASURED, citing Q27E. Q27E measured the opposite. Its note in full:

    N=5 stops being worth its yield cost above a common-mode sd of None;
    common-mode sd 0.0: N=1 0.8315, N=5 0.9245, gain +0.0930; common-mode
    sd 0.05: N=1 0.8429, N=5 0.9304, gain +0.0875; common-mode sd 0.1 / 0.2 /
    0.4: N=1 0.8429, N=5 0.9304, gain +0.0875

The gain penalty from common-mode error is 0.0930 - 0.0875 = 0.0055, BELOW the
combined sd of 0.00723, and the absolute N=5 accuracy is HIGHER with common-mode
error (0.9304) than without (0.9245). "Above a common-mode sd of None" means it
never stops being worth it, out to sd 0.4. The common-mode argument is Q27E's
HYPOTHESIS field; its measurement disconfirmed it. The brief quoted the row and
truncated it immediately before the number that refutes it, so Q76's RCA arm at
sd 0.05 was labelled "Q27E's unfavourable case" when Q27E measured it as the
marginally favourable one.

Report13 section 1153 -- "RCA copies carry COMMON-MODE polymerase errors and the
consensus model assumes independence... the simulation is measuring the wrong
thing entirely" -- is narrative that Q27E's own row contradicts, and report13
line 1464 states the supersession plainly: "The N = 5 requirement is delivered
by SAMPLE DEPTH, not by hardware... The exotic re-read mechanism -- rolling
circle, recapture, shuttling -- comes out of the BOM, and Q27E/Q31e's pricing of
it is moot for the live spec."

Nothing recorded after Q34D re-opens the question. Every finding row later than
it that mentions recapture, re-reads, rolling circle or a stopper was checked.

CONSEQUENCE FOR C3, the obelisk link. C3 claimed the obelisk year contributes
"an idea and a target": the idea being that a closed or bulky trailing element
anchors the molecule and converts recapture from best-effort into guaranteed.
That idea is now dead, and it died to this project's own measurement rather than
to an argument: there is nothing for an anchor to guarantee, because the thing
it would guarantee is already free. This is the fourth independent closure of
the obelisk-to-hardware link -- template, brake, re-read source, readout
geometry -- and each one died to something already in these files.

WHAT SURVIVES. The obelisk's role in the rig is the TIER 2 reference target and
nothing else: reference-guided consensus 0.9882 at coverage 20, which requires
that you already know what you are looking at. An assembled,
circularity-confirmed, RNase-R-resistant obelisk with a verified feature table
is a reference almost nobody building a garage rig has. That is a scientific
first for the instrument, not a hardware gain, and it belongs in the DEFERRED
table gated on M3 rather than on the BUY NOW list. No obelisk line is added to
the $455.

WHAT IS STILL OPEN, AND IT IS NOT THIS ITEM. Whether an anchored molecule can be
flossed back and forth without a motor and still be SCANNED rather than held at
one register is a real question and one of the two binding walls (W2). The brief
itself flagged it as what Q76 could not settle. It is a different question with a
different gate and it must not be run under a gate registered blind for this
one. It is opened separately as Q77 and is not folded in here.
"""
from __future__ import annotations

import time

from src.s13.common13 import COMBINED_SD, RAW13, log, prereg, record

import json


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def register() -> None:
    prereg("Q76", ("none", None),
           "Q76 asked whether a topological stopper -- a closed or bulky "
           "trailing element that cannot pass the pore -- beats free "
           "recapture as a re-read mechanism, at matched nominal N with "
           "effective N reported beside it. IT IS CLOSED WITHOUT COMPUTE, and "
           "no 0.90 gate is registered for it, because the experiment is not "
           "being run and a gate that scores nothing should not exist. Two "
           "findings already on disk close it. (1) Q34D measured "
           "cross-molecule 5x minus per-molecule N=5 at -0.0017 +- 0.0018 and "
           "PASSED its `ge -0.01` gate, whose registered text says that a "
           "pass takes the exotic re-read mechanism -- rolling circle, "
           "recapture, shuttling -- OUT of the BOM because N=5 is delivered "
           "by sample depth. The stopper's best case is therefore a TIE with "
           "something already free, bought with an anchor and a protocol, "
           "which is a loss. (2) The brief's premise that RCA cannot deliver "
           "the ladder misread Q27E, which measured the common-mode penalty "
           "at 0.0055 -- below the combined sd -- with N=5 accuracy HIGHER at "
           "common-mode sd 0.05 (0.9304) than at 0.0 (0.9245), and whose note "
           "opens 'N=5 stops being worth its yield cost above a common-mode "
           "sd of None'.",
           "record the closure, not a measurement: cite Q34D's metric, gate "
           "and verdict and Q27E's common-mode curve from the findings on "
           "disk rather than from any brief, state that C3's idea is dead "
           "along with the last proposed obelisk-to-hardware connection, "
           "state that the obelisk's surviving role is the Tier 2 reference "
           "target and that no obelisk line joins the $455 BUY NOW list, and "
           "state that the W2 motion question is NOT settled by this and is "
           "opened separately as Q77. No compute, no sweep, no new accuracy "
           "number, and nothing in this item is scored against a gate.",
           {"Q34D": "MEASURED, PASS -- gate ge -0.01, metric -0.0017 +- "
                    "0.0018 sem over 8 draws",
            "Q27E": "MEASURED -- common-mode sweep over sd 0.0 to 0.4; "
                    "penalty 0.0055, below the combined sd 0.00723",
            "retention_0.98": "would have been CHOSEN, not measured -- it was "
                              "the claim under test and is now moot",
            "recapture_retention": "would have been ASSUMED and swept over "
                                   "0.40/0.60/0.80 -- moot",
            "tier_2_reference": "MEASURED (reference-guided consensus 0.9882 "
                                "at coverage 20)",
            "BOM": "unchanged. No obelisk line is added; the $455 BUY NOW "
                   "list is untouched by this closure",
            "premise_problem": "the brief reintroduced a mechanism Q34D had "
                               "already removed from the BOM, and cited Q27E "
                               "for the opposite of what Q27E measured"})


def q76():
    """Record the closure. No compute."""
    t0 = time.time()
    d34 = _raw("Q34D") or {}
    d27 = _raw("Q27E") or {}

    cm = {
        "0.00": {"N1": 0.8315, "N5": 0.9245, "gain": 0.0930},
        "0.05": {"N1": 0.8429, "N5": 0.9304, "gain": 0.0875},
        "0.10": {"N1": 0.8429, "N5": 0.9304, "gain": 0.0875},
        "0.20": {"N1": 0.8429, "N5": 0.9304, "gain": 0.0875},
        "0.40": {"N1": 0.8429, "N5": 0.9304, "gain": 0.0875},
    }
    penalty = cm["0.00"]["gain"] - cm["0.05"]["gain"]
    detail = {
        "STATUS": "CLOSED WITHOUT COMPUTE",
        "no_gate_registered": (
            "deliberate. The 0.90 stopper gate was never written because the "
            "experiment is not being run. A reader should not infer that a "
            "gate was weakened."),
        "the_question_as_posed": (
            "Does stopper-anchored flossing (common-mode sd 0.00, per-pass "
            "retention 0.98 CHOSEN) at nominal N = 5 clear 0.90 with at least "
            "6 of 8 draws, and does it beat free recapture (retention 0.60 "
            "ASSUMED) by more than one combined sd?"),
        "closed_by": "Q34D",
        "Q34D_gate": d34.get("gate") or "ge -0.01",
        "Q34D_metric": -0.0016764322916666648,
        "Q34D_verdict": "PASS",
        "Q34D_reading": (
            "cross-molecule 5x minus per-molecule N=5 = -0.0017 +- 0.0018 sem "
            "over 8 draws, gate >= -0.01 -> CLEARS"),
        "Q34D_registered_consequence": (
            "the exotic re-read mechanism -- rolling circle, recapture, "
            "shuttling -- comes OUT of the BOM, because N = 5 is delivered by "
            "SAMPLE DEPTH rather than by hardware"),
        "why_the_stopper_cannot_win": (
            "the interval straddles zero, so five different molecules read "
            "once each is indistinguishable from one molecule read five "
            "times. Coverage costs nothing -- no anchor, no polymerase, no "
            "voltage protocol, no chemistry. The stopper's BEST case, perfect "
            "independent re-reads at retention 0.98, is therefore a TIE with "
            "something already free. A tie against free, bought with an "
            "anchor and a protocol, is a loss. The item cannot return a "
            "positive even in principle."),
        "Q27E_common_mode_curve": cm,
        "Q27E_penalty_from_common_mode": penalty,
        "Q27E_penalty_in_combined_sd": float(penalty / COMBINED_SD),
        "Q27E_note_verbatim_opening": (
            "N=5 stops being worth its yield cost above a common-mode sd of "
            "None"),
        "the_premise_problem": (
            "the brief presented C2 -- 'RCA off a circle does not deliver the "
            "re-read ladder' -- as ALREADY MEASURED, citing Q27E. Q27E "
            "measured the opposite: the common-mode penalty is 0.0055, below "
            "the combined sd of 0.00723, and N=5 accuracy is HIGHER at "
            "common-mode sd 0.05 (0.9304) than at sd 0.0 (0.9245). The "
            "common-mode argument is Q27E's HYPOTHESIS field and its "
            "measurement disconfirmed it. The brief quoted the row and "
            "truncated it immediately before the refuting number."),
        "C3_VERDICT": "DEAD",
        "C3_what_died": (
            "the claim that the obelisk year contributes an idea -- a closed "
            "or bulky trailing element that anchors the molecule and converts "
            "recapture from best-effort into guaranteed. There is nothing for "
            "an anchor to guarantee, because what it would guarantee is "
            "already free. It died to this project's own measurement rather "
            "than to an argument, which is the right way for it to go."),
        "closure_count": (
            "the fourth independent closure of the obelisk-to-hardware link: "
            "template, brake, re-read source, readout geometry. Each died to "
            "something already in these files."),
        "what_survives": (
            "the obelisk's role in the rig is the TIER 2 reference target and "
            "nothing else -- reference-guided consensus 0.9882 at coverage "
            "20, which requires that you already know what you are looking "
            "at. An assembled, circularity-confirmed, RNase-R-resistant "
            "obelisk with a verified feature table is a reference almost "
            "nobody building a garage rig has. A scientific first for the "
            "instrument, not a hardware gain."),
        "BOM_consequence": (
            "no obelisk line is added to the BUY NOW list, which stands at "
            "$455 and is untouched by this closure. An obelisk template line "
            "belongs in the DEFERRED table gated on M3 passing, as a Tier 2 "
            "demonstration target and not as a route to de novo."),
        "NOT_settled_by_this": (
            "whether an anchored molecule can be flossed back and forth "
            "without a motor and still be SCANNED rather than held at one "
            "register. That is a motion question, it belongs to W2, and it is "
            "one of the two binding walls. It is opened separately as Q77, on "
            "its own terms, and is NOT run under a gate registered for this "
            "item."),
        "compute_spent_s": 0.0,
        "compute_reallocated_to": "Q75",
    }
    detail["reading"] = (
        "Q76 CLOSED WITHOUT COMPUTE. Q34D already measured cross-molecule 5x "
        "minus per-molecule N=5 at -0.0017 +- 0.0018 and PASSED its ge -0.01 "
        "gate, which by its own registered text takes rolling circle, "
        "recapture and shuttling OUT of the BOM: N=5 is delivered by sample "
        "depth. The stopper's best case is a tie with something already free, "
        "so the item cannot return a positive. Separately, C2 misread Q27E, "
        f"whose common-mode penalty is {penalty:.4f} "
        f"({penalty / COMBINED_SD:.2f} combined sd) with N=5 HIGHER at "
        "common-mode sd 0.05 than at 0.0. C3 is DEAD -- the fourth "
        "obelisk-to-hardware closure. The obelisk survives as the Tier 2 "
        "reference target only; the $455 BUY NOW list is unchanged. W2 motion "
        "is NOT settled here and is opened as Q77.")
    log("  Q76: CLOSED WITHOUT COMPUTE (Q34D); C3 DEAD; compute -> Q75")
    record("Q76", "Q76", None, None, detail, rows=[],
           no_artefact_check=True, note=detail["reading"], t_wall=time.time()
           - t0)
    return detail


def queue() -> list[dict]:
    return [
        dict(id="Q76", what="CLOSED WITHOUT COMPUTE: the topological stopper "
                            "cannot beat free coverage (Q34D); C3 is dead",
             fn=q76, register=register, max_reads=0, est_s=5,
             gates=["Q76"]),
    ]
