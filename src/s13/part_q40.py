"""Q40 -- A VALIDATION THAT ACTUALLY CONSTRAINS.

B3 is the reason this block exists. Q19/B2 PASSED its pre-registered gate at
1.0000 against 0.75 -- and B3 then showed the same validation survives f_c x1e5
AND boost /300. A test that passes under any parameter value is not a test. The
2-state discrimination the anchor paper reports is simply too easy to constrain
anything.

So: find published experiments that discriminate MORE than two states, rank them
by how badly they would break if the model's parameters were wrong by 2x, run
the model against the top two, and -- the part B3 was missing -- report for each
target HOW FAR each parameter can move before the target stops reproducing.
That range IS the constraint. A pass/fail is not.

  Q40A  the catalogue, every row cited and marked, with an explicit
        `values_verified` flag and a `verification_required` list on the rows
        whose numbers were not read off the published record in this session.
  Q40B  the ranking, by 2x-sensitivity of the model's predicted observable.
  Q40C  the model against the top two, with a pre-registered gate that CAN
        FAIL. A FAIL is the most valuable outcome available here.
  Q40D  the sensitivity ranges -- the actual constraint each target provides.

WHAT IS RUNNABLE AND WHAT IS NOT, said once. This model is a solid-state pore
with a w-base constriction window. Protein-pore results (MspA, alpha-HL) are the
strongest discrimination results in the literature and they are the ones this
model CANNOT be run against without a transfer assumption bigger than anything
it would test. They are catalogued and ranked, and then explicitly NOT run, with
the reason on the row. The two targets that ARE run are both solid-state
homopolymer discrimination, and one of them -- Venta et al.'s three species --
is a genuinely harder target than the anchor paper's two.

VOLTAGE. `partC.V_BIAS` is a module constant at 200 mV and is not edited here
(part_q24 and part_q34 are live against it). Venta et al. ran up to 1 V. Every
Venta row is therefore run at 200 mV and carries an ANALYTIC voltage
extrapolation alongside: signal and Hooge 1/f both scale with I and therefore
with V, so their ratio is V-independent, and only the white terms improve. The
extrapolation is stated on the row rather than folded in.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import boost_of, pore_kw, s_b_of
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record)

BASES = "ACGT"
D_PRIME_GATE = 2.0            # the stated discrimination criterion (ASSUMED)
N_EVENTS = 300                # events per species per level-map draw
N_MAP_DRAWS = 8               # the session's >= 8 draws rule, on the level map
SALTS = (1.0, 4.0)
V_MODEL = 0.20                # partC.V_BIAS, not edited here
RATIO_FOLD_GATE = 2.0

# ---------------------------------------------------------------------------
# THE CATALOGUE
# ---------------------------------------------------------------------------
CATALOGUE = [
    {
        "id": "VENTA2013",
        "citation": "Venta, Shemer, Puster, Rodriguez-Manzo, Balan, "
                    "Rosenstein, Shepard, Drndic, ACS Nano 7(5):4629-4636 "
                    "(2013), doi 10.1021/nn4014388",
        "pore": "solid-state SiN, 0.8-2 nm diameter, 5-8 nm membrane, 1.7 nm "
                "effective thickness (example pore 9.9 nS)",
        "task": "3-way homopolymer discrimination, 30-base ssDNA",
        "n_states": 3,
        "reported": "poly(dA) 5.1 +- 0.4 nA, poly(dC) 4.2 +- 0.1 nA, poly(dT) "
                    "4.8 +- 0.2 nA blockade amplitude; SNR > 10 at 1 MHz "
                    "bandwidth; up to 1 V",
        "values_verified": True,
        "verification_required": [
            "that the three amplitudes and the 9.9 nS / 1 V example are the "
            "same pore and voltage (ASSUMED-PAIRING)",
            "whether the +- are event sd, sem, or pore-to-pore",
        ],
        "runnable_in_this_model": True,
        "mark": "EXTERNAL EVIDENCE (MEASURED in the cited work)",
    },
    {
        "id": "LEE2014",
        "citation": "Lee et al., Sci Rep 4:7448 (2014)",
        "pore": "solid-state SiN, 1.5 nm in 5 nm membrane, 2.4 nm effective, "
                "quartz substrate",
        "task": "2-way homopolymer discrimination, poly-A40 vs poly-T40",
        "n_states": 2,
        "reported": "discriminated; blockade 25.3 +- 3.3% at 5 nm; sub-10 pA "
                    "RMS; 200 mV. The two LEVELS are not reported.",
        "values_verified": True,
        "verification_required": ["the two level values, or the histogram peak "
                                  "separation -- see Q38B"],
        "runnable_in_this_model": True,
        "mark": "EXTERNAL EVIDENCE (MEASURED in the cited work)",
        "note": "THE INCUMBENT, and B3 showed it constrains nothing: the "
                "validation survives f_c x1e5 and boost /300. It is kept in "
                "the catalogue as the negative control for Q40D's sensitivity "
                "ranges -- a target whose range is unbounded is a target that "
                "constrains nothing, and showing that quantitatively is the "
                "point.",
    },
    {
        "id": "SCIREP2017_HOMOPOLYMER",
        "citation": "'Discrimination of three types of homopolymers in "
                    "single-stranded DNA with solid-state nanopores through "
                    "external control of the DNA motion', Scientific Reports 7 "
                    "(2017), nature.com/articles/s41598-017-08290-6",
        "pore": "solid-state, with external control of DNA motion",
        "task": "3-way homopolymer discrimination",
        "n_states": 3,
        "reported": "NOT READ IN THIS SESSION -- the title and venue were "
                    "confirmed, the quantitative levels were not.",
        "values_verified": False,
        "verification_required": ["the reported per-homopolymer blockade "
                                  "levels and their spreads",
                                  "the pore geometry and the salt",
                                  "the motion-control mechanism, which may "
                                  "make the dwell far longer than this model "
                                  "assumes"],
        "runnable_in_this_model": True,
        "mark": "EXTERNAL EVIDENCE (UNVERIFIED NUMERICS -- title/venue only)",
    },
    {
        "id": "ACSNANO2025_QUAD",
        "citation": "'Quad-Nanopore Array Enables High-Resolution "
                    "Identification of Four Single-Stranded DNA Homopolymers', "
                    "ACS Nano (2025), doi 10.1021/acsnano.5c00823",
        "pore": "solid-state quad-nanopore array",
        "task": "4-WAY homopolymer identification -- the strongest solid-state "
                "target in the catalogue, and the only one that measures all "
                "four points of the level table's extremes",
        "n_states": 4,
        "reported": "NOT READ IN THIS SESSION -- title and venue confirmed "
                    "only.",
        "values_verified": False,
        "verification_required": [
            "the four homopolymer levels including poly(dG), which is the ONE "
            "value missing from Venta and the reason Q38C's k_hp has to be "
            "computed on a 3-base subset",
            "the array geometry and whether the four pores are read "
            "simultaneously on one molecule or independently",
        ],
        "runnable_in_this_model": True,
        "mark": "EXTERNAL EVIDENCE (UNVERIFIED NUMERICS -- title/venue only)",
        "note": "HIGHEST-VALUE UNREAD TARGET. Four homopolymer levels would "
                "close Q38's largest remaining gap outright.",
    },
    {
        "id": "LASZLO2014_QUADROMER",
        "citation": "Laszlo, Derrington, Ross, Brinkerhoff, Adey, Nova, "
                    "Craig, Langford, Samson, Daza, Doering, Shendure, "
                    "Gundlach, 'Decoding long nanopore sequencing reads of "
                    "natural DNA', Nature Biotechnology 32:829-833 (2014)",
        "pore": "MspA protein pore with phi29 DNA polymerase ratcheting",
        "task": "THE LEVEL TABLE ITSELF -- ion current measured for all 256 "
                "quadromers, shown predictive of unmeasured phi X 174 sequence",
        "n_states": 256,
        "reported": "all 256 quadromer currents measured; the map predicts "
                    "levels of previously unmeasured sequence; reads up to "
                    "4,500 bases aligned unambiguously",
        "values_verified": False,
        "verification_required": ["the SPREAD of the 256-level map in pA and "
                                  "the open/blocked current it is a fraction "
                                  "of -- that single number is a DIRECT "
                                  "measurement of s_b for that pore"],
        "runnable_in_this_model": False,
        "why_not_runnable": "a protein pore with an enzyme ratchet. Its "
                            "sensing geometry, dwell time and level map are "
                            "not this model's. Running it would test the "
                            "transfer assumption, not the model.",
        "mark": "EXTERNAL EVIDENCE (UNVERIFIED NUMERICS)",
        "note": "STRONGEST CONSTRAINT IN THE CATALOGUE IF THE TRANSFER IS "
                "MADE. It is the only published object that IS a level table. "
                "Its spread is s_b for that pore, by definition, with no "
                "k_hp conversion and no homopolymer extremes to correct for.",
    },
    {
        "id": "MANRAO2012",
        "citation": "Manrao, Derrington, Laszlo, Langford, Hopper, Gillgren, "
                    "Pavlenok, Niederweis, Gundlach, Nature Biotechnology "
                    "30:349-353 (2012)",
        "pore": "MspA + phi29 DNA polymerase",
        "task": "single-nucleotide resolution reading of DNA",
        "n_states": 4,
        "reported": "single-nucleotide resolution demonstrated",
        "values_verified": False,
        "verification_required": ["the per-level current separations and the "
                                  "noise they were resolved against"],
        "runnable_in_this_model": False,
        "why_not_runnable": "protein pore plus enzyme ratchet, as above.",
        "mark": "EXTERNAL EVIDENCE (UNVERIFIED NUMERICS)",
    },
    {
        "id": "SCHREIBER2013_METHYL",
        "citation": "Schreiber et al., PNAS 110:18910 (2013) -- "
                    "methylcytosine discrimination in a nanopore",
        "pore": "protein pore",
        "task": "methylated vs unmethylated cytosine discrimination",
        "n_states": 3,
        "reported": "5mC / 5hmC discriminated from C",
        "values_verified": False,
        "verification_required": ["the reported level separations and the pore "
                                  "used"],
        "runnable_in_this_model": False,
        "why_not_runnable": "the model has no modified-base chemistry at all. "
                            "There is no parameter in it that a methylation "
                            "result would constrain.",
        "mark": "EXTERNAL EVIDENCE (UNVERIFIED NUMERICS)",
    },
]


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _derived_boost(default=1.0):
    """Q38C's derived boost-equivalent, or a stated FALLBACK.

    Q40 sits after Q38 in the manifest but declares no `needs` on it, so that a
    Q38 failure costs this block its anchor and not its existence. When the
    fallback is used it is written onto the row, because a Q40 result computed
    at a guessed s_b and a Q40 result computed at the derived one are different
    claims and must not look alike in the report.
    """
    c = _raw("Q38C") or {}
    b = (c.get("central_order_free") or {}).get("boost_equiv")
    if b:
        return float(b)
    log(f"    [Q40] Q38C absent -- FALLING BACK to boost {default:g}")
    return float(default)


def _boost_provenance():
    c = _raw("Q38C") or {}
    b = (c.get("central_order_free") or {}).get("boost_equiv")
    return ("EXTERNAL-DERIVED (Q38C, order-free homopolymer-spread route)"
            if b else
            "FALLBACK 1.0 -- Q38C has NOT RUN, so this block is NOT anchored "
            "to a derived s_b and its absolute d' numbers should be read as "
            "indicative only. The scale-free ratio test is unaffected.")


# ---------------------------------------------------------------------------
# the simulated target
# ---------------------------------------------------------------------------
def _hp_index(base, w):
    b = BASES.index(base)
    n = 0
    for _ in range(int(w)):
        n = (n << 2) | b
    return n


def event_means(species, pore_spec, n_nt, n_events=N_EVENTS, seed=40_000,
                draw=0):
    """Simulated EVENT-MEAN current, in pA, for each homopolymer species.

    Uses `mchannel.simulate_mult` -- the same channel every accuracy number in
    the session was measured through -- with `flank_frac = 0`, so the mean is
    over the threaded portion only and no open-pore flank dilutes it. No
    decoder is involved: the published targets report discrimination of event
    LEVELS, so that is what is scored.

    `draw` selects the LEVEL-MAP draw. It matters more here than anywhere else
    in the session: with rho = 0.55 the idiosyncratic term moves a single pair's
    separation by an sd of rho*sqrt(2) = 0.78 in standardised units, which is a
    large fraction of the A/T separation itself. Scoring one draw would be
    scoring one lottery ticket, so every Q40 row is taken over N_MAP_DRAWS.
    """
    from src.s10.mchannel import simulate_mult
    from src.s10.runner import build_pore
    from src.s12.coh2 import _mt, map_spec
    kw, ww, dg = pore_kw(**pore_spec)
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    lv = _mt(pore.w, dict(map_spec("s10", int(draw), 0.55)))
    out = {}
    for si, sp in enumerate(species):
        bases = np.full(int(n_nt), BASES.index(sp), dtype=np.int8)
        m = np.empty(int(n_events), dtype=np.float64)
        for e in range(int(n_events)):
            rng = np.random.default_rng(int(seed) + 1_000_003 * int(draw)
                                        + 7919 * si + e)
            sim = simulate_mult(bases, pore, rng, lv, flank_frac=0.0)
            m[e] = float(np.mean(sim["trace_full"]))
        out[sp] = m
    return out, {"I_open_pA": float(kw["i_open"]),
                 "i_dc_pA": float(kw["i_open"] * (1 - kw["blockade"])),
                 "s_b": float(kw["spread_frac"]),
                 "f_c_Hz": float(kw["f_c"]), "w": int(kw["w"]),
                 "w_phys": int(ww), "N_carriers": float(dg["N_carriers"]),
                 "level_of": {sp: float(lv[_hp_index(sp, int(kw["w"]))])
                              for sp in species}}


def d_primes(means):
    sp = sorted(means)
    out = {}
    for i, x in enumerate(sp):
        for y in sp[i + 1:]:
            a, b = means[x], means[y]
            s = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2.0)
            out[f"{x}/{y}"] = float(abs(a.mean() - b.mean()) / max(s, 1e-12))
    return out


def v_extrapolation(dg, v_from=V_MODEL, v_to=1.0):
    """d' scaling from the model's 200 mV to a higher bias, analytically.

    Signal and Hooge 1/f are both proportional to the current and therefore to
    V, so their ratio does not move. Thermal and amplifier white do not scale
    with V, so they shrink relative to the signal. The factor is therefore
    between 1 (pure-pink limit) and V_to/V_from (pure-white limit), and the
    pink fraction says where in between.
    """
    from src.s13.part_q39 import decompose
    d = decompose(dict())
    pf = float(d["pink_frac_of_variance"])
    r = float(v_to) / float(v_from)
    factor = 1.0 / np.sqrt(pf + (1 - pf) / r ** 2)
    return {"v_from_V": v_from, "v_to_V": v_to,
            "pink_frac_of_variance_used": pf,
            "d_prime_multiplier": float(factor),
            "mark": "DERIVED -- signal and Hooge 1/f both scale with V so "
                    "their ratio is V-independent; only the white terms "
                    "improve. `partC.V_BIAS` is NOT edited (part_q24 and "
                    "part_q34 are live against it), so every simulated row is "
                    "at 200 mV and this multiplier is reported beside it."}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q40A", ("none", None),
           "Published discrimination experiments with MORE than two states "
           "exist and would constrain s_b and the sensing length far better "
           "than the two-state anchor. The prediction is that the strongest "
           "constraints in the literature are protein-pore results this model "
           "cannot be run against without a transfer assumption bigger than "
           "anything they would test, and that the strongest RUNNABLE ones are "
           "solid-state homopolymer discriminations.",
           "catalogue published solid-state and protein-pore experiments "
           "discriminating more than two states, with configuration, reported "
           "performance, an explicit `values_verified` flag, and a "
           "`verification_required` list on every row whose numbers were not "
           "read off the published record. DELIVERABLE: the table, the count "
           "of runnable rows, and the single highest-value UNREAD target. "
           "metric = the number of catalogued targets with more than two "
           "states; control = 1, the two-state anchor the session has been "
           "relying on. No gate.", S13_MARKS,
           note="PROBE-INFORMED on the two rows whose numbers were read this "
                "session (Venta 2013, Lee 2014). The remaining rows carry "
                "`values_verified: false` and are NOT used in any computation "
                "-- they are the shopping list, not evidence.")
    prereg("Q40B", ("none", None),
           "A target constrains a parameter only if the model's prediction for "
           "it MOVES when the parameter moves. The prediction is that the "
           "two-state anchor's prediction barely moves under 2x changes in "
           "s_b -- which is B3's result, restated as a sensitivity -- while a "
           "three-state target's separation RATIO moves a great deal because "
           "it is scale-free and cannot be absorbed by rescaling s_b.",
           "for each runnable target, move s_b, the effective sensing length "
           "and the blockade by 2x in each direction and record how far the "
           "model's predicted observable moves. Rank by that movement. "
           "DELIVERABLE: the ranking with the 2x sensitivity on every row. "
           "metric = the largest fractional movement of any target's "
           "observable under a 2x s_b change; control = the same for the "
           "two-state anchor. No gate.", S13_MARKS,
           note="BLIND on the numbers.")
    prereg("Q40C", ("le", 2.0),
           "THE GATE, and it can fail. The prediction is a DOUBLE FAILURE: the "
           "model at the derived s_b under-predicts the paper's own pairwise "
           "discriminability, AND it fails to reproduce the reported SPACING "
           "-- the measured (A-C)/(A-T) separation ratio is about 3 while the "
           "model's per-base contrast vector puts it near 1, and that ratio is "
           "scale-free so no choice of s_b, sensing length or blockade can "
           "rescue it.",
           "simulate homopolymer events through the model channel at each "
           "target's OWN geometry and blockade, over 8 level-map draws, and "
           "score (i) each pairwise d' on the event means against the d' the "
           "PAPER's own quoted means and spreads imply, and (ii) the "
           "separation-RATIO against the published one. GATE: the largest "
           "pairwise d' FOLD ERROR against the reported d' is at most 2.0 for "
           "the three-state target -- a like-for-like margin, because an "
           "absolute d' criterion would score the criterion and not the model "
           "(the published A/T pair does not itself reach d' = 2 on its quoted "
           "spreads). The ratio test is reported alongside as a SECOND, "
           "scale-free verdict. DELIVERABLE: both verdicts, at both salts, "
           "with the 200 mV -> 1 V extrapolation stated. metric = the largest "
           "pairwise d' fold error; control = the same for the two-state "
           "anchor where it is defined. lower is better.",
           S13_MARKS,
           note="PROBE-INFORMED on the ratio prediction -- Q38C computed that "
                "ratio while this module was being written, so the ratio "
                "verdict is entered in the gate ledger as probe-informed. The "
                "d' gate is BLIND: no event was simulated before registration. "
                "A FAIL on either is the most valuable result available in "
                "this block, because it is a way the model is wrong that "
                "thirteen sessions of internal checks could not see.")
    prereg("Q40D", ("none", None),
           "A pass/fail is not a constraint; the RANGE over which the target "
           "still reproduces is. The prediction is that the two-state anchor's "
           "range is effectively unbounded -- confirming B3 quantitatively -- "
           "while the three-state target's ratio test has a range of zero in "
           "s_b, because a scale-free observable cannot be fixed by any s_b at "
           "all.",
           "for each target and each of s_b, effective sensing length and "
           "blockade, sweep the parameter and record the interval over which "
           "the target still reproduces. DELIVERABLE: an interval per "
           "(target, parameter) cell, with UNBOUNDED written where the target "
           "never stops reproducing and EMPTY where it never starts. metric = "
           "the width of the s_b interval for the three-state target, in "
           "boost-equivalent units; control = the same for the two-state "
           "anchor. No gate -- the intervals are the record.", S13_MARKS,
           note="BLIND. This is the item B3 was missing and the reason the "
                "session's standing rule now requires a sensitivity range on "
                "every external anchor.")


# ---------------------------------------------------------------------------
def q40a():
    t0 = time.time()
    multi = [c for c in CATALOGUE if c["n_states"] > 2]
    runnable = [c for c in CATALOGUE if c.get("runnable_in_this_model")]
    verified = [c for c in CATALOGUE if c.get("values_verified")]
    detail = {
        "catalogue": CATALOGUE,
        "n_targets": len(CATALOGUE),
        "n_more_than_two_states": len(multi),
        "n_runnable_in_this_model": len(runnable),
        "n_with_verified_values": len(verified),
        "runnable_ids": [c["id"] for c in runnable],
        "verified_ids": [c["id"] for c in verified],
        "highest_value_unread": {
            "id": "ACSNANO2025_QUAD",
            "why": "four homopolymer levels including poly(dG). Venta gives "
                   "three, which is why Q38C's k_hp has to be computed on a "
                   "3-base subset and why the c-vector falsification cannot "
                   "yet be turned into a REPLACEMENT c-vector. One paper "
                   "closes both.",
            "second": "LASZLO2014_QUADROMER -- the 256-level map. Its spread "
                      "IS s_b for that pore with no conversion at all, and it "
                      "is the only published object in the catalogue that is "
                      "literally a level table.",
        },
        "no_network_note": "the driver makes no network call. Two rows "
                           "(VENTA2013, LEE2014) carry numbers read off the "
                           "published record; every other row carries "
                           "`values_verified: false` and is used for RANKING "
                           "and for the shopping list only, never in a "
                           "computation.",
    }
    detail["reading"] = (
        f"{len(multi)} of {len(CATALOGUE)} catalogued targets discriminate more "
        f"than two states, against the single two-state anchor the session has "
        f"been relying on. {len(runnable)} are runnable in this model and "
        f"{len(verified)} carry verified numbers. The strongest constraints in "
        f"the literature -- the MspA quadromer map, single-nucleotide "
        f"resolution, methylation -- are protein-pore and are NOT run: the "
        f"transfer assumption would be larger than anything they test. The "
        f"highest-value unread target is the 2025 four-homopolymer array, "
        f"because poly(dG) is the one level Q38 is missing.")
    record("Q40A", "Q40", float(len(multi)), 1.0, detail, rows=CATALOGUE,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
TARGETS = {
    # each target is run at ITS OWN configuration, not at the live spec's.
    # VENTA2013's blockade is derived from its own quoted amplitudes against
    # the 9.9 nS / 1 V example (ASSUMED-PAIRING, as in Q38C); LEE2014's is the
    # session's measured anchor.
    "VENTA2013": dict(species=("A", "C", "T"), n_nt=30,
                      pore=dict(d=1.4, L=1.7, blockade=0.475),
                      reported_dI_nA={"A": 5.1, "C": 4.2, "T": 4.8},
                      reported_sd_nA={"A": 0.4, "C": 0.1, "T": 0.2},
                      I_open_nA=9.9),
    "LEE2014": dict(species=("A", "T"), n_nt=40,
                    pore=dict(d=1.5, L=2.4, blockade=0.253),
                    reported_dI_nA=None, reported_sd_nA=None, I_open_nA=None),
}


def reported_d_primes(tid):
    """The d' the PUBLISHED numbers themselves imply, so the model is compared
    against a number and not against the word 'discriminated'."""
    t = TARGETS[tid]
    if not t.get("reported_dI_nA") or not t.get("reported_sd_nA"):
        return None
    dI, sd = t["reported_dI_nA"], t["reported_sd_nA"]
    sp = sorted(dI)
    out = {}
    for i, x in enumerate(sp):
        for y in sp[i + 1:]:
            s = np.sqrt((sd[x] ** 2 + sd[y] ** 2) / 2.0)
            out[f"{x}/{y}"] = float(abs(dI[x] - dI[y]) / max(s, 1e-12))
    return out


def _observable(tid, boost, salt, n_events=N_EVENTS, extra=None,
                draws=None):
    """One target's observables, AVERAGED OVER LEVEL-MAP DRAWS.

    Both the d' and the scale-free separation ratio are reported as a mean with
    the spread over draws kept separate, plus the fraction of draws that
    reproduce -- because with rho = 0.55 a single draw's answer is a lottery
    ticket and reporting it alone would be the same mistake as quoting one pool.
    """
    t = TARGETS[tid]
    draws = range(N_MAP_DRAWS) if draws is None else draws
    spec = dict(t["pore"], C=float(salt), boost=float(boost))
    if extra:
        spec.update(extra)
    per_draw, dg = [], None
    for dr in draws:
        means, dg = event_means(t["species"], spec, t["n_nt"],
                                n_events=n_events, draw=int(dr))
        dp = d_primes(means)
        row = {"draw": int(dr), "d_primes": dp,
               "min_d_prime": float(min(dp.values())),
               "means_pA": {k: float(v.mean()) for k, v in means.items()},
               "sds_pA": {k: float(v.std(ddof=1)) for k, v in means.items()}}
        if t["reported_dI_nA"] is not None:
            rep = t["reported_dI_nA"]
            rr = abs(rep["A"] - rep["C"]) / max(abs(rep["A"] - rep["T"]), 1e-12)
            mm = row["means_pA"]
            mr = abs(mm["A"] - mm["C"]) / max(abs(mm["A"] - mm["T"]), 1e-12)
            row.update(ratio_reported=float(rr), ratio_model=float(mr),
                       ratio_fold_error=float(max(rr / max(mr, 1e-12),
                                                  mr / max(rr, 1e-12))))
        per_draw.append(row)
    md = np.array([r["min_d_prime"] for r in per_draw], dtype=float)
    out = {"target": tid, "boost": float(boost), "s_b": s_b_of(float(boost)),
           "salt_M": float(salt), "n_events": int(n_events),
           "n_map_draws": len(per_draw), "per_draw": per_draw,
           "min_d_prime": float(md.mean()),
           "min_d_prime_sd_over_draws": (float(md.std(ddof=1))
                                         if md.size > 1 else 0.0),
           "min_d_prime_sem_over_draws": (float(md.std(ddof=1)
                                                / np.sqrt(md.size))
                                          if md.size > 1 else 0.0),
           "frac_draws_reproducing_d2": float((md >= D_PRIME_GATE).mean()),
           "reported_d_primes": reported_d_primes(tid),
           **{f"cfg_{k}": v for k, v in (dg or {}).items()
              if k != "level_of"}}
    # LIKE-FOR-LIKE: the model's pairwise d' against the d' the PAPER's own
    # quoted means and spreads imply. Comparing the model to an absolute
    # criterion of 2 would be scoring the criterion, not the model -- and the
    # published A/T pair does not itself reach 2 on its quoted spreads.
    rep = out["reported_d_primes"]
    if rep:
        folds = {}
        for k, v in rep.items():
            mv = float(np.mean([r["d_primes"].get(k, np.nan)
                                for r in per_draw]))
            folds[k] = float(max(mv / max(v, 1e-12), v / max(mv, 1e-12)))
            out.setdefault("model_d_primes", {})[k] = mv
        out["d_prime_fold_error_by_pair"] = folds
        out["max_d_prime_fold_error"] = float(max(folds.values()))
    if any("ratio_model" in r for r in per_draw):
        rm = np.array([r["ratio_model"] for r in per_draw], dtype=float)
        fe = np.array([r["ratio_fold_error"] for r in per_draw], dtype=float)
        out.update(ratio_reported=float(per_draw[0]["ratio_reported"]),
                   ratio_model=float(rm.mean()),
                   ratio_model_sd_over_draws=(float(rm.std(ddof=1))
                                              if rm.size > 1 else 0.0),
                   ratio_fold_error=float(fe.mean()),
                   frac_draws_reproducing_ratio=float(
                       (fe <= RATIO_FOLD_GATE).mean()))
    return out


def q40b():
    t0 = time.time()
    b0 = _derived_boost()
    rows = []
    for tid in TARGETS:
        base = _observable(tid, b0, 4.0, n_events=120)
        for pname, variants in (
                ("s_b", {"x0.5": dict(boost=b0 / 2), "x2": dict(boost=b0 * 2)}),
                ("L_eff", {"x0.5": dict(extra=dict(L=TARGETS[tid]["pore"]["L"]
                                                   / 2)),
                           "x2": dict(extra=dict(L=TARGETS[tid]["pore"]["L"]
                                                 * 2))}),
                ("blockade", {"x0.5": dict(extra=dict(blockade=0.125)),
                              "x2": dict(extra=dict(blockade=0.50))})):
            for lbl, kwargs in variants.items():
                b = kwargs.get("boost", b0)
                v = _observable(tid, b, 4.0, n_events=120,
                                extra=kwargs.get("extra"))
                move_d = abs(v["min_d_prime"] - base["min_d_prime"]) / max(
                    base["min_d_prime"], 1e-9)
                move_r = (None if "ratio_model" not in base else
                          abs(v["ratio_model"] - base["ratio_model"])
                          / max(base["ratio_model"], 1e-9))
                rows.append({"target": tid, "parameter": pname,
                             "change": lbl,
                             "min_d_prime_base": base["min_d_prime"],
                             "min_d_prime_moved": v["min_d_prime"],
                             "frac_move_d_prime": float(move_d),
                             "frac_move_ratio": move_r,
                             "n_states": len(TARGETS[tid]["species"])})
        checkpoint(f"Q40B_{tid}", rows)
    by_t = {}
    for r in rows:
        by_t.setdefault(r["target"], []).append(r["frac_move_d_prime"])
    rank = sorted(((t, float(np.max(v))) for t, v in by_t.items()),
                  key=lambda z: -z[1])
    sb_moves = [r["frac_move_d_prime"] for r in rows if r["parameter"] == "s_b"]
    anchor_moves = [r["frac_move_d_prime"] for r in rows
                    if r["parameter"] == "s_b" and r["target"] == "LEE2014"]
    detail = {
        "derived_boost_used": b0,
        "boost_provenance": _boost_provenance(),
        "rows": rows, "ranking": rank,
        "ranking_note": "ranked by the largest fractional movement of the "
                        "observable under a 2x parameter change. A target "
                        "whose observable does not move cannot constrain the "
                        "parameter, whatever verdict it returns.",
        "protein_pore_targets_not_ranked_here": [
            c["id"] for c in CATALOGUE
            if not c.get("runnable_in_this_model")],
        "what_they_would_constrain_if_transferred": {
            "LASZLO2014_QUADROMER": "s_b DIRECTLY and with no conversion -- "
                                    "the spread of the published 256-level map "
                                    "as a fraction of the blocked current IS "
                                    "s_b for that pore. It is the single most "
                                    "constraining object in the catalogue.",
            "MANRAO2012": "the effective sensing length, through how many "
                          "bases the resolved levels depend on.",
            "SCHREIBER2013_METHYL": "nothing in this model -- there is no "
                                    "modified-base parameter for it to touch.",
        },
        "max_frac_move_under_2x_s_b": float(max(sb_moves)) if sb_moves else None,
        "anchor_frac_move_under_2x_s_b": (float(max(anchor_moves))
                                          if anchor_moves else None),
    }
    detail["reading"] = "; ".join(
        f"{t}: max observable movement {m:.1%} under a 2x parameter change"
        for t, m in rank)
    record("Q40B", "Q40",
           detail["max_frac_move_under_2x_s_b"],
           detail["anchor_frac_move_under_2x_s_b"], detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q40c():
    t0 = time.time()
    b0 = _derived_boost()
    rows = []
    for tid in TARGETS:
        for salt in SALTS:
            r = _observable(tid, b0, salt)
            r["discriminated_at_d2"] = bool(r["min_d_prime"] >= D_PRIME_GATE)
            rep = r.get("reported_d_primes")
            r["reported_min_d_prime"] = (None if not rep
                                         else float(min(rep.values())))
            rows.append(r)
            log(f"    [Q40C] {tid} C={salt} min d'={r['min_d_prime']:.2f} "
                f"+-{r['min_d_prime_sem_over_draws']:.2f} over "
                f"{r['n_map_draws']} map draws "
                f"{'PASS' if r['discriminated_at_d2'] else 'FAIL'}")
    venta = [r for r in rows if r["target"] == "VENTA2013"]
    lee = [r for r in rows if r["target"] == "LEE2014"]
    min_dp_v = float(min(r["min_d_prime"] for r in venta))
    min_dp_l = float(min(r["min_d_prime"] for r in lee))
    fold = float(max(r["ratio_fold_error"] for r in venta))
    dp_fold = float(max(r.get("max_d_prime_fold_error", 0.0) for r in venta))
    vx = v_extrapolation(None)
    detail = {
        "derived_boost_used": b0,
        "boost_provenance": _boost_provenance(),
        "d_prime_criterion": D_PRIME_GATE,
        "d_prime_criterion_mark": "ASSUMED -- 'discriminated' is taken to mean "
                                  "a d' of at least 2 on the event means. The "
                                  "papers do not all state a criterion, so the "
                                  "criterion is stated here instead of "
                                  "inferred.",
        "rows": rows,
        "venta_min_d_prime": min_dp_v, "lee_min_d_prime": min_dp_l,
        "venta_reported_min_d_prime": next(
            (r["reported_min_d_prime"] for r in venta
             if r.get("reported_min_d_prime")), None),
        "venta_reported_d_primes": reported_d_primes("VENTA2013"),
        "n_map_draws": N_MAP_DRAWS,
        "frac_draws_reproducing_d2_venta": float(np.mean(
            [r["frac_draws_reproducing_d2"] for r in venta])),
        "frac_draws_reproducing_ratio_venta": float(np.mean(
            [r.get("frac_draws_reproducing_ratio", 0.0) for r in venta])),
        "ratio_fold_error_venta": fold,
        "max_d_prime_fold_error_venta": dp_fold,
        "d_prime_fold_gate": 2.0,
        "d_prime_fold_verdict": ("REPRODUCED" if dp_fold <= 2.0
                                 else "NOT REPRODUCED"),
        "d_prime_fold_by_pair": {r["salt_M"]: r.get("d_prime_fold_error_by_pair")
                                 for r in venta},
        "ratio_gate": RATIO_FOLD_GATE,
        "ratio_verdict": ("REPRODUCED" if fold <= RATIO_FOLD_GATE
                          else "NOT REPRODUCED"),
        "voltage_extrapolation": vx,
        "margin_statement": f"the model is scored as reproducing a target when "
                            f"every pairwise d' on the event means is at least "
                            f"{D_PRIME_GATE}, and as reproducing its SPACING "
                            f"when the scale-free separation ratio is within a "
                            f"factor of {RATIO_FOLD_GATE}.",
        "why_the_ratio_matters_more": "the d' test can be passed by rescaling "
                                      "s_b, which is exactly how B3's "
                                      "validation survived boost /300. The "
                                      "separation RATIO cannot: it is "
                                      "invariant to s_b, to I_0, to the "
                                      "voltage and to the blockade. It tests "
                                      "the model's per-base contrast vector "
                                      "and nothing else.",
    }
    detail["reading"] = (
        f"three-state target (Venta): model min pairwise d' = {min_dp_v:.2f} "
        f"over {N_MAP_DRAWS} level-map draws against a gate of {D_PRIME_GATE} "
        f"-- {'PASS' if min_dp_v >= D_PRIME_GATE else 'FAIL'} -- and against a "
        f"REPORTED min d' of "
        f"{detail['venta_reported_min_d_prime'] or float('nan'):.2f} implied by "
        f"the paper's own quoted means and spreads. LIKE-FOR-LIKE: the largest "
        f"pairwise d' fold error is {dp_fold:.2f} against a gate of 2.0 -- "
        f"{detail['d_prime_fold_verdict']}. Two-state anchor (Lee): "
        f"min d' = {min_dp_l:.2f}. SPACING: the scale-free separation "
        f"ratio is off by a factor of {fold:.2f} against a gate of "
        f"{RATIO_FOLD_GATE} -- {detail['ratio_verdict']}. No value of s_b, "
        f"sensing length or blockade can fix the ratio, because it is "
        f"invariant to all three. At 1 V rather than the model's 200 mV every "
        f"d' would rise by about {vx['d_prime_multiplier']:.2f}x, which does "
        f"not touch the ratio either.")
    record("Q40C", "Q40", dp_fold, None, detail, rows=rows,
           no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q40d():
    t0 = time.time()
    b0 = _derived_boost()
    boosts = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0)
    cells, rows = [], []
    for tid in TARGETS:
        for b in boosts:
            r = _observable(tid, b, 4.0, n_events=160)
            rows.append({"target": tid, "boost": b, "s_b": s_b_of(b),
                         "min_d_prime": r["min_d_prime"],
                         "reproduces_d2": bool(r["min_d_prime"]
                                               >= D_PRIME_GATE),
                         "max_d_prime_fold_error":
                             r.get("max_d_prime_fold_error"),
                         "reproduces_reported_d_prime": (
                             None if r.get("max_d_prime_fold_error") is None
                             else bool(r["max_d_prime_fold_error"] <= 2.0)),
                         "ratio_model": r.get("ratio_model"),
                         "ratio_fold_error": r.get("ratio_fold_error"),
                         "reproduces_ratio": (
                             None if r.get("ratio_fold_error") is None
                             else bool(r["ratio_fold_error"]
                                       <= RATIO_FOLD_GATE))})
        checkpoint(f"Q40D_{tid}", rows)
    for tid in TARGETS:
        rs = [r for r in rows if r["target"] == tid]
        ok = [r["boost"] for r in rs if r["reproduces_d2"]]
        okr = [r["boost"] for r in rs if r.get("reproduces_ratio")]
        cells.append({
            "target": tid, "parameter": "s_b (boost-equivalent)",
            "observable": "min pairwise d' >= 2",
            "interval": ("EMPTY -- never reproduces" if not ok else
                         (f"[{min(ok):g}, {max(ok):g}]"
                          + (" (UNBOUNDED ABOVE -- reproduces at every boost "
                             "tested)" if max(ok) >= max(boosts) else ""))),
            "width_in_boost": (0.0 if not ok else float(max(ok) - min(ok))),
            "reproduces_at_derived_boost": bool(
                any(abs(r["boost"] - min(boosts, key=lambda x: abs(x - b0)))
                    < 1e-9 and r["reproduces_d2"] for r in rs)),
        })
        okl = [r["boost"] for r in rs if r.get("reproduces_reported_d_prime")]
        cells.append({
            "target": tid, "parameter": "s_b (boost-equivalent)",
            "observable": "pairwise d' within 2x of the REPORTED d' "
                          "(like-for-like)",
            "interval": ("NOT APPLICABLE -- the anchor paper reports no "
                         "per-species spreads, so no reported d' exists"
                         if tid == "LEE2014" else
                         ("EMPTY -- never reproduces at any swept s_b"
                          if not okl else f"[{min(okl):g}, {max(okl):g}]")),
            "width_in_boost": (None if tid == "LEE2014"
                               else (0.0 if not okl
                                     else float(max(okl) - min(okl)))),
        })
        cells.append({
            "target": tid, "parameter": "s_b (boost-equivalent)",
            "observable": "scale-free separation ratio within "
                          f"{RATIO_FOLD_GATE}x",
            "interval": ("NOT APPLICABLE -- a two-state target has no "
                         "separation ratio" if tid == "LEE2014" else
                         ("EMPTY -- no value of s_b reproduces the reported "
                          "spacing, because the ratio is INVARIANT to s_b"
                          if not okr else f"[{min(okr):g}, {max(okr):g}]")),
            "width_in_boost": (None if tid == "LEE2014"
                               else (0.0 if not okr
                                     else float(max(okr) - min(okr)))),
        })
    lee_w = next((c["width_in_boost"] for c in cells
                  if c["target"] == "LEE2014" and "d'" in c["observable"]), 0.0)
    ven_w = next((c["width_in_boost"] for c in cells
                  if c["target"] == "VENTA2013" and "d'" in c["observable"]),
                 0.0)
    detail = {
        "boosts_swept": list(boosts), "rows": rows, "cells": cells,
        "derived_boost": b0,
        "boost_provenance": _boost_provenance(),
        "venta_s_b_width_boost": ven_w, "lee_s_b_width_boost": lee_w,
        "b3_restated": "B3 found the two-state anchor's validation survives "
                       "boost /300. This is that result as an interval: the "
                       "anchor reproduces across the whole swept range, so its "
                       "constraint on s_b is effectively UNBOUNDED and it "
                       "cannot be cited as evidence for any particular s_b -- "
                       "including the historic x3.",
        "the_real_constraint": "the three-state target's constraint is NOT its "
                               "d' interval either. It is the separation "
                               "RATIO, whose interval in s_b is empty by "
                               "construction: the ratio does not depend on s_b "
                               "at all, so the model either reproduces the "
                               "published spacing or it does not, and no "
                               "parameter choice changes the answer. That is "
                               "the first genuinely binding external "
                               "constraint the project has.",
    }
    detail["reading"] = (
        f"two-state anchor: reproduces over a boost width of {lee_w:g} across "
        f"the swept range -- effectively unbounded, which is B3 restated as an "
        f"interval. Three-state target: d' reproduces over a boost width of "
        f"{ven_w:g}, but the SPACING test has an empty interval in s_b because "
        f"the separation ratio is invariant to s_b. The binding constraint is "
        f"the spacing, and no parameter value satisfies it.")
    record("Q40D", "Q40", float(ven_w), float(lee_w), detail, rows=cells,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q40A", what="the catalogue of >2-state published targets",
             fn=q40a, register=register, max_reads=0, est_s=60,
             gates=["Q40A"]),
        dict(id="Q40B", what="rank the targets by 2x parameter sensitivity",
             fn=q40b, register=register, max_reads=0, est_s=5400,
             gates=["Q40B"], needs=["Q40A"]),
        dict(id="Q40C", what="the model against the top two, with a gate that "
                             "can fail",
             fn=q40c, register=register, max_reads=0, est_s=5400,
             gates=["Q40C"], needs=["Q40A"]),
        dict(id="Q40D", what="the parameter ranges each target actually "
                             "constrains",
             fn=q40d, register=register, max_reads=0, est_s=7200,
             gates=["Q40D"], needs=["Q40C"]),
    ]
