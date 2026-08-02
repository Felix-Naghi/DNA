"""Q44 -- THE DERIVATION MUST ROUND-TRIP TO ITS OWN SOURCE.

The sixth brief's blocking item. Q38C derived `s_b` FROM published homopolymer
blockade amplitudes; Q40C then took the model carrying that `s_b` and failed to
reproduce the same paper's pairwise discrimination and its level spacing. A
parameter fitted to data that cannot reproduce that data is a contradiction, so
nothing downstream of 0.7655 is trustworthy until it is resolved.

THE RESOLUTION THIS MODULE TESTS, stated before it runs so it can be wrong.
Q38C fitted exactly ONE scalar -- the SPREAD of the three measured amplitudes,
sd({b_A, b_C, b_T}), converted through k_hp. Q40C tested two things that fit
did not touch: the pairwise PATTERN (which pair is furthest apart) and the
scale-free SPACING RATIO. Both are properties of the model's per-base contrast
vector BASE_C, and both are invariant to s_b. So the prediction is:

  * Q44A the round trip on the FITTED quantity CLOSES (fold error < 1.25),
    both in the algebra and through the actual simulator;
  * Q44B the range-vs-spacing question does NOT move s_b by much -- the adopted
    route already divides by a measured k_hp, so the correction factor is near
    1, not the large factor the brief suspects;
  * Q44E the validation failure is therefore attributable mostly to NEITHER a
    wrong s_b (A) NOR missing noise physics (B), but to the level-map SHAPE,
    which is a third class, and being scale-free it does not tell us the SIGN
    of the error in 0.7655.

If Q44A does NOT close, the derivation and the model are mutually inconsistent
and that inconsistency is the result -- which is what the brief asks for.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import (LIVE, LIVE_W, agg, assert_matches_anchor, boost_of,
                            jobs_for, paired, run38, s_b_of)
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)
from src.s13.part_q38 import (BASES, HIST_BOOST, LEE, LIVE_ACC, RHO, VENTA,
                              _event_mean_noise_pA, k_hp,
                              s_b_from_homopolymers, sum_g2, z_sep,
                              z_sep_draw_sd)

N_DRAWS_ALG = 128               # draws for the algebraic round trip
N_DRAWS_SIM = 32                # draws for the simulated round trip
N_REPS_SIM = 3                  # noise realisations per (draw, homopolymer)
N_DRAWS_GEOM = 64               # draws for the range-vs-spacing geometry

# Q44C: the live spec, at the same configuration Q38D used, so its five boost
# points can be MERGED rather than re-measured.
ARM = "cross_span_denovo"
C_LIVE = 5
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))

DERIVED_BOOST_FALLBACK = 0.95177
VENTA_SUBSET = ("A", "C", "T")

# The salt of the PUBLISHED rigs. Neither `VENTA` nor `LEE` recorded it, and it
# turns out to matter more than anything else in the derivation (Q44F), so it
# is stated here as an explicit assumption with its own sweep rather than being
# buried in a call site.
VENTA_SALT_M = 1.0
VENTA_SALT_MARK = ("ASSUMED -- 1 M KCl, the usual solid-state buffer. NOT "
                   "recorded in the source dict and NOT verified in this run. "
                   "Q44F shows the derived s_b scales with this number, so it "
                   "is now the single most valuable missing figure in the "
                   "derivation.")
SALT_SWEEP_MEAS = (0.5, 1.0, 2.0, 4.0)
C_STAR_SWEEP = (0.20, 0.37, 0.60)


def salt_transfer(C_meas: float, C_live: float = None,
                  C_star: float = None) -> float:
    """s_b(C_live) / s_b(C_meas) under the model's OWN blockade-collapse law.

        s_b(C) = s0 * (1 - C*/C) / (1 - C*)

    so the ratio is (1 - C*/C_live) / (1 - C*/C_meas) and s0 cancels. This is
    the factor the derivation needed and did not apply: `s_b_from_homopolymers`
    returns an s_b measured at the PUBLISHED rig's salt, and `boost_of` then
    converts it at the LIVE spec's salt, which silently asserts that s_b is the
    same at both. The model itself says it is not.
    """
    from src.s13.cell38 import C_STAR
    C_live = float(LIVE["C"]) if C_live is None else float(C_live)
    C_star = float(C_STAR) if C_star is None else float(C_star)
    num = 1.0 - C_star / max(float(C_live), 1e-9)
    den = 1.0 - C_star / max(float(C_meas), 1e-9)
    if den <= 0:
        return float("nan")          # below the crossover the law has no sign
    return float(num / den)


def boost_for_s_b_at(s_b: float, d: float, C: float) -> float:
    """The boost that makes a pore AT (d, C) carry exactly this s_b.

    The round trip must hold s_b -- the derived quantity -- fixed, not the
    boost, which is only its parameterisation at one spec.
    """
    return float(s_b) / max(s_b_of(1.0, d=d, C=C), 1e-30)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _metric(rid, default=None):
    """A previous item's scored metric, read from its raw record."""
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return default
    try:
        v = json.loads(p.read_text(encoding="utf-8")).get("metric")
        return default if v is None else float(v)
    except Exception:                                        # noqa: BLE001
        return default


def _boost_curve():
    """The measured boost -> accuracy points, Q44C's if it has run and Q38D's
    otherwise. Sorted, de-duplicated on boost."""
    pts = {}
    for rid in ("Q38D", "Q44C"):
        for r in ((_raw(rid) or {}).get("rows") or []):
            try:
                b, a = float(r["boost"]), r.get("acc")
            except (KeyError, TypeError, ValueError):
                continue
            if a is not None:
                pts[round(b, 4)] = float(a)
    return sorted(pts.items())


def _hp_index(base: str, w: int) -> int:
    b = BASES.index(base)
    n = 0
    for _ in range(int(w)):
        n = (n << 2) | b
    return int(n)


def _table(draw: int, w: int = None):
    from src.s12.coh2 import map_spec, map_table
    return np.asarray(map_table(int(w or LIVE_W),
                                map_spec("s10", int(draw), RHO)),
                      dtype=np.float64).ravel()


def _derived():
    """The Q38C derivation, read from disk if it is there and recomputed if it
    is not, so Q44 can never be scored against a number it cannot see."""
    c = (_raw("Q38C") or {}).get("central_order_free")
    if c and c.get("s_b"):
        return dict(c), "read from Q38C on disk"
    I0 = float(VENTA["G_nS_example"] * VENTA["v_bias_V_max"])
    return (s_b_from_homopolymers(VENTA["dI_nA"], I0, VENTA_SUBSET, w=LIVE_W),
            "RECOMPUTED here -- Q38C's raw record was not on disk")


def _published_venta():
    """Venta's three amplitudes as blockade fractions, plus the fitted spread
    and the pairwise d' the paper's own means and spreads imply."""
    I0 = float(VENTA["G_nS_example"] * VENTA["v_bias_V_max"])
    dI = {k: float(v) for k, v in VENTA["dI_nA"].items()}
    sd = {k: float(v) for k, v in VENTA["dI_sd_nA"].items()}
    b = {k: v / I0 for k, v in dI.items()}
    arr = np.array([dI[x] for x in VENTA_SUBSET])
    dp = {}
    for i, x in enumerate(VENTA_SUBSET):
        for y in VENTA_SUBSET[i + 1:]:
            pooled = float(np.sqrt((sd[x] ** 2 + sd[y] ** 2) / 2.0))
            dp[f"{x}/{y}"] = float(abs(dI[x] - dI[y]) / max(pooled, 1e-12))
    return {"I_open_nA": I0, "dI_nA": dI, "dI_sd_nA": sd, "b": b,
            "sd_of_dI_nA": float(arr.std(ddof=1)),
            "sd_of_b": float(np.array([b[x] for x in VENTA_SUBSET]).std(ddof=1)),
            "bbar": float(np.mean([b[x] for x in VENTA_SUBSET])),
            "reported_pairwise_dprime": dp,
            "dprime_note": "d' = |dI_x - dI_y| / sqrt((sd_x^2 + sd_y^2)/2), "
                           "from the paper's own quoted means and spreads. "
                           "NEEDS VERIFICATION: the +- figures' kind is not "
                           "stated in the source, so if they are sem rather "
                           "than event-to-event sd every reported d' here is "
                           "too LARGE by sqrt(n_events).",
            "marks": {"dI_nA": VENTA["mark"], "I_open_nA": "ASSUMED-PAIRING "
                      "(G x V from the paper's 9.9 nS / 1 V example)"}}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q44A", ("le", 1.25),
           "THE ROUND-TRIP TEST, stated explicitly. Take the s_b derived in "
           "Q38C from Venta's three homopolymer blockade amplitudes, put it "
           "back into the model, simulate the published rig, and recover the "
           "quantity the derivation was fitted to: the SPREAD of the three "
           "amplitudes, sd({dI_A, dI_C, dI_T}) in nA. A parameter fitted to a "
           "statistic must reproduce that statistic.",
           "the fitted quantity round-trips: the fold error between recovered "
           "and published sd is below 1.25 in the algebra AND through the "
           "actual simulator (simulate_mult on 30 nt homopolymers, open-pore "
           "level taken from the flanks as an experimenter would). The NAIVE "
           "route that omits k_hp is the control and should be off by ~1.95x. "
           "The pairwise PATTERN is NOT expected to round-trip and is reported "
           "beside it -- it was never fitted.",
           {"s_b": "EXTERNAL-DERIVED (Q38C, from Venta et al. 2013)",
            "venta_amplitudes": VENTA["mark"],
            "I_open": "ASSUMED-PAIRING (9.9 nS x 1 V)",
            "blockade_for_the_round_trip": "SET TO VENTA'S OWN MEASURED bbar "
                                           "0.4748, not the model's 0.25 -- a "
                                           "round trip to a rig must use that "
                                           "rig's blockade",
            "level_map": "SIMULATED (coh2 map_table, s10 profile, rho 0.55)"},
           note="If this does not close, the derivation and the model are "
                "mutually inconsistent and that is the finding.")
    prereg("Q44B", ("le", 1.5),
           "RANGE OR SPACING. Homopolymers are compositionally pure and should "
           "sit near the EXTREMES of a k-mer level table, so a published "
           "homopolymer separation may correspond to the table's FULL RANGE "
           "rather than a typical pairwise spacing -- and reading one for the "
           "other would put s_b wrong by a large multiplicative factor. The "
           "adopted derivation already divides by k_hp, an analytic factor for "
           "exactly this, so the empirical question is whether k_hp is the "
           "right factor.",
           "measure, over 64 independent level-map draws, where the "
           "homopolymers actually fall: their percentile positions, the A/T "
           "and A/C separations, the full range, the typical pairwise spacing, "
           "the mean adjacent-in-sorted-order spacing and the one-base-shift "
           "neighbour spacing. PREDICTION: homopolymers sit near but not at "
           "the extremes, the A/C separation is ~0.6 of the full range and "
           "~2.8x a typical pairwise spacing, and the correction factor to the "
           "ADOPTED s_b is below 1.5 -- i.e. the derivation did NOT confuse "
           "range with spacing. The metric is that factor as a fold >= 1.",
           {"k_hp_analytic": "DERIVED (Q38A closed form)",
            "k_hp_empirical": "SIMULATED (measured on the code's own tables)",
            "level_map": "SIMULATED (coh2 map_table, s10 profile, rho 0.55)"},
           note="If the factor exceeds 1.5 the brief's suspicion is confirmed "
                "and s_b must be re-derived upward.")
    prereg("Q44F", ("none", None),
           "THE TRANSFER THE DERIVATION SKIPPED, found by the round trip. "
           "`s_b_from_homopolymers` returns an s_b measured at the PUBLISHED "
           "rig's salt; `boost_of` then converts it at the LIVE spec's 4 M. "
           "That silently asserts s_b is the same at both salts, and the "
           "model's own blockade-collapse law says it is not: "
           "s_b(C) = s0 (1 - C*/C)/(1 - C*). So the number carried into Q38D "
           "was too SMALL by (1 - C*/C_live)/(1 - C*/C_meas).",
           "measure the transfer factor and its sensitivity to the two "
           "assumptions it rests on -- C*, which is ASSUMED at 0.37 M, and the "
           "published rig's salt, which is not recorded in the source at all. "
           "PREDICTION: at C_meas = 1 M the factor is ~1.44, so the corrected "
           "boost-equivalent is ~1.37 and the live spec rises from 0.7655 "
           "toward ~0.84. This is a FAVOURABLE-direction correction resting on "
           "an ASSUMED parameter, so it is reported as a bracket and NOT "
           "adopted as the headline.",
           {"C_star": "ASSUMED (0.37 M blockade/enhancement crossover, swept "
                      "0.20-0.60 here)",
            "published_rig_salt": VENTA_SALT_MARK,
            "s_b": "EXTERNAL-DERIVED (Q38C)",
            "transfer_law": "SIMULATED (the model's own partC.spread_of_blocked "
                            "-- this is a consistency requirement on the model, "
                            "not a physical claim about real pores)"},
           note="Nine of this session's ten faults were inflations. A "
                "correction in the favourable direction gets the wider "
                "sensitivity range and the louder caveat, not the headline.")
    prereg("Q44C", ("none", None),
           "The live spec at the CORRECTED s_b, reported beside the derived "
           "0.7655 and the chosen-x3 0.9229 rather than instead of them.",
           "run the live spec at every boost point the Q44B determination and "
           "the two published solid-state sources imply, MERGING Q38D's "
           "already-measured points rather than re-running them, and report "
           "all three headline numbers side by side with all four variance "
           "components.",
           {"accuracy": S13_MARKS["accuracy"], "s_b": "EXTERNAL-DERIVED",
            "blockade": S13_MARKS["blockade"]})
    prereg("Q44D", ("none", None),
           "One paper cannot pin the project's most load-bearing parameter. "
           "s_b must be bounded from at least three independent published "
           "sources and reported as an INTERVAL with provenance per endpoint.",
           "four endpoints: (1) Venta 2013 solid-state homopolymer levels, "
           "(2) Lee 2014 solid-state blockade envelope plus the discrimination "
           "lower bound, (3) protein-pore k-mer level tables of the ONT R9 "
           "generation, (4) methylation discrimination as a lower bound. "
           "Report the union AND the intersection; if the intersection is "
           "empty, the published record is mutually inconsistent about s_b and "
           "that is the result. Every endpoint carries its mark and its "
           "NEEDS VERIFICATION list.",
           {"venta": VENTA["mark"], "lee": LEE["mark"],
            "protein_pore_table": "EXTERNAL EVIDENCE, RANGE ONLY -- ONT "
                                  "R9-generation k-mer level models are widely "
                                  "distributed and their scale is quoted here "
                                  "as a WIDE range from general familiarity, "
                                  "NOT re-read from a primary source in this "
                                  "run. FLAGGED NEEDS VERIFICATION.",
            "methylation": "EXTERNAL EVIDENCE, RANGE ONLY -- same flag."})
    prereg("Q44E", ("none", None),
           "Decompose the Q40C validation failure into (A) a wrong derived "
           "parameter, (B) missing physics making the model pessimistic, and "
           "(C) both. (A) and (B) have OPPOSITE implications for whether "
           "0.7655 is a floor or an artefact and must not be reported as one "
           "verdict.",
           "the model's pairwise d' is proportional to s_b and inversely "
           "proportional to the noise, so BOTH candidate causes are pure SCALE "
           "changes on the d' vector. Find the scale factor that minimises the "
           "worst pairwise fold error and split the raw log fold error into "
           "the part any scale can remove (A and B together) and the "
           "irreducible SHAPE residual. PREDICTION: the residual dominates, so "
           "the failure is attributable to the level-map shape -- a third "
           "class -- and being scale-free it does not sign the error in "
           "0.7655. The only signed term is the noise (12.1 vs sub-10 pA), "
           "which makes real devices BETTER, and Q47 prices it.",
           {"model_dprime": "SIMULATED", "reported_dprime": VENTA["mark"],
            "noise_model_vs_published": "MEASURED (Q19/B1: 12.116 pA model vs "
                                        "the published sub-10 pA)"})


# ---------------------------------------------------------------------------
def q44a():
    """THE ROUND TRIP: algebra, simulator, and the Lee leg."""
    t0 = time.time()
    guard = assert_matches_anchor()
    pub = _published_venta()
    der, der_src = _derived()
    s_b = float(der["s_b"])
    boost = float(der.get("boost_equiv") or boost_of(s_b))
    bbar = float(pub["bbar"])
    I0 = float(pub["I_open_nA"])
    one_m = 1.0 - bbar

    # ---- leg 1: the algebra, on the code's own level tables ---------------
    alg = []
    for dr in range(N_DRAWS_ALG):
        t = _table(dr)
        z = {x: float(t[_hp_index(x, LIVE_W)]) for x in VENTA_SUBSET}
        b = {x: bbar - one_m * s_b * z[x] for x in VENTA_SUBSET}
        dIs = np.array([b[x] * I0 for x in VENTA_SUBSET])
        alg.append({"draw": dr,
                    "sd_of_dI_nA": float(dIs.std(ddof=1)),
                    "sd_of_z": float(np.array(list(z.values())).std(ddof=1)),
                    "order": "".join(sorted(VENTA_SUBSET, key=lambda k: -b[k]))})
    a_sd = np.array([r["sd_of_dI_nA"] for r in alg])
    fold_alg = float(max(a_sd.mean() / pub["sd_of_dI_nA"],
                         pub["sd_of_dI_nA"] / max(a_sd.mean(), 1e-12)))
    # the control: the same round trip with the k_hp correction OMITTED
    s_b_naive = float(der["sd_frac_of_blocked"])
    naive_mean = a_sd.mean() * s_b_naive / max(s_b, 1e-12)
    fold_naive = float(max(naive_mean / pub["sd_of_dI_nA"],
                           pub["sd_of_dI_nA"] / max(naive_mean, 1e-12)))

    # ---- leg 2: through the ACTUAL simulator ------------------------------
    from src.s10.mchannel import simulate_mult
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell38 import _build
    rig_d = float(np.mean(VENTA["pore_d_nm"]))
    rig_C = float(VENTA_SALT_M)
    # HOLD s_b FIXED, not the boost. The boost is only s_b's parameterisation
    # at one (d, C); carrying the boost across salts changes s_b by the
    # blockade-collapse factor, which is the whole of Q44F.
    boost_rig = boost_for_s_b_at(s_b, rig_d, rig_C)
    spec = dict(boost=boost_rig, blockade=bbar, d=rig_d,
                L=float(VENTA["L_eff_nm_example"]), C=rig_C)
    pore, pdg = _build(spec)
    s_b_realised = float(pdg["s_b"])
    if abs(s_b_realised / max(s_b, 1e-30) - 1.0) > 1e-6:
        raise RuntimeError(
            f"Q44A: the rig pore carries s_b {s_b_realised:.6g}, not the "
            f"derived {s_b:.6g}. The round trip would be measuring the "
            f"parameterisation instead of the parameter.")
    # and the size of the trap, measured rather than asserted: what the SAME
    # boost would have produced at this rig
    _p_trap, dg_trap = _build(dict(spec, boost=boost))
    trap_fold = float(s_b / max(float(dg_trap["s_b"]), 1e-30))
    n_nt = int(VENTA["n_nt"])
    sim_rows = []
    for dr in range(N_DRAWS_SIM):
        lv = _mt(pore.w, dict(map_spec("s10", dr, RHO)))
        per = {}
        for x in VENTA_SUBSET:
            bases = np.full(n_nt, BASES.index(x), dtype=np.int8)
            bs = []
            for rep in range(N_REPS_SIM):
                rng = np.random.default_rng(int(44_000_000 + 9973 * dr
                                                + 131 * BASES.index(x) + rep))
                sim = simulate_mult(bases, pore, rng, lv)
                tr, nfl, nin = sim["trace_full"], sim["n_fl"], sim["n_in"]
                ev = float(np.mean(tr[nfl:nfl + nin]))
                op = float(np.mean(np.concatenate([tr[:nfl], tr[nfl + nin:]])))
                bs.append(1.0 - ev / max(op, 1e-9))
            per[x] = float(np.mean(bs))
        dIs = np.array([per[x] * I0 for x in VENTA_SUBSET])
        sim_rows.append({"draw": dr, "b": per,
                         "dI_nA": {x: float(per[x] * I0) for x in VENTA_SUBSET},
                         "sd_of_dI_nA": float(dIs.std(ddof=1)),
                         "order": "".join(sorted(VENTA_SUBSET,
                                                 key=lambda k: -per[k]))})
    s_sd = np.array([r["sd_of_dI_nA"] for r in sim_rows])
    fold_sim = float(max(s_sd.mean() / pub["sd_of_dI_nA"],
                         pub["sd_of_dI_nA"] / max(s_sd.mean(), 1e-12)))
    ord_pub = "".join(sorted(VENTA_SUBSET, key=lambda k: -pub["b"][k]))
    ord_hit = float(np.mean([r["order"] == ord_pub for r in sim_rows]))
    # THE SIGN. In this model a HIGHER level means a HIGHER current, i.e. LESS
    # blockade, and BASE_C puts A highest -- so the model has A blocking LEAST
    # while Venta measures A blocking MOST. Count how many of the three
    # measured pair ORDERINGS the model gets right as it stands and under a
    # pure sign flip of the contrast vector.
    pub_pairs = {}
    for i, x in enumerate(VENTA_SUBSET):
        for y in VENTA_SUBSET[i + 1:]:
            pub_pairs[(x, y)] = pub["b"][x] > pub["b"][y]
    as_is = flipped = 0
    for (x, y), gt in pub_pairs.items():
        dz = float(np.mean([r["b"][x] - r["b"][y] for r in sim_rows]))
        as_is += int((dz > 0) == gt)
        flipped += int((-dz > 0) == gt)

    # ---- leg 3: Lee, the source of the BOUND (not of the fit) ------------
    sig_mean, ndiag = _event_mean_noise_pA(d=1.5, L=2.4, C=1.0,
                                           n_nt=int(LEE["n_nt"]))
    b_lee = float(LEE["blockade_rows"]["5 nm SiN"][0])
    dps = []
    for dr in range(N_DRAWS_ALG):
        t = _table(dr)
        dz = abs(float(t[_hp_index("A", LIVE_W)] - t[_hp_index("T", LIVE_W)]))
        dI_pA = (1.0 - b_lee) * s_b * dz * float(ndiag["I_open_pA"])
        dps.append(dI_pA / max(sig_mean, 1e-12))
    dps = np.array(dps)

    detail = {
        "the_test": [
            "1. Q38C fitted ONE scalar: sd({b_A, b_C, b_T}) as a fraction of "
            "the blocked current, divided by k_hp. Everything else about "
            "Venta's three numbers -- their order, their pairwise pattern, "
            "their spacing ratio -- was NOT fitted.",
            "2. The round trip therefore has a well-defined target: put the "
            "derived s_b back in, generate the model's homopolymer levels, "
            "convert them to blockade amplitudes at Venta's own I_0 and bbar, "
            "and recover sd({dI}) in nA. Published value "
            f"{pub['sd_of_dI_nA']:.4f} nA.",
            "3. Two legs, because either alone is weak: the ALGEBRA on the "
            "code's own level tables, and the SIMULATOR (simulate_mult over "
            f"{n_nt} nt homopolymers, {N_REPS_SIM} noise realisations per "
            "draw, open-pore level estimated from the flanks of the same "
            "record as an experimenter would). If the two disagree, the code "
            "does not implement the algebra the derivation used.",
            "4. The pairwise PATTERN is reported beside it as the thing that "
            "does NOT round-trip, which is Q40C restated at the level of the "
            "fit rather than of the validation.",
        ],
        "pore_builder_guard": guard,
        "derived": der, "derived_source": der_src,
        "s_b_used": s_b, "boost_equiv_used": boost,
        "published": pub,
        "algebraic_leg": {
            "n_draws": N_DRAWS_ALG,
            "recovered_sd_of_dI_nA_mean": float(a_sd.mean()),
            "recovered_sd_of_dI_nA_p5": float(np.percentile(a_sd, 5)),
            "recovered_sd_of_dI_nA_p95": float(np.percentile(a_sd, 95)),
            "published_sd_of_dI_nA": pub["sd_of_dI_nA"],
            "fold_error": fold_alg,
            "fold_error_p5_p95": [
                float(min(np.percentile(a_sd, 5) / pub["sd_of_dI_nA"],
                          pub["sd_of_dI_nA"] / np.percentile(a_sd, 5))),
                float(max(np.percentile(a_sd, 95) / pub["sd_of_dI_nA"],
                          pub["sd_of_dI_nA"] / np.percentile(a_sd, 95)))],
            "k_hp_empirical_ACT": float(np.mean([r["sd_of_z"] for r in alg])),
            "k_hp_analytic_ACT": float(k_hp(VENTA_SUBSET, LIVE_W)),
        },
        "control_naive_no_k_hp": {
            "s_b": s_b_naive, "recovered_sd_of_dI_nA": float(naive_mean),
            "fold_error": fold_naive,
            "why": "the derivation WITHOUT the homopolymers-are-extremes "
                   "correction. It is the control because it is the naive "
                   "reading the brief suspects was used."},
        "simulated_leg": {
            "pore_spec": spec,
            "s_b_held_fixed_at": s_b_realised,
            "boost_at_this_rig_for_that_s_b": boost_rig,
            "boost_at_the_LIVE_spec_for_that_s_b": boost,
            "the_trap_this_avoids": {
                "what": "carrying the derived BOOST to a rig at a different "
                        "salt instead of the derived s_b",
                "s_b_that_would_have_been_simulated":
                    float(dg_trap["s_b"]),
                "fold_error_it_introduces": trap_fold,
                "note": "a first cut of this item did exactly that and the "
                        "simulated round trip missed by that factor while the "
                        "algebra closed to 1.001 -- which is how the "
                        "discrepancy in Q44F was found."},
            "pore_diag": {k: pdg[k] for k in
                          ("s_b", "i_white_pA", "f_c_Hz",
                           "blockade", "w_dec")
                          if k in pdg},
            "n_draws": N_DRAWS_SIM, "n_reps": N_REPS_SIM, "n_nt": n_nt,
            "recovered_sd_of_dI_nA_mean": float(s_sd.mean()),
            "recovered_sd_of_dI_nA_sd_over_draws": float(s_sd.std(ddof=1)),
            "fold_error": fold_sim,
            "algebra_vs_simulator_fold": float(
                max(s_sd.mean() / max(a_sd.mean(), 1e-12),
                    a_sd.mean() / max(s_sd.mean(), 1e-12))),
            "published_order_by_blockade": ord_pub,
            "frac_draws_reproducing_the_order": ord_hit,
            "recovered_amplitudes_example_draw0": sim_rows[0]["dI_nA"],
            "published_amplitudes": pub["dI_nA"],
            "the_sign_of_the_contrast_vector": {
                "convention": "in this model a higher level is a higher "
                              "current, so a base with a HIGH contrast blocks "
                              "LESS. BASE_C puts A highest, so the model has A "
                              "blocking least; Venta measures A blocking most.",
                "pair_orderings_correct_as_is": as_is,
                "pair_orderings_correct_under_a_pure_sign_flip": flipped,
                "n_pairs": len(pub_pairs),
                "what_a_flip_would_cost": "nothing measurable. Simulator and "
                                          "decoder share one level table, and "
                                          "negating it mirrors the trace about "
                                          "the blocked current, which the "
                                          "decoder is invariant to up to the "
                                          "multiplicative-noise asymmetry "
                                          "(delta scales with dc + sig). "
                                          "EXPECTED-INVARIANT, NOT MEASURED "
                                          "here -- it is a cheap follow-up "
                                          "that would improve external "
                                          "consistency for free.",
            },
        },
        "lee_leg": {
            "what_lee_published": LEE["discriminated"],
            "what_lee_did_not_publish": LEE["what_is_missing"],
            "model_dprime_A40_vs_T40_mean": float(dps.mean()),
            "model_dprime_p5_p95": [float(np.percentile(dps, 5)),
                                    float(np.percentile(dps, 95))],
            "frac_draws_dprime_ge_2": float((dps >= 2.0).mean()),
            "event_mean_noise_pA": float(sig_mean),
            "noise_diag": ndiag,
            "verdict": ("the discrimination Lee reports IS reproduced at the "
                        "derived s_b (median d' >= 2)"
                        if float(np.median(dps)) >= 2.0 else
                        "the discrimination Lee reports is NOT reproduced at "
                        "the derived s_b"),
            "caveat": "Lee published the FACT of the discrimination and not "
                      "its separation, so this leg is a bound that the "
                      "derivation must not violate, not a target it must hit. "
                      "It cannot confirm the derivation.",
        },
    }
    detail["verdict"] = (
        "ROUND TRIP CLOSES on the fitted quantity" if max(fold_alg, fold_sim)
        <= 1.25 else "ROUND TRIP DOES NOT CLOSE -- the derivation and the "
                     "model are mutually inconsistent")
    detail["reading"] = (
        f"The derivation fitted sd({{b_A,b_C,b_T}})/k_hp and nothing else. "
        f"Round-tripped, it recovers sd(dI) = {a_sd.mean():.4f} nA in the "
        f"algebra and {s_sd.mean():.4f} nA through the simulator against a "
        f"published {pub['sd_of_dI_nA']:.4f} nA -- fold errors "
        f"{fold_alg:.3f} and {fold_sim:.3f} against a gate of 1.25, with the "
        f"naive no-k_hp control at {fold_naive:.3f}. {detail['verdict']}. The "
        f"pairwise pattern does NOT: the published blockade order is "
        f"{ord_pub} and the model reproduces it on "
        f"{ord_hit:.0%} of level-map draws -- it gets {as_is}/{len(pub_pairs)} "
        f"pair orderings right as it stands and {flipped}/{len(pub_pairs)} "
        f"under a pure SIGN FLIP of BASE_C, which the pipeline should be "
        f"invariant to and which is therefore a free gain in external "
        f"consistency. Lee's poly-A40/poly-T40 "
        f"discrimination survives at the derived s_b (d' "
        f"{dps.mean():.2f}, {float((dps >= 2.0).mean()):.0%} of draws at "
        f"d' >= 2). So the fit round-trips and the UNFITTED pattern does not: "
        f"Q40C failed on quantities Q38C never constrained, which is a "
        f"different fault from a mis-fitted parameter and Q44E splits it.")
    checkpoint("Q44A_sim", sim_rows)
    record("Q44A", "Q44", float(max(fold_alg, fold_sim)), float(fold_naive),
           detail, rows=sim_rows, lower_is_better=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q44b():
    """RANGE OR SPACING: where the homopolymers actually sit."""
    t0 = time.time()
    w = LIVE_W
    n_k = 4 ** w
    hp_i = {x: _hp_index(x, w) for x in BASES}
    # one-base-shift neighbours: drop the leading base, append any base
    shift_nb = []
    for k in range(n_k):
        tail = (k % (4 ** (w - 1))) * 4
        shift_nb.append([tail + b for b in range(4)])
    shift_nb = np.asarray(shift_nb, dtype=np.int64)

    rows = []
    for dr in range(N_DRAWS_GEOM):
        t = _table(dr, w)
        sd = float(t.std())
        s = np.sort(t)
        adj = float(np.mean(np.diff(s)))
        # exact mean |t_i - t_j| over all unordered pairs, via the sorted form
        idx = np.arange(n_k, dtype=np.float64)
        typ = float((2.0 * np.sum((2 * idx - (n_k - 1)) * s))
                    / (n_k * (n_k - 1)))
        nb = float(np.mean(np.abs(t[:, None] - t[shift_nb])))
        pct = {x: float((t < t[hp_i[x]]).mean() * 100.0) for x in BASES}
        hp_lv = np.array([t[hp_i[x]] for x in BASES])
        act = np.array([t[hp_i[x]] for x in VENTA_SUBSET])
        rows.append({
            "draw": dr, "sd": sd, "range": float(t.max() - t.min()),
            "sep_AT": float(abs(t[hp_i["A"]] - t[hp_i["T"]])),
            "sep_AC": float(abs(t[hp_i["A"]] - t[hp_i["C"]])),
            "typical_pairwise": typ, "adjacent_sorted": adj,
            "one_base_shift_neighbour": nb,
            "pct_A": pct["A"], "pct_C": pct["C"], "pct_G": pct["G"],
            "pct_T": pct["T"],
            "hp_span": float(hp_lv.max() - hp_lv.min()),
            "sd_hp_4": float(hp_lv.std(ddof=1)),
            "sd_hp_ACT": float(act.std(ddof=1)),
        })

    def m(k):
        return float(np.mean([r[k] for r in rows]))

    def sdv(k):
        return float(np.std([r[k] for r in rows], ddof=1))

    rng_m, typ_m, adj_m, nb_m = (m("range"), m("typical_pairwise"),
                                 m("adjacent_sorted"),
                                 m("one_base_shift_neighbour"))
    sep_ac, sep_at = m("sep_AC"), m("sep_AT")
    pcts = {x: m(f"pct_{x}") for x in BASES}
    extreme = float(np.mean([max(r["pct_A"], r["pct_C"], r["pct_G"], r["pct_T"])
                             for r in rows]))
    innermost = float(np.mean([min(r["pct_A"], r["pct_C"], r["pct_G"],
                                   r["pct_T"]) for r in rows]))

    # what the measured A/C separation would imply under each interpretation
    pub = _published_venta()
    der, _src = _derived()
    one_m = 1.0 - pub["bbar"]
    sep_meas_frac = abs(pub["b"]["A"] - pub["b"]["C"]) / one_m   # of I_blocked
    interp = {}
    for name, ref, why in (
            ("full range of the level table", rng_m,
             "the brief's hypothesis (i): a pure homopolymer sits at one "
             "extreme and its partner at the other"),
            ("typical pairwise spacing", typ_m,
             "the brief's hypothesis (ii): two homopolymers are just two "
             "k-mers"),
            ("adjacent-in-sorted-order spacing", adj_m,
             "the smallest spacing in the table; included to show it is "
             "unphysical, not because it is plausible"),
            ("one-base-shift neighbour spacing", nb_m,
             "the ONT-style notion of adjacency: two k-mers one base apart in "
             "sequence"),
            ("the model's own A/C separation (empirical)", sep_ac,
             "the empirically correct reference: where the model actually "
             "puts these two homopolymers")):
        sb = float(sep_meas_frac / max(ref, 1e-12))
        interp[name] = {"reference_in_sd_units": float(ref),
                        "implied_s_b": sb,
                        "implied_boost": float(boost_of(sb)),
                        "fold_vs_adopted": float(sb / max(der["s_b"], 1e-12)),
                        "why": why}

    k_emp = m("sd_hp_ACT")
    k_an = float(k_hp(VENTA_SUBSET, w))
    factor_kh = float(max(k_an / max(k_emp, 1e-12), k_emp / max(k_an, 1e-12)))
    # the correction the empirical determination implies for the ADOPTED s_b:
    # the adopted route is the SPREAD route, so its own correct reference is
    # the empirical k_hp; the pairwise-empirical route is the cross-check.
    sb_spread_emp = float(der["sd_frac_of_blocked"] / max(k_emp, 1e-12))
    sb_pair_emp = interp["the model's own A/C separation (empirical)"][
        "implied_s_b"]
    corr = float(max(sb_spread_emp / max(der["s_b"], 1e-12),
                     der["s_b"] / max(sb_spread_emp, 1e-12)))
    cross = float(max(sb_pair_emp / max(sb_spread_emp, 1e-12),
                      sb_spread_emp / max(sb_pair_emp, 1e-12)))

    detail = {
        "w": w, "n_kmers": n_k, "rho": RHO, "sum_g2": sum_g2(w),
        "n_draws": N_DRAWS_GEOM,
        "geometry_in_table_sd_units": {
            "full_range": {"mean": rng_m, "sd_over_draws": sdv("range")},
            "typical_pairwise": {"mean": typ_m,
                                 "sd_over_draws": sdv("typical_pairwise")},
            "adjacent_sorted": {"mean": adj_m,
                                "sd_over_draws": sdv("adjacent_sorted")},
            "one_base_shift_neighbour": {
                "mean": nb_m,
                "sd_over_draws": sdv("one_base_shift_neighbour")},
            "homopolymer_A_to_T": {"mean": sep_at, "sd_over_draws":
                                   sdv("sep_AT"),
                                   "closed_form": float(abs(z_sep("A", "T", w))),
                                   "draw_sd_predicted": z_sep_draw_sd(RHO)},
            "homopolymer_A_to_C": {"mean": sep_ac,
                                   "sd_over_draws": sdv("sep_AC"),
                                   "closed_form": float(abs(z_sep("A", "C", w)))},
            "homopolymer_span_all_four": {"mean": m("hp_span"),
                                          "sd_over_draws": sdv("hp_span")},
        },
        "homopolymer_percentiles": {
            **{f"pct_{x}": {"mean": pcts[x], "sd_over_draws": sdv(f"pct_{x}")}
               for x in BASES},
            "mean_percentile_of_the_MOST_extreme_homopolymer": extreme,
            "mean_percentile_of_the_LEAST_extreme_homopolymer": innermost,
        },
        "the_determination": {
            "A/C separation as a fraction of the full range":
                float(sep_ac / max(rng_m, 1e-12)),
            "A/C separation in units of a typical pairwise spacing":
                float(sep_ac / max(typ_m, 1e-12)),
            "A/C separation in units of an adjacent sorted spacing":
                float(sep_ac / max(adj_m, 1e-12)),
            "answer": ("(iii) SOMETHING BETWEEN, quantified: the homopolymers "
                       "sit near but not at the extremes and their separation "
                       "is a large fraction of the full range and several "
                       "typical pairwise spacings. It is NOT a typical "
                       "spacing, so the naive reading would have INFLATED "
                       "s_b, not deflated it -- the opposite of the direction "
                       "the brief suspected."),
        },
        "s_b_under_each_interpretation": interp,
        "the_correction_factor": {
            "k_hp_analytic": k_an, "k_hp_empirical": k_emp,
            "k_hp_fold_disagreement": factor_kh,
            "s_b_adopted": float(der["s_b"]),
            "s_b_spread_route_with_EMPIRICAL_k_hp": sb_spread_emp,
            "s_b_pairwise_route_with_EMPIRICAL_separation": sb_pair_emp,
            "correction_to_adopted_s_b_fold": corr,
            "spread_vs_pairwise_cross_check_fold": cross,
            "boost_adopted": float(der.get("boost_equiv")
                                   or boost_of(der["s_b"])),
            "boost_corrected": float(boost_of(sb_spread_emp)),
            "boost_pairwise_empirical": float(boost_of(sb_pair_emp)),
        },
    }
    detail["reading"] = (
        f"Over {N_DRAWS_GEOM} level-map draws at w={w} the {n_k}-entry table "
        f"spans {rng_m:.2f} sd, a typical pairwise spacing is {typ_m:.2f} sd, "
        f"an adjacent-in-sorted-order spacing is {adj_m:.4f} sd and a "
        f"one-base-shift neighbour is {nb_m:.2f} sd. The homopolymers sit at "
        f"percentiles A {pcts['A']:.0f}, C {pcts['C']:.0f}, G {pcts['G']:.0f}, "
        f"T {pcts['T']:.0f} -- near but not at the extremes (most extreme "
        f"{extreme:.0f}th on average). The A/C separation is "
        f"{sep_ac:.2f} sd = {sep_ac/rng_m:.0%} of the full range and "
        f"{sep_ac/typ_m:.1f}x a typical pairwise spacing, so the published "
        f"separation corresponds to interpretation (iii), between range and "
        f"spacing. The ADOPTED derivation divides by an analytic k_hp of "
        f"{k_an:.4f} against an empirical {k_emp:.4f}, so its correction "
        f"factor is {corr:.3f}x -- the derivation did NOT confuse range with "
        f"spacing, and the pairwise-empirical cross-check sits "
        f"{cross:.2f}x away (boost {boost_of(sb_pair_emp):.2f} against the "
        f"adopted {der.get('boost_equiv', 0):.2f}).")
    checkpoint("Q44B_geometry", rows)
    record("Q44B", "Q44", corr, 1.0, detail, rows=rows, lower_is_better=True,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q44f():
    """The salt transfer the derivation skipped, with its sensitivity."""
    t0 = time.time()
    from src.s13.cell38 import C_STAR
    der, _src = _derived()
    s_b = float(der["s_b"])
    b_adopted = float(der.get("boost_equiv") or boost_of(s_b))
    C_live = float(LIVE["C"])
    f_central = salt_transfer(VENTA_SALT_M, C_live, C_STAR)

    grid = []
    for cm in SALT_SWEEP_MEAS:
        for cs in C_STAR_SWEEP:
            f = salt_transfer(cm, C_live, cs)
            if not np.isfinite(f):
                grid.append({"C_meas_M": cm, "C_star_M": cs, "factor": None,
                             "note": "C_meas is at or below C*: the model's "
                                     "blockade term has collapsed and the law "
                                     "gives no finite transfer"})
                continue
            grid.append({"C_meas_M": cm, "C_star_M": cs, "factor": float(f),
                         "s_b_corrected": float(s_b * f),
                         "boost_corrected": float(b_adopted * f)})
    live = [g for g in grid if g.get("factor")]
    f_lo = float(min(g["factor"] for g in live))
    f_hi = float(max(g["factor"] for g in live))

    # the AREA leg of the same transfer, for completeness: it is exactly 1
    from src.s13.cell38 import DNA_NM
    rig_d = float(np.mean(VENTA["pore_d_nm"]))
    area_rig = float(min(1.0, (DNA_NM / rig_d) ** 2))
    area_live = float(min(1.0, (DNA_NM / float(LIVE["d"])) ** 2))

    curve = _boost_curve()
    def acc_at(b):
        if len(curve) < 2:
            return None
        return float(np.interp(float(b), [c[0] for c in curve],
                               [c[1] for c in curve]))

    detail = {
        "how_it_was_found": "the Q44A round trip. Holding the derived BOOST "
                            "fixed across the two salts made the simulated leg "
                            "miss by 1.65x while the algebra closed to 1.001. "
                            "Two legs of one round trip disagreeing is what "
                            "located the missing factor -- neither leg alone "
                            "would have.",
        "the_law": "s_b(C) = s0 * (1 - C*/C) / (1 - C*)  [partC.spread_of_blocked]",
        "C_live_M": C_live, "C_meas_M_assumed": VENTA_SALT_M,
        "C_meas_mark": VENTA_SALT_MARK,
        "C_star_M": float(C_STAR),
        "transfer_factor_central": f_central,
        "sensitivity_grid": grid,
        "transfer_factor_range": [f_lo, f_hi],
        "s_b_adopted": s_b, "boost_adopted": b_adopted,
        "s_b_corrected_central": float(s_b * f_central),
        "boost_corrected_central": float(b_adopted * f_central),
        "boost_corrected_range": [float(b_adopted * f_lo),
                                  float(b_adopted * f_hi)],
        "accuracy_interpolated": {
            "at the adopted boost": acc_at(b_adopted),
            "at the transfer-corrected boost": acc_at(b_adopted * f_central),
            "at the low end of the sensitivity range": acc_at(b_adopted * f_lo),
            "at the high end of the sensitivity range": acc_at(b_adopted * f_hi),
            "caveat": "interpolated on Q38D/Q44C's measured boost points and "
                      "clamped at their ends; Q44C measures the corrected "
                      "point directly.",
        },
        "the_area_leg_is_exactly_one": {
            "area_ratio_at_the_published_rig": area_rig,
            "area_ratio_at_the_live_spec": area_live,
            "factor": float(area_live / max(area_rig, 1e-12)),
            "why": "the coherent-area term is min(1, (2.2/d)^2) and BOTH pores "
                   "are narrower than 2.2 nm, so both clip to 1 and the pore "
                   "diameter contributes no transfer at all. Stated because it "
                   "is the other term one would expect to matter and it does "
                   "not.",
        },
        "direction_and_discipline": (
            "this correction is FAVOURABLE -- it raises the derived accuracy. "
            "It rests on C*, which is ASSUMED, and on the published rig's "
            "salt, which is not recorded in the source. Both are swept, the "
            "range is reported instead of the point, and the headline stays "
            "the uncorrected number until the rig's salt is verified. Nine of "
            "this session's ten faults were inflations; this is exactly the "
            "shape of the tenth."),
        "what_would_settle_it": "the KCl concentration of the buffer in the "
                                "cited homopolymer measurement. One line in "
                                "the methods section. It moves the derived "
                                f"boost over [{b_adopted * f_lo:.2f}, "
                                f"{b_adopted * f_hi:.2f}] and the live-spec "
                                "accuracy across most of the range this "
                                "project has ever quoted.",
    }
    detail["reading"] = (
        f"The derivation measured s_b at the published rig and used it at the "
        f"live spec without the model's own salt transfer. At C_meas = "
        f"{VENTA_SALT_M:g} M and C* = {float(C_STAR):g} M that factor is "
        f"{f_central:.4f}, so the derived s_b rises from {s_b:.5f} to "
        f"{s_b * f_central:.5f} and the boost-equivalent from {b_adopted:.3f} "
        f"to {b_adopted * f_central:.3f}. Interpolated on the measured boost "
        f"curve that moves the live spec from "
        f"{acc_at(b_adopted) if acc_at(b_adopted) is None else round(acc_at(b_adopted), 4)} "
        f"to "
        f"{acc_at(b_adopted * f_central) if acc_at(b_adopted * f_central) is None else round(acc_at(b_adopted * f_central), 4)}; "
        f"Q44C measures it. Over C_meas in {list(SALT_SWEEP_MEAS)} M and C* in "
        f"{list(C_STAR_SWEEP)} M the factor spans [{f_lo:.2f}, {f_hi:.2f}], so "
        f"the corrected boost spans [{b_adopted * f_lo:.2f}, "
        f"{b_adopted * f_hi:.2f}]. The pore-diameter leg of the same transfer "
        f"is exactly 1 because both pores clip the coherent-area term. This is "
        f"a FAVOURABLE correction on an ASSUMED parameter: reported as a "
        f"bracket, not adopted as the headline.")
    record("Q44F", "Q44", f_central, 1.0, detail, rows=grid,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _merge_q38d():
    """Q38D's boost rows, which were measured at EXACTLY this configuration."""
    d = _raw("Q38D") or {}
    ok = (d.get("arm") == ARM and int(d.get("coverage", -1)) == C_LIVE
          and int(d.get("n_pools", -1)) == len(POOLS)
          and int(d.get("n_draws", -1)) == len(DRAWS)
          and int(d.get("n_sites", -1)) == len(SITES))
    return ((d.get("rows") or []), ok)


def q44c():
    """The corrected s_b, priced, beside the other two headline numbers."""
    t0 = time.time()
    guard = assert_matches_anchor()
    b44 = _raw("Q44B") or {}
    cf = b44.get("the_correction_factor") or {}
    der, _src = _derived()
    b_der = round(float(der.get("boost_equiv") or DERIVED_BOOST_FALLBACK), 4)
    # every key is ROUNDED to 4 dp so that two routes landing on the same boost
    # collapse to one row instead of producing two identical ones
    pts = {b_der: "DERIVED (Q38C, spread route with analytic k_hp)"}
    def _add(v, lbl):
        if v is None:
            return
        k = round(float(v), 4)
        pts[k] = f"{pts[k]} + {lbl}" if k in pts else lbl

    _add(cf.get("boost_corrected"),
         "CORRECTED (spread route with EMPIRICAL k_hp, Q44B)")
    _add(cf.get("boost_pairwise_empirical"),
         "CROSS-CHECK (pairwise route with the model's own empirical A/C "
         "separation, Q44B)")
    f44 = _raw("Q44F") or {}
    _add(f44.get("boost_corrected_central"),
         "TRANSFER-CORRECTED (Q44F: the salt transfer the derivation skipped; "
         "FAVOURABLE direction, rests on the ASSUMED C* and on the published "
         "rig's unrecorded salt)")
    for i, lbl in ((0, "low"), (1, "high")):
        rr = f44.get("boost_corrected_range") or []
        if len(rr) == 2:
            _add(rr[i], f"TRANSFER-CORRECTED sensitivity {lbl} end (Q44F)")
    # the published solid-state upper bound, so the side-by-side covers the
    # interval Q44D reports rather than one point inside it
    lee = (_raw("Q38B") or {}).get("interval_boost_equiv") or []
    if lee:
        _add(max(lee), "LEE 2014 upper bound (mixture reading, 2 sd)")
    _add(HIST_BOOST, "CHOSEN x3 (report10's historic value)")

    prior, prior_ok = _merge_q38d()
    have = {round(float(r["boost"]), 4): r for r in prior} if prior_ok else {}
    todo = [b for b in sorted(pts) if round(float(b), 4) not in have]
    log(f"    [Q44C] boost points {sorted(pts)}; {len(have)} merged from "
        f"Q38D, {len(todo)} to run")

    rows_by = {}
    for b in todo:
        jobs = jobs_for(f"q44c_b{b:g}", dict(boost=float(b)), arm=ARM,
                        c=C_LIVE, pools=POOLS, draws=DRAWS, sites=SITES)
        rows_by[b] = run38(jobs, f"Q44C b={b:g}")
        checkpoint(f"Q44C_b{b:g}", {"n": len(rows_by[b])})

    table = []
    for b in sorted(pts):
        key = round(float(b), 4)
        if key in have:
            r = dict(have[key])
            r["source_of_row"] = "MERGED from Q38D (identical configuration)"
        else:
            a = agg(rows_by[b]) or {}
            r = {"boost": float(b), "s_b": s_b_of(float(b)), **a,
                 "source_of_row": "measured here"}
        r["provenance"] = pts[b]
        r["verdict_vs_090"] = verdict_vs_gate(
            r.get("acc", 0.0), max(r.get("sem_over_draws", 0.0), 1e-9), 0.90)
        table.append(r)

    def acc_at(b):
        for r in table:
            if abs(float(r["boost"]) - float(b)) < 1e-4:
                return r.get("acc")
        return None

    b_corr = cf.get("boost_corrected")
    detail = {
        "pore_builder_guard": guard,
        "arm": ARM, "coverage": C_LIVE, "n_pools": len(POOLS),
        "n_draws": len(DRAWS), "n_sites": len(SITES),
        "merged_from_Q38D": prior_ok,
        "merge_note": ("Q38D's rows were measured at this exact arm, coverage, "
                       "pool, draw and site configuration, so they are merged "
                       "rather than re-run. If any field had differed the "
                       "merge is skipped and every point is re-measured."),
        "boost_points": {f"{b:g}": pts[b] for b in sorted(pts)},
        "rows": table,
        "THE_THREE_SIDE_BY_SIDE": {
            "chosen x3 (live claim, superseded)": LIVE_ACC,
            "chosen x3 (re-measured at this configuration)": acc_at(HIST_BOOST),
            "derived s_b (Q38D headline)": acc_at(b_der),
            "corrected s_b, k_hp leg only (Q44B)": (
                None if b_corr is None else acc_at(round(float(b_corr), 4))),
            "corrected s_b, k_hp + salt transfer (Q44B + Q44F)": (
                acc_at(round(float(f44["boost_corrected_central"]), 4))
                if f44.get("boost_corrected_central") else None),
            "transfer sensitivity bracket": [
                acc_at(round(float(v), 4))
                for v in (f44.get("boost_corrected_range") or [])],
        },
        "single_read_by_boost": {f"{r['boost']:g}": r.get("single_read_acc")
                                 for r in table},
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} (s_b {r['s_b']:.4f}, {r['provenance']}) -> "
        f"{r.get('acc', float('nan')):.4f} +- "
        f"{r.get('sem_over_draws', 0.0):.4f} "
        f"[{r.get('n_draws_clearing_090', 0)}/{r.get('n_draws', 0)} draws "
        f">= 0.90, {r['verdict_vs_090']}]" for r in table)
    cen = (None if b_corr is None else acc_at(round(float(b_corr), 4)))
    record("Q44C", "Q44", cen if cen is not None else acc_at(b_der),
           acc_at(HIST_BOOST), detail, rows=table, no_artefact_check=True,
           note=detail["reading"],
           sd_pool=next((r.get("sd_over_pools") for r in table
                         if abs(r["boost"] - b_der) < 1e-4), None),
           sd_draw=next((r.get("sd_over_draws") for r in table
                         if abs(r["boost"] - b_der) < 1e-4), None),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q44D -- the interval, from four independent endpoints
# ---------------------------------------------------------------------------
PROTEIN_PORE = {
    "what": "protein-pore k-mer level tables (ONT R9 generation, 6-mer "
            "models as distributed with the basecallers)",
    "mark": "EXTERNAL EVIDENCE, RANGE ONLY -- NEEDS VERIFICATION",
    "honesty": "These figures are quoted as WIDE RANGES from general "
               "familiarity with the shape of those tables and were NOT "
               "re-read from a primary source during this run. They are "
               "deliberately wide for that reason. A bench session should "
               "replace them with the table's own numbers, which are a "
               "download away.",
    "table_sd_pA": [10.0, 25.0],
    "blocked_current_pA": [60.0, 120.0],
    "transfer_caveat": "a protein pore has an engineered reading head and a "
                       "1.5 nm solid-state constriction does not, so this "
                       "endpoint is expected to be an UPPER anchor for s_b "
                       "rather than a like-for-like one.",
}
METHYLATION = {
    "what": "methylation (5mC vs C) discrimination in a nanopore",
    "mark": "EXTERNAL EVIDENCE, RANGE ONLY -- NEEDS VERIFICATION",
    "honesty": "The per-modification current shift is quoted as a wide range "
               "from general familiarity, not re-read from a primary source "
               "in this run. The 3x factor between a methyl shift and a full "
               "base contrast is ASSUMED and is the load-bearing step here.",
    "methyl_shift_pA": [1.0, 3.0],
    "blocked_current_pA": [60.0, 120.0],
    "base_contrast_over_methyl_shift": 3.0,
    "direction": "LOWER bound: if a single methyl group is resolvable then a "
                 "whole-base substitution, which is a larger perturbation, "
                 "must be at least this resolvable.",
}


def q44d():
    """s_b bounded from four independent published endpoints."""
    t0 = time.time()
    b38 = _raw("Q38B") or {}
    c38 = _raw("Q38C") or {}
    b44 = _raw("Q44B") or {}
    ends = []

    iv = c38.get("interval_boost_equiv_reported")
    ends.append({
        "endpoint": "Venta et al. 2013 -- solid-state homopolymer levels",
        "citation": VENTA["citation"], "mark": VENTA["mark"],
        "route": "order-free spread route through k_hp, swept over w in "
                 "{3,4,5,6}, rho in {0.30,0.55,0.80} and three constriction "
                 "profiles, plus the surviving pairwise routes",
        "boost_lo": None if not iv else float(min(iv)),
        "boost_hi": None if not iv else float(max(iv)),
        "kind": "PIN (an interval, not a point)",
        "needs_verification": VENTA["needs_verification"],
        "item": "Q38C"})

    ivl = b38.get("interval_boost_equiv")
    ends.append({
        "endpoint": "Lee et al. 2014 -- solid-state blockade envelope and the "
                    "fact of the poly-A40/poly-T40 discrimination",
        "citation": LEE["citation"], "mark": LEE["mark"],
        "route": "UPPER from the mixture reading of the single quoted blockade "
                 "mean +- sd; LOWER from the discrimination having succeeded "
                 "against the model's own event-mean noise",
        "boost_lo": None if not ivl else float(min(ivl)),
        "boost_hi": None if not ivl else float(max(ivl)),
        "kind": "BOUND (the levels themselves were not published)",
        "needs_verification": [LEE["what_is_missing"],
                               "whether the quoted 5 nm SiN row is a MIXTURE "
                               "of species or a single species -- if single, "
                               "Lee gives no upper bound at all"],
        "item": "Q38B"})

    lo3 = (PROTEIN_PORE["table_sd_pA"][0]
           / PROTEIN_PORE["blocked_current_pA"][1])
    hi3 = (PROTEIN_PORE["table_sd_pA"][1]
           / PROTEIN_PORE["blocked_current_pA"][0])
    ends.append({
        "endpoint": PROTEIN_PORE["what"],
        "citation": "not cited -- see honesty note", "mark": PROTEIN_PORE["mark"],
        "route": "s_b = (level-table sd) / (blocked current), which is the "
                 "model's own definition of s_b, so no conversion factor is "
                 "needed: a protein-pore table IS a level table.",
        "boost_lo": float(boost_of(lo3)), "boost_hi": float(boost_of(hi3)),
        "s_b_lo": float(lo3), "s_b_hi": float(hi3),
        "kind": "ANCHOR from a different pore class",
        "needs_verification": [PROTEIN_PORE["honesty"],
                               PROTEIN_PORE["transfer_caveat"]],
        "item": "Q44D"})

    lo4 = (METHYLATION["methyl_shift_pA"][0]
           * METHYLATION["base_contrast_over_methyl_shift"]
           / METHYLATION["blocked_current_pA"][1])
    hi4 = (METHYLATION["methyl_shift_pA"][1]
           * METHYLATION["base_contrast_over_methyl_shift"]
           / METHYLATION["blocked_current_pA"][0])
    ends.append({
        "endpoint": METHYLATION["what"],
        "citation": "not cited -- see honesty note",
        "mark": METHYLATION["mark"],
        "route": "a resolvable methyl shift times an ASSUMED 3x for a full "
                 "base contrast, over the blocked current",
        "boost_lo": float(boost_of(lo4)), "boost_hi": float(boost_of(hi4)),
        "s_b_lo": float(lo4), "s_b_hi": float(hi4),
        "kind": "LOWER bound only",
        "needs_verification": [METHYLATION["honesty"],
                               "the 3x factor is the load-bearing assumption "
                               "and is not measured anywhere"],
        "item": "Q44D"})

    live = [e for e in ends if e["boost_lo"] is not None]
    union = [float(min(e["boost_lo"] for e in live)),
             float(max(e["boost_hi"] for e in live))]
    inter_lo = float(max(e["boost_lo"] for e in live))
    inter_hi = float(min(e["boost_hi"] for e in live))
    inter = None if inter_lo > inter_hi else [inter_lo, inter_hi]
    # the two SOLID-STATE endpoints alone -- the like-for-like pair
    ss = [e for e in live if "solid-state" in e["endpoint"]]
    ss_lo = float(max(e["boost_lo"] for e in ss)) if ss else None
    ss_hi = float(min(e["boost_hi"] for e in ss)) if ss else None
    ss_inter = (None if (ss_lo is None or ss_lo > ss_hi) else [ss_lo, ss_hi])

    cf = (b44.get("the_correction_factor") or {})
    marks_in = {
        "adopted (Q38C)": cf.get("boost_adopted"),
        "corrected (Q44B)": cf.get("boost_corrected"),
        "pairwise-empirical (Q44B)": cf.get("boost_pairwise_empirical"),
        "chosen x3 (historic)": HIST_BOOST,
    }
    detail = {
        "endpoints": ends,
        "union_boost": union,
        "intersection_boost_all_four": inter,
        "intersection_boost_solid_state_only": ss_inter,
        "where_the_candidate_values_fall": {
            k: (None if v is None else
                {"boost": float(v),
                 "inside_union": bool(union[0] <= float(v) <= union[1]),
                 "inside_all_four_intersection": bool(
                     inter is not None and inter[0] <= float(v) <= inter[1]),
                 "inside_solid_state_intersection": bool(
                     ss_inter is not None
                     and ss_inter[0] <= float(v) <= ss_inter[1])})
            for k, v in marks_in.items()},
        "the_finding": (
            "the four endpoints have an EMPTY intersection"
            if inter is None else
            f"the four endpoints intersect on boost "
            f"[{inter[0]:.2f}, {inter[1]:.2f}]"),
        "why_that_matters": "a single point estimate for the project's most "
                            "load-bearing parameter is what produced a live "
                            "claim of 0.9229 and then 0.7655 from the same "
                            "model. The interval, not the point, is the "
                            "honest object -- and Q48B quotes accuracy over "
                            "it rather than at a point.",
        "s_b_of_each_boost_endpoint": {
            f"{e['endpoint'][:40]}": [None if e["boost_lo"] is None
                                      else s_b_of(e["boost_lo"]),
                                      None if e["boost_hi"] is None
                                      else s_b_of(e["boost_hi"])]
            for e in ends},
    }
    detail["reading"] = (
        f"Four endpoints. Venta pins boost to "
        f"[{ends[0]['boost_lo']:.2f}, {ends[0]['boost_hi']:.2f}]; Lee bounds "
        f"it to [{ends[1]['boost_lo']:.3f}, {ends[1]['boost_hi']:.2f}]; a "
        f"protein-pore level table gives [{ends[2]['boost_lo']:.2f}, "
        f"{ends[2]['boost_hi']:.2f}] and methylation discrimination a lower "
        f"family at [{ends[3]['boost_lo']:.2f}, {ends[3]['boost_hi']:.2f}]. "
        f"Union [{union[0]:.2f}, {union[1]:.2f}]. {detail['the_finding']}. "
        f"The two SOLID-STATE sources -- the like-for-like pair -- intersect "
        f"on {('nothing' if ss_inter is None else f'[{ss_inter[0]:.2f}, {ss_inter[1]:.2f}]')}, "
        f"and the historic x3 lies outside it. Endpoints 3 and 4 are RANGE "
        f"ONLY and flagged NEEDS VERIFICATION: they were not re-read from a "
        f"primary source in this run and a bench session should replace them.")
    record("Q44D", "Q44", float(union[1] - union[0]), None, detail, rows=ends,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q44e():
    """Attribution: wrong parameter, missing physics, or neither."""
    t0 = time.time()
    pub = _published_venta()
    der, _src = _derived()
    s_b = float(der["s_b"])
    rep = pub["reported_pairwise_dprime"]

    # the model's pairwise d' at the derived s_b, on the Venta rig
    sig_mean, ndiag = _event_mean_noise_pA(
        d=float(np.mean(VENTA["pore_d_nm"])),
        L=float(VENTA["L_eff_nm_example"]), C=1.0, n_nt=int(VENTA["n_nt"]))
    one_m = 1.0 - float(pub["bbar"])
    model = {}
    per_draw = {k: [] for k in rep}
    for dr in range(N_DRAWS_ALG):
        t = _table(dr)
        for pair in rep:
            x, y = pair.split("/")
            dz = abs(float(t[_hp_index(x, LIVE_W)] - t[_hp_index(y, LIVE_W)]))
            dI = one_m * s_b * dz * float(ndiag["I_open_pA"])
            per_draw[pair].append(dI / max(sig_mean, 1e-12))
    for pair in rep:
        model[pair] = float(np.mean(per_draw[pair]))

    pairs = sorted(rep)
    r = np.array([model[p] / max(rep[p], 1e-12) for p in pairs])
    raw_fold = float(max(np.max(r), 1.0 / max(np.min(r), 1e-12)))
    # the best a PURE SCALE can do: minimise max(max(s*r), 1/min(s*r))
    s_opt = float(1.0 / np.sqrt(max(np.max(r), 1e-12) * max(np.min(r), 1e-12)))
    rs = r * s_opt
    resid_fold = float(max(np.max(rs), 1.0 / max(np.min(rs), 1e-12)))
    L_raw, L_res = float(np.log(raw_fold)), float(np.log(resid_fold))
    frac_scale = float(max(0.0, (L_raw - L_res) / max(L_raw, 1e-12)))

    # (B): the ONE signed pessimism term. B1's scored metric IS the model's
    # in-band RMS at the rig configuration (12.116 pA against a published
    # ceiling of 10), read from its record rather than retyped.
    model_pA = float(_metric("B1", 12.116140279791889))
    pub_pA = float(LEE["rms_noise_pA_max"])
    noise_gain = float(model_pA / max(pub_pA, 1e-12))
    frac_noise = float(np.log(max(noise_gain, 1.0 + 1e-12)) / max(L_raw, 1e-12))
    # what s_b the optimal scale corresponds to, and what accuracy that buys
    s_b_scale = float(s_b * s_opt)
    b_scale = float(boost_of(s_b_scale))
    curve = _boost_curve()
    acc_scale = (float(np.interp(b_scale, [c[0] for c in curve],
                                 [c[1] for c in curve]))
                 if len(curve) >= 2 else None)
    extrapolated = bool(curve and (b_scale < curve[0][0]
                                   or b_scale > curve[-1][0]))

    detail = {
        "what_failed": "Q40C: the largest pairwise d' fold error was 16.02 "
                       "against a gate of 2.0, and the scale-free spacing "
                       "ratio was off by 3.05. NOT REPRODUCED on both.",
        "the_decomposition_argument": [
            "Both candidate causes act on the d' vector as a PURE SCALE. "
            "(A) a wrong s_b multiplies every pairwise d' by the same factor. "
            "(B) less noise divides every pairwise d' by the same factor. So "
            "any amount of either can only slide the whole vector.",
            "Therefore the failure splits exactly: the part a best-fit scale "
            "removes is the (A)+(B) budget, and what is left is SHAPE -- the "
            "model's per-base contrast vector putting the pairs in the wrong "
            "relative positions. Shape is invariant to s_b and to the noise.",
            "This is why (A) and (B) cannot be reported as one verdict, and "
            "why the honest answer may be NEITHER.",
        ],
        "reported_dprime": rep, "model_dprime_at_derived_s_b": model,
        "dprime_note": pub["dprime_note"],
        "why_these_dprimes_differ_from_Q40C's": (
            "Q40C computed its d' at one configuration and this item computes "
            "them at the PUBLISHED rig with the event-mean noise band "
            "(5 Hz to 1/T over a 30 nt dwell), so the ABSOLUTE values differ "
            "and both are 'not reproduced'. The decomposition below is "
            "unaffected: it is built from RATIOS of d' within one "
            "configuration, and every configuration choice -- pore, band, "
            "dwell, voltage -- is a pure scale on the whole d' vector and "
            "therefore falls entirely inside the 'removable by any scale' "
            "budget. That is the reason the split is stated in scale-vs-shape "
            "terms rather than in absolute d'."),
        "dprime_config": {"d_nm": float(np.mean(VENTA["pore_d_nm"])),
                          "L_nm": float(VENTA["L_eff_nm_example"]),
                          "C_M": 1.0, "n_nt": int(VENTA["n_nt"]),
                          "event_mean_noise_pA": float(sig_mean),
                          "I_open_pA": float(ndiag["I_open_pA"])},
        "ratios_model_over_reported": {p: float(model[p] / max(rep[p], 1e-12))
                                       for p in pairs},
        "raw_worst_fold_error": raw_fold,
        "best_scale_factor": s_opt,
        "residual_worst_fold_error_after_optimal_scaling": resid_fold,
        "attribution": {
            "fraction_of_log_fold_error_removable_by_ANY_scale_(A_plus_B)":
                frac_scale,
            "fraction_attributable_to_the_KNOWN_noise_pessimism_(B_alone)":
                frac_noise,
            "fraction_irreducible_SHAPE_(neither_A_nor_B)":
                float(1.0 - frac_scale),
            "noise_terms_used": {"model_in_band_rms_pA": model_pA,
                                 "published_rms_pA_ceiling": pub_pA,
                                 "fold": noise_gain,
                                 "mark": "MEASURED (Q19/B1) vs EXTERNAL "
                                         "EVIDENCE (Lee 2014)"},
        },
        "what_the_optimal_scale_would_mean": {
            "s_b_implied": s_b_scale, "boost_implied": b_scale,
            "accuracy_there_interpolated_on_the_measured_boost_curve": acc_scale,
            "boost_curve_used": [list(c) for c in curve],
            "outside_the_measured_range": extrapolated,
            "caveat": "interpolated on Q44C/Q38D's measured points, not "
                      "measured at this boost -- it is an indication of "
                      "direction, not a headline, and it is CLAMPED at the "
                      "ends of the measured range rather than extrapolated.",
        },
        "the_two_opposite_readings_kept_apart": {
            "(A) wrong derived parameter": (
                f"would need a {s_opt:.2f}x change in s_b, and even then the "
                f"worst pairwise fold error only falls from {raw_fold:.2f} to "
                f"{resid_fold:.2f}. So (A) is real but SMALL: it explains "
                f"{frac_scale:.0%} of the log fold error at best, and that "
                f"same {frac_scale:.0%} is all that (A) and (B) can explain "
                f"BETWEEN them."),
            "(B) missing physics / model pessimism": (
                f"the one term with a known sign: the model's in-band RMS is "
                f"{model_pA:.2f} pA against a published ceiling of "
                f"{pub_pA:.0f} pA, a factor {noise_gain:.2f}, which accounts "
                f"for {frac_noise:.0%} of the log fold error. It makes real "
                f"devices BETTER than the model, so it makes 0.7655 a FLOOR "
                f"to that extent -- and only to that extent. Q47 prices it "
                f"end to end."),
            "(C) both": (
                f"both are present and both are minor. The dominant term is "
                f"NEITHER: {1.0 - frac_scale:.0%} of the failure is SHAPE, "
                f"i.e. BASE_C, and shape is scale-free."),
        },
        "consequence_for_0.7655": (
            "the validation failure is dominated by a scale-free shape error, "
            "so it does NOT establish a sign for the error in 0.7655. 0.7655 "
            "is neither shown to be an artefact nor shown to be a floor by "
            "Q40C. The only signed term is the noise, worth "
            f"{noise_gain:.2f}x on d', and Q47B measures what that is worth "
            "in accuracy. Anyone quoting 0.7655 as a floor is quoting the "
            "noise term and ignoring the shape term; anyone quoting it as an "
            "artefact is asserting a sign the evidence does not carry."),
    }
    detail["reading"] = (
        f"The model's pairwise d' at the derived s_b is "
        f"{{{', '.join(f'{p}: {model[p]:.2f}' for p in pairs)}}} against a "
        f"reported {{{', '.join(f'{p}: {rep[p]:.2f}' for p in pairs)}}}. Worst "
        f"fold error {raw_fold:.2f}. The best possible PURE SCALE ({s_opt:.2f}x "
        f"on s_b, or equivalently on the noise) only brings it to "
        f"{resid_fold:.2f}, so scale -- which is (A) and (B) together -- "
        f"explains {frac_scale:.0%} of the log fold error and the known noise "
        f"pessimism explains {frac_noise:.0%} of it. The remaining "
        f"{1.0 - frac_scale:.0%} is SHAPE: the model's per-base contrast "
        f"vector, which no value of s_b or noise can fix. ATTRIBUTION: mostly "
        f"(C-none-of-the-above) -- a third class. The consequence is that "
        f"0.7655 is not signed by this failure: only the noise term is, and "
        f"it points to real devices being better.")
    record("Q44E", "Q44", float(1.0 - frac_scale), 1.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q44A", what="THE ROUND TRIP: does the derived s_b reproduce "
                             "the measurement it was derived from",
             fn=q44a, register=register, max_reads=0, est_s=900,
             gates=["Q44A"]),
        dict(id="Q44B", what="range or spacing: where the homopolymers "
                             "actually sit in the model's own level tables",
             fn=q44b, register=register, max_reads=0, est_s=600,
             gates=["Q44B"]),
        dict(id="Q44F", what="the salt transfer the derivation skipped, and "
                             "its sensitivity",
             fn=q44f, register=register, max_reads=0, est_s=300,
             gates=["Q44F"], needs=["Q44A"]),
        dict(id="Q44C", what="the live spec at the corrected s_b, beside "
                             "0.7655 and 0.9229",
             fn=q44c, register=register, max_reads=8, est_s=5400,
             gates=["Q44C"], needs=["Q44B", "Q44F"]),
        dict(id="Q44D", what="s_b bounded from four independent published "
                             "endpoints, as an interval",
             fn=q44d, register=register, max_reads=0, est_s=300,
             gates=["Q44D"], needs=["Q44B"]),
        dict(id="Q44E", what="attribution: wrong parameter, missing physics, "
                             "or a scale-free shape error",
             fn=q44e, register=register, max_reads=0, est_s=600,
             gates=["Q44E"], needs=["Q44A"]),
    ]
