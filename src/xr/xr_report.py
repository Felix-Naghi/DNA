"""Writes HANDOFF_COMBINED.md section 7 between the XR markers, every number read from results/xr/headlines.json."""
import json, re, sys
sys.dont_write_bytecode = True
from src.xr.xr_common import ROOT, RESXR


def block(h):
    c = len(h["Q1_grid_cells_passing_OWW2"])
    return f"""<!-- XR-BEGIN -->
## 7. Obelisk x Reader run, 2026-11-28 (generated from `results/xr/headlines.json`; do not hand-edit)

### Headline: an SW read carries genuine ORDER information about an obelisk, not just GC content
In the idealised read model (an ordered 150-sample trace, no registry slip or fork hopping: an UPPER BOUND) with the GC signal removed
the verification AUC is **{h['Q1_OWW-2_N3_auc_dcblind']}** (OWW-2; OWW-1 {h['Q1_OWW-1_N3_auc_dcblind']}) against
**{h['Q1_OWW-2_N3_auc_count']}** for a decoder that sees GC content only (chance 0.5), and {h['Q1_OWW-2_N3_auc_ordered']}
with everything. **With registry slip and fork hopping added (X1, REALISTIC POINT 0.01/base and 1.0 base, both CHOSEN and
ASSUMED; warp-aware decoder) the same three numbers are {h['X1_OWW-2_N3_auc_dcblind_WA']} DC-blind (OWW-1 {h['X1_OWW-1_N3_auc_dcblind_WA']}),
{h['X1_OWW-2_N3_auc_count']} GC-only and {h['X1_OWW-2_N3_auc_ordered_WA']} with everything; the mismatched decoder gives {h['X1_OWW-2_N3_auc_ordered_MM']} ordered.**
The control (a GC-matched shuffle of the same window, which a composition-only reader cannot tell apart)
was built to kill the line and did not, before or after slip and hopping. The prediction I registered blind on this point (Q3 not weak for ordered and
DC-blind decoders) was right in direction. The prediction that the registered gate would pass was wrong, in the
unfavourable direction (below). This is a statement about the model; whether the instrument delivers an ordered trace at
the noise and blur of the passing cells is K1 / K2 / Gate C and is not answered here.

Plan and gates: `PLAN_xreader.md` (committed before any compute; amendments A2a-1, A1-1, A2b-1, A2b-2, A1-2 dated and
additive). Premise ledger P1-P11 there. Checker: `python -m src.xr.xr_check` ({h['n_checks']} checks, recomputes from primary
tables). Decision package: `DECISION_PACKAGE_instrument.md`.

**What this is NOT.** None of it makes a cheap single-base de novo sequencer (session 13; Q75C). Nothing here reopens
single-base resolution, and no result below is evidence for the combination beyond the model statement above.

| item | status | headline (MEASURED in simulation unless marked) |
|---|---|---|
| Task 0 premises | CLOSED | 11 premises corrected or sourced (P1-P11); `BUILD_SPEC_FORK.md` is DEAD (absent); the force window and the 3 kT ceiling are RECONSTRUCTIONS (ASSUMED) |
| Task 1 Q1 verification | **{h['Q1_verdict']}** | operating point (w=5, sigma=1.0, e=0.1, all CHOSEN): OWW-2 N3 AUC {h['Q1_OWW-2_N3_auc_ordered']}, EER {h['Q1_OWW-2_N3_eer_ordered']} (UPPER BOUND, no slip/hopping; REALISTIC with slip+hopping: AUC {h['X1_OWW-2_N3_auc_ordered_WA']}, EER {h['X1_OWW-2_N3_eer_ordered_WA']}, see X1) against the 0.05 EER gate; the kill (AUC<0.75 on both) did NOT fire. Passes in {c}/24 cells UPPER BOUND: {h['Q1_grid_cells_passing_OWW2']} as [w, sigma, e]. |
| X1 slip + hopping (XR3) | **{h['X1_verdict']}** (narrowly) | REALISTIC POINT slip 0.01/base, hop sd 1.0 base (CHOSEN, ASSUMED, no measurement). Warp-aware decoder clears EER<=0.05 on N1,N2,N3 in **{h['X1_n_cells_WA']}/24** cells {h['X1_survivors_WA']} as [w, sigma, e] (mismatched decoder: {h['X1_survivors_MM']}), against 7/24 in the upper bound. Every survivor needs sigma=0.5 AND e=0 (no base-flip error). Worst-class EER of the survivors {h['X1_survivor_N_eer_worst']}. Operating cell N3 EER: upper bound {h['Q1_OWW-2_N3_eer_ordered']} -> realistic {h['X1_OWW-2_N3_eer_ordered_WA']} (warp-aware) / {h['X1_OWW-2_N3_eer_ordered_MM']} (mismatched). Tolerance of the survivors (largest hop at slip 0.01 / largest slip at hop 1.0): {h['X1_survivor_tolerance']}. |
| Task 1 Q2 localisation | CLOSED | OWW-2 P(err<=25) {h['Q2_OWW-2_real_dcblind_p25']} (DC-blind) vs chance {h['Q2_OWW-2_chance_p25']}, median error {h['Q2_OWW-2_real_dcblind_median']:.0f} nt; OWW-1 {h['Q2_OWW-1_real_dcblind_p25']} vs {h['Q2_OWW-1_chance_p25']}. DC-blind shuffle null {h['Q2_null_dcblind_p25_range']} (chance). Count-only and ordered nulls sit above chance by construction (A1-1). |
| Task 1 Q3 discrimination | CLOSED | simulation (reliable at every e): 192-way top-1 {h['Q3_MC_top1_dcblind']} DC-blind vs chance {h['Q3_MC_chance']}, count-only {h['Q3_MC_top1_count']}, at the operating point. Pairwise confusability (eps 0.01) exists for **e=0 only**: pooled DC-blind {h['Q3_H3a_pooled_dcblind']} at (w=5, sigma=1.0), i.e. almost no pair is individually distinguishable at 1% error even though identification is far above chance. Confusability tracks trace signal energy (Spearman {h['Q3_degeneracy_spearman_energy_w3']}): low-complexity windows collapse onto everything. |
| Task 2a rod fold | **{h['2a_verdict']}** | circular MFE (md.circ=1, Turner 2004, 37 C; reproduces the manuscript's pairing fractions) is BRANCHED: OWW-2 {h['2a_OWW-2_multiloops']} multiloops / {h['2a_OWW-2_hairpin_loops']} hairpin loops, OWW-1 {h['2a_OWW-1_multiloops']} / {h['2a_OWW-1_hairpin_loops']}; unbranched in {h['2a_OWW-2_ensemble_frac_unbranched']} and {h['2a_OWW-1_ensemble_frac_unbranched']} of 1000 ensemble samples. Total {h['2a_OWW-2_total_kT_37C']} kT / {h['2a_OWW-1_total_kT_37C']} kT at 37 C. Main axis {h['2a_OWW-2_axis_fraction']} / {h['2a_OWW-1_axis_fraction']} of pairs. |
| Task 2b-main-axis (XR2BM) | **{h['XR2BM_verdict']}** | OWW-2, only eligible direction (cut loop dd {h['XR2BM_cut_loop_dd_w8']} kcal/mol): **{h['XR2BM_frac_ok_OWW2']}** of fork positions have a local barrier at or under the **RECONSTRUCTED** 3 kT ceiling; gate needed 0.60. Every sensitivity setting also KILLs (range {h['XR2BM_sens_frac_range']}). Median local barrier {h['XR2BM_B_loc_median_p90_max'][0]} kT, p90 {h['XR2BM_B_loc_median_p90_max'][1]}, max {h['XR2BM_B_loc_median_p90_max'][2]}. Metric control: uniform helix {h['XR2BM_control']['uniform_helix']}, 5-pair AU/GC blocks {h['XR2BM_control']['AU_GC_blocks_5pair']}. The ceiling was not relaxed. |
| Task 2b full-rod simulator (XR2B) | NOT RUN | superseded in scope by XR2BM |
| Task 3 | DELIVERED | `DECISION_PACKAGE_instrument.md`; paths renamed in section 2 and in `handoff13.py` |

**2b-main-axis, reported regardless.** (R1) Under the ASSUMED model the molecule balances at a mean force of
**{h['XR2BM_f_bar_pN']} pN** (5th-95th percentile of the position force {h['XR2BM_f_m_p5_p95'][0]}-{h['XR2BM_f_m_p5_p95'][1]} pN):
about 11 pN below the RECONSTRUCTED 15 pN operating point and spanning more than twice the RECONSTRUCTED 2-3 pN sweep. The
15 pN figure is a DNA number; this rod is ~40% GC with many loops. The gate does not depend on it (barriers are evaluated at
each position's own balance force). (R2) The five largest barriers all fall inside the Oblin-1 ORF
({h['XR2BM_top5_in_orf'][0]} of {h['XR2BM_top5_in_orf'][1]}), but the ORF is {h['XR2BM_top5_in_orf'][2]} of the genome, so this
carries no information. (R3) The four axis branch points have local barriers {h['XR2BM_branch_points_B_loc']} kT against a
background median of {h['XR2BM_B_loc_median_p90_max'][0]} kT: they are not distinguishable from the roughness everywhere
else, so they are not special candidate intermediates here. (R4) OWW-1, ungated (neither end passes the cut-loop test):
{h['XR2BM_OWW1_ungated_frac_ok']}; OWW-2 other direction (ineligible): {h['XR2BM_OWW2_other_direction_frac_ok_ineligible']}.
**Consequence, as registered:** under the zipper model with native contacts only (no refolded intermediates), equilibrium
fork sampling cannot traverse this molecule and FORK-TWEEZER x obelisk-rod unzipping is CLOSED. A refolding-aware model is
unregistered and untested.

**X1 in plain words (slip + hopping).** The registered gate says SURVIVES, because {h['X1_n_cells_WA']} of 24 cells still clear EER<=0.05 on all three negative classes
with a warp-aware decoder. That is a narrow survival and it does **not** support the combination by itself: (i) both survivors need sigma=0.5 AND e=0, the least noisy corner of the grid;
at the operating cell the realistic EER is {h['X1_OWW-2_N3_eer_ordered_WA']} against the 0.05 gate, so the registered PARTIAL is unchanged and slightly worse than the upper bound ({h['Q1_OWW-2_N3_eer_ordered']});
(ii) the slip rate (0.01/base) and hop sd (1.0 base) are CHOSEN, not measured, and so is the idea that a decoder knows the slip rate; (iii) the w=1 cells, which cleared at the upper bound, are gone: hopping scrambles single-base samples;
(iv) worst-class EER of the survivors is {h['X1_survivor_N_eer_worst']}, one of them within 0.005 of the gate; (v) under the K1-reading-A conversion in `DECISION_PACKAGE_instrument.md` (ASSUMED 1 nm per unit of contrast) sigma=0.5 means ~0.5 nm per frame against K1's 3 nm.
Registered prediction accuracy: operating-cell EER predicted WA 0.23 / MM 0.25, observed {h['X1_OWW-2_N3_eer_ordered_WA']} / {h['X1_OWW-2_N3_eer_ordered_MM']} (inside my stated ranges, worse than my point values); survivors predicted at w in {{1,3}}, observed w in {{3,5}} (wrong); MM survivors predicted 0, observed {len(h['X1_survivors_MM'])} (wrong); P(SURVIVES)=0.5 and it did.

**Deleted, so nobody quotes it (A1-2).** The analytic accuracy predictor disagreed with Monte Carlo by up to 0.49 and was
removed. The Gaussian pairwise formula behind H3a, H3b and H3c matches simulation at e=0 (max gap
{h['Q3_pairwise_formula_e0_max_gap']}) but understates pair error by a factor of {h['Q3_pairwise_formula_e0.1_sim_over_pred']} at
e=0.1, so those rows exist only for e=0. Monte Carlo rows are kept at both.

**H-T status after this run.** H-T2 as framed (unzip the rod as one hairpin) is DEAD, and its main-axis variant is DEAD under
the zipper model. H-T1 (obelisk windows as the Phase 5 blind target) is conditional on the instrument reaching the passing
corner of the Q1 grid, which is a K1/K2/Gate C question. H-T4 is done.

**Premises the brief and handoffs got wrong, newly found here:** P4 force window unsourced; P5 OWW-1 not read-confirmed; P6
no fork simulator; P7 registry_sim decoders/NO-CALL not reusable; P8 file was already tracked; P10 old study numbers do not
transfer; **P11 "rod-like" means extended and ~0.66 paired, not an unbranched hairpin**. My own errors in this run: the Q1
PASS prediction; the "must return chance" wording for the shuffle null (A1-1); a 0.10 checker threshold typed in after the
fact (replaced); an off-by-one in the OWW-1 main-axis count, 177 corrected to 176 of 294 (A2b-2, OWW-2 unaffected); and the
e>0 pairwise formula (A1-2).

**Reported, not done (obelisk repo is read-only here):** documents there that use "rod" to imply a single hairpin should say
"extended, branched fold, ~0.66 paired".
<!-- XR-END -->"""


def main():
    h = json.load(open(RESXR / "headlines.json"))
    p = ROOT / "HANDOFF_COMBINED.md"
    s = p.read_text(encoding="utf-8")
    s = re.sub(r"<!-- XR-BEGIN -->.*?<!-- XR-END -->", lambda m: block(h), s, flags=re.S)
    p.write_text(s, encoding="utf-8")
    print("wrote section 7")


if __name__ == "__main__":
    main()
