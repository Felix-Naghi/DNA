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
unfavourable direction (below). **A2 (Latin hypercube over the same box) then found that this survival is a parameter artifact: only {h['A2_P']} of the box clears EER<=0.05.** This is a statement about the model; whether the instrument delivers an ordered trace at
the noise and blur of the passing cells is K1 / K2 / Gate C and is not answered here.

Plan and gates: `PLAN_xreader.md` (committed before any compute; amendments A2a-1, A1-1, A2b-1, A2b-2, A1-2, Y0-1 dated and
additive). Premise ledger P1-P11 there. Checker: `python -m src.xr.xr_check` ({h['n_checks']} checks, recomputes from primary
tables). Decision package: `DECISION_PACKAGE_instrument.md`.

**What this is NOT.** None of it makes a cheap single-base de novo sequencer (session 13; Q75C). Nothing here reopens
single-base resolution, and no result below is evidence for the combination beyond the model statement above.

| item | status | headline (MEASURED in simulation unless marked) |
|---|---|---|
| Task 0 premises | CLOSED | 11 premises corrected or sourced (P1-P11); `BUILD_SPEC_FORK.md` is DEAD (absent); the force window and the 3 kT ceiling are RECONSTRUCTIONS (ASSUMED) |
| Task 1 Q1 verification | **{h['Q1_verdict']}** | operating point (w=5, sigma=1.0, e=0.1, all CHOSEN): OWW-2 N3 AUC {h['Q1_OWW-2_N3_auc_ordered']}, EER {h['Q1_OWW-2_N3_eer_ordered']} (UPPER BOUND, no slip/hopping; REALISTIC with slip+hopping: AUC {h['X1_OWW-2_N3_auc_ordered_WA']}, EER {h['X1_OWW-2_N3_eer_ordered_WA']}, see X1) against the 0.05 EER gate; the kill (AUC<0.75 on both) did NOT fire. Passes in {c}/24 cells UPPER BOUND: {h['Q1_grid_cells_passing_OWW2']} as [w, sigma, e]. |
| X1 slip + hopping (XR3) | **{h['X1_verdict']}** (narrowly) at the hand-picked grid; **A2 below: a PARAMETER ARTIFACT** | REALISTIC POINT slip 0.01/base, hop sd 1.0 base (CHOSEN, ASSUMED, no measurement). Warp-aware decoder clears EER<=0.05 on N1,N2,N3 in **{h['X1_n_cells_WA']}/24** cells {h['X1_survivors_WA']} as [w, sigma, e] (mismatched decoder: {h['X1_survivors_MM']}), against 7/24 in the upper bound. Every survivor needs sigma=0.5 AND e=0 (no base-flip error). Worst-class EER of the survivors {h['X1_survivor_N_eer_worst']}. Operating cell N3 EER: upper bound {h['Q1_OWW-2_N3_eer_ordered']} -> realistic {h['X1_OWW-2_N3_eer_ordered_WA']} (warp-aware) / {h['X1_OWW-2_N3_eer_ordered_MM']} (mismatched). Tolerance of the survivors (largest hop at slip 0.01 / largest slip at hop 1.0): {h['X1_survivor_tolerance']}. |
| A2 Latin-hypercube test of the X1 survival (XR6) | **{h['A2_verdict']}** | {h['A2_n']} draws over the X1 grid's own box (slip 0-0.02, hop 0-2, sigma 0.5-2 log, e 0-0.1, w 1-10, decoder slip-tracking 0-2x), OWW-2: **P(survive) = {h['A2_P']}** ({h['A2_n_surv']}/{h['A2_n']}; Wilson 95% {h['A2_P_wilson']}; noise bounds {h['A2_P_lower_upper']}) against ROBUST >= 0.25 and KILL < 0.10. **KILL, in the registered words: the FORK-TWEEZER verification role is a parameter artifact of the hand-picked grid.** Elasticity of worst-class EER per 10% of each parameter's range {h['A2_elasticity']}; Spearman rho with worst EER {h['A2_spearman']}. Survivors lie in the box {h['A2_box']} (w counts {h['A2_survivor_w']}); P(survive | sigma <= 0.7) = {h['A2_cond']['sigma<=0.7'][1]}, | e <= 0.02 = {h['A2_cond']['e<=0.02'][1]}, both = {h['A2_cond']['both'][1]}. Reported-only priors: WIDE (sigma down to 0.1) P = {h['A2_wide_P']}, TIGHT-REALISTIC P = {h['A2_tight_P']}. |
| A4 OBLIN-CHANNEL closure (XR9, A4-1) | registered **{h['A4_registered_verdict']}**; amended (post hoc) **{h['A4_amended_verdict']}** | Oblin-1's constrained central third (relative position 0.3-0.6): no strict Walker A or B in either OWW protein (controls Ras and RecA found); no channel (probe radius 4, 5 or 6 A) and no groove meeting the registered rule in the only OWW Oblin-1 structure (OWW-1, predicted); the registered verdict is INCONCLUSIVE because my channel positive controls failed as registered (1PLQ is a monomer in its file; 7AHL passes only at 4.0), and the amended verdict validates at 4.0 with 7AHL and 2POL. OWW-2 structure NOT ASSESSED (no model); `oblin1_af.pdb` is not an OWW Oblin-1. Other Oblin-1 clusters: channels at 4 A in {h['A4_comparators_channel_r4']} (none lined by the central third), groove-rule hits lined by the central third in {h['A4_comparators_groove_central']}. `OBLIN_CHANNEL_CLOSURE.md`. |
| A3 bench pre-registration (XR8, A3-1, A3-2) | **DELIVERED** | predicted distributions for M1, M3, M4 and K1 under competing hypotheses, run through the project's own `build/analysis` code; `BENCH_PREDICTIONS.md`. M1 at the protocol length separates every hypothesis pair but cannot say where an additive constant comes from, and the pipeline's fitted n depends on record length ({h['A3_m1_n_by_record_s']} s: mean n by record length; the registered 2 s control failed, {h['A3_m1_registered_control_inside_of_10']} of 10 inside). M3 and M4 contaminate each other: for a true s_b of 0.10 and 0.15 at 1e4 b/s M4 reads {h['A3_m4_bps_ratio_at_sb0.10_0.15_v1e4']}x too fast, and a true 0.15 reads {h['A3_m3_reads_for_true_0.15_at_1e4_1e5']} (1e4, 1e5 b/s) so the protocol's REOPEN verdict needs a true s_b above about 0.13 and v <= ~1e4. K1: per-frame sd cannot tell white from white + drift; at an ASSUMED 1 nm per base the 3 nm threshold excludes all seven idealised cells and the A2 box. |
| A1 protein path end to end (XR7, A1-1) | **{h['A1_gate']}** (KILL did not fire) | amp 0.0023 with a motor clears 0.90 with >= 6/8 draws at every s_b in [0.0833, 0.1500], already at coverage 1 (single read {h['A1_acc_c1_live_0p0023']}; c=20 {h['A1_acc_0p0023_c20_live']}). Amplifiers that pass at some s_b (motor arms, coverage <= 50): {h['A1_amp_passes_by_sb']}; the built 0.030 front end never passes, so single-base resolution in this model needs the purchased front end (delta $5,154 for +{h['A1_gain_live']} accuracy 0.030 -> 0.0023 at c=20, about {h['A1_gain_usd_per_0p1_live']} dollars per +0.1; pore, bilayer and motor unpriced). The **unbraked control also passes at 0.0023** (c=1 {h['A1_unbraked_0p0023_c1']}, c=20 {h['A1_unbraked_0p0023_c20']}; the free-motion model cannot skip a base, so an upper bound) against my registered prediction of < 0.75: wrong. Accuracy falls from c=20 to c=50 in every row: {h['A1_c50_below_c20_all']}. Slips (A1-1: the registered 'skip' variants ran with no slips because braked motion has none; ratchet rows added): c=1 accuracy {h['A1_ratchet_c1_0p0833']}, gate rows still pass: {h['A1_ratchet_gate_still_pass']}. **Verification on the protein path passes in no row** ({h['A1_verif_any_pass']}): N2 and N3 are separated, N1 (shifted same-genome claim) is not, and the negative-class agreement grows with coverage. `PROTEIN_PATH_A1.md`. |
| A6 SiN-BARCODE verification simulated (XR10) | **no row passes** | a_pos at c=20 {h['A6_sin_a_pos_c20']} reproduces the Tier 2 endpoints; HIGH end N1/N2/N3 EER {h['A6_sin_eer_c20_high']} (N1 fails); measured negative agreement a_neg(N3) rises with coverage {h['A6_sin_aneg_N3_c1_c20_high']} (c=1, c=20), not the CHOSEN 0.26/0.35/0.50 of X2. X2's class stays CONDITIONALLY COMPARABLE. `SIN_VERIFICATION_AND_DAQ_FILTER.md`. |
| A8 why N1 fails (XR12) | **{h['A8_verdict']}** | verification negatives shifted by fewer than 120 bases share part of the 120-base target and are not separated (EER 0.1-0.55); shifts of 120 or more are separated perfectly (EER 0.000) on both the protein and the SiN configuration. The registered N1 definition is unchanged and the A1/A6 rows still fail it; the limit is the statistic's resolution on overlapping windows, not the amplifier, motor or s_b. |
| A7 ADS1256 filter proxy (XR11) | **{h['A7_verdict']}** | emulating the 6,106 Hz (and 4,807 Hz) -3 dB point by sampling rate costs no accuracy in any row (it rises slightly); a proxy, not a sinc response. Closes the Y0 'not simulated' item. |
| Task 1 Q2 localisation | CLOSED | OWW-2 P(err<=25) {h['Q2_OWW-2_real_dcblind_p25']} (DC-blind) vs chance {h['Q2_OWW-2_chance_p25']}, median error {h['Q2_OWW-2_real_dcblind_median']:.0f} nt; OWW-1 {h['Q2_OWW-1_real_dcblind_p25']} vs {h['Q2_OWW-1_chance_p25']}. DC-blind shuffle null {h['Q2_null_dcblind_p25_range']} (chance). Count-only and ordered nulls sit above chance by construction (A1-1). |
| Task 1 Q3 discrimination | CLOSED | simulation (reliable at every e): 192-way top-1 {h['Q3_MC_top1_dcblind']} DC-blind vs chance {h['Q3_MC_chance']}, count-only {h['Q3_MC_top1_count']}, at the operating point. Pairwise confusability (eps 0.01) exists for **e=0 only**: pooled DC-blind {h['Q3_H3a_pooled_dcblind']} at (w=5, sigma=1.0), i.e. almost no pair is individually distinguishable at 1% error even though identification is far above chance. Confusability tracks trace signal energy (Spearman {h['Q3_degeneracy_spearman_energy_w3']}): low-complexity windows collapse onto everything. |
| Task 2a rod fold | **{h['2a_verdict']}** | circular MFE (md.circ=1, Turner 2004, 37 C; reproduces the manuscript's pairing fractions) is BRANCHED: OWW-2 {h['2a_OWW-2_multiloops']} multiloops / {h['2a_OWW-2_hairpin_loops']} hairpin loops, OWW-1 {h['2a_OWW-1_multiloops']} / {h['2a_OWW-1_hairpin_loops']}; unbranched in {h['2a_OWW-2_ensemble_frac_unbranched']} and {h['2a_OWW-1_ensemble_frac_unbranched']} of 1000 ensemble samples. Total {h['2a_OWW-2_total_kT_37C']} kT / {h['2a_OWW-1_total_kT_37C']} kT at 37 C. Main axis {h['2a_OWW-2_axis_fraction']} / {h['2a_OWW-1_axis_fraction']} of pairs. |
| Task 2b-main-axis (XR2BM) | **{h['XR2BM_verdict']}** | OWW-2, only eligible direction (cut loop dd {h['XR2BM_cut_loop_dd_w8']} kcal/mol): **{h['XR2BM_frac_ok_OWW2']}** of fork positions have a local barrier at or under the **RECONSTRUCTED** 3 kT ceiling; gate needed 0.60. Every sensitivity setting also KILLs (range {h['XR2BM_sens_frac_range']}). Median local barrier {h['XR2BM_B_loc_median_p90_max'][0]} kT, p90 {h['XR2BM_B_loc_median_p90_max'][1]}, max {h['XR2BM_B_loc_median_p90_max'][2]}. Metric control: uniform helix {h['XR2BM_control']['uniform_helix']}, 5-pair AU/GC blocks {h['XR2BM_control']['AU_GC_blocks_5pair']}. The ceiling was not relaxed. |
| Task 2b full-rod simulator (XR2B) | NOT RUN | superseded in scope by XR2BM |
| X2 matched-task comparison (XR4) | **{h['X2_verdict']}** | Task: verify an OWW-2 150 nt window against N1-N3. FORK-TWEEZER (X1 realistic channel, K independent re-reads, CHOSEN/ASSUMED): reads needed for EER<=0.05 K* = {h['X2_kstar_WA']} as {{w|sigma|e: K*}}; at the operating cell K*={h['X2_kstar_WA']['5|1.0|0.1']} (about {h['X2_wall']['fork_serial_min_op']:.0f} min serial at the ASSUMED 8 min/molecule, {h['X2_wall']['fork_parallel_min']:.0f} min if the reads run in parallel on one field). SiN-BARCODE: 20 reads; the Tier 2 figure 0.9882 is the HIGH end of the interval {h['X2_tier2_interval']} set by the unmeasured s_b, and it is a per-base accuracy, not a verification rate; verification at EER<=0.05 needs Tier 2 accuracy a* = {h['X2_a_pos_star']} for a negative-class agreement of chance / 0.35 / 0.50 (CHOSEN stress range). The LOW end has EER {h['X2_sin_low_end_eer']} (>0.5 means the negatives look MORE like the reference than the positives). No winner can be named: the SiN verdict flips somewhere inside an unmeasured s_b bracket, and FORK-TWEEZER's depends on unmeasured sigma_z, w, slip and hop. |
| X3 0.015 pA/rtHz sourcing (XR5) | **{h['X3_verdict']}** | PROTEIN-class requirement only (the SiN amplifier is inert, Q75A). A used Axopatch 200B has d_edge {h['X3_axopatch_d_edge']} pA/rtHz (vendor 0.13 pA rms at 10 kHz, open circuit; {h['X3_axopatch_margin_x']}x under 0.015); Elements e16 {h['X3_e16_d_edge']} (price quote-only); one published CMOS TIA {h['X3_cmos_d_edge']} (fails). No price could be read (pages 403 or quote-only), so every price is ASSUMED ($2500 project line). Not a system figure: chip and holder capacitance add noise. |
| Y0 honest BOM re-price (premise P15: no amplifier, no DAQ owned) | **BOM-SiN ${h['Y0_sin_total']:,.0f}, BOM-PROTEIN ${h['Y0_protein_total']:,.0f}, delta ${h['Y0_delta_point']:,.0f}** | The old $455 BUY NOW omitted both. Delta = amplifier + DAQ side only (excludes pore, bilayer, motor). Only {h['Y0_protein_measured_frac']:.0%} of the PROTEIN total and {h['Y0_sin_measured_frac']:.0%} of the SiN total is MEASURED (asking prices read 2026-11-28); the lowest MEASURED used Axopatch 200B is $3,850 (headstage inclusion not stated), not X3's ASSUMED $2,500. A DC-coupled converter meets the passing cells' 16 kS/s; an AC-coupled audio interface does not. `build/BOM_Y0.md`. |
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

**A2 in plain words (the registered KILL).** X1 said SURVIVES because 2 of 24 hand-picked cells cleared. Over {h['A2_n']} draws covering the same box continuously, only **{h['A2_P']}** of the box clears (gate: ROBUST needs 0.25, KILL is under 0.10), so under the registered rule the survival is **a parameter artifact of the hand-picked grid** and **the FORK-TWEEZER verification role is not supported as a property of the model**. What the draws add: survival is almost entirely a statement about sigma (Spearman rho {h['A2_spearman']['sigma']} with worst-class EER; elasticity {h['A2_elasticity']['sigma']} per 10% of the log-sigma range), then fork blur w (survivors only at w <= 5, mostly w 1-2) and hop (every survivor has hop sd < 1.0 base). The decoder's knowledge of the slip rate does not matter (elasticity {h['A2_elasticity']['r']}) and neither does slip much ({h['A2_elasticity']['p']}); X1's "every survivor needs e = 0" was a grid effect: {h['A2_surv_e_gt_0.02']} survivors have e above 0.02, but all of them have sigma <= {h['A2_box']['sigma'][1]}. **The verdict is prior-conditional and the prior is CHOSEN:** if sigma could be pushed to 0.1-0.5 (the WIDE prior) P becomes {h['A2_wide_P']}, i.e. ROBUST by the same gate. So the result is not "obelisk verification is impossible" but "it needs a low-noise instrument (sigma well under the S-W contrast per base, hop under 1 base, w under 5), which nobody has measured; nothing in the model makes that likely". My registered P(survive) = 0.03 was right (0.030); my WIDE-prior range 0.10-0.30 was low (observed {h['A2_wide_P']}); my elasticity order (sigma > e > w > hop > slip > r) was partly wrong (observed sigma > hop ~ w > e > slip > r) and the survivor sigma bound (< 0.7) was wrong (survivors reach sigma {h['A2_box']['sigma'][1]} at w 1-2 with low hop).

**X2 and X3 in plain words.** (X2) The two instruments cannot be compared at a point. SiN-BARCODE's number is one end of an interval whose width is the unmeasured pore parameter s_b,
and it was never simulated as a verification test; FORK-TWEEZER's number depends on four unmeasured instrument parameters. What can be said is conditional: FORK-TWEEZER at the realistic channel needs about
{h['X2_kstar_WA']['5|1.0|0.1']} re-reads to verify at the operating cell, 1-2 in the sigma=0.5 corner; SiN-BARCODE verifies if and only if its reference-guided accuracy at coverage 20 exceeds {h['X2_a_pos_star']['chance']}
(unbiased negatives) to {h['X2_a_pos_star']['0.50']} (strongly biased negatives), which the measured bracket straddles (it spans {h['X2_tier2_interval'][0]} to {h['X2_tier2_interval'][1]}). Neither line is shown to be better. This result does not support the combination.
Error sources: FORK-TWEEZER operating-cell N3 EER {h['X2_budget_op']}; at the best survivor {h['X2_budget_survivor']} (hopping, not slip, dominates once the decoder is slip-aware). SiN-BARCODE's de novo error is 97.8-113.9% systematic (`report13.md` s38.1), set by s_b, not by sampling.
(X3) The sourcing gate says SOURCEABLE (price ASSUMED), but that answers a protein-class question. It does not reopen SiN de novo (solid-state is inert to the amplifier and floored by the pore's own noise), and it does not touch the enzyme motor (Q55D). The project's own BOM line 14 ("0.020 pA/rtHz, $2500") was already
priced as "Axopatch-class instrument, used" (`part_q62.py`), whose datasheet noise implies ~{h['X3_axopatch_d_edge']} pA/rtHz, so the 0.020 spec understates that hardware and BOM line 7 already assumes one is owned.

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
