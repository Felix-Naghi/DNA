"""Writes HANDOFF_COMBINED.md section 7 between the XR markers, every number read from results/xr/headlines.json."""
import json, re, sys
sys.dont_write_bytecode = True
from src.xr.xr_common import ROOT, RESXR


def block(h):
    c = len(h["Q1_grid_cells_passing_OWW2"])
    return f"""<!-- XR-BEGIN -->
## 7. Obelisk x Reader run, 2026-11-28 (generated from `results/xr/headlines.json`; do not hand-edit)

Plan and gates: `PLAN_xreader.md` (committed before any compute; amendments A2a-1 and A1-1 dated
and additive). Premise ledger P1-P11 there. Checker: `python -m src.xr.xr_check` ({h['n_checks']} checks,
recomputes from primary tables). Decision package: `DECISION_PACKAGE_instrument.md`.

**What this is NOT.** None of it makes a cheap single-base de novo sequencer (session 13; Q75C).
Nothing here reopens single-base resolution, and no result below is evidence for the combination.

| item | status | headline (MEASURED in simulation unless marked) |
|---|---|---|
| Task 0 premises | CLOSED | 11 premises corrected or sourced (P1-P11); `BUILD_SPEC_FORK.md` is DEAD (absent), force window is a RECONSTRUCTION (ASSUMED) |
| Task 1 Q1 verification | **{h['Q1_verdict']}** | operating point (w=5, sigma=1.0, e=0.1, all CHOSEN): OWW-2 N3 AUC {h['Q1_OWW-2_N3_auc_ordered']}, EER {h['Q1_OWW-2_N3_eer_ordered']} against the 0.05 EER gate. The kill (AUC<0.75 on both) did NOT fire. Passes in {c}/24 cells: {h['Q1_grid_cells_passing_OWW2']} as [w, sigma, e]. My blind prediction of PASS was wrong. |
| GC control (Q1) | CLOSED | DC-blind AUC {h['Q1_OWW-2_N3_auc_dcblind']} vs ordered {h['Q1_OWW-2_N3_auc_ordered']} vs count-only {h['Q1_OWW-2_N3_auc_count']} (chance 0.5): the information is order, not GC |
| Task 1 Q2 localisation | CLOSED | OWW-2 P(err<=25) {h['Q2_OWW-2_real_dcblind_p25']} (DC-blind) vs chance {h['Q2_OWW-2_chance_p25']}, median error {h['Q2_OWW-2_real_dcblind_median']:.0f} nt; OWW-1 {h['Q2_OWW-1_real_dcblind_p25']} vs {h['Q2_OWW-1_chance_p25']}. DC-blind shuffle null {h['Q2_null_dcblind_p25_range']} |
| Task 1 Q3 discrimination | CLOSED | confusable non-overlapping pairs (eps 0.01, DC-blind, op point): pooled {h['Q3_H3a_pooled_dcblind']}; 192-way Monte Carlo top-1 {h['Q3_MC_top1_dcblind']} vs chance {h['Q3_MC_chance']}; count-only {h['Q3_MC_top1_count']}. The analytic predictor is UNRELIABLE (max gap to Monte Carlo {h['Q3_MC_vs_analytic_max_gap']}). Confusability tracks trace signal energy (Spearman {h['Q3_degeneracy_spearman_energy_w3']}): low-complexity windows collapse onto everything. Intermediate-H3a cells (neither 0 nor 1): {h['Q3_H3a_dcblind_OWW2_intermediate_cells']} |
| Task 2a rod fold | **{h['2a_verdict']}** | circular MFE (md.circ=1, Turner 2004, 37 C; reproduces the manuscript's pairing fractions) is BRANCHED: OWW-2 {h['2a_OWW-2_multiloops']} multiloops / {h['2a_OWW-2_hairpin_loops']} hairpin loops, OWW-1 {h['2a_OWW-1_multiloops']} / {h['2a_OWW-1_hairpin_loops']}; unbranched in {h['2a_OWW-2_ensemble_frac_unbranched']} and {h['2a_OWW-1_ensemble_frac_unbranched']} of 1000 ensemble samples. Total {h['2a_OWW-2_total_kT_37C']} kT / {h['2a_OWW-1_total_kT_37C']} kT at 37 C ({h['2a_OWW-2_total_kT_25C']} / {h['2a_OWW-1_total_kT_25C']} at 25 C); main axis carries {h['2a_OWW-2_axis_fraction']} / {h['2a_OWW-1_axis_fraction']} of pairs. Accessible hairpin loops (8-nt window, cost <= 5 kcal/mol): {h['2a_OWW-2_n_accessible_hairpin_loops_dd8_le5']} / {h['2a_OWW-1_n_accessible_hairpin_loops_dd8_le5']}. |
| Task 2b fork simulator | NOT RUN | registered run condition (unbranched rod and a cut site) not met. Barrier positions vs the Oblin-1 ORF and long-lived intermediates are therefore UNDETERMINED, not negative. |
| Task 3 | DELIVERED | `DECISION_PACKAGE_instrument.md`; paths renamed in section 2 and in `handoff13.py` |

**H-T status after this run.** H-T2 as framed (unzip the rod as one hairpin) is DEAD at the MFE and
ensemble level; a branch-aware or main-axis variant is untested and unregistered. H-T1 (obelisk
windows as the Phase 5 blind target) is conditional on the instrument reaching the passing corner of
the Q1 grid, which is a K1/K2/Gate C question this work cannot answer. H-T4 is done.

**Premises the brief and handoffs got wrong, newly found here:** P4 force window unsourced; P5 OWW-1
not read-confirmed; P6 no fork simulator; P7 registry_sim decoders/NO-CALL not reusable; P8 file was
already tracked; P10 old study numbers do not transfer; **P11 "rod-like" means extended and ~0.66
paired, not an unbranched hairpin**. My own errors in this run: the PASS prediction (Q1), the
"must return chance" wording for the shuffle null (A1-1), and a 0.10 checker threshold typed in
after the fact, which the checker now replaces with the A1-1 test.

**Reported, not done (obelisk repo is read-only here):** documents there that use "rod" to imply a
single hairpin should say "extended, branched fold, ~0.66 paired".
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
