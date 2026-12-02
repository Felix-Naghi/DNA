# PLAN_xreader.md: obelisk x Reader, pre-registration

Registered 2026-11-28, committed BEFORE any compute. Gates and kill conditions below never
move. Amendments are additive, dated, and appended under "AMENDMENTS". Machine-readable
mirror: rows `XR0`, `XR1`, `XR2A`, `XR2B` in `results/s13/prereg13.jsonl`.

Every number is tagged **MEASURED** (a file on disk or published measurement), **ASSUMED**
(taken from reasoning/literature, not checked here) or **CHOSEN** (a design choice of this
plan). **RECONSTRUCTION** marks anything derived from the lost `BUILD_SPEC_FORK.md`; the spec
wins if it resurfaces.

Blindness statement: before this commit I had looked only at the OWW FASTA headers/lengths
(898, 1012 nt). No decoder, fold, GC value or score on either genome exists on record.

## What this is NOT
None of this makes a cheap single-base de novo sequencer (session 13: de novo dead at the
MEASURED s_b bracket, 0.7148 +- 0.0085 vs 0.90; Q75C: no home-buildable front end reaches
0.90). A route to single-base resolution would need its own gate and would have to beat those
numbers on their own terms. Nothing here reopens it.

## XR0. Premise ledger (established from files, no compute)
| # | premise in the brief/handoff | truth, with file | status |
|---|---|---|---|
| P1 | SW keeps ~99% of 4-letter performance | task-dependent: classification 0.34-0.53, geometry 0.98, anomaly 0.99 (k6) / 0.89 (k4); `archive/report.md` | corrected in `HANDOFF_COMBINED.md` |
| P2 | H-T2 blocker (a) = unknown native seam | native seam irrelevant; a designed cut at an accessible apical loop is a design cost | corrected |
| P3 | `BUILD_SPEC_FORK.md` exists | searched, absent; `registry_sim/BUILD_SPEC.md` is the nanopore spec | recorded |
| P4 | "B=3 kT at 2-3 pN" is the calibration protocol's window | no primary source; Felix's reconstruction: 15 pN operating point, 2-3 pN sweep width, 3 kT barrier ceiling | RECONSTRUCTION, ASSUMED |
| P5 | OWW-1 and OWW-2 both circularity-confirmed | OWW-2 read-level (4 reads, seam depth 5, 0.66x); OWW-1 terminal repeat only, and a re-detection; `manuscript_layer1.md` L330-340, `confirm5_results.tsv` | OWW-2 primary, OWW-1 separate |
| P6 | the Reader fork simulator exists and is reusable | no fork simulator on disk | Task 2b is a from-scratch build |
| P7 | registry_sim HMM/DTW and a "NO-CALL rule" can be reused | HMM/DTW model nanopore velocity jitter; NO-CALL is a requirement statement (FINDINGS_PHASE6 s4), not code | Task 1 builds its own decoder and margin NO-CALL |
| P8 | `HANDOFF_COMBINED.md` is not in git | tracked since dc49b7ce | corrected |
| P9 | "first physical measurement on an obelisk" | synthetic circularised copy; wording is "first mechanical measurement of an obelisk rod's free-energy landscape, on a synthetic copy of a catalogued sequence" | corrected (Felix) |
| P10 | the 2-letter study's numbers speak to 150 bp windows | bag-of-k-mer whole genomes (chance 5%) and 1500-in-2000 bp splice | priors only, never evidence |

## TASK 1. What can an SW instrument do with an obelisk? (XR1)

### Targets
OWW-2 (1012 nt, PRIMARY) and OWW-1 (898 nt, reported SEPARATELY, never pooled) from
`obelisk/OWW_genomes.fasta`. Context panel: 300 genomes sampled with seed 20261128 from
`obelisk/obelisk_catalog.fasta` (7,202 sequences; MEASURED count). SW map: G,C -> 1 (S);
A,T/U -> 0 (W); windows containing other symbols are dropped. Windows are 150 nt (CHOSEN, from
the project summary's 150 bp barcode length). Genomes are circles, windows may wrap (CHOSEN).
SW is strand-symmetric, so the antisense strand has the same SW string reversed: the only
ambiguity is read direction, and every decoder searches both orientations.

### Read model (CHOSEN throughout; no tweezer measurement exists; K1 unpassed)
`s` = SW bits of the window. Per-base flip probability `e`. Trailing running mean of width `w`
(valid mode, so 150-w+1 samples). Additive Gaussian noise `sigma` per sample, in units of the
full S-W per-base contrast. Grid: w in {1,3,5,10} (project summary: "1-3 bp plausible", published
5-10 bp), sigma in {0.5,1,2}, e in {0, 0.1}. **Idealisation, stated in advance:** no fork
hopping, registry slip or indels, so every result is an UPPER BOUND for the instrument. The
model is force-controlled so the nanopore velocity-jitter HMM/DTW of `registry_sim` is not
applicable (P7); the decoder is the exact matched filter for the Gaussian channel, which is
what the HMM reduces to when there is no jitter. The decoder knows `w` and `sigma`, not `e`
(mismatched when e>0).

### Decoders
- **ORDERED**: LL(c) = -||y - t(c)||^2 / (2 sigma^2), candidates c = (offset, orientation).
- **DC-BLIND** (the GC-regressed arm): the same with the mean of `y` and of `t(c)` removed.
  This is the control Felix made mandatory: discrimination that survives it is not GC in disguise.
- **COUNT-ONLY**: sees only the mean of `y` (window GC content). The order-free arm; the
  information regime the 2-letter study actually measured.

### Q1 Verification (GATED)
Claim "this window is genome X at offset Y". Statistic T = max over orientation of LL(claim) -
LL(null), null = constant trace at the genome mean S fraction (smoothed). Positives: true source.
Negative classes, each reported separately:
- N1 same genome, shifted claim by d, |d| uniform in [10, L/2];
- N2 the other OWW genome at a random offset;
- N3 **GC-matched shuffle** of the true window (same S count, order permuted), claim = original
  offset. This is the Q1 form of the GC control;
- N4 near shifts d in {1,2,3,5} (reported, not gated).
n = 4000 per class per condition, fixed seeds. Metrics: AUC and EER with 200-bootstrap CIs.
**Chance: AUC 0.5, EER 0.5.**

**Operating point for the gate (CHOSEN, blind): w=5, sigma=1.0, e=0.1.** (e>0 so the gate can
fail; e=0 is reported as the upper bound.)
- **PASS (Tier 2 worthwhile):** OWW-2 EER <= 0.05 on each of N1, N2, N3 at the operating point.
  (0.05 is CHOSEN: a single-read error that repeat molecules compound down.)
- **KILL:** AUC on N3 < 0.75 (a CHOSEN 0.25 margin over chance 0.5) for BOTH OWW genomes at the
  operating point. Consequence, pre-committed: sections 2-4 of `HANDOFF_COMBINED.md` are
  rewritten around "the instrument cannot support obelisk labelling".
- Otherwise **PARTIAL**, with the failing class named.

### Q2 Localisation (not gated; distributions)
Unknown 150 nt window within the known genome, decoded by argmax over all 2L candidates.
Error = circular distance between estimated and true window start; orientation accuracy
separate. n = 4000 per condition. Report P(err=0), P(err<=5), P(err<=25), median, p90, p99, the
full histogram. **Chance (analytic, uniform on the circle): P(err<=5)=11/L, P(err<=25)=51/L,
median ~ L/4.** Empirical-null control: decode GC-matched shuffles of the source window (must
return chance). Headline = DC-BLIND arm; ORDERED and COUNT-ONLY alongside. NO-CALL: margin =
LL(best) - max LL over candidates >10 nt from the best; risk-coverage at coverage
{1, 0.9, 0.75, 0.5}, error = err > 10.

### Q3 Discrimination (not gated; headline is the GC-regressed number)
Panels: OWW-2 windows at stride 10; OWW-1 at stride 10; pooled OWW; catalogue context (stride
150, 300 genomes). Noiseless templates t_i. Distance d_ij = min over orientations of
||t_i - t_j||. Pairwise error P_ij = Q(d_ij / (2 sigma_eff)), sigma_eff^2 = sigma^2 + e/w
(ASSUMED approximation for flips; checked by Monte Carlo). "Distinguishable at error rate eps"
means P_ij <= eps, **eps = 0.01 (CHOSEN)**.
- **H3a (headline):** fraction of NON-OVERLAPPING window pairs with P_ij > eps, DC-BLIND arm,
  each genome separately, at the operating point and across the grid. ORDERED and COUNT-ONLY
  alongside. Chance: pairs that are indistinguishable give P=0.5.
- **H3b:** N_dist = size of a greedy maximal pairwise-distinguishable set (a lower bound; ceiling
  = panel size), DC-BLIND and ORDERED.
- **H3c:** shift resolution: smallest shift d at which >= 90% of windows are distinguishable
  from their own d-shifted copy.
- **Degeneracy:** connected components of the confusability graph; the lowest-decile windows by
  nearest-neighbour distance, tied to SW run-length entropy, longest SW homopolymer run,
  autocorrelation period and window GC.
- Monte Carlo check: N-way identification accuracy on the pooled panel with simulated reads
  (n=2000) for the three decoders. If it disagrees with the analytic prediction by > 0.05 the
  analytic number is reported as unreliable.

### Predictions, registered blind (NOT gates)
1. Q1 PASSES at the operating point; EER ~ 0 for N1 and N2; N3 and N4 are where it degrades.
   This is an UPPER-BOUND pass (no registry/hopping), so it is weak evidence about the
   instrument and is not to be reported as support for the combination.
2. Q3 is NOT weak for the ORDERED and DC-BLIND arms at w<=5, sigma<=1: the 2-letter study's
   classification weakness was an order-free (bag-of-k-mer, whole-genome) result and an ordered
   150-sample trace is a different information regime. This contradicts the brief's 0.1
   expectation. Weakness appears in the COUNT-ONLY arm and at (w=10, sigma=2).
3. Whatever SW can do here, it is limited by what the instrument delivers, which is K1/K2/Gate C
   and not answerable by this task.

## TASK 2a. The rod (XR2A). Compute, no spec, no simulator

Tooling: ViennaRNA (pip). **Folding convention matches the obelisk repo: `md.circ = 1`, default
Turner 2004 parameters, 37 C** (`phase2/scripts/rod_test.py`; sensitivity at 25 C). Parameter
set: Turner 2004 nearest-neighbour RNA (ViennaRNA default). The NN values are MEASURED in the
literature (optical melting, 1 M NaCl standard state); applying them to a bench buffer is
ASSUMED. Oblin-1 ORF coordinates from the obelisk repo's own `circular_orf.py`
(`find_circular_orfs`), accepted only if the ORF length equals the MEASURED `external_lookups.md`
values (OWW-1 208 aa, OWW-2 258 aa); otherwise reported as a premise problem.

Outputs per genome (OWW-2 primary, OWW-1 separate):
- **M1** circular MFE (kcal/mol) and total kT = -MFE/kT (kT at the folding temperature);
  paired fraction; number of pairs, helices, multiloops.
- **M2** rod-likeness: UNBRANCHED if the structure has no multiloop with >= 3 branches. If
  branched, the zipper landscape below is NOT computed and the result is "needs 2b".
- **M3** every hairpin loop and the exterior (circular closing) loop: size, and accessibility cost
  dd = MFE(8 contiguous nt forced unpaired at the loop) - MFE. **Gate G2a: an accessible cut site
  exists if at least one rod-terminal loop has dd <= 5 kcal/mol (CHOSEN; a 16-18 nt DNA:RNA
  guide hybrid is ASSUMED to be tens of kcal/mol, which dwarfs a few kcal of opening).**
  CLOSED(yes) / DEAD(no) for the cut-site question.
- **M4** zipper-model landscape (ASSUMED model: pairs open sequentially from the cut end, remaining
  pairs stay native, per Cocco-Marko-Monasson): G0(m) = eval_structure(structure with first m pairs
  removed) - eval(native). Non-native refolding intermediates are EXCLUDED (stated limitation).
- **M5** tilt: F(m; f) = G0(m) - f * x(m), x = 2 * d_nt * (nt opened), d_nt = 0.55 nm/nt
  (ASSUMED; sweep 0.45-0.65). Mean force f_bar = G0(M)/x_total. Sanity check S1 (a check on the
  RECONSTRUCTION, not a gate): f_bar should land in 10-20 pN. Trap depth
  D(f) = max over a<b of min(maxF[a,b]-F(a), maxF[a,b]-F(b)) on a grid f in f_bar +- 1.5 pN
  (the reconstructed 2-3 pN sweep). Proxy for the B <= 3 kT ceiling: **long-lived intermediates
  present iff D(f) > 3 kT for some f in the sweep.** It is a PROXY; the real gate is 2b.
- **M6** where the largest barriers/traps sit relative to the Oblin-1 ORF (genome coordinates of the
  opened pair), as counts against the ORF's share of the genome. Descriptive only.

Predictions, blind: obelisk rods are largely but not fully unbranched; D(f) > 3 kT in the sweep
for both genomes (RNA GC stems); an accessible cut site may or may not exist (genuinely open).

## TASK 2b. Fork simulator (XR2B). Build from scratch; NOT run until 2a reports
Own gate, registered now, blind to 2a:
- Model: RNA Turner-2004 landscape + force-dependent ssRNA elasticity (ASSUMED: WLC, Lp 1 nm,
  0.59 nm/nt contour) + linker/bead compliance (ASSUMED, spring k swept) -> measured-landscape
  F(z; f). All ASSUMED, RECONSTRUCTION of the lost spec.
- **PASS:** at least one of OWW-1/OWW-2 has D(f) <= 3 kT for every f in f_c +- 1.5 pN, with f_c
  the force at which the cumulative fork is half-way along the rod, with f_c in [12, 18] pN.
- **KILL:** both genomes fail. Consequence: H-T2 needs a different instrument configuration, not
  a different analysis. Say so and stop. **The window is never widened to fit.**
- Not run unless 2a finds the rod unbranched and a cut site exists (otherwise 2b has no object).

## TASK 3. Decision package (written, not decided; after 1 and 2)
One page for Felix: costs, measured ceilings, what K1 must return (K1 as written: z-precision
> 3 nm/frame at 1 kHz kills; the plan says >= 500 fps), what the $455 buy returns regardless,
and distinct names for the three "Path C"s. No document is to say "Path C" unqualified.

## Consistency checker
`src/xr/xr_check.py` recomputes every headline from the primary tables in `results/xr/` and
asserts equality with `results/xr/headlines.json` and with the numbers `handoff13.py` prints.
`handoff13.py` is patched (not `HANDOFF.md`) to add the x-reader section from those files.

## AMENDMENTS (additive, dated)
### A2a-1 (2026-11-28, POST HOC: registered after the 2a MFE run showed both circular folds branched)
Task 1 and the 2a MFE run are done; the 2a MFE result is: OWW-2 4 multiloops / 9 hairpin loops,
OWW-1 3 / 15, paired fractions 0.656 / 0.655 (these reproduce the obelisk manuscript's 0.655 and
0.656, `manuscript_layer1.md` L320, which validates the fold convention). Under the plan's own
rule the zipper landscape is therefore NOT computed and XR2B does not run. This amendment adds,
without changing any gate, a robustness question so that the DEAD is not an artefact of a single
MFE structure: (a) draw 1000 stochastic-backtrack structures from the circular ensemble at 37 C
(`md.circ=1`); report the fraction with zero multiloops and exactly two leaf loops (an unbranched
chain). Reading, CHOSEN in advance: >= 10% unbranched means MFE branching is not decisive and the
verdict becomes PARTIAL; < 1% means the branching is robust and the verdict stands as DEAD for the
single-hairpin geometry. (b) report the main axis (longest path in the loop tree) as pairs on the
axis / total pairs, descriptively. New premise P11: "rod-like" in the obelisk repo means extended
with ~0.66 pairing, not an unbranched hairpin.

### A1-1 (2026-11-28, after the Q2 grid ran: correction to my own registered wording)
The Q2 text above says the GC-matched-shuffle null "must return chance". That is wrong for the
DC-aware arms: the shuffle preserves the window's S count, which is exactly the information the
ORDERED and COUNT-ONLY decoders use, so they sit above chance on that null by construction
(observed: count-only null p25 up to 0.112 vs chance 0.05; ordered up to 0.077). The statement
that holds is: **the DC-BLIND arm returns chance on the shuffle null** (observed p25 0.043-0.064
over the whole grid). The checker tests that, with a tolerance of +0.02 absolute over the analytic
chance (a checker tolerance, CHOSEN, not a gate), and records the DC-aware excess as a finding.
No gate, kill condition or headline moved.

### A2b-1 (2026-11-28): Task 2b-main-axis, a new registered question (Felix's request). Gates fixed BEFORE any landscape compute.
Status of the original XR2B (full-rod fork simulator): still NOT RUN; this is a narrower, separate question, row `XR2BM`.
**Premise step (done, `src/xr/xr2bm_premise.py`, `results/xr/xr2bm_premise.json`; no landscape computed):** main axis is
DEFINED operationally as the path of maximum base-pair count between two leaf loops in the loop tree of the MFE circular fold
(exterior loop = weight-0 node, each pair = weight-1 node). Brute force over all leaf pairs from the stored fold file gives OWW-2
285/332 = 0.858 and OWW-1 177/294 = 0.602, matching the earlier figures. Ends: OWW-2 loop 305-314 (8 nt, opening cost dd 3.6 kcal/mol,
eligible) and loop 816-822 (5 nt, dd 6.0, NOT eligible); OWW-1 loops 70-74 (dd 5.4) and 519-525 (dd 5.7), neither eligible
(eligible = dd_w8 <= 5 kcal/mol, the XR2A threshold). So the only eligible OWW-2 direction is cut at 305-314, unzip toward 816-822.

**Model (ASSUMED, RECONSTRUCTION of the lost spec; Turner 2004 NN values MEASURED in literature, transfer to bench buffer ASSUMED):**
- Structure: OWW-2 MFE circular fold, md.circ=1, 37 C, from `xr2a_rod.json`. Linearise at the centre of the cut loop.
- Fork coordinate m = 0..M (M = 332 pairs), pairs removed in a fixed order, CHOSEN primary "branches as barriers": at each pair, remove
  it, then fully open every side-child subtree (5'->3', outer pair first, depth first), then continue to the axis child. Branch points
  are therefore traversed, not excluded. Sensitivity (not gating): sides-last order.
- E(m) = ViennaRNA `eval_structure` of the linear molecule with the first m pairs removed (native remaining pairs, NO refolding;
  stated limitation); G0(m) = E(m) - E(0).
- Extension x(m) = d_nt * (n_ext(m) - n_ext(0)), n_ext = nucleotides not enclosed by any remaining pair; d_nt = 0.55 nm/nt ASSUMED
  (sensitivity 0.45, 0.65). Conversion 1 pN nm = 0.14393 kcal/mol; kT = 0.61633 kcal/mol at 310.15 K.
- Position force: f_m = [G0(m+h) - G0(m-h)] / [x(m+h) - x(m-h)] in pN, h = 5 (CHOSEN; sensitivity 3, 10), one-sided at the ends.
- Landscape at that force: F_m(m') = [G0(m') - f_m x(m') * 0.14393] / kT for m' in [m-W, m+W], W = 10 (CHOSEN; sensitivity 5, 20).
- Local barrier B_loc(m): over local maxima k of F_m inside the window, a_k and b_k = the minima reached by descending left and right
  from k within the window (window edges count as ends); barrier(k) = F(k) - min(F(a_k), F(b_k)) (the deeper side: the fork must hop both
  ways). B_loc(m) = max barrier(k) over maxima whose [a_k, b_k] contains m; 0 if none.

**GATE (fixed now):** frac_ok = #{m in 0..M : B_loc(m) <= 3 kT} / (M+1), 3 kT = the **RECONSTRUCTED** barrier ceiling (Felix's reading,
ASSUMED, not a spec). **PASS iff frac_ok >= 0.60** on OWW-2 in the one eligible direction.
**KILL iff frac_ok < 0.60**, which is identical to "branch-point barriers exceed 3 kT at more than 40% of positions" (the two are
complementary by construction; there is no PARTIAL). On KILL: equilibrium fork sampling cannot traverse this molecule under the
zipper model and FORK-TWEEZER x obelisk is CLOSED; say so and stop. **The 3 kT ceiling is never relaxed to fit.** A verdict that
flips under a sensitivity setting is reported as FRAGILE, but the verdict at the registered setting stands.
Limitation recorded in advance: a zipper model with native contacts only excludes refolded intermediates, so a KILL here is a KILL
under that model, which is the registered question.

**Reported regardless (obelisk results either way):** (R1) the range of f_m (min, 5th-95th percentile, max) against the RECONSTRUCTED
15 pN operating point and 2-3 pN sweep width; (R2) the top-5 barrier positions (>= 5 positions apart) as genome coordinates of the pair
being opened, each flagged in/out of the Oblin-1 ORF (ORF = 0.765 of OWW-2; observed k of 5 vs that fraction, descriptive only);
(R3) every axis junction (branch point) as a candidate intermediate: its position, B_loc, and the escape depth of the nearest local
minimum of F at f_m; (R4) OWW-1 run identically, UNGATED, both directions, flagged ineligible (dd 5.4 and 5.7 > 5).
**Blind prediction:** KILL (frac_ok well below 0.60). Uncertainty lies in the metric definition, not the physics.

### A2b-2 (2026-11-28): correction to the main-axis count in A2b-1 and in the 2a ensemble file
Loops are nodes of the structure tree and base pairs are the edges between them, so a path of k loops contains k-1 pairs. My earlier
node-weight count equals that only when the path passes through the exterior loop (OWW-2: unchanged, 285/332 = 0.858) and overcounts by
one otherwise (OWW-1: 177 was wrong; **176/294 = 0.599**). Found by the self-check in `xr2bm_landscape.py` (axis from the rotated tree
must equal the premise count). The ensemble script was fixed and re-run with a fixed seed (20261128); both genomes now show 0 of 1000
unbranched samples (the earlier unseeded draw showed 1 for OWW-1). The gated question concerns OWW-2 only, so no gate, kill or verdict moved.

### A1-2 (2026-11-28, Felix's request plus a validation I added): the analytic predictor and the e>0 pairwise rows are deleted
The registered Monte Carlo check said an analytic number disagreeing by >0.05 "is reported as unreliable". It disagreed by up to 0.49,
and per Felix it is DELETED rather than retained (the column and all prose that cited it are removed; the old registered sentence is kept
here as history). I then tested the Gaussian pairwise formula P_ij = Q(d_ij / (2 sigma_eff)) that H3a, H3b and H3c are built on, by
simulation (`xr1_q3_pairwise_check.py`): at e=0 it matches (max gap < 0.01); at e=0.1 simulated pair error is 2.4-4.8x the formula, because
flips act on the signal and the decoder is mismatched. So the H3a/H3b/H3c rows at e=0.1 are DELETED too; analytic rows exist for e=0 only.
Q1, Q2 and the Monte Carlo identification rows are simulation, unaffected, and keep both e. The registered Q3 headline at the operating
point (e=0.1) therefore cannot be delivered analytically; it is reported as the Monte Carlo top-1 at e=0.1 and as H3a at e=0, w=5, sigma=1.
No gate moved: Q3 had none.

---

# QUEUE 2 (X1-X4), registered 2026-11-28, item by item BEFORE each item's compute

Standing authority from Felix: register, run, report, commit, next. Stop only for (a) irreversible or outside these repos,
(b) a premise conflict that changes an already-registered gate, (c) a kill that makes a later item pointless, (d) a request to
edit the obelisk repo. The obelisk repo is read-only here.

## Premise ledger, queue 2 (established from files, no compute; added before X1 compute)
| # | premise in the queue | truth, with file | effect on registered gates |
|---|---|---|---|
| P12 | "SiN-BARCODE Tier 2 reference-guided, 0.9882 at coverage 20" is a point value | 0.9882 is the **HIGH (best) end of an interval [0.2776, 0.9882]** over the MEASURED solid-state s_b bracket (boost 0.5598 at s_b 0.0266; the LOW end, boost 0.2962, is 0.2776). `report13.md` s37.6 / s38.1, `findings13.jsonl` ids Q52E, Q53B, Q56C. It is also a per-base **consensus accuracy given a reference**, which "biases toward the reference" (s37.6), not a verification statistic. DECISION_PACKAGE and HANDOFF quote 0.9882 without the interval. | none registered yet; binds X2 |
| P13 | the 0.015 pA/rtHz sourcing question is about SiN-BARCODE | The 0.015 threshold is a **protein-pore** result (Q75B: s_b bracket top 0.15, N=10; 0.020 gives 0.9076 at 7/8 draws, 0.015 gives 0.9533 at N=10). For the SOLID-STATE / SiN class Q75A found the front end INERT (0 of 84 rows clear 0.90; the whole 8x sweep spans 2.3 combined sd; the pore's own thermal noise floors i_white at ~0.023 pA/rtHz) and Q75D says line 14 "buys under one combined sd -- i.e. nothing" on SiN-BARCODE. `findings13.jsonl` Q75A/B/D, `build/BOM.md` s5. So 0.015 is not a requirement of the chosen line, and a failed sourcing gate cannot by itself close "de novo at every price" (the protein path is also blocked by the enzyme motor, Q55D, which no amplifier touches). | none registered yet; binds X3 |
| P14 | BOM line 14 is the only route to a good front end | BOM line 7 already assumes a used Axopatch 200B / Tecella Pico is OWNED ($0). Whether that class already reaches 0.015 in-band is exactly what X3 must establish from datasheets; it is not known from files. | binds X3 |

## X1. Registry slip + fork hopping in the Task 1 verification model (row `XR3`)
**Question.** Task 1 Q1 is an UPPER BOUND because the read model has no registry slip and no fork hopping. Turn it into an estimate.

**Channel model (all CHOSEN or ASSUMED; no tweezer measurement exists, K1/K2 unpassed):**
- *Registry slip* (accumulating): at each base advance of the read, with probability p_slip the registry slips by one base, +1
  (skip) or -1 (repeat) with equal probability. The cumulative offset d_i is clipped to +-12 (CHOSEN margin; the read may draw
  on up to 12 genome bases beyond the 150 nt window). Forward read: genome index claim + i + d_i; reverse read: claim + 149 - i - d_i.
- *Fork hopping* (stationary, non-accumulating): after the sliding mean (width w), sample j is taken at start position
  j + h_j instead of j, h_j i.i.d. rounded Normal(0, s_hop^2), clipped to the valid range.
- Per-base flips e applied to the slipped bit stream, as before. Noise sigma as before.
- Hop and w are both expressions of position uncertainty (w = blur from averaging, hop = residual sample-to-sample jitter). The
  model double-counts if both are large; the grid below lets the reader see each alone.

**Grid:** p_slip in {0, 0.005, 0.01, 0.02} per base (0.75 / 1.5 / 3 expected slips per 150 nt window at the three nonzero values),
s_hop in {0, 0.5, 1, 2} bases, crossed with the 24 (w, sigma, e) cells of Task 1. **REALISTIC POINT (CHOSEN, ASSUMED, not
measured): p_slip = 0.01, s_hop = 1.0.** Rationale: Gate C asks whether the fork localises to ~1 bp, so a residual position
uncertainty of ~1 base is the natural anchor; slip at 1.5 per window is a middle value. Neither is evidence; they are fixed now so they cannot be tuned.

**Decoders (the same registered ordered matched-filter family; Q1 statistic T = max over orientation of LL(claim) - LL(null), null = constant trace at genome mean):**
- **MM** (mismatched): the Task 1 matched filter unchanged (assumes no slip, no hop). Pessimistic.
- **WA** (warp-aware): forward algorithm over a drift state d in [-8, +8] (CHOSEN), start d=0, transitions stay (1-p), +-1 (p/2 each),
  where the decoder knows p_slip, w and sigma but NOT e and NOT s_hop (hopping is unmodelled noise). Emission uses the contiguous
  template starting at claim + d (forward) or claim - d (reverse). This is the best a competent pipeline does with a calibrated slip rate.
  At p_slip = 0 WA is identical to MM by construction.
- **VERDICT USES WA** (the more generous decoder), so a KILL cannot be an artefact of a deliberately blind decoder. MM is reported alongside.
- DC-blind and count-only arms are reported at the operating point only. DC-blind WA centres each drift template on the drift-0 template mean (approximation, stated).

**Metric and sampling:** same as Task 1 Q1 (AUC, EER on N1, N2, N3, N4; PASS needs OWW-2 EER <= 0.05 on each of N1, N2, N3). n = 4000 per
class at the realistic point and at p=0,s=0 (both genomes); n = 2000 per class on the rest of the channel grid (OWW-2 only, WA and MM). Fixed seeds, disjoint from Task 1.

**GATE (registered now).** At the REALISTIC POINT, with the WA decoder, over the 24 (w, sigma, e) cells for OWW-2:
- **SURVIVES iff at least one cell has EER <= 0.05 on each of N1, N2, N3.**
- **KILL iff no cell does.** Consequence, pre-committed: obelisk verification on FORK-TWEEZER is CLOSED; HANDOFF_COMBINED section 7 and
  DECISION_PACKAGE say so; X2 still runs (its FORK-TWEEZER arm then reports its own EER, not a pass).
- The REALISTIC EER everywhere the 0.886 and 0.890 appear is the WA value at the realistic point (operating cell w=5, sigma=1, e=0.1); the upper bound stays beside it.
- Reported regardless: the TOLERANCE MAP: for every cell, the largest (p_slip, s_hop) on the grid at which it still clears. That turns the kill into a hardware requirement.

**Control (checker, CHOSEN tolerance):** at p_slip = 0, s_hop = 0 the new generator must reproduce the stored Task 1 EERs within +-0.02 for all 24 cells (both decoders).

**PREDICTIONS, registered blind (NOT gates):** (1) Operating-point N3 EER at the realistic point: WA 0.23 (range 0.19-0.30), MM 0.25 (0.20-0.32). I expect a modest degradation at w=5 because the signal is
already weak against sigma=1, so the loss is small in absolute terms. (2) The cells most hurt are w=1 (a single slip desynchronises a matched filter; hopping sd 1 scrambles single-base samples).
(3) P(SURVIVES) = 0.5; if any cell survives it is at sigma=0.5, e=0, w in {1,3}. MM survives in 0 cells. (4) The tolerance map will show slip is the binding term for MM and hop for WA.
My Q1 prediction in Task 1 was wrong in the unfavourable direction; this one leans toward degradation on purpose.

**Marks:** p_slip, s_hop, slip/hop model, drift clip, D=8: CHOSEN/ASSUMED. All EERs SIMULATED.

## X2. Matched-task comparison, SiN-BARCODE vs FORK-TWEEZER (row `XR4`), registered 2026-11-28 before any X2 compute
Registered AFTER X1's result was in hand (X1 numbers are inputs here, so this registration is blind to X2's outcome but not to X1's).

**Task (the same on both).** "This molecule is the 150 nt window of OWW-2 at offset Y." Decision against the Task 1 negative classes N2 (the other OWW genome) and N3
(GC-matched shuffle of the true window), plus N1 reported. Threshold-free metric: EER.

**Premise P12 applies (recorded above):** the SiN-BARCODE Tier 2 figure 0.9882 is the HIGH end of the interval [0.2776, 0.9882] set by the unmeasured s_b, and it is a per-base
consensus accuracy against a reference, not a verification statistic. No SiN verification EER exists on file and none is simulated here (the s13 simulator takes ~300 s per finding and
was never run on non-matching molecules for this purpose). So the SiN side can only be DERIVED, with an ASSUMED negative-class model. Registered derivation:
- SiN verification statistic = number of agreements between the reference-guided consensus and the claimed 150 nt reference. True molecule: Binomial(150, a_pos), a_pos = the Tier 2 per-base
  accuracy at coverage 20 (MEASURED in simulation: 0.2776 at the LOW s_b end, 0.9882 at the HIGH end). Negative molecule: Binomial(150, a_neg), a_neg = chance agreement for a composition-matched
  molecule (0.26 for OWW-2's base composition, computed from the genome) PLUS a bias toward the reference that was never measured for a mismatched molecule. a_neg is therefore a
  STRESS RANGE, **CHOSEN**: {chance, 0.35, 0.50}. (The only measured reference effect, the +0.063 "leak", is a lift on matching molecules and is NOT used as a negative-class rate.)
- Reported: (a) the EER at the LOW and HIGH ends for each a_neg; (b) **a_pos\*** = the smallest a_pos giving EER <= 0.05 for each a_neg, which is the SiN-side requirement stated in the same units as Tier 2.

**FORK-TWEEZER side (simulation, X1 channel, REALISTIC POINT slip 0.01/base + hop sd 1.0 base, warp-aware decoder, CHOSEN/ASSUMED):** K independent reads of the same molecule (fresh noise, flips, slip and
hops each read; same orientation per molecule), log-likelihoods summed per orientation, then the registered statistic. K in {1,2,3,4,6,8,12,16,20}. Cells: the operating cell (5, 1.0, 0.1) and the cells that
cleared in X1 or came within 2x of the gate: (3, 0.5, 0.0), (5, 0.5, 0.0), (3, 0.5, 0.1), (5, 0.5, 0.1). n = 4000 per class. **K\*** = smallest K with EER <= 0.05 on N1, N2 and N3. Independence across
re-reads is ASSUMED (systematic, molecule-specific error is not modelled; Q27E found such common-mode terms on the nanopore side).

**THE COMPARISON METRIC (registered): reads per verified claim at EER <= 0.05, and wall-clock per verified claim.**
- Events: SiN-BARCODE = 20 (coverage 20, the Tier 2 definition); FORK-TWEEZER = K\* from the simulation.
- Per-read time: FORK-TWEEZER ~8 min per molecule (`PROJECT_SUMMARY` s11, ASSUMED, K2 unmeasured; serial figure; if several beads are in one field the wall-clock is the single-read time, ASSUMED parallelism).
  SiN-BARCODE: capture rate 0.1-10 events/s/nM (ASSUMED literature band, `part_q41.py`), translocation time unmeasured (bench step M4), so wall-clock is stated as a range with its basis, not a point.
- Per-molecule cost: SiN-BARCODE consumables $15 per run (`build/BOM.md` s3, ASSUMED); FORK-TWEEZER per-construct consumables (hairpin + digoxigenin + biotin + beads) are NOT in any file and will be reported as such.
- Error budget. FORK-TWEEZER: EER at the operating cell with each channel term removed in turn (noise only; + slip; + hop; + both), read from the X1 grid (n=2000, OWW-2). SiN-BARCODE: from files, the
  de novo per-read error is 97.8-113.9% SYSTEMATIC (`report13.md` s38.1; coverage cannot remove it) and the interval width is set by the s_b parameter (0.0141-0.0266), not by sampling.

**COMPARABILITY RULE (registered).**
- COMPARABLE AT A POINT iff both sides yield a point EER (or K\*) from files and simulation with a MEASURED (not bracketed) value of the parameter that dominates each side's error
  (SiN: s_b; FORK-TWEEZER: sigma_z, w, slip, hop).
- COMPARABLE CONDITIONALLY iff the sides can be put in common units (here: reads and hours per verified claim at EER <= 0.05) as a function of the unmeasured parameter. Then report the conditional table and name the measurement that resolves it. No winner is declared.
- NOT COMPARABLE otherwise, and say so.
- **BLIND PREDICTION:** CONDITIONALLY COMPARABLE (P=0.7); NOT COMPARABLE (0.25); AT A POINT (0.05). Neither parameter has been measured on either line, so no point comparison is possible. K\* at the operating cell = 7 (range 5-10: from
  AUC 0.818 -> d' ~1.3, needing d' ~3.3 for EER 0.05, so K ~ (3.3/1.3)^2 ~ 6.5 if reads were independent); K\* = 1 at (3,0.5,0) and (5,0.5,0); K\* = 2 at (3,0.5,0.1) and (5,0.5,0.1). a_pos\* between ~0.35 and ~0.6
  depending on a_neg, i.e. between the two Tier 2 endpoints for the lower a_neg values, which means the SiN verdict flips somewhere inside the unmeasured s_b bracket.
- Not a gate: nothing here can PASS or KILL a line. Its job is to stop the question being answered with a point value that neither side has.
**Marks:** a_neg stress range CHOSEN; Tier 2 endpoints MEASURED in simulation (ASSUMED inputs); 8 min/molecule ASSUMED; capture band ASSUMED; $15/run ASSUMED; K\* SIMULATED.

## X3. The 0.015 pA/rtHz sourcing question (row `XR5`), registered 2026-11-28
**NOT BLIND, stated plainly.** Before this registration I had already seen, via search results: the Axopatch 200B datasheet text "open-circuit noise of 0.13 pA rms (10 kHz)", one used-listing
snippet ($250, unverified, power-on only), no Tecella or Elements price. The registered rule below is nevertheless fixed before the sourcing is completed, and the datasheet figure is not used to choose it.

**Scope correction (P13, recorded above).** 0.015 pA/rtHz is the protein-pore requirement (Q75B), not an SiN requirement; on SiN the amplifier is inert (Q75A, Q75D) because the pore's own thermal
floor is ~0.023 and SiN binds on s_b. So this item answers "can the PROTEIN-class front end be sourced", and a SOURCEABLE verdict does NOT reopen SiN de novo. The model parameter is `i_white_amp`
(amplifier white-noise density, `cell50.py`); the channel adds the pore's thermal term in quadrature, so the amplifier-only figure is the right comparison.

**Quantity (registered).** In-band input-referred current-noise density of the amplifier at 8 kHz. Vendor datasheets give rms noise (pA) over a stated bandwidth B (Hz), open circuit. Two derived numbers:
d_white = rms / sqrt(B) (white-equivalent), and d_edge = sqrt(3) * d_white (the value at the band edge if the noise is the f^2-rising capacitor-feedback kind, the worst plausible shape). **A configuration meets 0.015 iff d_edge <= 0.015 pA/rtHz.**
Open-circuit headstage is NOT the system: input capacitance of chip, holder and cell adds noise that datasheets quote only for specific holders, so a PASS here is "the amplifier is not the limit", not "the system reaches 0.015".

**GATE (the user's, with scope per above).** SOURCEABLE iff at least one configuration has d_edge <= 0.015 AND an all-in price (headstage + amplifier + digitiser) <= $5000.
**KILL iff none does on ASSUMED-or-better evidence.** Consequence, pre-committed: protein-class de novo is closed at every price reachable here and that is the project's answer (the enzyme motor, Q55D, is a separate blocker that this item does not touch). If a configuration meets the density but its price rests only on ASSUMED evidence the verdict is
**SOURCEABLE (price ASSUMED)**, never a bare SOURCEABLE.

**Price marks (registered).** MEASURED = a price I read on a fetched vendor or listing page (URL and date recorded, asking price, not a transaction). ASSUMED = anything from a search snippet, memory, a range, or a page I could not read. No price is called MEASURED on the strength of a search result alone.
**Candidates:** (1) used Axopatch 200B (capacitor feedback); (2) Tecella Pico 2; (3) Elements eONE / Chimera class; (4) integrated CMOS TIA (user's range $2000-20000; check against the 2025 review arXiv 2504.07734); (5) home-built discrete TIA (Q75C ceiling >= 0.03, ASSUMED); (6) BOM line 14 as written ($2500, spec 0.020, ASSUMED).
**PREDICTION:** SOURCEABLE (price ASSUMED) via (1), because a capacitor-feedback headstage has no feedback-resistor thermal noise; a price I can read and mark MEASURED will be hard to get; (2) and (3) specs will not be retrievable from public pages; (4) will not be pinned below $5000 on public evidence.
**Marks:** every number below tagged in the report row, not in a footnote.

## X4. Consolidation (no gate; a document)
`OBELISK_X_READER.md`, generated by `src/xr/xr_final.py` from `results/xr/headlines.json` and `HANDOFF.md`; the checker fails if the file differs from the regeneration.
Written 2026-11-28 after X1-X3. Registered here for the record: it states only what the tables and files say, labels RECONSTRUCTED / ASSUMED / CHOSEN / MEASURED in the row, and does not edit the obelisk repo.

## Y0. Honest re-price of the BOM, two paths (row `Y0`), registered 2026-11-28 before any price lookup or DAQ calculation
**Premise correction (Felix, recorded as P15).** `build/BOM.md` lines 7 (amplifier) and 8 (DAQ) say "$0, ASSUMED already owned". Felix owns NEITHER. Both lines are FALSE as written and the "$455 BUY NOW" total (`handoff13.py` s228, `part_q74.py`) is wrong. BOM.md is generated by `part_q74.py` (session 13, locked); it is NOT regenerated or edited in place here. The correction is a new generated file `build/BOM_Y0.md` plus a pointer erratum at the top of `build/BOM.md`.

**Two BOMs, not one.** Requirement differs by more than an order of magnitude by path:
- **BOM-SiN (SiN-BARCODE, reference-guided):** amplifier <= 1 pA/rtHz (BOM line 7's own spec). Q75A/Q75D: the front end is INERT on SiN above the pore's own ~0.023 pA/rtHz floor, so a home-built TIA at the Q75C 0.030 ceiling already sits at SiN's physical floor. Priced with a BUILT front end (RO10's $150 TIA + shielding, itemised parts list).
  Scope note, stated so it is not lost: this is the BARCODE path. SiN de novo is a different claim and Q75A found 0 of 84 rows clearing 0.90 at any i_white; nothing here reopens it.
- **BOM-PROTEIN:** needs d_edge <= 0.015 pA/rtHz (X3 / XR5), so a PURCHASED Axopatch-class or Elements-class instrument. The enzyme motor (Q55D) is a separate blocker and is NOT in this BOM, as in BOM.md s4.

**Price marks (carried from X3, unchanged).** MEASURED = an asking price I read on a fetched vendor or listing page (URL and date recorded; asking, not transacted). ASSUMED = search snippet, memory, range, a page I could not read, or a figure from a project file. A quote I cannot obtain is NOT AVAILABLE, never a number. **I cannot send a quote request (outward-facing, needs Felix's approval); I draft the text for Tecella and Nanion/Elements and mark those lines NOT AVAILABLE until a reply exists.** Every line carries low / point / high; the point is the lowest MEASURED listing if one exists, else the midpoint of an ASSUMED range (CHOSEN rule). Totals are reported as point with [low, high], plus the fraction of dollars that is MEASURED.

**DAQ specification question (answered from the model, registered rule).** The passing cells are the Q75 rows (protein s_b 0.0833-0.15 at i_white <= 0.020; SiN at the live spec); `protein_pore_kw` inherits `SOLID_STATE` v_bases 1000 b/s and f_sample 16 kHz (`cell50.py`), so the acquisition those cells assume is **16 kS/s with an 8 kHz Nyquist band** (the Q75 docstring's 8 kHz). The Q61B sweep shows that below 16 samples/base the model loses accuracy, so 16 kS/s at 1000 b/s is a floor, not a slack margin. A DAQ MEETS the requirement iff ALL of: (a) sample rate >= 16 kS/s per channel with an anti-alias filter at <= 8 kHz available upstream (the amplifier's Bessel counts); (b) **DC-coupled** input (the blocked-current LEVEL is the signal; AC coupling with corner f_hp droops a level held for t by exp(-2 pi f_hp t) and the barcode event is ~150 ms); (c) quantisation noise q/sqrt(12) adds <= 5% in quadrature to the SMALLEST in-band noise rms of the passing cells, with full scale chosen to cover 2x the open-pore current; (d) input range accepts the amplifier output (ex. +-10 V) without an AC-coupled or clipping stage. In-band noise is taken from `cell50.py`'s analytic white+pink split, not typed in. Verdict per candidate: MEETS / FAILS (which clause).

**Reported, no gate.** BOM-SiN total, BOM-PROTEIN total, DELTA = PROTEIN - SiN (the stated cost of single-base resolution on the amplifier-plus-DAQ side only: pore, chips and consumables are common), and the same with only MEASURED lines. The decision-relevant number is the delta; if it rests on ASSUMED prices the report says so in the same sentence.

**BLIND-ish PREDICTION (stated before lookup; I know rough ranges from memory, so not fully blind):** BOM-SiN buy-now $700-1,100 (built TIA + a used DC-coupled 16-bit DAQ); BOM-PROTEIN $3,500-8,000; DELTA $3-7k; at most ~40% of lines MEASURED (eBay and vendor pages are often blocked); a standard 24-bit AC-coupled audio interface FAILS clause (b); a DC-coupled 24-bit device MEETS all four.
**Marks:** every price MEASURED/ASSUMED/NOT AVAILABLE on its row; 16 kS/s MEASURED-in-model (code), band edge CHOSEN by the model; 5% quantisation criterion CHOSEN; DC-coupling droop rule DERIVED.

### Y0 result note (2026-11-28, written after the run; the registration above is unchanged)
`src/xr/y0_bom.py` -> `results/xr/y0_bom.json`, `build/BOM_Y0.md`, `build/QUOTE_REQUESTS_Y0.md`; checker rows "Y0 ..." (20 checks). Prices were read by fetching pages (HTTP 403/429/timeouts blocked eBay, Equipnet, Digi-Key, Mouser, Perfect Circuit, LabJack, Digilent, NI used listings).
**Predictions vs outcome.** BOM-SiN $700-1,100 -> $763 (hit). BOM-PROTEIN $3,500-8,000 -> $5,917 (hit). Delta $3-7k -> $5,154 (hit). "at most ~40% of lines MEASURED": by line count 2 of 16 lines on the protein path and 1 of 20 on the SiN path are MEASURED (hit); by DOLLARS 66% of BOM-PROTEIN (one expensive MEASURED line) and 5% of BOM-SiN. AC-coupled audio ADC FAILS on DC coupling (hit). "A DC-coupled 24-bit ADC MEETS": the ADS1256 board does; the DC-coupled audio-class ES-9 is UNDETERMINED because its noise spec could not be read (partly missed).
**Errors caught in this item before commit, recorded:** (1) a draft sentence said a 16-bit DAQ fails the quantisation clause on the protein path; the computed numbers say it passes by a factor of ~140 once the amplifier gain fills the converter; the sentence was removed and the finding corrected. (2) X3's "$2,500" Axopatch price was ASSUMED and is now contradicted by the lowest price read ($3,850 amplifier alone); X3's registered verdict is NOT edited (under its own lowest-case rule it still clears), but at the point estimate amplifier + headstage + DAQ is above X3's $5,000 cap.
**Not done, by rule:** no quote request was sent (outward-facing); Tecella, Elements and new-Axopatch prices remain NOT AVAILABLE. The effect of the ADS1256's 6.1 kHz filter (vs the model's 8 kHz Nyquist) on accuracy was not simulated.

### Y0-1 (2026-11-28, Felix): the SPI host is owned
Premise P16: Felix owns a Raspberry Pi. The `daq.host` line ($60 ASSUMED, [$0, $100]) is dropped from BOTH totals; it cancels in the delta, so the delta is unchanged and BOM-SiN falls by $60 (about $703). Not a gate change. The quote-request drafts gain a single fill-in block and a one-line "Resolves:" statement naming the spec each quote settles. Sending stays Felix's.

---

# QUEUE 3 (A1-A5), registered 2026-11-28, item by item BEFORE each item's compute

Standing authority (Felix): register, run, log to `build/RUN_LOG.md`, commit, next. Stop only for an irreversible or out-of-repo action, an outward-facing action,
a premise conflict that changes a registered gate, or a need to write in the obelisk repo (read-only here). Corrections carried, not rediscovered: BOM lines 7-8 NOT OWNED;
0.015 pA/rtHz is a protein requirement, not SiN; Tier 2's 0.9882 is the top of [0.2776, 0.9882] and is per-base consensus; X3's $2,500 is contradicted by a measured $3,850-4,160
listing (no headstage stated); "B = 3 kT" and "15 pN" are RECONSTRUCTED (the rod balances at ~3.8 pN); "rod" = extended, ~0.66 paired; K1 has two readings (A: >3 nm/frame at 1 kHz kills;
B: >=500 fps, no precision), both carried. The paste that carried this queue ended mid-A5 and omitted "section R" (queue refill rule); recorded in RUN_LOG.

## A2. Is the X1 survival real? Latin hypercube (row `XR6`)  [A2 is registered and run before A1 because it reuses the existing X1 simulator unchanged and is cheap]
**Question.** X1 declared SURVIVES because 2 of 24 hand-picked grid cells cleared EER<=0.05 at ONE chosen channel point. Does survival hold over the channel's plausible parameter space, or is it a corner artifact?

**Design (all CHOSEN; no measurement exists).** N_draw = 4000 (>= 2000 required) points from a scrambled Latin hypercube (scipy.stats.qmc.LatinHypercube, seed 20261128), OWW-2 (primary), same simulator as X1
(`x1_channel.channel_reads`, `wa_scores`, `arm_scores_claim`; nothing in them changed). Per draw n = 1500 per class (pos, N1, N2, N3), seed = 900000 + draw index. Parameters and PRIMARY PRIOR (= the X1 grid's span, so the LHS replaces
the hand-picked grid by a continuous cover of the same box):
| parameter | range | scale |
|---|---|---|
| p_slip (registry slip per base) | [0, 0.02] | uniform |
| s_hop (fork-hop sd, bases) | [0, 2.0] | uniform |
| sigma (noise, units of S-W contrast per base) | [0.5, 2.0] | log-uniform |
| e (base-flip probability) | [0, 0.1] | uniform |
| w (fork blur, bases) | {1,...,10} | uniform integers |
| r (decoder slip-tracking: decoder's assumed slip = r x p_slip) | [0, 2] | uniform; r=0 is the mismatched decoder, r=1 a perfectly calibrated one, r=2 doubles the true rate |
A draw SURVIVES iff the decoder's EER <= 0.05 on each of N1, N2, N3 (the X1 criterion, unchanged). r=0 is scored with the Task 1 matched filter (MM); r>0 with the warp-aware forward algorithm (drift range +-8) at the assumed slip.
**Prior is a CHOSEN input and the verdict is conditional on it.** Two reported-only sensitivity priors (2000 draws each, cannot change the verdict): WIDE (sigma log-uniform [0.1, 2.0], everything else as primary) and TIGHT-REALISTIC
(p_slip [0.005, 0.015], s_hop [0.5, 1.5], r [0.5, 1.5], the rest primary).

**GATE (fixed now).** P(survive) = survivors / 4000 on the PRIMARY prior, with a Wilson 95% CI.
- **ROBUST iff P >= 0.25.**
- **KILL iff P < 0.10.** Consequence, pre-committed: the FORK-TWEEZER verification role is a parameter artifact of the hand-picked grid; HANDOFF_COMBINED section 7 (generated by `xr_report.py`) and `OBELISK_X_READER.md` (`xr_final.py`) are rewritten to say so in those words.
- **FRAGILE** in between (0.10 <= P < 0.25): survival is real but occupies a minority of the box; reported with the surviving region.
Interpretation of "P(any cell clears)": each LHS draw plays the role of one grid cell (a full (w, sigma, e) x channel setting); P is the fraction of the box that clears. Estimation noise: a draw's EER is from 1500 samples (SE ~0.006 at 0.05), so draws whose worst-class EER is within [0.04, 0.06]
are counted and reported as AMBIGUOUS, with P recomputed counting them all as survivors (upper) and all as failures (lower); the gate uses the point criterion above, and a verdict that flips between lower and upper is called NOISE-LIMITED, not changed.

**Reported regardless.** (1) Per-parameter ELASTICITY, defined now: OLS of ln(worst-class EER) on the six parameters each scaled to [0,1] (ln sigma for sigma), coefficient x 0.1 = fractional change in worst-class EER per 10% of the parameter's range; plus Spearman rho of each parameter with worst-class EER, plus
a logistic regression of survival on the same scaled parameters (standardised coefficients); bootstrap (200) CIs on all. (2) Survival probability by quintile of each parameter. (3) The survivors' box: min/max of each parameter among survivors. (4) Conditional survival: P(survive | sigma <= 0.7), P(survive | e <= 0.02), and both. (5) Draws with e > 0 that survive, if any (X1 found none).
**PREDICTION (registered; NOT blind to X1's grid results, which are inputs).** P(survive, primary) = 0.03 (plausible range 0.01-0.08), i.e. **KILL (P 0.75)**, FRAGILE 0.20, ROBUST 0.05. Elasticity ranking: sigma > e > w > s_hop > p_slip > r. Survivors concentrated at sigma < 0.7 and e < 0.03 with w in 2-6. WIDE prior P in 0.10-0.30 (more room below sigma 0.5), which would be stated as "survival is possible only at sigma the model grid did not examine".
**Marks.** Every parameter range CHOSEN (the prior); the channel model CHOSEN/ASSUMED as in X1; EERs SIMULATED.

### A2 result note (2026-11-28, written after the run; the registration above is unchanged)
`src/xr/a2_lhs.py` -> `results/xr/a2_lhs_{primary,wide,tight}.json`; `a2_analyze.py` -> `a2_summary.json`; checker rows "A2 ..." (22 checks). **Verdict KILL**: P(survive) = 121/4000 = 0.0302 (Wilson [0.0254, 0.036]; ambiguity bounds [0.023, 0.039]; both bounds KILL). Registered consequence executed: s7 and OBELISK_X_READER say the FORK-TWEEZER verification role is a parameter artifact of the hand-picked grid.
**Predictions vs outcome.** P(survive) 0.03 -> 0.0302 (hit). Verdict KILL (P 0.75) -> KILL. WIDE prior 0.10-0.30 -> 0.315 (miss, high). Elasticity order sigma>e>w>hop>slip>r -> observed sigma (0.149) > hop (0.069) ~ w (0.068) > e (0.036) > slip (0.016) > r (0.001): sigma first and slip/r last were right; e vs hop/w was wrong. "Survivors at sigma < 0.7, e < 0.03, w 2-6" -> survivors reach sigma 1.40 and e 0.096, w 1-5 (mostly 1-2): wrong. Corrections to earlier text: X1's "every survivor needs e = 0" was a grid effect (81 survivors have e > 0.02), and "decoder knows the slip rate" is not an operative assumption in this model (elasticity 0.001).
**Caveat that matters for reading the KILL:** it is conditional on the CHOSEN primary prior (the X1 box). The WIDE prior (sigma to 0.1) is ROBUST by the same gate (0.315), so the honest statement is "survival needs a sigma, hop and w that nobody has measured", not "impossible".

## A5. Write-up of the obelisk results for Felix to move (no gate; a document)
Registered 2026-11-28: `OBELISK_RESULTS_FOR_REPO.md`, generated by `src/xr/a5_writeup.py` from `results/xr/*.json`; the checker fails if it differs from the regeneration. States only what the tables say, with MEASURED/ASSUMED/RECONSTRUCTED marks; writes nothing to the obelisk repo. Premise conflict noted and resolved toward the primary table: the brief says "0 of 1000 and 1 of 1000 unbranched"; the seeded ensemble file gives 0 and 0 (the 1 came from an earlier unseeded draw, superseded in A2b-2). The brief's A5 text ended mid-sentence after "four branch points at 11.4-13.0 kT"; the write-up also carries the other obelisk results already on file (main axis, ORF coordinates, cut-loop accessibility, sensitivity), nothing new computed.

## A3. Pre-register the bench: predicted distributions per hypothesis for M1, M3, M4 and K1 (row `XR8`), registered 2026-11-28 before any A3 compute
**Purpose.** `build/BENCH_PROTOCOL.md` says what each measurement settles but not what it can NOT tell apart. For each measurement this item generates, by simulation through the project's OWN analysis code (`build/analysis/`), the distribution of the number the measurement returns under each competing hypothesis, and states which hypotheses it excludes and which it cannot. No bench data exists; every hypothesis parameter is ASSUMED or CHOSEN and marked so.

**Discrimination criterion (CHOSEN, fixed now).** For two hypotheses H, H' with measured-output distributions p, p' (N replicate sessions each), the measurement **EXCLUDES** H' given H iff the best single threshold misclassifies at most 5% of the pooled replicates (balanced); otherwise it **CANNOT** exclude it, and the overlap is reported. 5% is CHOSEN. Replicates: 200 per hypothesis (M1: PSD-level simulation, see below; M3/M4: 100 sessions per hypothesis; K1: 200). Fixed seeds.

**M1 (noise PSD vs bias; sealed-chip control).** Hypotheses on how the 1/f amplitude A scales with bias V (the ledger assumes n=2, `mult_frac` 1):
H1a multiplicative, A ~ V^2; H1b additive, A independent of V (n=0); H1c mixed, equal multiplicative and additive parts at 100 mV; H1d multiplicative PLUS a bias-independent residual 1/f term that the sealed-chip control fails to subtract (chip capacitance differs between sealed and open chips), residual = 0.3 x A(100 mV); H1e a pure power law n=1. The estimator is the project's `fit_psd.fit_one` and the n-fit of `fit_psd.main` (8 biases x 2 polarities, sealed control subtracted, Welch 0.1 s segments). **Simulation at the PSD level:** for Gaussian stationary noise a Welch average of K independent segments is S(f) x Gamma(K, 1/K); at the protocol's 60 s per record at 100 kHz K = 1135 effective segments (Hann, 50% overlap, variance inflation 1.056). The true spectrum is white (0.05 pA/rtHz, the `synth.py` floor) + A(V)/f with A(100 mV) set so the 1/f corner is 5 kHz (ASSUMED); sensitivity at corner 500 Hz. **Control:** one full file-level replicate through `synth.py` + `fit_psd.main` must give a fitted n inside the PSD-level distribution's 99% interval for the same hypothesis. Output per hypothesis: fitted n and beta (median, 2.5-97.5%), the verdict string the protocol's rule would print, and the pairwise EXCLUDES/CANNOT matrix.

**M3 (blocked-level histogram -> s_b; poly-dA control).** The estimator is `fit_levels.main` unchanged, run on in-memory synthetic records from `synth.make_events` with ONE addition, because the protocol specifies it and `synth.py` omits it: the **10 kHz low-pass** (4-pole Bessel, ASSUMED) applied to the 100 kHz record (white floor generated at 100 kHz bandwidth and filtered). Hypotheses are pairs (true s_b, true translocation speed v): s_b in {0.0141, 0.0266, 0.06 (the registered "awkward middle"), 0.10, 0.15} x v in {1e3, 1e4, 1e5} bases/s; 100 poly-dA + 100 mixed events per session at 150 mV, 40-base templates, event-to-event scatter 3% on both templates as in `synth.py`. Two confound hypotheses at s_b 0.0266, v 1e4: H3x the poly-dA record's white variance differs from the mixed record's by +-5% (pore state drift between records, the subtraction's weak point) and H3y the poly-dA pore is 10% deeper blocked. Output: s_b_est (median, 2.5-97.5%), fraction of sessions whose protocol verdict is KILL STANDS / PARTIAL / REOPEN, and the matrix of which (s_b, v) pairs the single number s_b_est separates.

**M4 (dwell histogram -> bases/s).** The estimator is `fit_dwell.main` on the same event simulator, v in {1e3, 1e4, 1e5, 1e6} bases/s, dwell geometric sd 1.6 (`synth.py`); plus H4b a bimodal alternative (70% translocation at 1e4 b/s, 30% short bumping events of 0.1 ms median). Output: measured bases/s (median, 2.5-97.5%), fraction of true events detected (the code's `min_samples=8` and 100 us smoothing versus the protocol's "above 3 samples": a discrepancy recorded, not fixed), and the protocol verdict.

**K1 (z-tracking precision; stuck bead, camera only).** Both readings are carried, never picked: **A** = per-frame z precision > 3 nm at 1 kHz kills (`PROJECT_SUMMARY` s8); **B** = >= 500 fps is the Phase 1 gate with no precision threshold (`HANDOFF_COMBINED` s2). Hypotheses on the stuck-bead position record (60 s, 1 kHz): H_Ka white tracking noise sigma_w in {0.5, 1, 2, 3, 5} nm per frame; H_Kb white 1.5 nm + slow drift (random walk, 0.5 nm per sqrt(s)); H_Kc white 1.5 nm + a coherent 50 Hz line of 2 nm amplitude. Output: per-frame sd, Allan deviation at tau = 1, 10, 100, 1000 ms, the verdict under reading A and under B, and the pairwise EXCLUDES/CANNOT matrix for (per-frame sd alone) versus (per-frame sd + Allan deviation). **Consequence table, registered:** sigma in the model's units = sigma_z / c with c the S-W contrast in nm per base, **ASSUMED 1 nm** (Gate B's "~1 nm per opened bp"; not measured); report, for c in {0.5, 1, 2} nm, which of the seven idealised passing cells (Task 1 upper bound) and the A2 survivor box (sigma <= 1.40) a given K1 result excludes, and the number of frames n to average to reach sigma_eff = 0.5 (white noise, sigma_z / (c sqrt n)). **K1 measures sigma_z only; fork blur w comes from Phase 3 / Gate C, and K1 cannot certify any cell.** Also stated, with ASSUMED parameters swept: the thermal bead noise of a tethered bead, sigma_th = sqrt(kT L / F) (L 1-3 um, F 3.8-15 pN, bead radius 0.5 um), as what K1 cannot exclude.

**PREDICTIONS (registered; not blind to the protocol text).** (1) M1 separates H1a from H1b and H1c (EXCLUDES) and CANNOT separate H1c, H1d and H1e from each other (all fit n between 0.3 and 1.7, i.e. the protocol's MIXED zone); H1d alone fits n of about 1.2-1.6, so a sealed-control mismatch of 30% reads as a partial refutation of the ledger. (2) M3's s_b_est is attenuated by the 10 kHz filter: at v = 1e5 b/s a true s_b of 0.15 reads below 0.10 in most sessions, so **M3 can exclude s_b >= 0.10 only if M4 shows v <= ~3e4 b/s**; the two measurements must be read together. (3) M4 saturates: true v = 1e6 returns few events and a measured v below 5e5 (a lower bound), and "no events" is the outcome that says "fast". (4) K1: per-frame sd cannot tell white noise from white + drift; Allan deviation can. At c = 1 nm the 3 nm threshold of reading A excludes all seven idealised passing cells and the whole A2 survivor box (max sigma 1.40).
**Marks.** Every hypothesis parameter ASSUMED or CHOSEN; outputs SIMULATED through the repo's own analysis scripts; nothing here is a bench measurement.

## A4. Close OBLIN-CHANNEL: motif scan and channel/groove assessment of Oblin-1's constrained central third (row `XR9`), registered 2026-11-28 before any A4 compute
**Read-only on the obelisk repo.** Nothing is written there. Control structures are public PDB entries downloaded into a scratch directory (untrusted data, parsed by this project's own code only).

**Step 1, which models (reported first, no gate).** Before this registration, reconnaissance only (stated, so this is not blind to it): `oblin1_af.pdb` (230 residues, B-factor column all zero, `REMARK CREATED WITH OPENMM`) has 25-27% sequence identity to either OWW Oblin-1 and zero shared 5-mers, i.e. it is **not** an OWW Oblin-1 (consistent with phase 14's finding that it belongs to none of the 64 families); `OWW1_oblin_rank_001.pdb` (222 residues, pLDDT 30.6-95.3 in the B-factor column) contains the 208 aa OWW-1 Oblin-1 identically; **no model of the OWW-2 Oblin-1 (258 aa) exists in the repo.** Registered rule: the structural arm uses only a model whose sequence contains an OWW Oblin-1 exactly. `oblin1_af.pdb` is used for no OWW claim. The OWW-2 structural arm is therefore **NOT ASSESSED** (no model; folding one would send its sequence to an external service, not done). The six `Supplement_hsObl/representative_structures_obl1` models are other Oblin-1 clusters (human-gut obelisks) with real pLDDT and are analysed as **comparators, labelled as such, never as evidence about OWW**.

**Region.** The constrained central third = relative position 0.3 to 0.6 of the protein, rel_pos = (pos - 0.5)/n with pos 1-based (phase 14 D2, taken from phase 13 `b2_profile.tsv`, not moved). OWW-1: residues 63-125 of 208; OWW-2: residues 78-155 of 258.

**Sequence arm.** On each OWW Oblin-1 sequence (whole protein and central third separately) and on the six hsObl comparators:
- **Walker A / P-loop strict:** regex `G.{4}GK[ST]`. **Relaxed (CHOSEN):** 8-mers matching the consensus G x x x x G K [S/T] at >= 7 of its 8 positions (the four fixed positions G1, G6, K7, S/T8 count as positions; the x positions always match).
- **Walker B strict:** `[ILVMFAC]{4}D[DE]`. **Relaxed:** `[ILVMFAC]{3,4}D[DEQNST]`.
- **Null:** 10,000 composition-preserving shuffles of the scanned window per sequence; report P(at least one hit) under the null, so the scan's false-positive rate is known.
- **Controls (the scan is invalid if either fails):** the sequences extracted from the fetched structures 5P21 (H-Ras) and 2REB (E. coli RecA) must each hit Walker A strict.

**Structural arm (OWW-1 model; hsObl comparators; controls).** Heavy atoms of ATOM records, Bondi radii (C 1.70, N 1.55, O 1.52, S 1.80). 1 Angstrom grid; clearance = distance to the nearest atom centre minus its radius; convex-hull depth of each grid point from `scipy.spatial.ConvexHull` of the atom centres.
- **CHANNEL of nucleic-acid dimension:** accessible points (clearance >= r0 = **5.0 A**, CHOSEN: an ssDNA strand is ~1 nm across) with hull depth >= 3 A, grouped into 26-connected components; a **channel** is a component that has at least two mouths (its points with hull depth in [3, 5)) at least 15 A apart. Sensitivity r0 = 4.0 and 6.0 reported, not gating. Reported both with all atoms and with pLDDT >= 50 atoms only (the latter can only make a channel easier, so a channel that appears only there is flagged as such).
- **GROOVE of nucleic-acid dimension:** grid points with clearance >= 2.0 A and buriedness (fraction of 62 ray directions blocked within 12 A) in [0.35, 0.70]; 26-connected clusters of >= 150 points; a cluster is a **groove** iff its principal extent >= 20 A and its second extent in [8, 20] A and its lining (residues with an atom within 4 A of a cluster point) contains >= 3 K/R.
- **A candidate counts against the closure iff it is lined by >= 3 central-third residues** (counted in the 208 aa coordinates; the model's 14 extra residues are mapped by the exact-match offset).
- **Controls and their roles.** Channel positives: 7AHL (alpha-hemolysin heptamer) and 1PLQ (PCNA ring) must each show a channel at r0 = 5.0. Channel negative: 5P21 must not. Groove positive: 1CDW (TBP core, DNA chains removed) must show a groove. Groove negative: 5P21 must not. If a positive control fails, that arm is **NOT VALIDATED** and no closure is claimed from it; if a negative control passes, the arm is **NOT SPECIFIC**, with the same consequence. Thresholds are NOT tuned after seeing control results.

**VERDICT (fixed now).**
- **NEGATIVE (closes OBLIN-CHANNEL):** both sequence controls pass; no strict Walker A or Walker B anywhere in the central third of either OWW Oblin-1; any relaxed hit has null P(>=1 hit) >= 0.01 reported beside it; and, in the OWW-1 model, no channel and no groove lined by >= 3 central-third residues, with the channel arm validated (groove arm reported as validated or not). The closure statement names exactly what was and was not assessed (OWW-2 structure NOT ASSESSED).
- **POSITIVE (reopens, needs its own new gate):** a strict Walker A/B in a central third, or a validated channel or groove candidate lined by the central third.
- **INCONCLUSIVE:** a sequence control or the channel control fails.
**PREDICTION (registered; not blind to the reconnaissance above).** NEGATIVE (P 0.70): no strict Walker A or B in either central third (P 0.9), no channel at r0 = 5 in the OWW-1 model (P 0.9), groove criteria met by something in the model (P 0.30, because semi-enclosed clusters are common on any protein, which is why the groove arm needs its negative control), groove arm NOT SPECIFIC or NOT VALIDATED with P 0.35. INCONCLUSIVE 0.2, POSITIVE 0.1.
**Marks.** Motif definitions standard, relaxed rule CHOSEN; geometry thresholds CHOSEN; the OWW-1 structure is a PREDICTED model (pLDDT 30.6-95.3), not an experimental one; nothing here can show that Oblin-1 does not bind nucleic acid, only that no channel/groove/NTPase motif of the registered kind exists in the models and sequences available.

### A4-1 (2026-11-28, POST HOC, additive: registered after the A4 run showed the channel positive controls failing as registered)
**What happened under the registration, unchanged and reported as the registered result.** Sequence controls pass (5P21 `GAGGVGKS`, 2REB `GPESSGKT`). Channel positive controls **failed at r0 = 5.0**: 7AHL's channel is found at r0 = 4.0 (mouth separation 92.7 A) but not at 5.0; 1PLQ is not a ring in the file (`SEQRES` is chain A only, one PCNA monomer of 258 residues; the trimer exists only by crystal symmetry), so it was a bad control **by my selection error**. Under the registered verdict rule the channel arm is NOT VALIDATED and the registered verdict is **INCONCLUSIVE**. That verdict is not edited.
**Amendment (not tuned toward a desired answer; stated with what I had already seen).** I had seen the A4 numbers for the OWW-1 model (no channel at r0 = 4, 5 or 6) before writing this. The amendment changes only the validation, in the conservative direction for a NEGATIVE: (1) replace the failed ring control with **2POL** (E. coli beta sliding clamp; the file holds both chains of the ring); (2) validate the channel arm at **r0 = 4.0**, where alpha-hemolysin (the canonical ssDNA-passing pore) is positive; a negative at r0 = 4.0 implies a negative at 5.0 and 6.0, because accessible space shrinks monotonically with r0. Amended validation: 7AHL and 2POL must each show a channel at r0 = 4.0 and 5P21 must not. The registered 5.0 results stay reported beside it. **Amended verdict rule:** identical to the registered NEGATIVE/POSITIVE rule with "channel" read at r0 = 4.0. If 2POL fails at 4.0 the arm stays NOT VALIDATED and the verdict stays INCONCLUSIVE.
**Also reported, per the brief's "any folded representative", although the registered verdict concerns the OWW-1 model only:** the six hsObl Oblin-1 representatives (other clusters, not OWW) are scored by the same rules and listed with their central-third lining; a comparator candidate does not change the registered verdict and is not evidence about OWW.

## A1. The protein path end to end, with the amplifier as a cost (row `XR7`), registered 2026-11-28 before any A1 grid compute
**Harness check, run before this registration and not an A1 result:** the session-13 simulator driven through `cell59.run59` reproduces Q55F's `amp_0.02, s_b 0.1118, c=20` row as 0.7995 against the stored 0.7982 (tolerance 0.005 CHOSEN, met). The grid below uses that same harness unchanged (`cell50.protein_pore_kw` pore class, `part_q34` decoder, 8 pools x 8 level-map draws x 4 sites = 256 cells per row, arm `cross_span_denovo`).

**Pore (protein class; every number ASSUMED or EXTERNAL-EVIDENCE-RANGE, per `cell50.PROTEIN`).** Additive dielectric noise (`mult_frac` 0), 1/f corner 550 Hz (mid of [100, 1000]), blockade 0.65 (mid of [0.55, 0.75]), open-pore current 220 pA. Level spread s_b over the full protein bracket **[0.0833, 0.1500]**: points 0.0833, 0.1118 (geometric mid), 0.1500.

**Axes.**
- Amplifier white-noise density i_white_amp (pA/rtHz): **0.0023** (the datasheet-level d_edge of a used Axopatch 200B, X3: 0.00225), **0.015**, **0.020**, **0.030**.
- Motor arm (kinetics block of Q55D, unchanged): `motor_ont` (400 b/s, 4 kS/s, braked, dwell_cv 0.5), `motor_live_spec` (1000 b/s, 16 kS/s, braked, dwell_cv 0.75), and the **unbraked control** `no_motor_1e4` (1e4 b/s, free, exponential dwells; the most favourable no-motor case). The unbraked control is run at amp 0.0023 and 0.030 only (the two extremes), all s_b; the motor arms at all four amplifiers.
- Coverage c in {1, 5, 20, 50}, all with the full 8 x 8 x 4 cells (Q55D used 2 sites at the deepest coverage; here the site mix is held fixed so that a change with coverage is not a change of sites).
- Task DE NOVO: per-base accuracy of the soft consensus of c independent events against the 120-base target. A draw clears iff its accuracy is >= 0.90; a row passes iff its mean accuracy is >= 0.90 AND at least **6 of the 8** level-map draws clear (the Q75 rule).
- Task VERIFICATION of an OWW-2 window, on the same pore, using the simulator's own **slip-and-hopping motion model** (defaults p_skip 0.03 = slip, p_stay 0.10 and p_back 0.01 = hopping, dwell_cv per arm; the model that stands in for registry slip and fork hopping on a nanopore): claim "this molecule is the 120-base target of OWW-2 at offset Y" (200-base fragments, the Task 1 geometry of `part_q34`); positives are reads of the true window, negatives N1 (same genome, shifted claim, |d| in [10, L/2]), N2 (the other OWW genome), N3 (GC-matched shuffle of the target, flanks kept); statistic = reference-guided consensus accuracy against the claimed target; 120 trials per class per row, c in {1, 5, 20}, EER <= 0.05 on N1, N2 and N3 (the X1 criterion) is a pass. Configurations: motor arms x amp {0.0023, 0.020, 0.030} x s_b {0.0833, 0.1500}, plus the unbraked control at amp 0.0023, s_b 0.1500. This **measures the negative-class agreement a_neg that X2 could only assume** (a CHOSEN stress range there).
- Variants, c = 20, `motor_live_spec`, amp 0.0023, s_b in {0.0833, 0.1500}: 1/f corner {100, 1000} Hz; blockade {0.55, 0.75}; slip p_skip {0, 0.09} (de novo and verification); each reported against the baseline row, never merged into it.
- **Systematic ceiling (the Q52B analogue).** For each (arm, amp, s_b) the accuracy-versus-coverage curve is fitted as acc(c) = A - K c^-p (the Q52B/Q45C estimator, copied), reporting the fitted asymptote A, the deepest measured point beside it, and the systematic fraction (1 - A) / (1 - acc(1)). If accuracy FALLS between c = 20 and c = 50 that is reported as it is (Q55F saw it at 50 and 100) and the fit is then made on c <= 20.
- **Bilayer lifetime as an explicit axis (analytic overlay, ASSUMED inputs).** Per-event time t_ev = 200 bases / v_bases + capture wait; capture wait = 1 / (k_cap x C) with C = 10 nM and k_cap in {0.001, 0.01, 0.1} events/s/nM (a motor-loaded complex is captured far more slowly than bare DNA; the 0.1-10 band used for bare DNA in X2 is NOT used here). Run length required R(c) = c x t_ev for the smallest c at which a row passes; run length achievable = bilayer lifetime L_b in {10 min, 1 h, 6 h, 24 h} (planar lipid bilayers: minutes to hours, ASSUMED). A configuration is **time-feasible** iff R(c) <= L_b. Motor processivity is stated, not simulated (a 200-base read is far below any enzyme's processivity, ASSUMED).
- **Accuracy per dollar.** Costs are BOM_Y0 totals with the Raspberry Pi owned: a built front end (amp 0.030, the Q75C ceiling) = **BOM-SiN $702.97**; a purchased Axopatch-class front end (amp 0.0023; it also delivers 0.015 and 0.020, and no cheaper route to those values has been identified) = **BOM-PROTEIN $5,856.79**; delta **$5,153.82** (range $4,246-$6,355), amplifier + DAQ side only. The pore, bilayer chamber and motor are **not priced anywhere in the project (NOT AVAILABLE)**, so every accuracy-per-dollar figure here is an UPPER BOUND on value per dollar of the whole path. Reported: accuracy at the best passing coverage <= 50 for each amplifier at its cheapest identified price, accuracy gained per $1,000 of delta, and the dollars per +0.1 accuracy.

**GATE (fixed now), the amplifier question.** Evaluated at amp 0.0023, de novo task, over the two motor arms, coverage <= 50:
- **PASS (robust over the bracket):** at least one motor arm passes the row rule at the LOW end of the bracket, s_b = 0.0833.
- **CONDITIONAL:** no motor arm passes at 0.0833 but at least one passes at s_b >= 0.1118; the answer is then "single-base resolution on the protein path needs an s_b above the bracket's low end", with the smallest passing grid point named.
- **KILL:** no motor arm passes at any s_b in the bracket, at any coverage <= 50. Consequence, pre-committed, in these words: **if it fails at 0.0023 with a motor, no reachable amplifier opens single-base resolution and the central question is answered negatively.**
A second reported, ungated reading: the unbraked control at 0.0023 against the motor arms (what the motor buys).
**PREDICTIONS (registered; NOT blind to Q55F/Q75B, which are inputs).** De novo accuracy at amp 0.0023, `motor_live_spec`, c = 20: **0.93** at s_b 0.0833 (range 0.85-0.97), **0.97** at 0.1118, **0.985** at 0.1500; `motor_ont` within +-0.03 of `motor_live_spec`; the unbraked control below 0.75 at every s_b (a motor is required even with a perfect amplifier). Gate: **PASS 0.50, CONDITIONAL 0.40, KILL 0.10.** 6 of 8 draws at 0.0833: yes. Accuracy at c = 50 is below c = 20 in at least one s_b at amp 0.0023 (Q55F pattern): P 0.5. The amplifier gain between 0.030 and 0.0023 at s_b 0.1118, c = 20: at least +0.25. Verification: EER <= 0.05 on N1-N3 at amp 0.0023 at s_b 0.1500 with a motor (P 0.7), at s_b 0.0833 (P 0.4); measured a_neg for N3 (shuffled target) between 0.30 and 0.45 (above the composition chance of 0.26, i.e. a reference-guided bias). Bilayer lifetime is not the binding term at k_cap >= 0.01 and L_b >= 1 h; it is at k_cap 0.001 with L_b <= 1 h (P 0.8).
**Marks.** Pore class, kinetics and amplifier values ASSUMED / EXTERNAL EVIDENCE RANGE; decoder SIMULATED (session-8 tuned HMM, unchanged); accuracies SIMULATED end to end; prices per BOM_Y0 (MEASURED asking price for the amplifier only); bilayer/capture inputs ASSUMED.

### A3-1 and A3-2 (2026-11-28, POST HOC, additive: written after the registered A3 runs; the registration above is unchanged)
**What the registered runs returned that I did not predict.**
(a) **M1 control failed as registered.** The file-level control at synth.py's own 2 s record length gave fitted n = 2.18-2.61 (mean 2.41), outside the PSD-level simulation's 99% interval [1.91, 2.30] in 7 of 10 replicates. Diagnostics run afterwards (not registered): the same file-level pipeline gives n = 2.41 (2 s), 2.17 (6 s), 1.97 (20 s), 1.90 (60 s, the protocol length), against the PSD-level simulation's 1.96 at 60 s. So the pipeline's fitted n depends on record length (+0.4 at 2 s) and `test_analysis.py` cannot see it because its tolerance on n is 40% of 2.0. At the protocol length the PSD-level model is within about 0.06 of the file-level pipeline, which is small against the 0.2-1.2 separations that M1's verdicts rest on, so the PSD-level distributions are kept, with this stated limit.
(b) **My M1 prediction was wrong at the numerical level.** I predicted that H1c, H1d and H1e (all in the protocol's MIXED zone) could not be separated; at 60 s the fitted n has sd about 0.01, so every pair of fixed hypotheses is separated (misclassification 0). What M1 genuinely cannot do is **attribute an additive constant**: V^2 + constant (H1c: physics; H1d: a sealed-control failure) is one family, and n identifies the size of the constant, not its origin. Post-hoc analysis `a3_m1_family.py` (curvature of ln A against ln V) shows the family has curvature 0.28-0.42 while a pure power law has 0.0, so curvature, not n, separates "V^2 plus a constant" from "a different exponent".
(c) **M3/M4 failure modes found in the repo's own estimators**, none predicted: `fit_levels.find_events` takes the MEDIAN of the whole record as the open-pore level, so when events fill more than half the record (synth.py's 20 ms gaps with events of 40 ms at 1e3 b/s) the baseline is the blocked level and no events are found (v = 1e3: NO ESTIMATE for s_b <= 0.0266, and event fragmentation for s_b >= 0.06); at s_b >= 0.06 sequence-dependent levels cross the 15% / 40% detection thresholds inside one event, fragmenting it, so `fit_dwell` reads 1.8x (s_b 0.10) to 4x (s_b 0.15) too fast at a true 1e4 b/s; and the 10 kHz low-pass biases s_b low by 10-26% at 1e4 b/s and to 0.066 for a true 0.15 at 1e5 b/s. The REOPEN threshold (s_b_est >= 0.10) is therefore reached only when the true s_b is above about 0.13 and v <= ~1e4.
**A3-1 (analysis of the existing sessions, nothing new run).** Joint reading of (s_b_est, bases/s est): for each session classify the true pore as LOW (true s_b <= 0.0266), MID (0.06) or HIGH (>= 0.10) with a nearest-centroid rule in (log s_b_est, log bases/s est), 5-fold cross-validated, over the v in {1e4, 1e5} plain-grid sessions; report the confusion and the fraction of true HIGH pores whose protocol verdict is REOPEN.
**A3-2 (new compute, registered here before it runs).** The v = 1e3 and the high-s_b failures above may be artefacts of synth.py's 20 ms inter-event gap, which is shorter than any real capture interval at micromolar DNA. Re-run M3/M4 with a **200 ms** gap for v in {1e3, 1e4} x s_b in {0.0141, 0.0266, 0.06, 0.10, 0.15}, 100 sessions each, everything else identical, and report beside the 20 ms rows (the 20 ms rows are not replaced). If the 1e3 NO ESTIMATE disappears, it is attributed to the duty cycle; if the s_b >= 0.06 fragmentation persists, it is attributed to the estimator.

## QUEUE REFILL (the brief's "section R" was not in the pasted text; items taken from what this work itself recorded as open), registered 2026-11-28 before any compute
Rule used to pick items: only things the registered record itself lists as not done or assumed, that the existing simulator can answer without a new model, and that do not reopen anything on the SETTLED list. Not taken: the refolding-aware unzip model (SETTLED list: not a rescue), any SiN de novo variant, any obelisk-as-hardware idea.

## A6. SiN-BARCODE verification, simulated rather than derived (row `XR10`)
**Why.** X2 derived the SiN verification EER from the Tier 2 per-base accuracy endpoints with an ASSUMED, CHOSEN negative-class agreement a_neg in {chance, 0.35, 0.50}; it states that no SiN verification EER was ever simulated and that the negative-class agreement of a reference-guided consensus on a mismatched molecule was never measured. A1 built the worker that measures exactly that. **Design.** The A1 verification worker (`a1_protein._vtrial`, unchanged) on the SOLID-STATE pore class (`cell50.solid_state_pore_kw`, the live spec: blockade 0.25 measured, 1000 b/s, 16 kS/s, braked motion, default motion model), s_b at the two ends of the measured bracket {0.0141, 0.0266}, c in {1, 5, 20}, 120 trials per class, classes N1, N2, N3 as in A1, statistic = reference-guided consensus accuracy against the claimed 120-base OWW-2 target, EER on each class. **Reported:** a_pos and measured a_neg (N1, N2, N3) at each (s_b, c); EER <= 0.05 on N1, N2 and N3 is a pass (the X1/X2 criterion). Comparison, registered: X2's derivation put the SiN verification EER at the LOW end at {chance 0.415, 0.35 0.83, 0.50 0.998} and said the HIGH end clears if its Tier 2 accuracy exceeds a_pos* = {0.387, 0.482, 0.633}.
**No gate.** Nothing here can PASS or KILL a line (the SiN pore's s_b is unmeasured). **PREDICTIONS (registered; not blind to Q52/X2).** (1) At the HIGH end (0.0266) with c = 20 the SiN verification passes on N1-N3 (P 0.65); at the LOW end (0.0141) it does not (P 0.9). (2) Measured a_neg on N3 (shuffled target, composition-matched) is between 0.35 and 0.60 (reference-guided consensus is biased toward the claim); on N2 (other genome) it is lower than on N3 (P 0.85). (3) a_pos at c = 20 within +-0.15 of the Tier 2 endpoints 0.2776 (LOW) and 0.9882 (HIGH) (P 0.6). (4) X2's verdict class stays CONDITIONALLY COMPARABLE (it depends on the unmeasured s_b either way). **Marks.** SIMULATED; the solid-state pore parameters are the session-13 anchors; s_b bracket MEASURED from published pores (Q49B).

## A7. The cheap DAQ's filter: does the ADS1256's -3 dB at 6,106 Hz cost accuracy? (row `XR11`)
**Why.** Y0 chose the Waveshare ADS1256 board as the cheapest converter meeting every registered clause and recorded, as NOT DONE, that its sinc filter is -3 dB at 6,106 Hz against the model's 8 kHz Nyquist and that the accuracy effect was not simulated (the 15 kSPS setting, 4,807 Hz, is worse). **Design (a PROXY, stated as one).** The simulator has no post-ADC filter, so the effect is emulated by lowering the sampling rate so that the Nyquist frequency equals the DAQ's -3 dB point: f_sample = 12,212 Hz (30 kSPS setting) and 9,614 Hz (15 kSPS setting), against the 16,000 Hz baseline; a true sinc response rolls off more gently than a hard Nyquist, so this is a conservative stand-in for the signal-bandwidth loss and not for the aliasing behaviour. Protein pore class, `motor_live_spec` kinetics, amp {0.0023, 0.020}, s_b {0.0833, 0.1118, 0.1500}, c = 20, de novo task, 8 x 8 x 4 cells; and SiN class (live spec) at s_b {0.0141, 0.0266} on the A6 verification task at c = 20. Baselines are the A1 rows (16,000 Hz). **Gate (CHOSEN):** the DAQ is **ACCEPTABLE** iff at 12,212 Hz the mean accuracy of every protein row is within 2 combined sd (2 x 0.00723 = 0.0145, the project's `COMBINED_SD`) of its 16,000 Hz baseline, or higher; otherwise **COSTS ACCURACY** with the drop reported per row. **PREDICTION (registered).** ACCEPTABLE at 12,212 Hz (P 0.7): at 1000 b/s the bases arrive at 1 kHz, a 6.1 kHz band is six times that, and a lower sampling rate also lowers the noise bandwidth; COSTS ACCURACY at 9,614 Hz in at least one row (P 0.4). The SiN verification EER changes by less than 0.02 (P 0.7). **Marks.** SIMULATED proxy; the 6,106 / 4,807 Hz figures are from the ADS1256 datasheet text read in Y0.

### A3 result note (2026-11-28, written after the runs; registrations and amendments above unchanged)
`src/xr/a3_bench.py`, `a3_m1_control.py`, `a3_m1_family.py`, `a3_joint.py`, `a3_report.py` -> `results/xr/a3_*.json`, `BENCH_PREDICTIONS.md` (generated; checker rows "A3 ..." 12). No gate. **Predictions vs outcome:** (1) M1 separates H1a from H1b/H1c: right; "cannot separate H1c/H1d/H1e": wrong statistically (all pairs EXCLUDED at 60 s; sd of n about 0.01-0.03), right as identifiability (A3-1); (2) M3 attenuated and cannot exclude s_b >= 0.10 unless v is low: right in direction, understated (estimator biased low 10-26% at 1e4; REOPEN needs true s_b above ~0.13); (3) M4 saturates 3e5-5e5: right (3.76e5 at a true 1e6); (4) K1: per-frame sd cannot separate white from white + drift, Allan can: right; the c = 1 nm consequence: right. **Not predicted, found:** the registered M1 control failed (file-level n 2.41 at 2 s vs 1.90 at 60 s); `fit_levels.find_events` fails at duty cycle > 0.5 (200 ms gaps remove it, A3-2); M4 over-reads speed 1.7x (s_b 0.10) to 4x (s_b 0.15) at 1e4 b/s because a high-contrast pore fragments events (persists with 200 ms gaps: an estimator fault); a bimodal dwell population flips 37% of KILL-STANDS verdicts to PARTIAL.

### A1-1 (2026-11-28, POST HOC, additive: premise error in the registered A1 found by the results; registration above unchanged)
**What the registered runs showed.** The `skip0` and `skip0.09` variants are bit-identical to the baseline row (de novo accuracy 0.9780924 in all three, single-read accuracy identical, verification EERs identical). Cause, read from `src/reg/channel.py` after the fact: in the `braked` (and `free`, `fixed`) motion the base index advances by exactly +1 per dwell and only the dwell times are random; `p_stay`, `p_skip` and `p_back` are read only by the `ratchet` motion. **So my registration's statement that the simulator's defaults p_skip 0.03, p_stay 0.10, p_back 0.01 are the motion model of the motor arms was a premise error, and the registered verification rows ran with NO slip and NO hopping.** (Q55D's remark that the no-motor arms "cannot skip a base" applies to the braked arms as well.) The registered de novo and verification rows therefore stand as results for dwell-time jitter only; the variants `skip0`, `skip0.09` are null by construction and are reported as such.
**Amendment, new compute, registered here before it runs.** Rows with `motion = ratchet` (the simulator's only motion with slips and hops), `motor_live_spec` kinetics otherwise (1000 b/s, 16 kS/s, dwell scale as built into the ratchet branch, ratchet_cv 0.6 as hard-coded in `mchannel`): (a) RATCHET-DEFAULT p_stay 0.10, p_skip 0.03, p_back 0.01; (b) RATCHET-SLIP p_skip 0.09 (3x); (c) RATCHET-CLEAN p_stay = p_skip = p_back = 0 (the control: a ratchet with no slips, which should sit near the braked baseline). Amp 0.0023, s_b in {0.0833, 0.1500}, de novo at c in {1, 5, 20, 50} and verification at c in {1, 5, 20} (120 trials per class); plus amp 0.020 at s_b 0.1500 (ratchet default) in both tasks to see whether slips change the amplifier conclusion. **Pre-registered reading:** the A1 gate verdict is NOT re-evaluated from these rows (the gate was registered on the braked arms and stays PASS/whatever it was); these rows are the "slip-and-hopping" reading the brief asked for. **Prediction:** RATCHET-CLEAN within 0.02 of the braked baseline at each coverage (P 0.7); RATCHET-DEFAULT lowers single-read accuracy by at least 0.03 (P 0.8) but the row still passes at c >= 5 at amp 0.0023 (P 0.8); RATCHET-SLIP lowers it further; verification still fails on N1 (P 0.8).

### A1 / A1-1 / A6 / A7 result note (2026-11-29, written after the runs; registrations above unchanged)
Files: `src/xr/a1_protein.py`, `a1_ratchet.py`, `a1_analyze.py`, `a6_a7.py`, `a67_report.py`; rows `results/xr/a1/*.json` (254), `a1_summary.json`, `a67_summary.json`; docs `PROTEIN_PATH_A1.md`, `SIN_VERIFICATION_AND_DAQ_FILTER.md`; checker rows "A1 ...", "A6 ...", "A7 ..." (201 total).
**A1 gate: PASS** (KILL did not fire): amp 0.0023 with either motor arm clears 0.90 with 8/8 (7/8) draws at every s_b in [0.0833, 0.1500] already at coverage 1. Amp 0.015 passes at s_b >= 0.1118, 0.020 only at 0.1500, 0.030 never (all coverages <= 50). **Predictions vs outcome:** accuracy at 0.0023, live spec, c=20: 0.978 / 0.983 / 0.985 vs predicted 0.93 (0.85-0.97) / 0.97 / 0.985 (low end under-predicted); `motor_ont` within 0.03: right; **unbraked control below 0.75: wrong** (0.749 at c=1 and 0.919 at c=20 at s_b 0.0833, passing from c=5-20; the free-dwell model cannot skip a base, so it is an upper bound, and this contradicts Q55D's motor requirement only at a 0.0023 amplifier); gate PASS 0.50: right; accuracy at c=50 below c=20 in at least one row (P 0.5): true in EVERY row; gain 0.030 -> 0.0023 at s_b 0.1118 >= +0.25: right (+0.42); **verification EER <= 0.05 at s_b 0.15 with a motor (P 0.7): wrong, no row passes** (N1 fails; N2, N3 near 0); a_neg(N3) 0.30-0.45: wrong (0.51 at c=1 rising to 0.83 at c=20); bilayer lifetime not binding at k_cap >= 0.01 and L_b >= 1 h: right (passing coverage is 1, so even k_cap 0.001 with 10 min is feasible, a stronger result than predicted, and it follows from the pass at c=1).
**A1-1 premise error (mine):** the registered `skip` variants and the "slip-and-hopping model" claim were wrong for braked motion (no slips exist there); the ratchet rows fix it: slips cost 0.018 (default) to 0.028 (3x) of single-read accuracy at s_b 0.0833, the passing rows still pass from c = 5, my prediction of a drop of at least 0.03 was slightly wrong, and RATCHET-CLEAN sits within 0.002 of the braked baseline (right).
**A6:** the HIGH end a_pos at c=20 0.990 and the LOW end 0.338 reproduce the Tier 2 endpoints (0.9882, 0.2776); HIGH end N1 EER 0.075 so no row passes (prediction of a pass P 0.65: wrong); a_neg(N3) coverage-dependent (0.15 at c=1, 0.79 at c=20), not 0.35-0.60: wrong; a_neg(N2) < a_neg(N3): right. **A7:** ACCEPTABLE; accuracy rises slightly at 12,212 and 9,614 Hz (prediction ACCEPTABLE right; cost at 9,614 Hz in some row P 0.4: wrong, none).
**Why this does not reopen the settled list:** SiN de novo is untouched (A1 is the PROTEIN class; A1's 0.030 rows fail everywhere); the obelisk-as-hardware verdicts are untouched; what changes is that the protein-class "central question" is not answered negatively in the model, conditional on assumed pore numbers, an unpriced pore/bilayer/motor, and no bench measurement.

## A8. Why does N1 fail? Verification EER by shift size (row `XR12`), registered 2026-11-29 before compute (refill item)
**Why.** A1 and A6 found that verification on the nanopore paths fails on N1 (same genome, claim shifted by |d| in [10, L/2]) at every row while N2 and N3 separate almost perfectly, and A1 states the cause as untested ("shifts below ~60 bases overlap the target; fits but not tested"). **Design.** The A1 verification worker, unchanged except that it also returns the drawn shift d; two configurations at coverage 20: protein pore (amp 0.0023, s_b 0.1500, `motor_live_spec`) and SiN (HIGH end s_b 0.0266, live spec); 480 trials each (4x the A1 count so that the shift bins are populated). N1 negatives are binned by |d|: [10, 30), [30, 60), [60, 120), [120, 250), [250, 506]; EER of positives against each bin (positives all 480), and the fraction of the bin scoring above 0.9. **Registered reading (CHOSEN):** the N1 failure is a **near-shift effect** iff the EER for |d| >= 120 is <= 0.05 in both configurations; it is **not** iff the EER at |d| >= 120 stays above 0.05, in which case the statistic itself (reference-guided consensus accuracy) is the limit. **No gate on any line.** **PREDICTION:** near-shift effect (P 0.7): EER for [10, 30) about 0.3-0.5, [30, 60) 0.1-0.3, >= 120 below 0.03; the fraction scoring above 0.9 in the >= 250 bin below 0.02. **Marks.** SIMULATED; same pore parameters as A1/A6.

## C1. COARSE DETECTION of a known circular RNA (OWW-2): presence and +-120-base placement (row `XR13`), registered 2026-12-02 before any C1 compute
**This is a DETECTION claim, not sequencing.** It asks whether a rig can say "a molecule matching OWW-2 is present, and it is within +-120 bases of position c". It says nothing about base resolution. It cannot reopen any of the nine settled routes and is not a role for the obelisk as hardware: any known sequence would be detected the same way, so a survival would license "detection of a known circular RNA", not anything obelisk-specific.
**Premise ledger (read from files before registering; no compute).** (a) The A2 prior (sigma, slip, hop sd, e, w) is a prior on the TWEEZER channel model `x1_channel.channel_reads` (window WIN = 150, `xr_common.WIN`); A8's 120-base boundary was measured in the NANOPORE model (120-base target `part_q34.TARGET`, 200-base fragments, reference-guided consensus statistic). They are different models. A8 therefore cannot show the separation holds on the A2 channel; it can only show whether the separation is a property of the signal or of A8's negative construction, and that is Step 1. (b) The tweezer window is 150, not 120: shifts of 120-149 still overlap the claimed window by 30-1 bases there. The brief fixes 120; the registered far-shift boundary stays 120, the overlap is stated, and a sensitivity at 150 is reported. (c) Nothing here is tested on the SiN nanopore rig; A6 showed the SiN LOW end sits at chance (a_pos 0.338 at c=20), so no claim about the SiN rig follows from C1.
**Step 1 (analysis of existing A8 output, run first, no new compute).** Question: is the separation at |d| >= 120 a property of the signal or of A8's N1 construction? Rule (CHOSEN, fixed now): the separation is a PROPERTY OF THE SIGNAL iff (i) a_neg of both far bins ([120,250) and [250,507)) is within 0.10 of the a_neg of class N2 (other genome, same configuration, c=20, from `results/xr/a1/vf_*_c20.json`, A6 rows for SiN) in both configurations, i.e. far shifts score like unrelated sequence, and (ii) EER at |d| >= 120 <= 0.05 (A8's own, stored) in both. If (i) or (ii) fails the separation is a construction artifact and **C1 is VOID**: stated in RUN_LOG and C2 follows. Reported with it, not gating: a_neg by 10-base |d| bins against the geometric overlap of the 200-base fragment with the 120-base target. Marks: SIMULATED. PREDICTION: PROPERTY OF THE SIGNAL (P 0.8); the transition from a_neg ~ 1 to the N2 level lies between |d| = 60 and 130 (P 0.7). The separation is conditional on the operating point (HIGH ends only) and is also close to a statement about window length: that is reported, not hidden.
**Step 2. The gated run.** Model: `x1_channel.channel_reads` UNCHANGED (slip p, hop sd h, flips e, blur w, noise sigma; orientation random), decoder as A2 (r = 0: matched filter `arm_scores_claim` ordered; r > 0: warp-aware `wa_scores` at assumed slip r x p, drift +-8). Parameters: the A2 PRIMARY prior exactly (p [0,0.02] u, h [0,2.0] u, sigma [0.5,2.0] log, e [0,0.1] u, w {1..10} int, r [0,2] u), 2000 Latin-hypercube draws (scipy qmc scrambled, seed 20261202), per-draw seed 4000000 + i. Reported-only sensitivities (cannot change the verdict): WIDE (sigma [0.1,2.0]) and TIGHT-REALISTIC (p [0.005,0.015], h [0.5,1.5], r [0.5,1.5]), 1000 draws each.
Detector: a scan over a CLAIM GRID of 34 claims at centres c_k = 30 k (k = 0..33) on OWW-2 (L = 1012), both orientations; per read S* = max over k of the A2 ordered log-likelihood ratio against the composition null, placement c* = argmax. Per draw n = 1000 reads per class (A2 used 1500; the scan multiplies the cost by 34).
Classes: POS = OWW-2 window at uniform position t; NEGATIVE CLASSES = U (windows of UNRELATED catalogue obelisks: 300 sampled from `obelisk_catalog.fasta` with seed `CAT_SEED`, any sequence sharing a 30-mer with OWW-2 or OWW-1 excluded, random member, random position), S (GC-matched shuffle of an OWW-2 window, the A2 N3 construction). FAR SHIFTS enter as the placement test: for every positive the claims farther than 120 from t are far-shift negatives; the read is PLACED iff the argmax claim is within circular distance 120 of t. (Shifts under 120 are neither positives nor negatives of the placement test, because they are inside the +-120 claim.)
Metric (fixed now): tau = the larger of the two classes' 95th percentile of S* (so false alarm <= 0.05 in EACH negative class); DETECTION RATE DR = fraction of positives with S* >= tau AND placed. **GATE: a draw CLEARS iff DR >= 0.95.** Reported with it: presence-only rate, placement accuracy, per-class false alarm, Wilson CI on P, ambiguity bounds (draws with DR in [0.93, 0.97] counted all-as-clear / all-as-fail), Spearman of each parameter with DR, survivors' parameter box, P by quintile, P with placement tolerance +-60 and +-150, P with the far-shift boundary at 150.
**KILL (the brief's, fixed now): P(gate cleared) < 0.25 over the 2000 PRIMARY draws -> the obelisk has no role in this instrument at all; `OBELISK_X_READER.md` (via `xr_final.py`) says exactly that and closes the question permanently.** SURVIVES iff P >= 0.25; a verdict that flips between the ambiguity bounds is called NOISE-LIMITED, not changed. If it survives it licenses presence and +-120-base placement of a known circular RNA and nothing else (no base resolution, no sequencing, none of the nine reopened).
**PREDICTION (registered; NOT blind to A2's numbers, which are inputs).** P(clear, primary) = 0.12 (range 0.04-0.30): KILL P 0.65. Placement, not presence, is the binding term (P 0.6). Elasticity: sigma first, w second. WIDE-prior P > 0.25 (P 0.7). **Marks.** Prior CHOSEN (the A2 box); channel CHOSEN/ASSUMED as in X1; DR SIMULATED; catalogue MEASURED (file).

## C2. Does A1's unbraked pass survive a genuinely unretarded velocity? (row `XR14`), registered 2026-12-02 before any C2 compute
**Premise ledger (read from files; no compute).** (a) The unbraked arm of A1 is `no_motor_1e4` (`a1_protein.ARMS`): v_bases = 1e4, f_sample = 16 kS/s, motion `free` (exponential dwells), so samples per base = 1.6. Its speed is SET BY HAND in `ARMS`; it does NOT inherit a braked velocity (the braked arms are 400 and 1000 b/s with dwell_cv 0.5 / 0.75, 10 and 16 samples/base). But 1e4 is the SLOWEST point of the project's own range for unbraked transit (`cell59.UNBRAKED_V_BASES = (1e4, 1e5, 1e6)`; the code comment states the range is 1e4-1e9 b/s and that the sweep uses "the slow three decades, the choice most favourable to the device"; EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION). So the answer to "genuinely unretarded?" is: NOT at 1e4. (b) Q55D measured no-motor arms at 1e4 and 1e5 but at a noisier amplifier setting where EVERY arm, motors included, sat at or below its shuffled-label control (motor_ont c=1 0.4646 against control 0.4366; no_motor_1e5 c=1 0.2294). Q55D's "depth cannot recover a base never sampled" is its registered PREDICTION; its rows cannot separate sampling from amplifier noise. A1 is the first test of the no-motor arms at a quiet amplifier, and only at 1e4. (c) At 1.6 samples/base with exponential dwells about half of each read's bases receive no sample (E[(1 - d)+] with d ~ Exp(mean 0.625 sample periods)); they are DIFFERENT bases in each read, so depth CAN recover them: that is how A1's unbraked c=1 0.749 became 0.919 at c=20. At 0.16 samples/base (v = 1e5) the per-read sampled fraction is far lower and that mechanism may fail. (d) CONFLICT WITH THE BRIEF'S KILL WORDING, recorded now, not resolved by editing a gate: the brief says that if A1's pass does not survive a genuinely unretarded velocity "A1 is withdrawn, the protein path is NOT live". The unbraked arm is not what A1's gate was evaluated on (the gate is the MOTOR arms at 10-16 samples/base). A failure of the unbraked arm at 1e5 therefore does not touch the motor-arm pass; it would show that the motor is REQUIRED (Q55D's conclusion) and that A1's statement "the unbraked control passes" is withdrawn. I register the brief's gate on the arm it is about and the consequences separately below.
**Design.** Same A1 harness unchanged (`jobs59`/`run59`, `cross_span_denovo`, 8 pools x 8 level-map draws x 4 sites = 256 cells per row, amp 0.0023, protein pore class, row passes iff mean >= 0.90 AND >= 6/8 draws). Arms: (U) UNBRAKED `free` dwell_cv 1.0, f_sample 16 kS/s, v in {1e4 (A1 reproduction), 3e4, 1e5, 3e5, 1e6} b/s; (M) MOTOR-SPEC sweep, `braked` dwell_cv 0.75 (the live spec), f_sample 16 kS/s, v in {3e3, 1e4, 3e4, 1e5}, to find the fastest motor the pass tolerates. s_b in {0.0833, 0.1118, 0.1500}, coverage in {1, 5, 20, 50}. Samples per base = f_sample / v_bases is recorded in every row and REPORTED for the passing rows. Reported-only variant: f_sample 50 kS/s at v = 1e5 and 1e6 (unbraked), s_b 0.0833, to see whether a faster DAQ buys back the samples (the simulator scales the white noise with bandwidth).
**GATE (the brief's, fixed now; reference velocity named): "genuinely unretarded" = v = 1e5 b/s (10 us/base, the middle decade of the project's own range; 1e6 reported beside it). A1's unbraked pass SURVIVES iff the unbraked arm at amp 0.0023, v = 1e5, passes the row rule at s_b = 0.0833 (the low end, the criterion A1's own gate used) at some coverage <= 50.** Otherwise it does NOT survive.
**CONSEQUENCES (fixed now).** NOT SURVIVE: (1) the A1 claim "the unbraked control passes at 0.0023, a motor is not needed" is WITHDRAWN and rewritten in RUN_LOG, `PROTEIN_PATH_A1.md` and `OBELISK_X_READER.md` (the A1 table row); Q55D's motor requirement is restored as the reading. (2) A1's headline "single-base de novo opens on a protein pore with a purchased front end" stays only in the form "with a motor delivering <= v_max", where v_max is the fastest braked velocity in sweep (M) that still passes at s_b = 0.0833, reported with its samples per base; if NO braked velocity of the sweep passes at s_b 0.0833 then A1 is withdrawn and the protein path is NOT live, which is the brief's KILL in the one case where it touches the motor arms. SURVIVE: Q55D's mechanism claim is falsified in this model; the unbraked pass is reported with its samples per base; A1 stands as written plus the stated sampling requirement.
**PREDICTION (registered; NOT blind to A1).** Unbraked at 1e4 reproduces A1 (0.9187 at c=20 s_b 0.0833, within 0.01: P 0.95). 3e4: passes at c=50 at s_b 0.1500 only (P 0.5). 1e5: does NOT pass at s_b 0.0833 at any c <= 50 (P 0.7): NOT SURVIVE. 1e6: fails everywhere (P 0.9). Motor sweep (M): passes at 3e3 and 1e4 (P 0.9), at 1e5 does not (P 0.6); v_max between 1e4 and 1e5 b/s (P 0.5). The 50 kS/s variant at 1e5 passes (P 0.3). **Marks.** Velocities EXTERNAL EVIDENCE RANGE ONLY / NEEDS VERIFICATION; pore class ASSUMED as A1; accuracies SIMULATED.

## PART B (2026-12-02): design of the SiN rig, B1-B7. Additive section; written after B1-B3 were built, before B4 and the B3-recheck were run
No gate on B1-B3, B5-B7 (design documents; their statuses are PARTIAL/CLOSED in `build/RUN_LOG.md`). **Registered gates in this part:** (1) B4 decoder acceptance criteria A1-A4 and predictions: `build/B4_PREREG.md`, committed (15b9e1e0) before `build/analysis/validate_decoder.py` produced `b4_validation.json`; (2) the B3-recheck criterion (does the TRUE ADS1256 sinc5 response cost accuracy, against RAW and against A7's PROXY): appended to `build/B4_PREREG.md` and committed (f06c91a5) before `build/firmware/a7_recheck.py` produced its result. The checker (`src/xr/c_check.py`) verifies that order in git. These two registrations live in `build/B4_PREREG.md` rather than as rows of `prereg13.jsonl`; that is a departure from the usual place and is stated here.
**Premise ledger, Part B (read from vendor pages and datasheets this session; no compute).** B-P1: the Norcada NT005X named in the brief is a 30 nm membrane, 50 um window, 3.0 mm round frame, $190 per 10-pack: not the 5 nm-class chip the s_b bracket, `BENCH_PROTOCOL` M2 and BOM c1 assumed. B-P2: the A-M Systems 550015 is a 2.0 x 4.0 mm pellet at $36.00 each. B-P3: no earlier BOM included a pore-forming supply, and the headstage (+-200 mV bias, ~4 nA TIA ceiling) cannot form a pore. B-P4: a 1 GOhm TIA on the ADA4530-1 (GBP 2 MHz) reaches ~0.6-1.5 kHz uncompensated, not 6 kHz. B-P5: the brief's '1 GOhm feedback resistor with its parasitic capacitance' leaves chip capacitance, which is not on any datasheet, as the dominant noise term (ASSUMED model in `noise_budget.py`). B-P6: A7 used a sampling-rate proxy; the datasheet's true response is SBAS288K Eq. 2 and Table 12.

### C1-1 (2026-12-02, POST HOC, additive: a defect in the registered C1 detector found by a positive control; the registration above is unchanged, row `XR13A`)
**What the registered run showed.** `results/xr/c1_primary_scores.npz` (2000 draws): 0 draws clear DR >= 0.95, P = 0.0 (Wilson [0, 0.0019]), best DR 0.561; by the registered rule that is **KILL**. **Positive control (not registered, run after seeing it):** the same detector at sigma 0.02, w = 1, p = h = e = 0 gives DR 0.10 and placement 0.445: it cannot detect a noiseless matched read. Cause (verified by a step-1 matched-filter scan on the same kind of read: placement 1.00, median error 0): **my registered claim grid of 34 centres 30 bases apart cannot align a fixed-position matched filter with a read at an arbitrary offset** (up to 15 bases off, so a tenth of the window mismatches and the likelihood ratio collapses at small sigma). The registered KILL therefore reflects a defect of the detector I designed, not a limit of the channel. The registered verdict is reported as it is; it is NOT used alone for the consequence below.
**Amended detector (fixed now, before any amended compute).** Stage 1: matched-filter (A2 `ordered` LLR against the composition null) at EVERY position of OWW-2 (step 1), both orientations, by one matrix product. Stage 2: for draws with decoder slip r x p > 0, the top 5 positions of stage 1 (non-maximum suppression, spacing 15) are re-scored by the A2 warp-aware forward algorithm (drift +-8, assumed slip r x p); S* = the maximum, placement = that candidate's position; for r x p = 0, S* is the stage-1 maximum. Everything else is the registered C1 design unchanged: classes POS / U (unrelated catalogue obelisks) / S (shuffles), n = 1000 per class, the same 2000 LHS parameter draws as the registered run (seed 20261202, so the comparison is paired), per-draw seed 7000000 + i, tau = larger of the two negative classes' 95th percentiles, DR = detected AND placed within 120, a draw clears iff DR >= 0.95, **KILL iff P(clear) < 0.25 on the PRIMARY prior (2000 draws), gate and kill unchanged.** Reported-only WIDE and TIGHT-REALISTIC priors, 1000 draws each, as registered.
**Validity condition (fixed now).** The amended run counts only if the same positive control passes first: sigma 0.02, w = 1, p = h = e = 0, r = 0, DR >= 0.99 (n = 1000 per class). If it fails the amended run is VOID and the registered KILL's consequence stands.
**Consequence rule (fixed now).** Both results are reported side by side (as A4 / A4-1). The consequence pre-committed by the brief (OBELISK_X_READER says what the verdict says) is executed on the AMENDED verdict if the control passes: if it is KILL the brief's words are used and the question is closed; if it SURVIVES, what it licenses is stated plainly (presence and +-120-base placement of a known circular RNA, on the A2 tweezer-channel prior; nothing else) and the registered KILL is recorded as an artifact of the detector, with the amended run, not the registered one, as the evidence. This is not a relaxation of the gate: the gate is the same number on the same prior; only the detector's alignment grid changes, and the control shows the old grid could not pass any noise level.
**PREDICTION (registered now; the amended P has not been seen).** P(clear, amended, primary) = 0.10 (range 0.02-0.35): KILL P 0.6. Survivors (if any) at sigma <= 0.8 and w <= 3. The WIDE prior (sigma to 0.1) clears >= 0.25 (P 0.7). **Marks.** As C1.
