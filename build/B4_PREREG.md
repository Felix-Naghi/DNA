# B4 decoder validation: acceptance criteria and predictions, written 2026-12-02 BEFORE `validate_decoder.py` was run

Setup (fixed now): `build/firmware/simbackend.py` truth (8-block 2-class barcode, 5 bases per block, level = base x (1 +- s_b), gamma dwell CV 0.75, event-to-event scale sd 3 %, gap 0.2 s,
true ADS1256 sinc5 at 30 kS/s). Grid: s_b in {0.0141, 0.0266, 0.06, 0.10} x bases/s in {1e3, 3e3, 1e4} x i_white in {0.03, 0.22, 0.64} pA/rtHz (the three scenario floors of `FRONTEND.md`), 60 events per cell,
decoder parameters = the defaults of `decode.Params` (not tuned on the validation cells). Matching: a decoded event matches a true event when starts differ by <= 15 samples.
Reported per cell: event recall and false events, symbol CALL RATE (fraction not 'N'), ACCURACY AMONG CALLED, FORCED accuracy (the same decoder with the NO-CALL rule off: every symbol called by the nearer class), whole-barcode exact recovery among events with all 8 symbols called, and the record-level verdict.

Acceptance (CHOSEN; failing a line is reported as a failure, not edited):
- A1. At (s_b 0.0266, 1e3 b/s, i_white 0.22): event recall >= 0.95, call rate >= 0.60, accuracy among called >= 0.95.
- A2. NO-CALL value: in every cell where any symbol is called, accuracy among called >= forced accuracy (the rule must never hurt).
- A3. At the LOW end (s_b 0.0141) at 1e4 b/s the record-level resolvability test (R2) says unresolvable, or, if it does not, accuracy among called is still >= 0.90.
- A4. Zero silent failures: no cell with accuracy among called < 0.80 and call rate > 0.20 (that would be confident wrong calls).
Predictions (not gates): A1 passes (P 0.6); the decoder's accuracy among called exceeds forced accuracy by >= 0.05 in at least a quarter of the cells (P 0.7); at s_b 0.10 and 1e3 b/s, exact whole-barcode recovery >= 0.7 (P 0.6); at 1e4 b/s every cell has call rate below 0.3 (P 0.6); i_white matters little between 0.03 and 0.22 and noticeably at 0.64 (P 0.6).
Marks: every simulator number ASSUMED or CHOSEN; results SIMULATED, not measured.

## B3-recheck (A7 with the TRUE ADS1256 response), registered 2026-12-02 before `build/firmware/a7_recheck.py` is run
A7 used a PROXY (hard Nyquist at 6,106 Hz) and found no accuracy cost. Here the same simulated pore signals (hi-rate trace, 16 x 30 kS/s) are read three ways: TRUE (datasheet sinc5, `sinc5.apply`, 30 kS/s), RAW (one 16-sample box average, 30 kS/s: no digital filter beyond that: the 'no ADC filter' reference) and PROXY (FFT brick-wall at 6,106 Hz, decimated to about 12.3 kS/s: A7's construction). Decoder = `decode.Params()` defaults; cells: s_b in {0.0266, 0.10} x bases/s in {1e3, 1e4} at i_white 0.03 (so noise is not the limit), 80 events per cell.
Criterion (CHOSEN): the true response **costs no accuracy** iff for every cell the whole-event `recovery` (correct symbols / all true symbols) under TRUE is >= RAW minus 0.03 and the accuracy among called under TRUE is >= RAW minus 0.03. A7's finding is **reproduced** iff the same holds for PROXY against RAW. Prediction (P 0.6): TRUE costs no accuracy at 1e3 b/s and costs more than 0.03 at 1e4 b/s (100 us per base against a ~165 us sinc5 kernel); the proxy understates the cost at 1e4 b/s.
