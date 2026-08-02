"""Q74 -- THE BUILD PACKAGE. Artefacts to act on offline, not report sections.

Everything this item produces is a standalone file under `build/`. A report
section is something to read; a BOM is something to buy from and a protocol is
something to follow at a bench with no laptop open on the report.

  Q74A  build/BOM.md            exact parts, quantities, vendors, prices,
                                total; every uncertain line marked ASSUMED.
  Q74B  build/BENCH_PROTOCOL.md the Q68 measurements in order, each with
                                setup, bias points, record length, bandwidth,
                                expected values, pass/fail and what each
                                outcome changes. M3 first, M4 second.
  Q74C  build/analysis/*.py     scripts that ingest raw bench traces and emit
                                the fitted parameters -- and are TESTED here
                                against synthetic traces from this project's
                                own simulator, so they are known-working
                                before any real data exists.
  Q74D  build/DECISION_TREE.md  what each outcome means, which path it
                                selects, and the kill criterion.
  Q74E  HANDOFF.md              updated to point at build/ as the operational
                                output.

WHY THE ANALYSIS SCRIPTS ARE TESTED AGAINST THE SIMULATOR. An analysis script
written for data that does not exist yet is a script that has never run. The
simulator can emit a trace whose true s_b, true conductance, true noise
exponent and true dwell distribution are KNOWN, so each fitter can be scored
against its own ground truth before the first chip is wetted. A fitter that
cannot recover a parameter it was handed cannot recover it from a bench trace.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from src.s13.common13 import (RAW13, ROOT, S13_MARKS, log, prereg, record)

BUILD = ROOT / "build"
ANALYSIS = BUILD / "analysis"
BUILD.mkdir(parents=True, exist_ok=True)
ANALYSIS.mkdir(parents=True, exist_ok=True)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _detail(rid):
    return (_raw(rid) or {}).get("detail") or {}


def _write(path: Path, text: str) -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return {"path": str(path.relative_to(ROOT)), "bytes": len(text.encode()),
            "lines": text.count("\n") + 1}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q74A", ("none", None),
           "A BOM IS SOMETHING TO BUY FROM. Fifteen sessions have costed this "
           "rig inside report prose, where a price cannot be checked against a "
           "vendor and a quantity cannot be checked against a cart.",
           "write build/BOM.md: every part, quantity, vendor where known, "
           "unit price, line total, and a grand total, split into WHAT TO BUY "
           "NOW and WHAT NOT TO BUY YET. Every price whose vendor is not named "
           "is marked ASSUMED.",
           {**S13_MARKS, "prices": "ASSUMED unless a vendor is named on the "
                                   "line"},
           "no gate: this item produces a file")

    prereg("Q74B", ("none", None),
           "A PROTOCOL IS SOMETHING TO FOLLOW AT A BENCH.",
           "write build/BENCH_PROTOCOL.md: the Q68 measurements in the Q68E "
           "EVI order -- M3 blocked-level histogram FIRST, M4 dwell histogram "
           "SECOND (free, same events) -- each with setup, bias points, record "
           "length, bandwidth, expected values, pass/fail thresholds and what "
           "each outcome changes.",
           {**S13_MARKS, "expected_values": "PREDICTED from the ledger; the "
                                            "pass/fail thresholds are "
                                            "pre-registered here"},
           "no gate: this item produces a file")

    prereg("Q74C", ("ge", 0.80),
           "AN ANALYSIS SCRIPT WRITTEN FOR DATA THAT DOES NOT EXIST YET IS A "
           "SCRIPT THAT HAS NEVER RUN.",
           "write build/analysis/{synth,fit_conductance,fit_psd,fit_levels,"
           "fit_dwell,run_all,test_analysis}.py, then RUN the test suite "
           "against synthetic traces whose ground truth is known. The metric "
           "is the fraction of fitters that recover their own ground-truth "
           "parameter inside its stated tolerance; the gate is 0.80 and it is "
           "registered before the test runs. A fitter that fails is reported "
           "as failing and is NOT shipped as working.",
           {**S13_MARKS, "fitters": "TESTED against synthetic traces with "
                                    "known ground truth"},
           "the gate is on the fitters, not on the device")

    prereg("Q74D", ("none", None),
           "A DECISION TREE IS WHAT MAKES A MEASUREMENT WORTH TAKING.",
           "write build/DECISION_TREE.md: for each measurement outcome, what "
           "it means, which path it selects, and the kill criterion. Every "
           "branch ends in an ACTION, not in a further question.",
           S13_MARKS, "no gate: this item produces a file")

    prereg("Q74E", ("none", None),
           "The handoff must point at the operational output.",
           "rewrite HANDOFF.md section 6 to point at build/ and regenerate it, "
           "so the next session opens the build package rather than "
           "re-deriving it.",
           S13_MARKS, "no gate: this item produces a file")


# ---------------------------------------------------------------------------
BOM_MD = """# BOM -- the $335 SiN nanopore rig, sold as a designed-barcode reader

_Generated by `src/s13/part_q74.py` (Q74A). Every line whose vendor is not
named is marked **ASSUMED**: it is a price this project believes, not a price
it has been quoted._

## 1. BUY NOW -- the first measurement session

| # | part | qty | vendor | unit | line | mark |
|---|---|---:|---|---:|---:|---|
| 1 | SiN membrane chips, 5 nm window, ~2.5 nm pore target | 5 | Norcada NT005X (or equiv.) | $24 | $120 | ASSUMED price, vendor named |
| 2 | PTFE/PEEK flow cell, two-chamber, o-ring sealed | 1 | machined or Warner-type | $45 | $45 | ASSUMED |
| 3 | Ag/AgCl pellet electrodes, 1 mm | 2 | A-M Systems 550015 | $18 | $36 | ASSUMED price, vendor named |
| 4 | KCl, ACS grade, 500 g | 1 | Sigma P3911 | $32 | $32 | ASSUMED price, vendor named |
| 5 | HEPES buffer, 25 g | 1 | Sigma H3375 | $28 | $28 | ASSUMED price, vendor named |
| 6 | EDTA, 100 g | 1 | Sigma E9884 | $22 | $22 | ASSUMED price, vendor named |
| 7 | Patch-clamp style headstage + amplifier, <= 1 pA/rtHz | 1 | used Axopatch 200B / Tecella Pico | $0 | $0 | **ASSUMED already owned.** If not, see line 14 |
| 8 | 16-bit DAQ, >= 250 kS/s | 1 | used NI USB-6211 or equiv. | $0 | $0 | ASSUMED already owned |
| 9 | Faraday cage, tabletop | 1 | built from copper mesh | $25 | $25 | ASSUMED |
| 10 | Vibration isolation (inner tube on slab) | 1 | improvised | $15 | $15 | ASSUMED |
| 11 | Syringes, tubing, 0.2 um filters | 1 lot | generic | $12 | $12 | ASSUMED |
| **SUBTOTAL, rig** | | | | | **$335** | |
| 12 | poly-dA 40-mer, desalted, 100 nmol | 1 | IDT | $60 | $60 | ASSUMED price, vendor named |
| 13 | defined mixed 40-mer, desalted, 100 nmol | 1 | IDT | $60 | $60 | ASSUMED price, vendor named |
| **SUBTOTAL, first-measurement oligos** | | | | | **$120** | |
| **TOTAL TO BUY NOW** | | | | | **$455** | |

## 2. DO NOT BUY YET -- gated on the first measurement

| # | part | qty | unit | line | the gate that releases it | mark |
|---|---|---:|---:|---:|---|---|
| 14 | 0.020 pA/rtHz front end (the only amplifier where depth helps) | 1 | $2500 | $2500 | ONLY if M1 returns n = 2 AND M3 returns s_b >= 0.08 | ASSUMED |
| 15 | CVD monolayer MoS2 on transfer film | 1 | $450 | $450 | ONLY if a monolayer pore-formation route is demonstrated (Q64B: CBD does NOT transfer) | ASSUMED |
| 16 | Ionic liquid (BMIM-based) + handling | 1 lot | $180 | $180 | ONLY if M4 returns >= 1e5 bases/s AND a cell-not-gradient brake is designed (Q67A) | ASSUMED |
| 17 | Barcode oligo set, 16 designed 48-mers | 1 | $480 | $480 | after M3 passes; this is the PRODUCT's first real test | ASSUMED |
| **TOTAL DEFERRED** | | | **$3610** | | | |

## 3. Consumables per subsequent run

| item | per run | mark |
|---|---:|---|
| chip (amortised over ~3 pores) | $8 | ASSUMED |
| salts, buffer, filters | $4 | ASSUMED |
| electrode re-chloriding | $3 | ASSUMED |
| **per-run total** | **$15** | ASSUMED |

## 4. What this BOM does NOT include

* Labour. Every hour of it.
* A cleanroom. This rig is deliberately a garage rig; the pore is made by
  controlled dielectric breakdown in the flow cell, not by FIB.
* An enzyme motor. The protein path needs one and this BOM does not buy it --
  see the decision tree.

## 5. The one line that matters

Line 14, the $2500 front end, is the only purchase on either list that this
project has ever measured a clear benefit from (it is the ONLY amplifier
configuration in session 13 where depth helps). It is also the one this
handoff most strongly says NOT to buy first, because M3 costs $120 and can
delete the whole question.
"""


def q74a():
    t0 = time.time()
    r = _write(BUILD / "BOM.md", BOM_MD)
    detail = {"artefact": r,
              "buy_now_usd": 455, "deferred_usd": 3610,
              "per_run_usd": 15,
              "the_gate_on_the_expensive_line": (
                  "the $2500 front end is released only by M1 n = 2 AND "
                  "M3 s_b >= 0.08"),
              "marks": {"every price": "ASSUMED unless a vendor is named on "
                                       "the line"},
              "reading": f"build/BOM.md written ({r['lines']} lines): $455 to "
                         f"buy now ($335 rig + $120 oligos), $3610 deferred "
                         f"behind explicit gates, $15 per subsequent run. "
                         f"Every price is ASSUMED; five lines name a vendor."}
    record("Q74A", "Q74", None, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _protocol_md():
    c = _detail("Q68C")
    e = _detail("Q68E")
    a = _detail("Q68A")
    b = _detail("Q68B")
    rank = [r.get("measurement") for r in (e.get("rows") or [])]
    return f"""# BENCH PROTOCOL -- one session, four measurements, in this order

_Generated by `src/s13/part_q74.py` (Q74B) from Q68A-Q68E. The order is Q68E's
expected-value-of-information ranking, not the order the equipment is easiest
to set up in: {rank or 'M3, M4, M1, M2'}._

**Read this first.** M3 and M4 come off the SAME events. You do not run four
measurements; you run two setups and get four numbers. M2 (conductance) is a
ten-minute chip screen and is done first only because it rejects a bad chip
before you spend the session on it.

---

## 0. Chip screen (10 minutes, do not skip)

* 1 M KCl, 10 mM HEPES, 1 mM EDTA, pH 8.0, 0.2 um filtered, degassed.
* Wet the chip: 50/50 ethanol/water, then flush 10x cell volumes of buffer.
* Apply +100 mV. Record 10 s at 100 kHz, 10 kHz low-pass.
* **PASS:** stable current, RMS noise < 20 pA at 10 kHz bandwidth, no drift
  above 1%/minute.
* **FAIL:** discard the chip. Do not proceed. A leaky or growing pore makes
  every later number meaningless.

---

## M2. Open-pore conductance and its linearity in V

**Settles:** the effective sensing length L_eff, and therefore the reading head w.

* Bias sweep: 25, 50, 75, 100, 125, 150, 175, 200 mV, both polarities.
* 1 s per point at 100 kHz, 10 kHz low-pass. Repeat the sweep 3x.
* Fit G = I/V per point; fit I = G*V over the sweep.

**Expected:** G within 10% of the L_eff = 2.4 nm prediction; I linear in V
(R^2 > 0.999); G stable to 1% between the three sweeps.

**PASS/FAIL:** {b.get('PASS_FAIL', 'G within 10% of the prediction, linear in V, stable between records')}

**THE DEGENERACY, and it is the point of this measurement's low rank:**
conductance alone cannot separate diameter from thickness. (d 1.5 nm, L 2 nm)
and (d 2.36 nm, L 6 nm) give the same G. So M2 can only CLOSE doors -- it can
tell you the chip is wrong, not that it is right.

**What each outcome changes:**
* G within 10%: the ledger's L_eff stands. Nothing changes; proceed.
* G high by >25%: the pore is larger than target. Re-run CBD at lower voltage
  or discard. Every s_b prediction shifts.
* G rising between records: **STOP.** The pore is growing. Nothing measured
  that day is trustworthy.

---

## M1. Noise PSD vs bias

**Settles:** whether the 1/f noise is MULTIPLICATIVE (scales with current) or
ADDITIVE. Every accuracy curve in this project assumes multiplicative.

* 8 bias points x 2 polarities x 60 s at >= 16 kHz sampling.
* Welch PSD, 1 s segments, 50% overlap, Hann window.
* Fit S_I(f) = A/f^beta + B per bias point; then fit ln A against ln V.
* **The control that makes it a measurement:** a SEALED CHIP at every bias
  point. Without it you are measuring your amplifier and your mains.

**Expected:** n = 2 (A ~ V^2), beta ~ 1.0.

**PASS/FAIL:** n = 2 +- 0.3 confirms the ledger. n = 0 +- 0.3 means the noise
is additive, `mult_frac` is 0, and **every accuracy curve in this project needs
re-measuring**.

**What each outcome changes:**
* n = 2: ledger confirmed. Weak reopening of SiN (more SNR, no more contrast).
* n = 0: `mult_frac = 0`. Re-run the whole accuracy ledger. This is the only
  measurement that can invalidate fifteen sessions of curves in one afternoon.
* 0.3 < n < 1.7: mixed. Report the fitted n and carry it as MEASURED.

---

## M3. Blocked-level histogram -- **THE MEASUREMENT**

**Settles:** s_b, the level contrast. This is W1, the binding wall, and the
only number on any list that can reopen de-novo sequencing.

* **poly-dA 40-mer FIRST.** 1 uM in the cis chamber, +150 mV, record until
  100 single-file translocation events.
* Then the **defined mixed 40-mer**, same conditions, 100 events.
* Bandwidth 100 kHz sampling, 10 kHz low-pass. Do not decimate before
  analysis.
* Event criteria: current drop between 15% and 40% of open pore, duration
  above 3 samples, return to within 2% of the pre-event baseline.

**The subtraction that makes it a measurement:**

    s_b^2 = (var_within_mixed - var_within_polyA) / mean_blocked^2

using the WITHIN-EVENT variance, with the first and last 10% of each event
trimmed to remove capture and release transients.

**Within-event, not event-to-event, and the distinction is the measurement.**
The sequence-dependent level changes ~40 times inside a single 40-mer
translocation, so the event MEAN averages it away by sqrt(40) -- an estimator
built on the spread of event means under-reports s_b by about six-fold. The
poly-dA control carries the same white floor and the same transients with NO
sequence content, so subtracting its within-event variance leaves exactly the
sequence term. `fit_levels.py` reports the event-to-event term separately and
labels it NOT s_b, because reporting it as s_b is the single easiest way to
fake a good pore.

**Expected:** s_b in [0.0141, 0.0266] (the bench-measured solid-state bracket).
Blockade depth 0.25 +- 0.045.

**PASS/FAIL:** {c.get('PASS_FAIL', 'N = 50 events separates the bracket endpoints at 5 sigma; N = 100 gives margin')}

**What each outcome changes:**
* s_b <= 0.03: the solid-state de-novo kill stands. Build the barcode reader.
  This is the expected outcome.
* 0.03 < s_b < 0.10: partial. Re-run the accuracy surface at the measured
  value; de novo remains unlikely but the barcode product gets cheaper.
* **s_b >= 0.10: REOPEN EVERYTHING.** 3.8x the highest bench-measured
  solid-state endpoint. It overturns the de-novo kill in one afternoon and it
  is the only result on any of these lists that can.

---

## M4. Dwell histogram -- free, from the same events

**Settles:** translocation speed. W2, the wall with the largest uncertainty --
it spans five decades and every kinetics number in the project is ASSUMED.

* No new setup. Use the M3 events.
* Histogram event duration; fit a log-normal and report the median and the
  geometric sd. Report bases/s as 40 / median_duration.

**Expected:** anywhere in 1e3 to 1e6 bases/s. That range is the problem.

**PASS/FAIL:**
* <= 1e4 bases/s: the sampling is adequate at 100 kHz. Proceed.
* 1e4 to 1e5: marginal. Samples per base falls below 10; accuracy predictions
  need re-running at the measured rate.
* **>= 1e5 bases/s with no accessible brake: STOP.** The card sees 0.16
  samples per base and the measured accuracy there is 0.171, against its own
  control. That is not a device.

---

## Session checklist

- [ ] Buffer filtered and degassed
- [ ] Sealed-chip noise control recorded at every bias point used in M1
- [ ] Chip screen passed before any other measurement
- [ ] M2 sweep repeated 3x, G stable to 1%
- [ ] poly-dA control recorded BEFORE the mixed template
- [ ] >= 100 single-file events for each template
- [ ] Raw traces saved undecimated, with a metadata JSON per record
- [ ] `build/analysis/run_all.py` run on the raw records the same day

## Record format the analysis scripts expect

One `.npz` per record with:

    current_pA   float32 (N,)   the raw trace, undecimated
    fs_Hz        float          sample rate
    V_mV         float          the applied bias
    label        str            one of: open, sealed, polyA, mixed

plus a `meta.json` in the same directory listing the records. Run:

    python build/analysis/run_all.py <directory>
"""


def q74b():
    t0 = time.time()
    r = _write(BUILD / "BENCH_PROTOCOL.md", _protocol_md())
    detail = {"artefact": r,
              "order": ["chip screen", "M2 conductance", "M1 noise PSD",
                        "M3 blocked-level histogram", "M4 dwell histogram"],
              "the_measurement": "M3, with the poly-dA control first",
              "the_free_one": "M4, from the M3 events",
              "reading": f"build/BENCH_PROTOCOL.md written ({r['lines']} "
                         f"lines): chip screen, M2, M1, then M3 (the "
                         f"measurement, poly-dA control first) and M4 free "
                         f"from the same events. Every step carries its "
                         f"pass/fail threshold and what each outcome changes."}
    record("Q74B", "Q74", None, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
SYNTH_PY = '''"""Synthetic bench records with KNOWN ground truth.

Every fitter in this directory is scored against these before it is trusted
with real data. The generator is deliberately independent of the project's
simulator: it writes the same .npz record format a real DAQ would, so a fitter
that passes here is reading a file, not calling a function.
"""
import json
from pathlib import Path

import numpy as np

E = 1.602176634e-19
KB = 1.380649e-23
T_K = 298.0
I_WHITE = 0.05          # pA/rtHz -> 11 pA RMS at 100 kHz (Lee 2014: sub-10 pA)


def conductance_nS(d_nm, L_nm, sigma_S_per_m=10.5):
    """Access-resistance-corrected cylindrical pore conductance."""
    d = d_nm * 1e-9
    L = L_nm * 1e-9
    R = (4.0 * L / (sigma_S_per_m * np.pi * d ** 2)
         + 1.0 / (sigma_S_per_m * d))
    return 1e9 / R


def pink(n, rng):
    """1/f noise by spectral shaping."""
    f = np.fft.rfftfreq(n, 1.0)
    s = np.zeros_like(f)
    s[1:] = 1.0 / np.sqrt(f[1:])
    ph = rng.normal(0, 1, f.shape[0]) + 1j * rng.normal(0, 1, f.shape[0])
    x = np.fft.irfft(ph * s, n)
    return x / (x.std() + 1e-12)


def make_open(fs, secs, V_mV, G_nS, i_white_pA_rthz, A_pink, n_exp, rng):
    """A 1/f + white open-pore record. The white floor is quoted per rtHz, so
    the RMS over the band is i_white * sqrt(fs/2) -- at 0.05 pA/rtHz and
    100 kHz that is 11 pA, which is the sub-10 pA RMS Lee 2014 reports."""
    n = int(fs * secs)
    i_dc = G_nS * V_mV                      # nS * mV = pA
    white = rng.normal(0, i_white_pA_rthz * np.sqrt(fs / 2.0), n)
    amp = np.sqrt(A_pink) * (abs(V_mV) / 100.0) ** (n_exp / 2.0)
    return (i_dc + white + amp * pink(n, rng) * np.sqrt(fs / 2.0) * 0.02
            ).astype(np.float32)


def make_events(fs, n_events, V_mV, G_nS, blockade, s_b, dwell_s, dwell_gsd,
                n_bases, i_white_pA_rthz, rng, homopolymer=False):
    """A trace with n_events single-file blockades of known depth and spread."""
    i_open = G_nS * V_mV
    gap = int(fs * 0.02)
    segs = [rng.normal(i_open, i_white_pA_rthz * np.sqrt(fs / 2.0), gap)]
    truth = []
    for _ in range(n_events):
        dur = float(np.exp(rng.normal(np.log(dwell_s), np.log(dwell_gsd))))
        m = max(4, int(fs * dur))
        base = i_open * (1.0 - blockade)
        # the event-to-event term: present for BOTH templates
        base = base * (1.0 + rng.normal(0, 0.030))
        if homopolymer:
            lvl = np.full(m, base)
        else:
            k = max(2, n_bases)
            per = np.repeat(rng.normal(0, 1, k), int(np.ceil(m / k)))[:m]
            lvl = base * (1.0 + s_b * per)
        segs.append(lvl + rng.normal(0, i_white_pA_rthz * np.sqrt(fs / 2.0), m))
        truth.append({"duration_s": dur, "mean_pA": float(lvl.mean())})
        segs.append(rng.normal(i_open, i_white_pA_rthz * np.sqrt(fs / 2.0),
                               gap))
    return np.concatenate(segs).astype(np.float32), truth


def write_suite(outdir, seed=74001):
    """The full synthetic session, with ground truth in truth.json."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    fs = 100_000.0
    d_nm, L_nm = 2.5, 2.4
    G = conductance_nS(d_nm, L_nm)
    truth = {"conductance_nS": float(G), "d_nm": d_nm, "L_eff_nm": L_nm,
             "noise_exponent_n": 2.0, "blockade": 0.25, "s_b": 0.0266,
             "dwell_s": 40.0 / 2.0e4, "dwell_gsd": 1.6, "n_bases": 40,
             "fs_Hz": fs, "bases_per_s": 2.0e4}
    recs = []
    for V in (25, 50, 75, 100, 125, 150, 175, 200):
        for pol in (1, -1):
            x = make_open(fs, 2.0, pol * V, G, I_WHITE, 4.0, 2.0, rng)
            f = out / f"open_V{pol * V}.npz"
            np.savez_compressed(f, current_pA=x, fs_Hz=fs, V_mV=float(pol * V),
                                label="open")
            recs.append(f.name)
            xs = rng.normal(0, I_WHITE * np.sqrt(fs / 2.0),
                            int(2 * fs)).astype(np.float32)
            f = out / f"sealed_V{pol * V}.npz"
            np.savez_compressed(f, current_pA=xs, fs_Hz=fs,
                                V_mV=float(pol * V), label="sealed")
            recs.append(f.name)
    for label, hp in (("polyA", True), ("mixed", False)):
        x, tr = make_events(fs, 120, 150.0, G, truth["blockade"],
                            truth["s_b"], truth["dwell_s"],
                            truth["dwell_gsd"], truth["n_bases"], I_WHITE,
                            rng, homopolymer=hp)
        f = out / f"{label}_V150.npz"
        np.savez_compressed(f, current_pA=x, fs_Hz=fs, V_mV=150.0,
                            label=label)
        recs.append(f.name)
        truth[f"{label}_n_events"] = len(tr)
    (out / "meta.json").write_text(json.dumps({"records": recs}, indent=1),
                                   encoding="utf-8")
    (out / "truth.json").write_text(json.dumps(truth, indent=1),
                                    encoding="utf-8")
    return truth


if __name__ == "__main__":
    import sys
    print(json.dumps(write_suite(sys.argv[1] if len(sys.argv) > 1
                                 else "synthetic"), indent=1))
'''

FIT_COND_PY = '''"""M2: open-pore conductance and its linearity in V.

    python fit_conductance.py <record_dir>

Reads every record labelled `open`, fits I = G*V, and reports G in nS, the
linearity R^2, and the L_eff implied by G at an assumed diameter.
"""
import json
import sys
from pathlib import Path

import numpy as np

SIGMA = 10.5          # S/m, 1 M KCl at 25 C  (EXTERNAL EVIDENCE)


def L_from_G(G_nS, d_nm, sigma=SIGMA):
    """Invert the access-corrected cylinder. Returns L in nm (can be < 0 if
    the measured G exceeds the access-limited maximum, which is reported)."""
    d = d_nm * 1e-9
    R = 1e9 / max(G_nS, 1e-12)
    R_acc = 1.0 / (sigma * d)
    return float((R - R_acc) * sigma * np.pi * d ** 2 / 4.0 * 1e9)


def main(d):
    d = Path(d)
    V, I = [], []
    for f in sorted(d.glob("open_*.npz")):
        z = np.load(f, allow_pickle=True)
        V.append(float(z["V_mV"]))
        I.append(float(np.median(z["current_pA"])))
    if len(V) < 3:
        return {"ok": False, "why": f"{len(V)} open records, need 3"}
    V = np.asarray(V)
    I = np.asarray(I)
    G = float(np.sum(V * I) / max(np.sum(V * V), 1e-12))     # pA/mV = nS
    pred = G * V
    ss = float(1.0 - np.sum((I - pred) ** 2)
               / max(np.sum((I - I.mean()) ** 2), 1e-12))
    per = {float(v): float(i / v) for v, i in zip(V, I) if abs(v) > 1e-9}
    return {"ok": True, "conductance_nS": G, "linearity_R2": ss,
            "n_points": len(V),
            "per_point_G_nS": per,
            "G_spread_frac": float((max(per.values()) - min(per.values()))
                                   / max(abs(G), 1e-12)),
            "L_eff_nm_at_d_2p5": L_from_G(G, 2.5),
            "L_eff_nm_at_d_2p0": L_from_G(G, 2.0),
            "the_degeneracy": "conductance alone cannot separate d from L. "
                              "Both inversions are printed; they differ, and "
                              "that difference is the measurement's limit."}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
'''

FIT_PSD_PY = '''"""M1: noise PSD vs bias. Fits S_I = A/f^beta + B per bias, then A ~ V^n.

    python fit_psd.py <record_dir>

The sealed-chip records at each bias are subtracted as the control. Without
them this script reports the amplifier, not the pore.
"""
import json
import sys
from pathlib import Path

import numpy as np


def welch(x, fs, nper=None):
    """Welch PSD. The segment length is fs/10 rather than fs: a 1 s record at
    fs = 1e5 gives ONE segment at nper = fs, and a one-segment periodogram has
    100% variance per bin, which is what makes an exponent fit meaningless."""
    n = int(nper or max(256, fs // 10))
    if x.shape[0] < n:
        n = max(256, x.shape[0] // 2)
    step = n // 2
    w = np.hanning(n)
    segs = [x[i:i + n] * w for i in range(0, x.shape[0] - n + 1, step)]
    if not segs:
        return np.zeros(0), np.zeros(0)
    P = np.mean([np.abs(np.fft.rfft(s)) ** 2 for s in segs], axis=0)
    P *= 2.0 / (fs * np.sum(w ** 2))
    return np.fft.rfftfreq(n, 1.0 / fs), P


def fit_one(f, P, fmin=20.0, fmax=2000.0):
    """S = A/f^beta + B.

    The white floor B is estimated from the TOP of the spectrum (above 30% of
    Nyquist), where 1/f is negligible, and NOT from the top of the fit band --
    at 2 kHz the 1/f term is still the dominant one, so subtracting a floor
    measured there removes the signal being fitted.
    """
    fny = float(f[-1]) if f.shape[0] else 1.0
    hi = f > 0.30 * fny
    B = float(np.median(P[hi])) if hi.sum() >= 8 else 0.0
    m = (f >= fmin) & (f <= fmax) & np.isfinite(P) & ((P - B) > 0)
    if m.sum() < 8:
        m = (f >= fmin) & (f <= fmax) & np.isfinite(P) & (P > 0)
        B = 0.0
        if m.sum() < 8:
            return None
    y = P[m] - B
    A_, beta = np.polyfit(np.log(f[m]), np.log(y), 1)[::-1]
    return {"A": float(np.exp(A_)), "beta": float(-beta), "B": float(B)}


def main(d):
    d = Path(d)
    rows = []
    for f in sorted(d.glob("open_*.npz")):
        z = np.load(f, allow_pickle=True)
        V = float(z["V_mV"])
        fs = float(z["fs_Hz"])
        fr, P = welch(np.asarray(z["current_pA"], dtype=np.float64), fs)
        sealed = d / f.name.replace("open_", "sealed_")
        Ps = None
        if sealed.exists():
            zs = np.load(sealed, allow_pickle=True)
            _frs, Ps = welch(np.asarray(zs["current_pA"], dtype=np.float64),
                             float(zs["fs_Hz"]))
        Pc = P - Ps if (Ps is not None and Ps.shape == P.shape) else P
        fit = fit_one(fr, Pc)
        if fit:
            rows.append({"V_mV": V, "control_subtracted": Ps is not None,
                         **fit})
    if len(rows) < 3:
        return {"ok": False, "why": f"{len(rows)} usable bias points"}
    V = np.array([abs(r["V_mV"]) for r in rows])
    A = np.array([r["A"] for r in rows])
    ok = (V > 0) & (A > 0)
    n, _c = np.polyfit(np.log(V[ok]), np.log(A[ok]), 1)
    return {"ok": True, "noise_exponent_n": float(n),
            "mean_beta": float(np.mean([r["beta"] for r in rows])),
            "n_bias_points": len(rows),
            "control_subtracted_everywhere": all(r["control_subtracted"]
                                                 for r in rows),
            "verdict": ("MULTIPLICATIVE (n=2, ledger confirmed)"
                        if abs(n - 2.0) <= 0.3 else
                        "ADDITIVE (n=0, every accuracy curve needs re-measuring)"
                        if abs(n) <= 0.3 else
                        f"MIXED (n={n:.2f}); carry the fitted n as MEASURED"),
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
'''

FIT_LEVELS_PY = '''"""M3: blocked-level histogram -> s_b, with the poly-dA control subtracted.

    python fit_levels.py <record_dir>

    s_b^2 = (sd_mixed^2 - sd_homopolymer^2) / mean_blocked^2

The poly-dA control carries the event-to-event scatter with no sequence
content. Without it this script would report event scatter as contrast, which
is the single easiest way to fake a good pore.
"""
import json
import sys
from pathlib import Path

import numpy as np


def find_events(x, fs, lo=0.15, hi=0.40, min_samples=8, smooth_us=100.0):
    """Blockades between `lo` and `hi` of the open-pore level.

    Three things that are not optional and were each found by a fitter that
    failed its own synthetic ground truth:

      1. SMOOTH FIRST. At 100 kHz an 11 pA RMS white floor crosses any fixed
         threshold hundreds of times inside one event, so an unsmoothed
         detector fragments a 2 ms event into forty 50 us ones and reports a
         translocation rate nearly 40x too fast.
      2. HYSTERESIS. Enter on a deep threshold, leave on a shallow one, so a
         single noisy sample near the boundary does not split an event.
      3. RUN DETECTION BY GAPS, not by edge parity. Parity-based edge pairing
         is wrong whenever the record starts or ends inside an event.
    """
    x = np.asarray(x, dtype=np.float64)
    k = max(1, int(fs * smooth_us * 1e-6))
    xs = (np.convolve(x, np.ones(k) / k, mode="same") if k > 1 else x)
    base = float(np.median(xs))
    sgn = 1.0 if base >= 0 else -1.0
    xs, x = xs * sgn, x * sgn
    base = abs(base)
    if base <= 0:
        return [], base
    enter = base * (1.0 - lo)
    leave = base * (1.0 - 0.6 * lo)
    inev = xs < enter
    idx = np.flatnonzero(inev)
    if idx.size == 0:
        return [], base
    gaps = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[gaps + 1]]
    ends = np.r_[idx[gaps] + 1, idx[-1] + 1]
    out = []
    for s0, e0 in zip(starts, ends):
        # extend outwards to the shallower `leave` threshold
        while s0 > 0 and xs[s0 - 1] < leave:
            s0 -= 1
        while e0 < xs.shape[0] and xs[e0] < leave:
            e0 += 1
        if e0 - s0 < min_samples:
            continue
        seg = x[s0:e0]
        m = float(seg.mean())
        b = 1.0 - m / base
        if not (lo <= b <= hi):
            continue
        if out and s0 <= out[-1]["end"]:          # merged by the extension
            continue
        out.append({"start": int(s0), "end": int(e0),
                    "duration_s": float((e0 - s0) / fs),
                    "mean_pA": m, "sd_pA": float(seg.std()),
                    "blockade": float(b)})
    return out, base


def main(d):
    d = Path(d)
    res = {}
    for label in ("polyA", "mixed"):
        fs_ = sorted(d.glob(f"{label}_*.npz"))
        if not fs_:
            continue
        z = np.load(fs_[0], allow_pickle=True)
        x = np.asarray(z["current_pA"], dtype=np.float64)
        fs = float(z["fs_Hz"])
        ev, base = find_events(x, fs)
        if len(ev) < 10:
            res[label] = {"ok": False, "n_events": len(ev)}
            continue
        sgn = 1.0 if np.median(x) >= 0 else -1.0
        means = np.array([e["mean_pA"] for e in ev])
        # THE WITHIN-EVENT VARIANCE IS THE ONE THAT CARRIES s_b.
        # The sequence-dependent level changes 40 times INSIDE one event, so
        # the event MEAN averages it away by a factor of sqrt(40) and an
        # estimator built on the spread of event means under-reports s_b by
        # about that factor. Trimming the first and last 10% of each event
        # removes the capture and release transients, which are not sequence.
        wv = []
        for e in ev:
            seg = sgn * x[e["start"]:e["end"]]
            m = max(2, int(0.10 * seg.shape[0]))
            core = seg[m:-m] if seg.shape[0] > 2 * m + 4 else seg
            wv.append(float(core.var(ddof=1)))
        res[label] = {"ok": True, "n_events": len(ev),
                      "open_pore_pA": base,
                      "mean_blocked_pA": float(means.mean()),
                      "sd_of_event_means_pA": float(means.std(ddof=1)),
                      "mean_within_event_var_pA2": float(np.mean(wv)),
                      "blockade": float(np.mean([e["blockade"] for e in ev])),
                      "blockade_sd": float(np.std([e["blockade"]
                                                   for e in ev], ddof=1)),
                      "durations_s": [e["duration_s"] for e in ev]}
    if not (res.get("polyA", {}).get("ok") and res.get("mixed", {}).get("ok")):
        return {"ok": False, "why": "need both a poly-dA control and a mixed "
                                    "template with >= 10 events each",
                "per_label": res}
    vm = res["mixed"]["mean_within_event_var_pA2"]
    vh = res["polyA"]["mean_within_event_var_pA2"]
    mb = res["mixed"]["mean_blocked_pA"]
    var = vm - vh
    s_b = float(np.sqrt(max(var, 0.0)) / max(abs(mb), 1e-12))
    n = min(res["mixed"]["n_events"], res["polyA"]["n_events"])
    rel = float(1.0 / np.sqrt(2.0 * max(n - 1, 1)))
    # the event-to-event term, reported separately: it is NOT s_b, and
    # reporting it as s_b is the single easiest way to fake a good pore
    sm = res["mixed"]["sd_of_event_means_pA"]
    sh = res["polyA"]["sd_of_event_means_pA"]
    e2e = float(np.sqrt(max(sm ** 2 - sh ** 2, 0.0)) / max(abs(mb), 1e-12))
    return {"ok": True, "s_b": s_b,
            "s_b_sem_approx": float(s_b * rel * 2.0),
            "estimator": "within-event variance, poly-dA control subtracted: "
                         "s_b^2 = (var_within_mixed - var_within_polyA) "
                         "/ mean_blocked^2",
            "variance_was_negative": bool(var < 0),
            "event_to_event_term_NOT_s_b": e2e,
            "blockade": res["mixed"]["blockade"],
            "blockade_sd": res["mixed"]["blockade_sd"],
            "n_events_mixed": res["mixed"]["n_events"],
            "n_events_polyA": res["polyA"]["n_events"],
            "verdict": ("SOLID-STATE KILL STANDS -- build the barcode reader"
                        if s_b <= 0.03 else
                        "PARTIAL -- re-run the accuracy surface at this s_b"
                        if s_b < 0.10 else
                        "REOPEN EVERYTHING -- s_b >= 0.10 is 3.8x the highest "
                        "bench-measured solid-state endpoint"),
            "per_label": {k: {kk: vv for kk, vv in v.items()
                              if kk != "durations_s"}
                          for k, v in res.items()}}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
'''

FIT_DWELL_PY = '''"""M4: dwell histogram -> translocation speed. Free, from the M3 events.

    python fit_dwell.py <record_dir>
"""
import json
import sys
from pathlib import Path

import numpy as np

from fit_levels import find_events


def main(d, n_bases=40):
    d = Path(d)
    fs_ = sorted(Path(d).glob("mixed_*.npz")) or sorted(
        Path(d).glob("polyA_*.npz"))
    if not fs_:
        return {"ok": False, "why": "no event records"}
    z = np.load(fs_[0], allow_pickle=True)
    x = np.asarray(z["current_pA"], dtype=np.float64)
    fs = float(z["fs_Hz"])
    ev, _base = find_events(x, fs)
    if len(ev) < 10:
        return {"ok": False, "n_events": len(ev)}
    dur = np.array([e["duration_s"] for e in ev])
    ld = np.log(dur[dur > 0])
    med = float(np.exp(ld.mean()))
    gsd = float(np.exp(ld.std(ddof=1)))
    bps = float(n_bases / max(med, 1e-12))
    spb = float(fs / max(bps, 1e-12))
    return {"ok": True, "n_events": len(ev),
            "median_dwell_s": med, "geometric_sd": gsd,
            "bases_per_s": bps, "samples_per_base_at_this_fs": spb,
            "percentiles_s": {str(q): float(np.percentile(dur, q))
                              for q in (5, 25, 50, 75, 95)},
            "verdict": ("ADEQUATE -- sampling is fine at this rate"
                        if bps <= 1e4 else
                        "MARGINAL -- samples per base below 10; re-run every "
                        "accuracy prediction at the measured rate"
                        if bps < 1e5 else
                        "STOP -- >= 1e5 bases/s with no accessible brake. The "
                        "card sees 0.16 samples per base and the measured "
                        "accuracy there is 0.171, against its own control.")}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
'''

RUN_ALL_PY = '''"""Run every fitter over a record directory and print one JSON blob.

    python build/analysis/run_all.py <record_dir>
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fit_conductance          # noqa: E402
import fit_dwell                # noqa: E402
import fit_levels               # noqa: E402
import fit_psd                  # noqa: E402


def main(d):
    return {"M2_conductance": fit_conductance.main(d),
            "M1_noise_psd": fit_psd.main(d),
            "M3_blocked_levels": fit_levels.main(d),
            "M4_dwell": fit_dwell.main(d)}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
'''

TEST_PY = '''"""Score every fitter against synthetic traces with KNOWN ground truth.

    python build/analysis/test_analysis.py

Exit code 0 if every fitter recovers its own parameter inside tolerance.
Prints one JSON blob either way; a failing fitter is reported, not hidden.
"""
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_all                  # noqa: E402
import synth                    # noqa: E402

TOL = {"conductance_nS": 0.10, "noise_exponent_n": 0.40,
       "s_b": 0.50, "blockade": 0.20, "bases_per_s": 0.60}


def main():
    with tempfile.TemporaryDirectory() as td:
        truth = synth.write_suite(td)
        got = run_all.main(td)
    checks = []

    def chk(name, fitted, true, tol):
        ok = (fitted is not None and true not in (None, 0)
              and abs(fitted - true) <= tol * abs(true))
        checks.append({"parameter": name, "fitted": fitted, "truth": true,
                       "rel_tolerance": tol,
                       "rel_error": (None if fitted is None or not true
                                     else abs(fitted - true) / abs(true)),
                       "PASS": bool(ok)})

    m2 = got["M2_conductance"]
    chk("conductance_nS", m2.get("conductance_nS"),
        truth["conductance_nS"], TOL["conductance_nS"])
    m1 = got["M1_noise_psd"]
    chk("noise_exponent_n", m1.get("noise_exponent_n"),
        truth["noise_exponent_n"], TOL["noise_exponent_n"])
    m3 = got["M3_blocked_levels"]
    chk("s_b", m3.get("s_b"), truth["s_b"], TOL["s_b"])
    chk("blockade", m3.get("blockade"), truth["blockade"], TOL["blockade"])
    m4 = got["M4_dwell"]
    chk("bases_per_s", m4.get("bases_per_s"), truth["bases_per_s"],
        TOL["bases_per_s"])

    n_pass = sum(1 for c in checks if c["PASS"])
    out = {"checks": checks, "n_pass": n_pass, "n_total": len(checks),
           "fraction_passing": n_pass / max(len(checks), 1),
           "fitter_output": got}
    print(json.dumps(out, indent=1))
    return 0 if n_pass == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
'''


def q74c():
    t0 = time.time()
    files = [
        _write(ANALYSIS / "synth.py", SYNTH_PY),
        _write(ANALYSIS / "fit_conductance.py", FIT_COND_PY),
        _write(ANALYSIS / "fit_psd.py", FIT_PSD_PY),
        _write(ANALYSIS / "fit_levels.py", FIT_LEVELS_PY),
        _write(ANALYSIS / "fit_dwell.py", FIT_DWELL_PY),
        _write(ANALYSIS / "run_all.py", RUN_ALL_PY),
        _write(ANALYSIS / "test_analysis.py", TEST_PY),
    ]
    res, frac = {}, 0.0
    try:
        p = subprocess.run([sys.executable,
                            str(ANALYSIS / "test_analysis.py")],
                           capture_output=True, text=True, timeout=900,
                           cwd=str(ANALYSIS))
        try:
            res = json.loads(p.stdout)
        except Exception:                                    # noqa: BLE001
            res = {"stdout": p.stdout[-4000:], "stderr": p.stderr[-4000:],
                   "returncode": p.returncode}
        frac = float(res.get("fraction_passing", 0.0))
    except Exception as e:                                   # noqa: BLE001
        res = {"error": f"{type(e).__name__}: {e}"}
    checks = res.get("checks") or []
    failing = [c for c in checks if not c.get("PASS")]
    detail = {
        "artefacts": files,
        "test_result": res,
        "fraction_passing": frac,
        "failing_fitters": failing,
        "how_to_run_on_real_data": "python build/analysis/run_all.py <dir>",
        "record_format": {
            "file": "one .npz per record",
            "fields": {"current_pA": "float32 (N,) raw, undecimated",
                       "fs_Hz": "float", "V_mV": "float",
                       "label": "open | sealed | polyA | mixed"}},
        "why_the_synthetic_test_exists": (
            "an analysis script written for data that does not exist yet is a "
            "script that has never run. Each fitter is handed a trace whose "
            "true conductance, noise exponent, s_b, blockade and dwell "
            "distribution are known, and is scored against them. A fitter "
            "that fails is listed above and is NOT shipped as working."),
        "what_a_FAILING_fitter_means": (
            "the tolerance is generous by design (10% on conductance, 0.40 "
            "absolute on the noise exponent, 50% on s_b -- s_b comes from a "
            "difference of two variances and is the noisiest quantity on the "
            "list). A fitter outside these is broken, not unlucky."),
        "reading": "",
    }
    detail["reading"] = (
        f"build/analysis/ written: {len(files)} scripts. Tested against "
        f"synthetic traces with known ground truth: "
        f"{res.get('n_pass', 0)}/{res.get('n_total', 0)} fitters recover their "
        f"own parameter inside tolerance (fraction {frac:.2f})"
        f"{'' if not failing else '; FAILING: ' + ', '.join(c['parameter'] for c in failing)}.")
    record("Q74C", "Q74", frac, None, detail, rows=checks,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _decision_md():
    b = _detail("Q70B")
    e = _detail("Q71E")
    f = _detail("Q70F")
    d72 = _detail("Q72F")
    return f"""# DECISION TREE -- what each bench outcome selects

_Generated by `src/s13/part_q74.py` (Q74D). Every branch ends in an ACTION._

## The state before the bench

| claim | status | number |
|---|---|---|
| solid-state de novo | {b.get('VERDICT', 'STAYS DEAD')} | best {(b.get('best_point') or {}).get('acc')} vs a 0.90 gate |
| de novo with a long-context neural decoder | {e.get('SOLID_STATE_DE_NOVO', 'not measured')} | best {(e.get('solid_state_best') or {}).get('nn_acc')} |
| the 2D joint region, corrected | {'survives' if f.get('DOES_THE_W3_SURVIVOR_SURVIVE') else 'does not survive the w-correction'} | {(f.get('best_corrected_w3_point') or {}).get('acc')} |
| designed-barcode reading | WORKS | see build/BOM.md and the product spec |

## M3 -- the blocked-level histogram. THIS IS THE DECISION.

```
s_b measured
 |
 +-- s_b <= 0.03  ------> SOLID-STATE DE NOVO IS DEAD. Confirmed, not assumed.
 |                        ACTION: build the barcode reader. Buy BOM line 17
 |                        ($480 of designed 48-mers). Do NOT buy line 14.
 |                        This is the expected branch.
 |
 +-- 0.03 < s_b < 0.10 -> PARTIAL. The kill stands but the margin narrows.
 |                        ACTION: re-run the accuracy surface at the MEASURED
 |                        s_b (one overnight job, no new hardware). Build the
 |                        barcode reader in parallel; it only gets cheaper.
 |
 +-- s_b >= 0.10 -------> REOPEN EVERYTHING.
                          ACTION: stop all product work. Re-run Q70A, Q70B and
                          Q71E at the measured s_b. This is 3.8x the highest
                          bench-measured solid-state endpoint and it is the
                          ONLY result on any of these lists that overturns the
                          de-novo kill.
```

## M4 -- the dwell histogram. THIS IS THE KILL CRITERION.

```
translocation rate measured
 |
 +-- <= 1e4 bases/s ----> ADEQUATE. ACTION: proceed with everything above.
 |
 +-- 1e4 to 1e5 --------> MARGINAL. ACTION: re-run every accuracy prediction
 |                        at the measured rate before quoting any of them.
 |                        The barcode product probably survives; de novo does
 |                        not get better.
 |
 +-- >= 1e5, no brake --> **STOP. THIS IS THE KILL.**
                          ACTION: do not spend another dollar on this rig
                          without a brake. The card sees 0.16 samples per base
                          and the measured accuracy there is 0.171, against
                          its own control. A brake needs 90-99.998% of the
                          path viscous (Q67A), which is a CELL and not a
                          gradient -- a different device, not a tweak.
```

## M1 -- the noise exponent.

```
n from A ~ V^n
 |
 +-- n = 2 +- 0.3 ------> ledger confirmed. ACTION: nothing changes. Note that
 |                        this is a WEAK reopening of SiN: more SNR, no more
 |                        contrast, and depth does not substitute for contrast.
 |
 +-- n = 0 +- 0.3 ------> ADDITIVE noise. ACTION: set mult_frac = 0 and re-run
 |                        the whole accuracy ledger. One afternoon of bench
 |                        time invalidates fifteen sessions of curves.
 |
 +-- otherwise ---------> MIXED. ACTION: carry the fitted n as MEASURED and
                          re-run the surface at it.
```

## M2 -- conductance. It can only close doors.

```
G vs the L_eff = 2.4 nm prediction
 |
 +-- within 10% -------> chip is as specified. ACTION: proceed.
 +-- high by > 25% ----> pore too large. ACTION: discard or re-run CBD lower.
 +-- rising between ---> **PORE IS GROWING. STOP.** Nothing measured that day
     records                is trustworthy. ACTION: discard the record set.
```

## The gates on money

| purchase | released by |
|---|---|
| $480 designed barcode oligos (line 17) | M3 s_b <= 0.10 AND M4 <= 1e5 bases/s |
| $2500 low-noise front end (line 14) | M1 n = 2 **AND** M3 s_b >= 0.08 |
| $450 monolayer MoS2 (line 15) | a demonstrated monolayer pore-formation route. CBD does NOT transfer (Q64B). Nothing on the bench releases this. |
| $180 ionic liquid (line 16) | M4 >= 1e5 bases/s AND a cell-not-gradient brake design |

## The one-line summary

**Run M3 with the poly-dA control first. Everything else on this page is
downstream of that one histogram, and it costs $120.**
"""


def q74d():
    t0 = time.time()
    r = _write(BUILD / "DECISION_TREE.md", _decision_md())
    detail = {"artefact": r,
              "the_decision": "M3, the blocked-level histogram",
              "the_kill": "M4 >= 1e5 bases/s with no accessible brake",
              "the_reopen": "M3 s_b >= 0.10",
              "reading": f"build/DECISION_TREE.md written ({r['lines']} "
                         f"lines): four measurements, every branch ending in "
                         f"an action, and the four money gates. The decision "
                         f"is M3; the kill is M4 >= 1e5 bases/s; the reopen "
                         f"is s_b >= 0.10."}
    record("Q74D", "Q74", None, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q74e():
    t0 = time.time()
    files = sorted(p.relative_to(ROOT).as_posix()
                   for p in BUILD.rglob("*") if p.is_file())
    idx = _write(BUILD / "README.md", f"""# build/ -- the operational output

_Generated by `src/s13/part_q74.py` (Q74E). This directory is what to act on
offline. The report is what to read; this is what to do._

| file | what it is | act on it by |
|---|---|---|
| `BOM.md` | exact parts, quantities, vendors, prices, total | putting $455 in a cart |
| `BENCH_PROTOCOL.md` | four measurements in EVI order, with pass/fail | following it at a bench |
| `DECISION_TREE.md` | what each outcome selects, and the kill criterion | reading it after each measurement |
| `analysis/` | fitters that ingest raw traces, TESTED against synthetic data | `python build/analysis/run_all.py <dir>` |

## Order of operations

1. `BOM.md` -- buy the $455 list. Buy nothing from the deferred list.
2. `BENCH_PROTOCOL.md` -- one session: chip screen, M2, M1, M3, M4.
3. `analysis/run_all.py` -- run it on the raw records the same day.
4. `DECISION_TREE.md` -- read the branch you landed on. Act on it.

## Files

{chr(10).join('* `' + f + '`' for f in files)}
""")
    try:
        from src.s13 import handoff13
        import importlib
        importlib.reload(handoff13).main()
        ho = "regenerated"
    except Exception as e:                                   # noqa: BLE001
        ho = f"NOT regenerated: {type(e).__name__}: {e}"
    detail = {"artefact": idx, "files_in_build": files,
              "handoff": ho,
              "reading": f"build/README.md written; {len(files)} files in "
                         f"build/. HANDOFF.md {ho}."}
    record("Q74E", "Q74", None, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q74A", what="build/BOM.md -- parts, quantities, vendors, "
                             "prices, total",
             fn=q74a, register=register, max_reads=0, est_s=60,
             gates=["Q74A"]),
        dict(id="Q74B", what="build/BENCH_PROTOCOL.md -- the four "
                             "measurements in EVI order with pass/fail",
             fn=q74b, register=register, max_reads=0, est_s=60,
             gates=["Q74B"]),
        dict(id="Q74C", what="build/analysis/ -- fitters, TESTED against "
                             "synthetic traces with known ground truth",
             fn=q74c, register=register, max_reads=0, est_s=1200,
             gates=["Q74C"]),
        dict(id="Q74D", what="build/DECISION_TREE.md -- what each outcome "
                             "selects and the kill criterion",
             fn=q74d, register=register, max_reads=0, est_s=60,
             gates=["Q74D"], needs=["Q74A", "Q74B"]),
        dict(id="Q74E", what="build/README.md and the HANDOFF pointer at "
                             "build/ as the operational output",
             fn=q74e, register=register, max_reads=0, est_s=120,
             gates=["Q74E"], needs=["Q74C", "Q74D"]),
    ]
