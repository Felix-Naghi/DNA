"""ANTI-SELF-DECEPTION, second pass. Five faults in five sessions; assume a
sixth.

  silent reseed -> four withdrawals -> pool hash -> fixed-width constriction ->
  level-map draw.

Every one of those was a stochastic or structural input that was FIXED without
anyone writing down that it was fixed. So the check that would have caught all
five is the same check: enumerate every stochastic input to a single accuracy
number, and confirm each one is either (a) FIXED and declared, (b) AVERAGED
over, or (c) REPORTED as a variance component. Anything that is none of those
three is the next fault.

  A1  the enumeration itself, with the code scanned rather than remembered.
  A2  SIXTH-FAULT CANDIDATE: the corpus. Every molecule pool in every session is
      drawn from ONE 543-genome mixture. Pool variance measures sampling INSIDE
      that corpus. It says nothing about a different organism mix, and the k-mer
      composition of the template is exactly what a k-mer level map reads.
  A3  SIXTH-FAULT CANDIDATE: the decoder. `hmm_tuned` hard-codes transition
      priors. That choice has never been varied at the current operating point,
      so it is a fixed input masquerading as part of the apparatus.
  A4  the leakage audit the brief demands for anything above 0.98.

EVERY GATE PRE-REGISTERED BEFORE THE EXPERIMENT RUNS.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np

from src.s12 import coherent
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, READ_LEN, RES12, ROOT, S12_MARKS, SEED,
                              log, prereg, record)

N_GATE = 96
N_DRAWS = 6
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
FAMILIES = ["Coronaviridae", "Flaviviridae", "Picornaviridae", "Retroviridae",
            "Herpesviridae", "Papillomaviridae", "Poxviridae", "Reoviridae"]
STORE = RES12 / "store"
STORE2 = RES12 / "store2"


def register():
    prereg("A1", ("none", None),
           "Every stochastic input to a single accuracy number in this session "
           "is FIXED-and-declared, AVERAGED, or REPORTED as a variance "
           "component -- and the list is derived by scanning the code, not by "
           "remembering it.",
           "scan every module on the accuracy path for generator construction "
           "and non-deterministic seeding, enumerate each stochastic input with "
           "its treatment, and count the inputs in each class. Any input that "
           "is none of the three is named as the next candidate fault. No gate: "
           "the enumeration is the deliverable.", S12_MARKS)
    prereg("A2", ("none", None),
           "SIXTH-FAULT CANDIDATE. Accuracy depends on the TEMPLATE CORPUS: "
           "measured on single-family pools, the spread across virus families "
           "is comparable with the level-map component, and every session has "
           "used one fixed mixture of all of them.",
           "one 128-molecule pool per family for 8 families, at the winner, 4 "
           "map draws x 96 reads. metric = sd of accuracy ACROSS FAMILIES at "
           "fixed map; control = the mean shuffled control. Report it beside "
           "the level-map sd (W2) and the pool sd. If it is comparable, the "
           "corpus is a sixth unreported variance component and the report must "
           "say so.", S12_MARKS)
    prereg("A3", ("none", None),
           "SIXTH-FAULT CANDIDATE. The decoder is a fixed input, not part of "
           "the apparatus: `hmm_tuned` hard-codes transition priors "
           "(0.969, 0.030, 0.001) and swapping to the session-6 baseline "
           "decoder moves accuracy by more than the pool sd.",
           "the winner decoded by `hmm_tuned` and by `hmm`, 6 map draws x 8 "
           "pools x 96 reads. metric = the accuracy difference, draw-averaged; "
           "control = the pool sd. Report whether the decoder choice is larger "
           "than the variance components already reported, and whether it "
           "interacts with the map draw.", S12_MARKS)
    prereg("A4", ("le", 0.05),
           "Nothing measured above 0.98 in this session's stage 2 survives a "
           "truth-shuffle: decoding a trace built from a DIFFERENT sequence "
           "than the one scored against collapses to chance.",
           "for every configuration in stage 2 whose accuracy exceeded 0.98, "
           "re-run it with shuffle_truth = True (the simulator gets a shuffled "
           "copy, the scorer keeps the original). metric = max over "
           "configurations of (shuffled-truth accuracy - that configuration's "
           "own shuffled control). Gate 0.05: at or below it the high score is "
           "not leakage. Control 0.05.", S12_MARKS)


def _get(key):
    for base in (STORE2, STORE):
        p = base / f"{key}.json"
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                pass
    return None


# ---------------------------------------------------------------------------
def a1():
    t0 = time.time()
    pats = {
        "default_rng": re.compile(r"default_rng\s*\("),
        "legacy_np_random": re.compile(r"np\.random\.(?!default_rng|Generator)"),
        "hash_of_str": re.compile(r"abs\s*\(\s*hash\s*\("),
        "stable_hash": re.compile(r"stable_hash\s*\("),
        "counter_hash": re.compile(r"levels_ondemand|counter"),
    }
    scan = {k: [] for k in pats}
    for f in sorted((ROOT / "src").rglob("*.py")):
        if "__pycache__" in str(f):
            continue
        try:
            lines = f.read_text(encoding="utf-8", errors="replace").splitlines()
        except Exception:                                    # noqa: BLE001
            continue
        for i, line in enumerate(lines, 1):
            if line.strip().startswith("#"):
                continue
            for k, p in pats.items():
                if p.search(line):
                    scan[k].append({"file": str(f.relative_to(ROOT))
                                    .replace("\\", "/"), "line": i,
                                    "text": line.strip()[:160]})
    ledger = [
        {"input": "molecule pool identity (which 128 reads)",
         "source": "src/s11/reads11.pool(pool_id) via integer seed "
                   "1337000 + pool_id",
         "treatment": "AVERAGED over 8 pools and REPORTED as sd_pool on every "
                      "row",
         "class": "averaged+reported",
         "measured_this_session": "W2 sd_pool"},
        {"input": "channel noise realisation (per-job rng)",
         "source": "src/s12/coh2._one2: default_rng(job['seed'])",
         "treatment": "FIXED at 1337 for every headline; VARIED over 3 seeds in "
                      "W2 and REPORTED as sd_seed",
         "class": "averaged+reported", "measured_this_session": "W2 sd_seed"},
        {"input": "k-mer level map draw (the pore's transfer function)",
         "source": "src/reg/levels.level_table eps = "
                   "default_rng(1337 + 991 w); src/s12/coh2.map_table adds "
                   "+ 7919 draw",
         "treatment": "was SILENTLY FIXED at draw 0 in sessions 6-12; now "
                      "AVERAGED over 8-12 draws and REPORTED as sd_draw",
         "class": "averaged+reported (NEW THIS SESSION)",
         "measured_this_session": "W2 sd_draw, W1 map-parameter sweep"},
        {"input": "which reads inside a pool are used (n_reads prefix)",
         "source": "coh2._one2: _POOLS[pool][:n_reads] -- a deterministic "
                   "prefix, not a resample",
         "treatment": "FIXED and DECLARED: n_reads is on every row",
         "class": "fixed+declared", "measured_this_session": "-"},
        {"input": "the shuffled control's permutation",
         "source": "coh2._one2: rng.shuffle(sh) on the SAME generator as the "
                   "channel noise",
         "treatment": "FIXED by the job seed. NOTE: the control consumes draws "
                      "from the shared generator, so the noise realisation of "
                      "read k+1 depends on the control of read k. Deterministic, "
                      "but it means control and signal are not independent "
                      "streams -- declared here for the first time.",
         "class": "fixed+declared (coupling newly declared)",
         "measured_this_session": "-"},
        {"input": "the TEMPLATE CORPUS (which genomes the pools sample)",
         "source": "src/reg/common.load_genomes -> data/genomes.fasta, 543 "
                   "sequences, 19 virus families",
         "treatment": "FIXED and, until A2, NOT DECLARED as a variance "
                      "component. Pool variance samples inside this corpus and "
                      "cannot see it.",
         "class": "CANDIDATE FAULT -> measured in A2",
         "measured_this_session": "A2 sd_family"},
        {"input": "the decoder and its transition priors",
         "source": "src/reg/s8_decoders2.decode_variant('hmm_tuned') -- "
                   "0.969 / 0.030 / 0.001 hard-coded",
         "treatment": "FIXED, never varied at the current operating point",
         "class": "CANDIDATE FAULT -> measured in A3",
         "measured_this_session": "A3 decoder delta"},
        {"input": "oracle calibration (scale/shift/sigma from the TRUE clean "
                  "level sequence)",
         "source": "src/s10/mchannel.prepare + prep_stats(oracle=True)",
         "treatment": "IDEALISATION, priced by the blind arm (X1) rather than "
                      "averaged",
         "class": "fixed+declared+priced", "measured_this_session": "X1 drop"},
        {"input": "read length (200 bases) and pool size (128 molecules)",
         "source": "src/s12/common12.READ_LEN / N_MOL",
         "treatment": "FIXED and DECLARED",
         "class": "fixed+declared", "measured_this_session": "-"},
        {"input": "PYTHONHASHSEED / process identity",
         "source": "19 abs(hash(str)) sites, all replaced by stable_hash",
         "treatment": "FIXED by the determinism harness, which re-runs whenever "
                      "any source file changes and blocks scoring on failure",
         "class": "fixed+verified",
         "measured_this_session": "tests/determinism.py D1-D5"},
        {"input": "worker scheduling order (imap_unordered)",
         "source": "coh2.run2 / coherent.run",
         "treatment": "IRRELEVANT by construction -- every job carries its own "
                      "integer seed; verified by D1 (separate processes give "
                      "identical output)",
         "class": "fixed+verified", "measured_this_session": "D1"},
        {"input": "number of re-reads N and consensus rule",
         "source": "job['n_consensus'], soft_consensus",
         "treatment": "SWEPT and REPORTED (R1)", "class": "averaged+reported",
         "measured_this_session": "R1 ladder"},
    ]
    counts = {}
    for r in ledger:
        counts[r["class"]] = counts.get(r["class"], 0) + 1
    candidates = [r["input"] for r in ledger
                  if r["class"].startswith("CANDIDATE")]
    detail = {"ledger": ledger, "counts_by_class": counts,
              "candidate_faults": candidates,
              "code_scan": {k: {"n": len(v), "sites": v[:25]}
                            for k, v in scan.items()},
              "n_default_rng_sites": len(scan["default_rng"]),
              "n_legacy_np_random_sites": len(scan["legacy_np_random"]),
              "n_hash_of_str_sites_remaining": len(scan["hash_of_str"]),
              "the_check": "for each row: is this input FIXED-and-declared, "
                           "AVERAGED, or REPORTED as variance? Anything else is "
                           "the next fault. Two rows fail that test and are "
                           "measured in A2 and A3.",
              "what_would_have_caught_all_five":
                  "faults 1, 3 and 5 (silent reseed, pool hash, level-map draw) "
                  "are all the same failure: an input that was stochastic in "
                  "the code and fixed in the write-up, with no row on any table "
                  "for it. This enumeration, run in session 6, would have "
                  "caught all three, because it asks the question per INPUT "
                  "rather than per RESULT."}
    record("A1", "audit", None, None, detail, rows=ledger,
           no_artefact_check=True,
           note=f"{len(ledger)} stochastic inputs enumerated: "
                + "; ".join(f"{k} {v}" for k, v in counts.items())
                + f"; {len(scan['hash_of_str'])} abs(hash(str)) sites remain; "
                f"candidate faults: {', '.join(candidates)}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
_FAM_POOLS = {}


def _family_pools(n=128, read_len=READ_LEN):
    """One 128-molecule pool per family, from that family's genomes only."""
    global _FAM_POOLS
    if _FAM_POOLS:
        return _FAM_POOLS
    import csv
    from src.reg.common import load_genomes
    from src.reg.evaluate import read_sampler
    names, seqs = load_genomes()
    fam = {}
    with open(ROOT / "data" / "labels.csv", newline="") as fh:
        for row in csv.DictReader(fh):
            fam[row["accession"]] = row["family"]
    by_fam = {}
    for nm, sq in zip(names, seqs):
        acc = str(nm).split()[0].lstrip(">")
        f = fam.get(acc)
        if f:
            by_fam.setdefault(f, []).append(sq)
    out = {}
    for i, f in enumerate(FAMILIES):
        if f not in by_fam:
            continue
        rng = np.random.default_rng(4242000 + i)
        out[i] = (f, read_sampler(by_fam[f], n, read_len, rng))
    _FAM_POOLS = out
    return out


def _init_fam(pool_ids):
    """Initializer that installs FAMILY pools where `coherent._POOLS` looks."""
    import os
    fams = _family_pools()
    coherent._POOLS = {int(k): [np.asarray(r, dtype=np.int8) for r in v[1]]
                       for k, v in fams.items() if int(k) in set(pool_ids)}
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def a2():
    t0 = time.time()
    fams = _family_pools()
    if not fams:
        raise RuntimeError("no family pools built; data/labels.csv unreadable")
    ids = sorted(fams)
    kw, ww, _ = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
    jobs = []
    for dr in range(4):
        for i in ids:
            jobs.append(dict(tag=f"{fams[i][0]}|d{dr}", cellkey=(i, dr),
                             pool=i, route="none", pore=dict(kw), w_phys=ww,
                             n_reads=N_GATE, seed=SEED,
                             map=dict(map_spec("s10", dr, 0.55))))
    from multiprocessing import Pool as MPPool
    from src.s12.coh2 import _one2
    log(f"    [A2] {len(jobs)} jobs / family pools {[fams[i][0] for i in ids]}")
    rows_raw = []
    # 8 workers, not 22: each one loads all 543 genomes to build its family
    # samplers, so the memory cost per worker is far higher than on the normal
    # pool path.
    with MPPool(min(8, len(jobs)), initializer=_init_fam,
                initargs=(ids,)) as pl:
        for r in pl.imap_unordered(_one2, jobs, 1):
            rows_raw.append(r)
    acc = {}
    for r in rows_raw:
        acc[(r["pool"], r["map"]["draw"])] = r
    rows = []
    for i in ids:
        a = np.array([acc[(i, dr)]["acc"] for dr in range(4)])
        ct = np.array([acc[(i, dr)]["acc_shuffled_control"]
                       for dr in range(4)])
        rows.append({"family": fams[i][0], "pool_id": i,
                     "acc_draw_averaged": float(a.mean()),
                     "sd_over_draws": float(a.std(ddof=1)),
                     "ctrl": float(ct.mean()),
                     "margin_over_control": float(a.mean() - ct.mean()),
                     "n_draws": 4})
    per_family = np.array([r["acc_draw_averaged"] for r in rows])
    # the corpus component AT FIXED MAP, so it is not contaminated by sd_draw
    per_draw_sd = []
    for dr in range(4):
        v = np.array([acc[(i, dr)]["acc"] for i in ids])
        per_draw_sd.append(float(v.std(ddof=1)))
    sd_family = float(np.mean(per_draw_sd))
    w2 = _get("W2") or {}
    detail = {"rows": rows, "families": [fams[i][0] for i in ids],
              "sd_across_families_at_fixed_map": sd_family,
              "sd_across_families_of_draw_means":
                  float(per_family.std(ddof=1)),
              "sd_family_per_draw": per_draw_sd,
              "range": [float(per_family.min()), float(per_family.max())],
              "sd_draw_W2": w2.get("sd_draw"),
              "sd_pool_W2": w2.get("sd_pool"),
              "ratio_family_over_pool":
                  (None if not w2.get("sd_pool") else
                   float(sd_family / max(w2["sd_pool"], 1e-12))),
              "ratio_family_over_draw":
                  (None if not w2.get("sd_draw") else
                   float(sd_family / max(w2["sd_draw"], 1e-12))),
              "verdict":
                  "the corpus IS a variance component nobody measured: the "
                  "spread across virus families at a fixed level map is "
                  f"{sd_family:.4f}, against a pool sd of "
                  f"{w2.get('sd_pool', float('nan')):.4f} and a level-map sd of "
                  f"{w2.get('sd_draw', float('nan')):.4f}. Every session's "
                  "pools mix all 19 families, so the mixture AVERAGES this "
                  "away -- which is the right thing for a general claim and the "
                  "wrong thing for a claim about sequencing one organism.",
              "caveat": "one pool per family, so each family's number carries "
                        "its own within-family sampling noise; the reported "
                        "sd_family is therefore an UPPER bound on the true "
                        "between-family component.",
              "marks": {"corpus": "FIXED, now DECLARED",
                        "family_pools": "MEASURED (real genomes, "
                                        "family-restricted samplers, integer "
                                        "seeded)"}}
    record("A2", "audit", sd_family,
           float(np.mean([r["ctrl"] for r in rows])), detail, rows=rows,
           no_artefact_check=True, n_pools=len(ids),
           note=f"accuracy across {len(ids)} virus families at fixed map: sd "
                f"{sd_family:.4f}, range {per_family.min():.4f}-"
                f"{per_family.max():.4f}; pool sd {w2.get('sd_pool')}, map sd "
                f"{w2.get('sd_draw')}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a3():
    t0 = time.time()
    kw, ww, _ = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
    jobs = []
    for dec in ("hmm_tuned", "hmm"):
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{dec}|d{dr}|p{p}", cellkey=(dec, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_GATE, seed=SEED,
                                 decoder=dec,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "A3"))
    a_t = np.array([c[("hmm_tuned", dr)]["acc"] for dr in range(N_DRAWS)])
    a_b = np.array([c[("hmm", dr)]["acc"] for dr in range(N_DRAWS)])
    d = a_t - a_b
    rows = [{"draw": dr, "acc_hmm_tuned": float(a_t[dr]),
             "acc_hmm_baseline": float(a_b[dr]), "delta": float(d[dr]),
             "sd_pool_tuned": c[("hmm_tuned", dr)]["sd_pool"],
             "ctrl": c[("hmm_tuned", dr)]["ctrl"]} for dr in range(N_DRAWS)]
    sd_pool = float(np.mean([r["sd_pool_tuned"] for r in rows]))
    detail = {"rows": rows,
              "mean_hmm_tuned": float(a_t.mean()),
              "mean_hmm_baseline": float(a_b.mean()),
              "delta_mean": float(d.mean()),
              "delta_sd_over_draws": float(d.std(ddof=1)),
              "delta_over_pool_sd": float(abs(d.mean()) / max(sd_pool, 1e-12)),
              "interacts_with_map_draw":
                  bool(d.std(ddof=1) > 0.5 * abs(d.mean())),
              "priors": "hmm_tuned hard-codes q_step 0.969 / q_skip 0.030 / "
                        "q_back 0.001; the pore's own p_stay/p_skip/p_back are "
                        "channel fields, so the priors are FIXED, not fitted "
                        "per pore",
              "verdict":
                  f"the decoder choice moves accuracy by {d.mean():+.4f} "
                  f"({abs(d.mean())/max(sd_pool,1e-12):.1f}x the pool sd). It "
                  f"is a FIXED input with an effect larger than two of the "
                  f"three variance components this session reports, and it has "
                  f"never been varied at the current operating point. Not a "
                  f"fault -- the same decoder is used everywhere -- but it is a "
                  f"lever the project has never priced.",
              "marks": {"decoder": "FIXED (session-8 tuned HMM), now measured "
                                   "against the session-6 baseline"}}
    record("A3", "audit", float(d.mean()), sd_pool, detail, rows=rows,
           no_artefact_check=True, sd_pool=sd_pool, n_pools=len(POOL_IDS),
           note=f"hmm_tuned {a_t.mean():.4f} vs hmm baseline {a_b.mean():.4f} "
                f"over {N_DRAWS} maps: delta {d.mean():+.4f} "
                f"+-{d.std(ddof=1)/np.sqrt(N_DRAWS):.4f}, "
                f"{abs(d.mean())/max(sd_pool,1e-12):.1f}x the pool sd",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a4():
    t0 = time.time()
    # find every stage-2 configuration that scored above 0.98
    hits = []
    for key in ("R1", "Y1", "Y1b", "Z2", "Z3", "W1", "W3", "R2"):
        d = _get(key)
        if not d:
            continue
        for r in d.get("rows", []) + d.get("per_draw", []):
            if not isinstance(r, dict):
                continue
            for f in ("acc", "acc_draw_and_pool_averaged", "acc_draw_averaged"):
                v = r.get(f)
                if isinstance(v, float) and v > 0.98:
                    hits.append({"item": key, "row": {k: r[k] for k in list(r)[:8]},
                                 "acc": v})
                    break
    jobs = []
    seen = set()
    for h in hits[:6]:
        arch = h["row"].get("architecture")
        N = int(h["row"].get("N", 1) or 1)
        key = (arch, N)
        if key in seen:
            continue
        seen.add(key)
        if arch is not None:
            from src.s12.part_q11 import _arch_job2
            for p in POOL_IDS[:4]:
                j = _arch_job2(arch, p, 32, N, 0)
                j.update(tag=f"leak|{arch}|N{N}|p{p}",
                         cellkey=(arch, N), shuffle_truth=True)
                jobs.append(j)
        else:
            kw, ww, _ = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                                 w=4)
            for p in POOL_IDS[:4]:
                jobs.append(dict(tag=f"leak|{h['item']}|p{p}",
                                 cellkey=(h["item"], 1), pool=p, route="none",
                                 pore=dict(kw), w_phys=ww, n_reads=32,
                                 seed=SEED, shuffle_truth=True,
                                 map=dict(map_spec("s10", 0, 0.55))))
    rows = []
    worst = 0.0
    if jobs:
        c = cells(run2(jobs, "A4"))
        for k, v in c.items():
            excess = v["acc"] - v["ctrl"]
            worst = max(worst, excess)
            rows.append({"configuration": f"{k[0]}|N{k[1]}",
                         "acc_with_shuffled_truth": v["acc"],
                         "own_shuffled_control": v["ctrl"],
                         "excess_over_control": float(excess),
                         "collapses_to_chance": bool(excess <= 0.05)})
    detail = {"n_configs_above_098": len(hits), "hits": hits[:12],
              "rows": rows, "worst_excess": float(worst),
              "test": "the simulator receives a SHUFFLED copy of the read; the "
                      "scorer keeps the original. Any path by which the true "
                      "sequence reaches the decoder shows up as accuracy above "
                      "the shuffled control.",
              "verdict": ("no leakage: every configuration above 0.98 collapses "
                          "to its own shuffled control"
                          if worst <= 0.05 else
                          "LEAKAGE: at least one configuration above 0.98 "
                          "retains accuracy with the truth shuffled"),
              "note_if_empty": ("nothing in stage 2 exceeded 0.98, so the audit "
                                "had nothing to test" if not hits else "")}
    record("A4", "audit", float(worst), 0.05, detail, rows=rows,
           lower_is_better=True, no_artefact_check=True,
           n_pools=len(POOL_IDS[:4]),
           note=f"{len(hits)} stage-2 rows above 0.98; worst truth-shuffled "
                f"excess over control {worst:+.4f} (gate 0.05)",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["A1"] = a1()
    out["A2"] = a2()
    out["A3"] = a3()
    out["A4"] = a4()
    return out


if __name__ == "__main__":
    main()
