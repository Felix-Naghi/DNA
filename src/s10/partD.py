"""PART D -- PORE CHOICE, RECONSIDERED WITH NOISE TYPE ATTACHED.

Session 8 chose treated SiN because its k-mer level spread is 45 pA against a
protein pore's 10 pA, and SNR is signal over noise. That comparison is correct
under ADDITIVE noise and it is the wrong comparison under MULTIPLICATIVE noise,
for a reason that falls out of Part B's algebra in one line:

    additive-limited        SNR = sigma_level / n_add          -> ABSOLUTE pA
    multiplicative-limited  SNR = sigma_level / (I_dc sigma_d)
                                = s_b / sigma_d                -> FRACTION of
                                                                  the RESIDUAL
                                                                  current

Under Hooge the current cancels and only the FRACTIONAL modulation of the
blocked current survives. On that axis the two pore classes swap places:

    solid-state SiN     45 pA on a ~1350 pA residual   ->  s_b ~ 0.033
    protein pore        10 pA on a ~80 pA residual     ->  s_b ~ 0.125

a factor of 3.8 the other way. E4c measured the consequence directly: 0.9044 at
s_b = 0.125 against 0.5472 at s_b = 0.033, both at mult_frac = 1.

D1 re-ranks every class on that basis. D2 reports the ranking under BOTH of
Part A's cases, because the ranking is not the same in the two:

  CASE L -- THE LITERATURE IS RIGHT (the null, and A2/A3 support it).
            Solid-state flicker is Hooge, mult_frac ~ 0.98. Biological pores
            get their 1/f from channel breathing and gating (multiplicative)
            but their higher-frequency noise from membrane dielectric loss,
            which is ADDITIVE -- so a protein pore has a LOWER mult_frac and a
            much lower corner. [EXTERNAL EVIDENCE, from the brief.]
  CASE N -- THE LITERATURE DOES NOT TRANSFER. mult_frac ~ 0.3 for every class,
            the additive share dominates, and session 8's absolute-pA ranking
            is restored.

Every pore number below is ASSUMED, sourced from session 8's D4 table where it
exists there and extended with the blockade depth and fractional modulation
that session 8 never represented.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, write_json
from src.s10.partA import A_MARKS
from src.s10.partB import LI_BUILDABLE, N_GATE, SPEC, sp
from src.s10.runner import get_reads, run

# name -> (i_open pA, blockade, s_b, f_c Hz, i_white pA/rtHz, usd, garage?)
# mult_frac is supplied per CASE, below.
CLASSES = {
    "SiN untreated (session 8 S4)":
        dict(i_open=1500., blockade=0.10, s_b=0.033, f_c=5.0e3, i_white=0.100,
             usd=45, garage=True),
    "SiN + garage stack (session 8 S1, THE SPEC)":
        dict(i_open=1500., blockade=0.10, s_b=0.033, f_c=100., i_white=0.060,
             usd=225, garage=True),
    "SiN thin membrane, 1.5 nm pore, 4 M KCl (Part C)":
        dict(i_open=3768., blockade=0.50, s_b=0.143, f_c=1.95e4, i_white=0.063,
             usd=245, garage=True),
    "protein pore in lipid (session 8 S3)":
        dict(i_open=250., blockade=0.68, s_b=0.125, f_c=50., i_white=0.040,
             usd=120, garage=True),
    "protein pore in triblock copolymer":
        dict(i_open=250., blockade=0.68, s_b=0.125, f_c=30., i_white=0.035,
             usd=160, garage=False),
    "glass nanopipette":
        dict(i_open=500., blockade=0.05, s_b=0.020, f_c=200., i_white=0.050,
             usd=30, garage=True),
    "graphene / 2D":
        dict(i_open=2000., blockade=0.30, s_b=0.100, f_c=5.0e4, i_white=0.120,
             usd=400, garage=False),
}

# mult_frac per class per case. CASE L values ASSUMED from the brief's
# EXTERNAL EVIDENCE; CASE N is a flat 0.3 by construction.
MULT_L = {
    "SiN untreated (session 8 S4)": 0.98,
    "SiN + garage stack (session 8 S1, THE SPEC)": 0.95,
    "SiN thin membrane, 1.5 nm pore, 4 M KCl (Part C)": 0.98,
    "protein pore in lipid (session 8 S3)": 0.60,
    "protein pore in triblock copolymer": 0.60,
    "glass nanopipette": 0.90,
    "graphene / 2D": 0.99,
}
MULT_N = {k: 0.30 for k in CLASSES}

D_MARKS = dict(A_MARKS)
D_MARKS["pore_class_table"] = ("ASSUMED (session 8 D4 where it exists; "
                               "blockade and s_b are new this session)")
D_MARKS["mult_frac_per_class"] = ("ASSUMED, informed by EXTERNAL EVIDENCE "
                                  "(brief): biological pores' HF noise is "
                                  "dielectric loss, i.e. ADDITIVE")


def register():
    prereg("D1", ("none", None),
           "Re-rank pore classes with noise TYPE modelled, not just magnitude. "
           "Session 8's 45-vs-10 pA comparison predates the additive/"
           "multiplicative split.",
           "PREDICTED: under CASE L the protein pore beats solid-state SiN, "
           "reversing session 8's choice, because SNR under Hooge depends on "
           "the FRACTIONAL modulation of the residual current and not on the "
           "absolute pA. Control = the same ranking under CASE N, where "
           "session 8's ordering should be restored.", D_MARKS)
    prereg("D2", ("none", None),
           "The ranking with mult_frac attached, under both Part A cases.",
           "report both orderings and whether any class wins under BOTH -- a "
           "class that wins in both is the robust choice and needs no bench "
           "measurement to justify.", D_MARKS)


def _pore(name, case, extra=None):
    c = CLASSES[name]
    mf = (MULT_L if case == "L" else MULT_N)[name]
    kw = dict(SPEC)
    kw.update(i_open=c["i_open"], blockade=c["blockade"],
              spread_frac=c["s_b"], spread_ref="blocked",
              f_c=c["f_c"], i_white=c["i_white"], mult_frac=mf)
    if extra:
        kw.update(extra)
    return kw, mf


def d1d2(reads):
    t0 = time.time()
    jobs = []
    for case in ("L", "N"):
        for name in CLASSES:
            kw, mf = _pore(name, case)
            jobs.append(dict(tag=f"{case}|{name}", case=case, cls=name,
                             mf=mf, route="none", pore=kw, n_reads=N_GATE,
                             seed=SEED))
    rr = run(jobs, reads, "D1", quiet=True)
    rows = []
    for x in rr:
        c = CLASSES[x["cls"]]
        rows.append({"case": x["case"], "pore": x["cls"], "mult_frac": x["mf"],
                     "i_open_pA": c["i_open"], "blockade": c["blockade"],
                     "s_b": c["s_b"],
                     "sigma_level_pA": x["diag"]["sigma_level_pA"],
                     "f_c_Hz": c["f_c"], "i_white": c["i_white"],
                     "usd": c["usd"], "garage": c["garage"],
                     "acc": x["acc"], "sem": x["acc_sem"],
                     "ctrl": x["acc_shuffled_control"],
                     "physical": x["diag"]["physical"]})
    rank = {}
    for case in ("L", "N"):
        sub = sorted([r for r in rows if r["case"] == case],
                     key=lambda z: -z["acc"])
        rank[case] = [(r["pore"], round(r["acc"], 4)) for r in sub]
    top_L, top_N = rank["L"][0][0], rank["N"][0][0]
    both = [p for p, _ in rank["L"][:3] if p in [q for q, _ in rank["N"][:3]]]
    sin_L = [r for r in rows if r["case"] == "L"
             and r["pore"].startswith("SiN + garage")][0]["acc"]
    prot_L = [r for r in rows if r["case"] == "L"
              and r["pore"].startswith("protein pore in lipid")][0]["acc"]
    record("D1", "D", prot_L, sin_L,
           {"protein_beats_SiN_under_case_L": bool(prot_L > sin_L),
            "ranking_case_L": rank["L"], "ranking_case_N": rank["N"],
            "rows": rows}, rows=rows,
           note=f"CASE L: protein pore {prot_L:.4f} vs session-8 SiN spec "
                f"{sin_L:.4f}", t_wall=time.time() - t0)
    record("D2", "D", float(len(both)), 0.0,
           {"top_under_L": top_L, "top_under_N": top_N,
            "in_top3_under_BOTH": both,
            "ranking_case_L": rank["L"], "ranking_case_N": rank["N"],
            "rows": rows}, rows=rows,
           note=f"top under CASE L: {top_L}; under CASE N: {top_N}; "
                f"{len(both)} class(es) in the top 3 of both",
           t_wall=time.time() - t0)
    return rows, rank


def main():
    register()
    reads = get_reads()
    rows, rank = d1d2(reads)
    write_json(RES10 / "partD_summary.json", {"rows": rows, "rank": rank})
    log("Part D complete")
    return rows


if __name__ == "__main__":
    main()
