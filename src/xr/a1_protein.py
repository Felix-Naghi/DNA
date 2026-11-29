"""A1 (PLAN_xreader.md QUEUE 3, row XR7): the protein path end to end. Registered before this ran.
Usage: python -m src.xr.a1_protein denovo|variants|verif   (resumable: one json per row in results/xr/a1/)
"""
import json, sys, time, itertools
from pathlib import Path
import numpy as np
from multiprocessing import Pool
from src.xr.xr_common import RESXR, oww, auc_eer

A1DIR = RESXR / "a1"
A1DIR.mkdir(parents=True, exist_ok=True)
LO, HI = 0.0833, 0.1500
SB = (LO, float(np.sqrt(LO * HI)), HI)
AMPS = (0.0023, 0.015, 0.020, 0.030)
ARMS = {
    "motor_ont": dict(v_bases=400.0, f_sample=4000.0, motion="braked", dwell_cv=0.5),
    "motor_live_spec": dict(v_bases=1000.0, f_sample=16000.0, motion="braked", dwell_cv=0.75),
    "no_motor_1e4": dict(v_bases=1.0e4, f_sample=16000.0, motion="free", dwell_cv=1.0),
}
COVS = (1, 5, 20, 50)
VCOVS = (1, 5, 20)
WORKERS = 18
SEED_V = 31_000_000


def spec_for(amp, sb, arm, extra=None, override_extra=None):
    ov = dict(ARMS[arm])
    if override_extra:
        ov.update(override_extra)
    s = dict(pore_class="protein", s_b=float(sb), i_white_amp=float(amp), override=ov)
    if extra:
        s.update(extra)
    return s


def key_of(task, amp, sb, arm, c, tag=""):
    return f"{task}_a{amp:g}_sb{sb:.4f}_{arm}_c{c}{('_' + tag) if tag else ''}"


def done(k):
    return (A1DIR / f"{k}.json").exists()


# ------------------------------------------------------------------ de novo
def run_denovo_row(amp, sb, arm, c, tag="", extra=None, override_extra=None):
    from src.s13.cell59 import jobs59, run59
    from src.s13.cell50 import agg45, class_noise
    k = key_of("dn", amp, sb, arm, c, tag)
    if done(k):
        return
    t0 = time.time()
    spec = spec_for(amp, sb, arm, extra, override_extra)
    jobs = jobs59(k, spec, arm="cross_span_denovo", c=int(c), pools=range(8), draws=range(8), sites=range(4))
    rows = run59(jobs, k, n_workers=WORKERS)
    a = agg45(rows) or {}
    per = [float(x) for x in (a.get("per_draw_acc") or [])]
    nz = class_noise(dict(pore_class="protein", s_b=float(sb), i_white_amp=float(amp), **(extra or {})))
    out = dict(key=k, task="denovo", amp=amp, s_b=sb, arm=arm, c=int(c), tag=tag, extra=extra or {}, override_extra=override_extra or {},
               acc=a.get("acc"), ctrl=a.get("ctrl"), single_read_acc=a.get("single_read_acc"), sem=a.get("sem_over_draws"),
               per_draw_acc=per, n_draws_clearing_090=int(sum(x >= 0.90 for x in per)), n_draws=len(per),
               row_pass=bool(a.get("acc", 0) >= 0.90 and sum(x >= 0.90 for x in per) >= 6),
               noise_to_level=nz.get("total_rel"), i_white_channel=nz.get("i_white_pA"), pink_frac=nz.get("pink_frac_of_variance"), secs=time.time() - t0)
    json.dump(out, open(A1DIR / f"{k}.json", "w"))
    print(f"[A1] {k} acc {out['acc']:.4f} draws {out['n_draws_clearing_090']}/{out['n_draws']} pass {out['row_pass']} ({out['secs']:.0f}s)", flush=True)


def denovo_plan():
    plan = []
    # gate-critical first: amp 0.0023, motor arms, then the unbraked control, then the other amplifiers
    for amp in (0.0023,):
        for sb in SB:
            for arm in ("motor_live_spec", "motor_ont"):
                for c in COVS:
                    plan.append((amp, sb, arm, c))
    for sb in SB:
        for c in COVS:
            plan.append((0.0023, sb, "no_motor_1e4", c))
    for amp in (0.030, 0.020, 0.015):
        for sb in SB:
            for arm in ("motor_live_spec", "motor_ont"):
                for c in COVS:
                    plan.append((amp, sb, arm, c))
    for sb in SB:
        for c in COVS:
            plan.append((0.030, sb, "no_motor_1e4", c))
    return plan


def run_denovo(budget):
    t0 = time.time()
    for (amp, sb, arm, c) in denovo_plan():
        if time.time() - t0 > budget:
            print("budget reached", flush=True)
            return
        run_denovo_row(amp, sb, arm, c)


VARIANTS = [  # c = 20, motor_live_spec, amp 0.0023, s_b low/high
    ("fc100", dict(extra=dict(f_c_Hz=100.0))), ("fc1000", dict(extra=dict(f_c_Hz=1000.0))),
    ("bl0.55", dict(extra=dict(blockade=0.55))), ("bl0.75", dict(extra=dict(blockade=0.75))),
    ("skip0", dict(override_extra=dict(p_skip=0.0))), ("skip0.09", dict(override_extra=dict(p_skip=0.09))),
]


def run_variants(budget):
    t0 = time.time()
    for sb in (LO, HI):
        for tag, kw in VARIANTS:
            if time.time() - t0 > budget:
                print("budget reached", flush=True)
                return
            run_denovo_row(0.0023, sb, "motor_live_spec", 20, tag=tag, **kw)


# ------------------------------------------------------------------ verification
_G = {}
ENC = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}


def _initv():
    g = oww()
    _G["b2"] = np.array([ENC[ch] for ch in g["OWW-2"]], dtype=np.int8)
    _G["b1"] = np.array([ENC[ch] for ch in g["OWW-1"]], dtype=np.int8)


def _vtrial(job):
    from src.s13.cell59 import _build59
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell38 import _one_event
    from src.s13.part_q34 import _ref_consensus, score_vs_target, TARGET, SPAN_LO, SPAN_HI, FRAG_LEN
    spec, c, trial, seed = job["spec"], int(job["c"]), int(job["trial"]), int(job["seed"])
    pore, _dg = _build59(dict(spec))
    lv = _mt(pore.w, dict(map_spec("s10", trial % 8, 0.55)))
    cfg = pore.as_channel7()
    rng = np.random.default_rng(seed)
    b2, b1 = _G["b2"], _G["b1"]

    def region(bits, off):
        return bits[(off - 140 + np.arange(400)) % len(bits)]
    y = int(rng.integers(0, len(b2)))
    claim = region(b2, y)
    target = claim[TARGET]
    src = {"pos": claim}
    d = int(rng.integers(10, len(b2) // 2 + 1) * rng.choice([-1, 1]))
    src["N1"] = region(b2, (y + d) % len(b2))
    src["N2"] = region(b1, int(rng.integers(0, len(b1))))
    sh = claim.copy(); tg = sh[TARGET].copy(); rng.shuffle(tg); sh[TARGET] = tg
    src["N3"] = sh
    out = dict(trial=trial, d=d)
    for ci, (cls, reg) in enumerate(src.items()):
        reads = []
        for ev in range(c):
            off = int(rng.integers(SPAN_LO, SPAN_HI + 1))
            bases = reg[off:off + FRAG_LEN]
            calls, posts, _a, _b = _one_event(bases, pore, lv, cfg, int(seed * 131 + 17 * ci + 3 * ev + 1))
            reads.append((calls, posts))
        cons, tcov, _m = _ref_consensus(claim, reads)
        out[cls] = float(score_vs_target(target, cons)["acc"])
    return out


def run_verif_row(amp, sb, arm, tag="", extra=None, override_extra=None, covs=VCOVS, n_trials=120):
    t0 = time.time()
    spec = spec_for(amp, sb, arm, extra, override_extra)
    for c in covs:
        k = key_of("vf", amp, sb, arm, c, tag)
        if done(k):
            continue
        seed0 = SEED_V + 1000 * int(round(sb * 1e4)) + 7 * int(round(amp * 1e4)) + 13 * c
        jobs = [dict(spec=spec, c=c, trial=i, seed=seed0 + i) for i in range(n_trials)]
        with Pool(WORKERS, initializer=_initv) as pool:
            res = pool.map(_vtrial, jobs, chunksize=2)
        pos = np.array([r["pos"] for r in res])
        row = dict(key=k, task="verification", amp=amp, s_b=sb, arm=arm, c=int(c), tag=tag, n_trials=n_trials, a_pos=float(pos.mean()),
                   raw={cls: [float(r[cls]) for r in res] for cls in ("pos", "N1", "N2", "N3")})
        ok = True
        for cls in ("N1", "N2", "N3"):
            neg = np.array([r[cls] for r in res])
            auc, eer = auc_eer(pos, neg)
            row[cls] = dict(a_neg=float(neg.mean()), auc=float(auc), eer=float(eer))
            ok &= eer <= 0.05
        row["pass_eer_le_0.05_all"] = bool(ok)
        row["secs"] = time.time() - t0
        json.dump(row, open(A1DIR / f"{k}.json", "w"))
        print(f"[A1v] {k} a_pos {row['a_pos']:.3f} EER N1 {row['N1']['eer']:.3f} N2 {row['N2']['eer']:.3f} N3 {row['N3']['eer']:.3f} a_neg(N3) {row['N3']['a_neg']:.3f} pass {ok}", flush=True)


def run_verif(budget):
    t0 = time.time()
    plan = []
    for amp in (0.0023, 0.030, 0.020):
        for sb in (HI, LO):
            for arm in ("motor_live_spec", "motor_ont"):
                plan.append((amp, sb, arm, "", None, None))
    plan.append((0.0023, HI, "no_motor_1e4", "", None, None))
    for sb in (LO, HI):
        for tag, kw in VARIANTS:
            plan.append((0.0023, sb, "motor_live_spec", tag, kw.get("extra"), kw.get("override_extra")))
    for amp, sb, arm, tag, ex, ov in plan:
        if time.time() - t0 > budget:
            print("budget reached", flush=True)
            return
        covs = VCOVS if not tag else (20,)
        run_verif_row(amp, sb, arm, tag, ex, ov, covs=covs)


if __name__ == "__main__":
    w = sys.argv[1]
    b = float(sys.argv[2]) if len(sys.argv) > 2 else 1e9
    if w == "denovo":
        run_denovo(b)
    elif w == "variants":
        run_variants(b)
    elif w == "verif":
        run_verif(b)
    print("done", w)
