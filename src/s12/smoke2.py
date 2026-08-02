"""Plumbing smoke test for stage 2. Writes NOTHING to findings12.jsonl.

Session 12 already had to quarantine one findings file because a smoke run
called `record`. This module therefore never imports `record`, never calls
`register`, and touches only the run plumbing:

  1. every stage-2 module imports
  2. the map path reproduces `coherent`'s named-map path exactly (W0's assertion,
     run here on 4 reads instead of 16 so it is free)
  3. the architecture arms -- including the lock-in and reference-channel routes
     -- survive the map path
  4. family pools build and run
  5. `shuffle_truth` and the alternative decoder run
  6. the pure-analysis helpers return finite numbers on synthetic input

Run:  python -m src.s12.smoke2
"""
from __future__ import annotations

import sys
import traceback

import numpy as np


def main():
    fails = []

    def check(name, fn):
        try:
            v = fn()
            print(f"  PASS  {name}: {v}")
        except Exception as e:                                # noqa: BLE001
            print(f"  FAIL  {name}: {type(e).__name__}: {e}")
            traceback.print_exc()
            fails.append(name)

    # 1 -- imports
    def _imports():
        from src.s12 import (coh2, part_audit2, part_q8, part_q9, part_q10,
                             part_q11)
        return "ok"
    check("imports", _imports)

    from src.s12 import coh2
    from src.s12.coh2 import (cells, map_properties, map_spec, map_table,
                              pore_for, run2, sigma_lv_of)
    from src.s12.coherent import run as run_ref

    # 2 -- equivalence of the two runners on the shared path
    def _equiv():
        eq = coh2.equivalence_check()
        assert eq["all_identical"], eq
        kw, ww, dg = pore_for(1.5, 1.36, 4.0, 3.0, w=4)
        base = dict(pool=0, route="none", pore=dict(kw), n_reads=4, seed=1337)
        a = run_ref([dict(base, tag="ref", cellkey="r", w_phys=ww,
                          level_spec=("s10", 0))], "smoke-ref", quiet=True)[0]
        b = run2([dict(base, tag="new", cellkey="n", w_phys=ww,
                       map=map_spec("s10", 0, 0.55))], "smoke-new",
                 quiet=True)[0]
        assert a["acc"] == b["acc"], (a["acc"], b["acc"])
        return f"acc {a['acc']:.6f} both paths; tables identical"
    check("map path == named-map path", _equiv)

    # 2b -- a different draw must give a DIFFERENT map and a different number
    def _draws_differ():
        t0 = map_table(4, map_spec("s10", 0, 0.55))
        t1 = map_table(4, map_spec("s10", 1, 0.55))
        assert not np.array_equal(t0, t1)
        kw, ww, _ = pore_for(1.5, 1.36, 4.0, 3.0, w=4)
        rows = run2([dict(tag=f"d{d}", cellkey=d, pool=0, route="none",
                          pore=dict(kw), w_phys=ww, n_reads=4, seed=1337,
                          map=map_spec("s10", d, 0.55)) for d in (0, 1)],
                    "smoke-draws", quiet=True)
        accs = sorted(r["acc"] for r in rows)
        assert accs[0] != accs[1], accs
        return f"draw 0 vs 1: {accs}"
    check("independent draws differ", _draws_differ)

    # 3 -- architecture arms on the map path
    def _arch():
        from src.s12.part_q11 import _arch_job2
        from src.s12.queue_impl import ARCH
        jobs = []
        for name in ARCH:
            j = _arch_job2(name, 0, 4, 2, 0)
            j.update(tag=name, cellkey=name)
            jobs.append(j)
        rows = run2(jobs, "smoke-arch", quiet=True)
        assert len(rows) == len(ARCH)
        return {r["cellkey"]: round(r["acc"], 4) for r in rows}
    check("all five architectures on the map path", _arch)

    # 4 -- family pools
    def _fam():
        from multiprocessing import Pool as MPPool
        from src.s12.coh2 import _one2
        from src.s12.part_audit2 import _family_pools, _init_fam
        fams = _family_pools()
        assert len(fams) >= 6, list(fams)
        ids = sorted(fams)[:2]
        kw, ww, _ = pore_for(1.5, 1.36, 4.0, 3.0, w=4)
        jobs = [dict(tag=f"f{i}", cellkey=i, pool=i, route="none",
                     pore=dict(kw), w_phys=ww, n_reads=4, seed=1337,
                     map=map_spec("s10", 0, 0.55)) for i in ids]
        with MPPool(2, initializer=_init_fam, initargs=(ids,)) as pl:
            rows = list(pl.imap_unordered(_one2, jobs, 1))
        return {fams[r["pool"]][0]: round(r["acc"], 4) for r in rows}
    check("family pools", _fam)

    # 5 -- shuffle_truth and the alternative decoder
    def _leak_and_decoder():
        kw, ww, _ = pore_for(1.5, 1.36, 4.0, 3.0, w=4)
        base = dict(pool=0, route="none", pore=dict(kw), w_phys=ww,
                    n_reads=4, seed=1337, map=map_spec("s10", 0, 0.55))
        rows = run2([dict(base, tag="sh", cellkey="shuffled",
                          shuffle_truth=True),
                     dict(base, tag="hmm", cellkey="hmm", decoder="hmm")],
                    "smoke-leak", quiet=True)
        out = {r["cellkey"]: (round(r["acc"], 4),
                             round(r["acc_shuffled_control"], 4))
               for r in rows}
        sh = next(r for r in rows if r["cellkey"] == "shuffled")
        assert sh["acc"] - sh["acc_shuffled_control"] < 0.15, out
        return out
    check("shuffle_truth collapses + alt decoder runs", _leak_and_decoder)

    # 6 -- w_phys mismatch must be REFUSED, not truncated
    def _refuse():
        kw, ww, _ = pore_for(1.5, 1.36, 4.0, 3.0, w=4)
        try:
            run2([dict(tag="bad", cellkey="bad", pool=0, route="none",
                       pore=dict(kw), w_phys=9, n_reads=2, seed=1337,
                       map=map_spec("s10", 0, 0.55))], "smoke-bad", quiet=True)
        except Exception as e:                                # noqa: BLE001
            return f"refused as required: {type(e).__name__}"
        raise AssertionError("a w_phys > pore.w job was NOT refused")
    check("mismatched window refused", _refuse)

    # 7 -- pure analysis helpers
    def _helpers():
        from src.s12.part_q8 import _components, _main_effect_map
        rng = np.random.default_rng(1)
        acc = {(i, j, k): 0.9 + 0.01 * i + 0.002 * j + 0.003 * k
               + 0.0005 * rng.normal()
               for i in range(4) for j in range(3) for k in range(8)}
        c = _components(acc, range(4), range(3), range(8))
        assert c["sd_draw"] > c["sd_seed"] > 0, c
        props = map_properties(map_table(4, map_spec("s10", 0, 0.55)), 0.3)
        assert np.isfinite(props["mean_nn_over_sigma"])
        from src.s12.part_q9 import _interp_cross, _screen
        assert abs(_interp_cross([1, 2], [0.8, 1.0], 0.9) - 1.5) < 1e-9
        rr = _screen([{"acc": 0.9, "ctrl": 0.4, "sd_pool": 0.01, "w": 4}],
                     {4: 0.02}, "w")
        assert rr[0]["screen"] == "RESULT"
        from src.s12.part_q11 import licl_dwell_cv
        assert licl_dwell_cv(20.0) > licl_dwell_cv(0.5)
        from src.s11.geom11 import L_eff_double_cone
        L = L_eff_double_cone(1.3, 10.0, 10.0)
        return {"sd_draw": round(c["sd_draw"], 5),
                "n_clusters": props["n_clusters"],
                "L_eff_double_cone(1.3nm,10deg,10nm)": round(L, 3)}
    check("analysis helpers", _helpers)

    print(f"\nSMOKE2: {'PASS' if not fails else 'FAIL ' + ', '.join(fails)}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
