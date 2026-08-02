"""Fast structural smoke test of every queue item at toy sizes.

Not a result: pool count, read count and sweep lengths are cut to the bone so
that a coding fault surfaces in minutes. Nothing it writes is quoted anywhere;
the driver re-runs everything at full size. Run with
`python -m src.s12.smoke` before launching the driver.
"""
from __future__ import annotations

import traceback


def main():
    import src.s12.common12 as c12
    c12.POOL_IDS = [0, 1]
    c12.N_POOLS = 2
    import src.s12.part3 as p3
    import src.s12.queue_impl as qi
    import src.s12.queue_q34 as q34
    import src.s12.queue_q567 as q5
    for m in (qi, q34, q5, p3):
        m.POOL_IDS = [0, 1]
        if hasattr(m, "N_POOLS"):
            m.N_POOLS = 2
        if hasattr(m, "N_GATE"):
            m.N_GATE = 8
        if hasattr(m, "N_SWEEP"):
            m.N_SWEEP = 8
    q34.N_LADDER = [1, 3]
    q34.LICL_C = [1.0, 4.0]
    q34.KCL_C = [1.0, 4.0]
    qi.L_SWEEP = [1.0, 2.0, 4.0]
    qi.L_GRID = [1.0, 2.0]
    qi.BOOST_GRID = [1.0, 3.0]
    p3.L_LEVELS = [1.4, 2.0]
    p3.BOOSTS = [1.0, 3.0]
    p3.L_MATCHED = [1.4, 2.0]
    p3.register()
    qi.register_all()

    res, fails = {}, []

    def T(name, fn):
        try:
            res[name] = fn()
            print("ok", name, flush=True)
        except Exception:                                    # noqa: BLE001
            traceback.print_exc()
            fails.append(name)
            print("FAIL", name, flush=True)

    T("G0", p3.g0)
    T("G1", p3.g1)
    if "G1" in res:
        T("G2", lambda: p3.g2(res["G1"]))
    T("G3", p3.g3)
    T("H3", qi.h3)
    T("H4", qi.h4)
    T("H5", qi.h5)
    T("N1", q34.n1)
    if "N1" in res:
        T("N2", lambda: q34.n2(res["N1"]))
        T("N3", lambda: q34.n3(res["N1"]))
        T("N4", lambda: q34.n4(res["N1"]))
    T("K1", q34.k1)
    if "K1" in res:
        T("K2", lambda: q34.k2(res["K1"]))
    T("K3", q34.k3)
    if "K3" in res:
        T("K4", lambda: q34.k4(res["K3"]))
    T("S1", q5.s1)
    T("S2", lambda: q5.s2(n_draws=16, n_reads=8))
    T("S3", lambda: q5.s3(N=8, n_reads=8))
    if "S3" in res:
        T("S4", lambda: q5.s4(res["S3"]))
    T("X1", lambda: q5.x1(res.get("K3")))
    from src.s12.coherent import coherent_pore
    kw, wp, _ = coherent_pore(1.5, 1.4, 4.0, 3.0)
    T("X2", lambda: q5.x2([("winner", kw, wp, True, 0.91)]))
    if "G1" in res and "S1" in res:
        T("X3", lambda: q5.x3(res["G1"], res["S1"]))
    T("O1", q5.o1)
    T("O2", q5.o2)
    if "N1" in res:
        T("O3", lambda: q5.o3(res["N1"]))
    T("X4", lambda: q5.x4(
        {"t": ([1, 2, 3], [0.1, 0.2, 0.3], "expect a turning point")}))
    print("SMOKE DONE. ok:", len(res), "fail:", fails, flush=True)


if __name__ == "__main__":
    main()
