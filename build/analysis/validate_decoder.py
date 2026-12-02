"""B4 validation of decode.py against synthetic traces with known ground truth. Acceptance criteria were committed in build/B4_PREREG.md BEFORE this ran.
Run from anywhere: python build/analysis/validate_decoder.py [n_events_per_cell]   -> build/analysis/b4_validation.json"""
import json, sys, time, itertools
from pathlib import Path
from multiprocessing import Pool
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "firmware"))
import decode                                    # noqa: E402
from simbackend import SimConfig, SimSession     # noqa: E402
import sinc5                                     # noqa: E402

SB = (0.0141, 0.0266, 0.06, 0.10)
V = (1e3, 3e3, 1e4)
IW = (0.03, 0.22, 0.64)
FORCED = decode.Params(z_min=0.0, n_min=0, sep_min=0.0, res_min=-1e9, frac_ambig=0.0, dur_lo=0.0, dur_hi=1e9)


def match(res, truth, tol=15):
    pairs = []
    ev = res["events"]
    used = set()
    for t in truth:
        best = None
        for j, e in enumerate(ev):
            if j in used:
                continue
            if abs(e["start"] - t["start_out"]) <= tol:
                best = j; break
        if best is not None:
            used.add(best); pairs.append((t, ev[best]))
        else:
            pairs.append((t, None))
    return pairs, len(ev) - len(used)


def score(pairs, n_sym=8):
    tot = len(pairs) * n_sym
    called = correct = 0; exact = full = 0
    for t, e in pairs:
        if e is None:
            continue
        truth = "".join("H" if b else "L" for b in t["barcode"])
        s = e["symbols"]
        c = sum(1 for a, b in zip(s, truth) if a != "N")
        ok = sum(1 for a, b in zip(s, truth) if a != "N" and a == b)
        called += c; correct += ok
        if "N" not in s:
            full += 1; exact += (s == truth)
    return dict(n_true_symbols=tot, called=called, correct=correct, call_rate=called / tot, acc_called=(correct / called if called else None),
                recovery=correct / tot, all_called_events=full, exact_among_all_called=(exact / full if full else None))


def cell(args):
    sb, v, iw, n_ev, seed = args
    cfg = SimConfig(s_b=sb, bases_per_s=v, i_white=iw)
    s = SimSession(cfg, seed)
    x, truth = s.trace(n_ev)
    fs = sinc5.F_DATA
    r = decode.decode_trace(x, fs, n_symbols=cfg.n_blocks)
    rf = decode.decode_trace(x, fs, n_symbols=cfg.n_blocks, P=FORCED)
    pairs, false_ev = match(r, truth)
    pf, _ = match(rf, truth)
    recall = sum(1 for _, e in pairs if e is not None) / len(truth)
    out = dict(s_b=sb, v=v, i_white=iw, n_events=n_ev, recall=recall, false_events=false_ev, sigma_pA=r["sigma_pA"], kappa=r["kappa"], resolvability=r.get("resolvability"),
               nocall=score(pairs), forced=score(pf))
    out["record_unresolvable"] = bool(r.get("resolvability") is not None and r["resolvability"] < decode.Params().res_min)
    return out


def main(n_ev=60):
    t0 = time.time()
    jobs = [(sb, v, iw, n_ev, 880000 + i) for i, (sb, v, iw) in enumerate(itertools.product(SB, V, IW))]
    with Pool(6) as p:
        rows = p.map(cell, jobs, chunksize=1)
    A1 = [r for r in rows if r["s_b"] == 0.0266 and r["v"] == 1e3 and r["i_white"] == 0.22][0]
    acc = lambda r: r["nocall"]["acc_called"]
    chks = dict(
        A1=bool(A1["recall"] >= 0.95 and A1["nocall"]["call_rate"] >= 0.60 and (acc(A1) or 0) >= 0.95),
        A2=all((acc(r) is None) or (r["forced"]["acc_called"] is None) or acc(r) >= r["forced"]["acc_called"] - 1e-9 for r in rows),
        A3=all(r["record_unresolvable"] or (acc(r) is None) or acc(r) >= 0.90 for r in rows if r["s_b"] == 0.0141 and r["v"] == 1e4),
        A4=not any((acc(r) is not None and acc(r) < 0.80 and r["nocall"]["call_rate"] > 0.20) for r in rows))
    gain = [acc(r) - r["forced"]["acc_called"] for r in rows if acc(r) is not None and r["forced"]["acc_called"] is not None]
    pred = dict(gain_ge_0p05_in_quarter=bool(np.mean(np.array(gain) >= 0.05) >= 0.25), frac_cells_gain_ge_0p05=float(np.mean(np.array(gain) >= 0.05)),
                exact_at_sb0p10_1e3=[(r["i_white"], r["nocall"]["exact_among_all_called"]) for r in rows if r["s_b"] == 0.10 and r["v"] == 1e3],
                callrate_lt_0p3_at_1e4=all(r["nocall"]["call_rate"] < 0.3 for r in rows if r["v"] == 1e4))
    json.dump(dict(rows=rows, acceptance=chks, predictions=pred, secs=time.time() - t0, params=decode.asdict(decode.Params())), open(HERE / "b4_validation.json", "w"), indent=1)
    for r in rows:
        print(f"s_b {r['s_b']:<7} v {r['v']:<7g} iw {r['i_white']:<5} recall {r['recall']:.2f} false {r['false_events']:<3} res {r['resolvability'] or 0:6.1f} "
              f"call {r['nocall']['call_rate']:.2f} acc {('%.3f' % acc(r)) if acc(r) is not None else ' -- '} forced {('%.3f' % r['forced']['acc_called']) if r['forced']['acc_called'] is not None else ' -- '} "
              f"recov {r['nocall']['recovery']:.2f} exact {r['nocall']['exact_among_all_called']}")
    print("ACCEPTANCE", chks); print("PREDICTIONS", pred)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 60)
