"""Task 2b-main-axis (XR2BM, PLAN_xreader.md A2b-1). Zipper landscape along the main axis with branches traversed as barriers.
ALL model parts ASSUMED / RECONSTRUCTION; Turner 2004 NN MEASURED in literature. The 3 kT ceiling is RECONSTRUCTED and is never moved."""
import sys, json, csv
sys.dont_write_bytecode = True
import numpy as np
import RNA
from scipy.stats import binom
from src.xr.xr_common import *
from src.xr.xr2a_rod import loop_tree, orf_sites

KB = 0.0019872041
T = 37.0
KT = KB * (273.15 + T)
PN_NM_KCAL = 0.14393
CEIL = 3.0          # kT, RECONSTRUCTED (Felix reading), ASSUMED
GATE_FRAC = 0.60    # CHOSEN (Felix)
PRIMARY = dict(d_nt=0.55, h=5, W=10, order="sides_first")


def build(db, centre, far_pair):
    L = len(db)
    pr0 = []
    st = []
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")":
            pr0.append((st.pop(), i))
    rot = (np.arange(L) + centre + 1) % L
    inv = np.empty(L, int)
    inv[rot] = np.arange(L)
    npairs = sorted((int(min(inv[i], inv[j])), int(max(inv[i], inv[j]))) for i, j in pr0)
    a = ["."] * L
    for i, j in npairs:
        a[i] = "("
        a[j] = ")"
    ndb = "".join(a)
    pr, ch, top = loop_tree(ndb)
    assert sorted(pr) == npairs
    parent = {c: p for p, cs in ch.items() for c in cs}
    far = (int(min(inv[far_pair[0]], inv[far_pair[1]])), int(max(inv[far_pair[0]], inv[far_pair[1]])))
    chain = [far]
    while chain[-1] in parent:
        chain.append(parent[chain[-1]])
    chain = chain[::-1]                     # root-most first
    return dict(L=L, rot=rot, pairs=npairs, ch=ch, top=top, axis=set(chain), chain=chain)


def dfs_all(p, ch):
    out = [p]
    for c in sorted(ch[p]):
        out += dfs_all(c, ch)
    return out


def make_order(S, kind):
    ch, top, axis = S["ch"], S["top"], S["axis"]
    if kind == "sides_first":
        # registered rule: remove the pair, then fully open every side-child subtree (5'->3', outer first, depth first),
        # then continue along the axis child. The exterior loop is treated the same way.
        def rec_pair(p):
            out = [p]
            for s_ in sorted(c for c in ch[p] if c not in axis):
                out += dfs_all(s_, ch)
            for a_ in [c for c in ch[p] if c in axis]:
                out += rec_pair(a_)
            return out
        out = []
        for s_ in sorted(c for c in top if c not in axis):
            out += dfs_all(s_, ch)
        for a_ in [c for c in top if c in axis]:
            out += rec_pair(a_)
        return out
    # sides_last: whole axis chain first, then side subtrees in order of exposure
    order = list(S["chain"])
    for p in S["chain"]:
        for s in sorted(c for c in ch[p] if c not in axis):
            order += dfs_all(s, ch)
    for s in sorted(c for c in top if c not in axis):
        order += dfs_all(s, ch)
    return order


def landscape(S, rna, order):
    L = S["L"]
    lin = "".join(rna[o] for o in S["rot"])
    md = RNA.md()
    md.temperature = T
    fl = RNA.fold_compound(lin, md)
    M = len(order)
    E = np.zeros(M + 1)
    nex = np.zeros(M + 1)
    remaining = set(S["pairs"])
    for m in range(M + 1):
        if m > 0:
            remaining.discard(order[m - 1])
        a = ["."] * L
        cov = np.zeros(L + 1, int)
        for i, j in remaining:
            a[i] = "("
            a[j] = ")"
            cov[i] += 1
            cov[j + 1] -= 1
        E[m] = fl.eval_structure("".join(a))
        nex[m] = int((np.cumsum(cov)[:L] == 0).sum())
    return E - E[0], nex


def local_barriers(G0, nex, d_nt, h, W):
    M = len(G0) - 1
    x = d_nt * (nex - nex[0])
    fbar = (G0[-1] / PN_NM_KCAL) / x[-1]
    f = np.zeros(M + 1)
    B = np.zeros(M + 1)
    for m in range(M + 1):
        lo, hi = max(0, m - h), min(M, m + h)
        dx = x[hi] - x[lo]
        f[m] = ((G0[hi] - G0[lo]) / PN_NM_KCAL) / dx if dx > 1e-9 else fbar
        w0, w1 = max(0, m - W), min(M, m + W)
        F = (G0[w0:w1 + 1] - f[m] * PN_NM_KCAL * x[w0:w1 + 1]) / KT
        pos = m - w0
        best = 0.0
        for k in range(1, len(F) - 1):
            if F[k] > F[k - 1] and F[k] >= F[k + 1]:
                a = k
                while a > 0 and F[a - 1] <= F[a]:
                    a -= 1
                b = k
                while b < len(F) - 1 and F[b + 1] <= F[b]:
                    b += 1
                if a <= pos <= b:
                    best = max(best, F[k] - min(F[a], F[b]))
        B[m] = best
    return f, B, x, fbar


def escape_depth(G0, x, f, m, W):
    M = len(G0) - 1
    w0, w1 = max(0, m - W), min(M, m + W)
    F = (G0[w0:w1 + 1] - f[m] * PN_NM_KCAL * x[w0:w1 + 1]) / KT
    mins = [k for k in range(len(F)) if (k == 0 or F[k] <= F[k - 1]) and (k == len(F) - 1 or F[k] <= F[k + 1])]
    if not mins:
        return None
    k0 = min(mins, key=lambda k: abs(k - (m - w0)))
    def side(rng):
        top = None
        for k in rng:
            if top is None or F[k] > top:
                top = F[k]
            if F[k] < F[k0] - 1e-9:
                return None
            if k != k0 and k in mins and abs(F[k] - F[k0]) <= 1e-9:
                break
        return None if top is None else top - F[k0]
    left = side(range(k0 - 1, -1, -1)) if k0 > 0 else None
    right = side(range(k0 + 1, len(F))) if k0 < len(F) - 1 else None
    vals = [v for v in (left, right) if v is not None]
    return float(min(vals)) if vals else None


def run_direction(name, rna, db, centre, far_pair, orf_cov, label, premise_axis_pairs):
    S = build(db, centre, far_pair)
    assert len(S["axis"]) == premise_axis_pairs, (len(S["axis"]), premise_axis_pairs)
    res = {}
    for kind in ("sides_first", "sides_last"):
        order = make_order(S, kind)
        assert len(order) == len(S["pairs"]) and set(order) == set(S["pairs"]), "order does not cover every pair exactly once"
        G0, nex = landscape(S, rna, order)
        res[kind] = (order, G0, nex)
    out = dict(label=label, centre=int(centre), M=len(S["pairs"]), axis_pairs=len(S["axis"]), sens={})
    order, G0, nex = res["sides_first"]
    f, B, x, fbar = local_barriers(G0, nex, PRIMARY["d_nt"], PRIMARY["h"], PRIMARY["W"])
    M = len(order)
    frac = float((B <= CEIL).mean())
    out.update(frac_ok=frac, verdict="PASS" if frac >= GATE_FRAC else "KILL", f_bar_pN=float(fbar),
               f_m=dict(min=float(f.min()), p5=float(np.percentile(f, 5)), p50=float(np.median(f)), p95=float(np.percentile(f, 95)), max=float(f.max())),
               B_loc=dict(median=float(np.median(B)), p90=float(np.percentile(B, 90)), max=float(B.max())),
               zipper_total_kT=float(G0[-1] / KT))
    for kind in ("sides_first", "sides_last"):
        for d_nt in (0.45, 0.55, 0.65):
            for h in (3, 5, 10):
                for W in (5, 10, 20):
                    if kind == "sides_first" and (d_nt, h, W) == (PRIMARY["d_nt"], PRIMARY["h"], PRIMARY["W"]):
                        continue
                    o2, G2, n2 = res[kind]
                    f2, B2, _, _ = local_barriers(G2, n2, d_nt, h, W)
                    fr = float((B2 <= CEIL).mean())
                    out["sens"][f"{kind}|d{d_nt}|h{h}|W{W}"] = dict(frac_ok=fr, verdict="PASS" if fr >= GATE_FRAC else "KILL")
    verdicts = {v["verdict"] for v in out["sens"].values()} | {out["verdict"]}
    out["fragile"] = bool(len(verdicts) > 1)
    out["sens_frac_range"] = [min(v["frac_ok"] for v in out["sens"].values()), max(v["frac_ok"] for v in out["sens"].values())]

    def pair_coords(m):
        a, b = order[min(m, M - 1)]
        return int(S["rot"][a]), int(S["rot"][b])
    chosen = []
    for m in np.argsort(-B, kind="stable"):
        if all(abs(int(m) - c) >= 5 for c in chosen):
            chosen.append(int(m))
        if len(chosen) == 5:
            break
    L = len(rna)
    out["top5_barriers"] = [dict(m=m, B_loc_kT=float(B[m]), pair_old=pair_coords(m),
                                 in_orf=bool(pair_coords(m)[0] in orf_cov or pair_coords(m)[1] in orf_cov)) for m in chosen]
    k = sum(t["in_orf"] for t in out["top5_barriers"])
    frac_orf = len(orf_cov) / L
    out["top5_in_orf"] = dict(k=k, of=len(chosen), orf_fraction_of_genome=frac_orf,
                              binom_P_ge_k_descriptive=float(binom.sf(k - 1, len(chosen), frac_orf)))
    # branch points on the axis as candidate intermediates
    idx = {p: i for i, p in enumerate(order)}
    bps = []
    for p in S["chain"]:
        sides = [c for c in S["ch"][p] if c not in S["axis"]]
        if sides:
            m_j = idx[p] + 1
            npairs_side = sum(len(dfs_all(s, S["ch"])) for s in sides)
            bps.append(dict(pair_old=[int(S["rot"][p[0]]), int(S["rot"][p[1]])], m=int(m_j), side_pairs=int(npairs_side),
                            B_loc_kT=float(B[min(m_j, M)]), max_B_loc_over_side_span=float(B[min(m_j, M):min(m_j + npairs_side, M) + 1].max()),
                            escape_depth_kT=escape_depth(G0, x, f, min(m_j, M), PRIMARY["W"])))
    out["branch_points"] = bps
    rows = [dict(m=m, f_m_pN=float(f[m]), B_loc_kT=float(B[m]), n_ext=float(nex[m]), G0_kcal=float(G0[m]), x_nm=float(x[m]),
                 pair_old=("%d-%d" % pair_coords(m))) for m in range(M + 1)]
    return out, rows


def main():
    r = json.load(open(RESXR / "xr2a_rod.json"))
    pre = json.load(open(RESXR / "xr2bm_premise.json"))
    g = oww()
    allout = {}
    for name, ea in (("OWW-2", 258), ("OWW-1", 208)):
        R = r[f"{name}|37.0"]
        rna = g[name].replace("T", "U")
        orf = orf_sites(g[name], ea)["cov"]
        e0, e1 = pre[name]["ends"]
        for lab, A, Bend in (("A_to_B", e0, e1), ("B_to_A", e1, e0)):
            if name == "OWW-2" and lab == "B_to_A" and not A["eligible"]:
                pass
            out, rows = run_direction(name, rna, R["structure"], A["centre"], tuple(Bend["pair"]), orf, f"{name} {lab}", pre[name]["axis_pairs"])
            out["cut_loop"] = dict(pair=A["pair"], dd_w8=A["dd_w8"], eligible=A["eligible"])
            out["gated"] = bool(name == "OWW-2" and A["eligible"])
            allout[f"{name}|{lab}"] = out
            with open(RESXR / f"xr2bm_{name}_{lab}_primary.csv", "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
            print(out["label"], "gated", out["gated"], "eligible", A["eligible"], "frac_ok", round(out["frac_ok"], 3), out["verdict"],
                  "fbar", round(out["f_bar_pN"], 1), "f_m p5-p95", round(out["f_m"]["p5"], 1), round(out["f_m"]["p95"], 1), "fragile", out["fragile"],
                  "sens range", [round(v, 3) for v in out["sens_frac_range"]])
    gated = [v for v in allout.values() if v["gated"]]
    final = "PASS" if any(v["verdict"] == "PASS" for v in gated) else "KILL"
    json.dump(dict(final_verdict=final, n_gated_directions=len(gated), results=allout), open(RESXR / "xr2bm_landscape.json", "w"), indent=1)
    print("FINAL (OWW-2, eligible directions):", final)


if __name__ == "__main__":
    main()
