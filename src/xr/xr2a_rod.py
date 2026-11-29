"""Task 2a (PLAN_xreader.md XR2A): fold the OWW circles (md.circ=1, obelisk convention), characterise the rod.
Zipper landscape = ASSUMED model (Cocco/Marko/Monasson style sequential opening, native remaining pairs)."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
import RNA
from src.xr.xr_common import *

KB = 0.0019872041                  # kcal/mol/K
PN_NM_KCAL = 0.14393               # 1 pN*nm in kcal/mol
KCAL_J = 6.9477e-21


def orf_sites(seq, expect_aa):
    sys.path.insert(0, str(OBELISK))
    import circular_orf as co
    orfs = co.find_circular_orfs(seq)
    best = orfs[0]
    L = len(seq)
    n = 3 * best["aa_len"]
    p = best["start"]
    if best["strand"] == "+":
        cov = {(p + k) % L for k in range(n)}
    else:
        cov = {(L - 1 - (p + k)) % L for k in range(n)}
    return dict(strand=best["strand"], start=p, aa_len=best["aa_len"], expect_aa=expect_aa,
                matches_measured_length=bool(best["aa_len"] == expect_aa), cov=cov)


def pairs_of(db):
    st, pr = [], []
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")":
            pr.append((st.pop(), i))
    return sorted(pr)


def loop_tree(db):
    pr = pairs_of(db)
    parent = {}
    stack = []
    for (i, j) in pr:
        while stack and stack[-1][1] < i:
            stack.pop()
        parent[(i, j)] = stack[-1] if stack else None
        stack.append((i, j))
    ch = {p: [] for p in pr}
    top = []
    for p, par in parent.items():
        (ch[par] if par else top).append(p)
    return pr, ch, top


def trap_depth(F):
    """D = max over a<b of min(maxF[a..b]-F[a], maxF[a..b]-F[b]); returns (D, a, b)."""
    M = len(F)
    best = (0.0, 0, 0)
    for a in range(M - 1):
        cm = np.maximum.accumulate(F[a:])
        dep = np.minimum(cm - F[a], cm - F[a:])
        dep[0] = 0
        k = int(np.argmax(dep))
        if dep[k] > best[0]:
            best = (float(dep[k]), a, a + k)
    return best


def analyse(name, seq, T, expect_aa):
    L = len(seq)
    rna = seq.replace("T", "U")
    kT = KB * (273.15 + T)
    md = RNA.md()
    md.circ = 1
    md.temperature = T
    fc = RNA.fold_compound(rna, md)
    db, mfe = fc.mfe()
    pr, ch, top = loop_tree(db)
    multiloops = [p for p in pr if len(ch[p]) >= 2]
    ext_deg = len(top)
    hairpins = [p for p in pr if len(ch[p]) == 0]
    leaves = [("hairpin", p) for p in hairpins] + ([("exterior", None)] if ext_deg == 1 else [])
    unbranched = (len(multiloops) == 0 and ext_deg <= 2 and len(leaves) == 2)
    out = dict(genome=name, T=T, L=L, circ_mfe=mfe, kT=kT, total_kT_circ=-mfe / kT, n_pairs=len(pr),
               paired_fraction=2 * len(pr) / L, n_multiloops=len(multiloops), n_top_level_pairs=ext_deg,
               n_hairpin_loops=len(hairpins), unbranched_rod=bool(unbranched),
               structure=db, hairpin_loop_sizes=[p[1] - p[0] - 1 for p in hairpins])

    def ext_run():
        cover = np.zeros(L, int)
        for i, j in top:
            cover[i:j + 1] += 1
        pos = [k for k in range(L) if cover[k] == 0]
        runs, cur = [], [pos[0]]
        for a in pos[1:]:
            if a == cur[-1] + 1:
                cur.append(a)
            else:
                runs.append(cur)
                cur = [a]
        runs.append(cur)
        if len(runs) > 1 and runs[0][0] == 0 and runs[-1][-1] == L - 1:
            runs[0] = runs[-1] + runs[0]
            runs.pop()
        return max(runs, key=len)

    def access(centre, width):
        win = [(centre + k) % L for k in range(-(width // 2), width - width // 2)]
        f2 = RNA.fold_compound(rna, md)
        for p in win:
            f2.hc_add_up(p + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
        _, m2 = f2.mfe()
        return m2 - mfe

    sites = []
    leafset = {(k, p) for k, p in leaves}
    cand = [("hairpin", p) for p in hairpins]
    if ext_deg >= 1:
        cand.append(("exterior", None))
    for kind, p in cand:
        if kind == "exterior":
            run = ext_run()
            size = len(run)
            centre = run[len(run) // 2]
        else:
            i, j = p
            size = j - i - 1
            centre = (i + j) // 2
        sites.append(dict(kind=kind, pair=p, loop_size=size, centre=int(centre), terminal=bool((kind, p) in leafset),
                          dd_w6=access(centre, 6), dd_w8=access(centre, 8), dd_w10=access(centre, 10)))
    out["cut_sites"] = sites
    term = [s for s in sites if s["terminal"]]
    out["G2a_accessible_site_exists"] = bool(unbranched and any(s["dd_w8"] <= 5.0 for s in term))
    out["G2a_best_dd_w8_terminal"] = min((s["dd_w8"] for s in term), default=None)
    orf = orf_sites(seq, expect_aa)
    out["orf"] = {k: v for k, v in orf.items() if k != "cov"}
    out["orf_fraction_of_genome"] = len(orf["cov"]) / L
    out["landscapes"] = []
    if unbranched:
        for s in term:
            c = s["centre"]
            rot = (np.arange(L) + c + 1) % L
            inv = np.empty(L, int)
            inv[rot] = np.arange(L)
            lin = "".join(rna[o] for o in rot)
            npairs = sorted((int(min(inv[i], inv[j])), int(max(inv[i], inv[j]))) for i, j in pr)
            nested = all(npairs[k][0] < npairs[k + 1][0] and npairs[k][1] > npairs[k + 1][1] for k in range(len(npairs) - 1))
            mdl = RNA.md()
            mdl.temperature = T
            fl = RNA.fold_compound(lin, mdl)
            M = len(npairs)

            def dbs(removed):
                a = ["."] * L
                for (i, j) in npairs[removed:]:
                    a[i] = "("
                    a[j] = ")"
                return "".join(a)

            E = np.array([fl.eval_structure(dbs(m)) for m in range(M + 1)])
            G0 = E - E[0]
            nopen = np.array([npairs[m][0] + (L - 1 - npairs[m][1]) if m < M else L for m in range(M + 1)], float)
            sweep = {}
            for d_nt in (0.45, 0.55, 0.65):
                x = d_nt * (nopen - nopen[0])
                fbar = (G0[-1] * KCAL_J) / (x[-1] * 1e-9) * 1e12
                sw = []
                for f in np.arange(fbar - 1.5, fbar + 1.5001, 0.25):
                    F = (G0 - f * PN_NM_KCAL * x) / kT
                    D, a, b = trap_depth(F)
                    sw.append(dict(f=float(f), D_kT=D, trap=[a, b]))
                sweep[str(d_nt)] = dict(f_bar_pN=float(fbar), sweep=sw,
                                        D_max=max(z["D_kT"] for z in sw), D_min=min(z["D_kT"] for z in sw),
                                        long_lived_intermediates=bool(any(z["D_kT"] > 3.0 for z in sw)),
                                        S1_fbar_in_10_20=bool(10 <= fbar <= 20))
            x = 0.55 * (nopen - nopen[0])
            fbar = sweep["0.55"]["f_bar_pN"]
            F = (G0 - fbar * PN_NM_KCAL * x) / kT
            ext = [0] + [m for m in range(1, M) if (F[m] - F[m - 1]) * (F[m + 1] - F[m]) < 0] + [M]
            steps = sorted(((abs(F[ext[k + 1]] - F[ext[k]]), ext[k], ext[k + 1]) for k in range(len(ext) - 1)), reverse=True)[:5]
            cov = orf["cov"]

            def old_pair(m):
                a, b = npairs[min(m, M - 1)]
                return int(rot[a]), int(rot[b])

            out["landscapes"].append(dict(
                cut_site=dict(kind=s["kind"], centre=c, loop_size=s["loop_size"], dd_w8=s["dd_w8"]), nested_chain=bool(nested),
                n_pairs=M, zipper_total_kT=float(G0[-1] / kT), G0_kcal=[float(v) for v in G0], n_open=[float(v) for v in nopen],
                by_d_nt=sweep,
                top_barrier_steps=[dict(height_kT=float(h), from_m=int(a), to_m=int(b), pair_old_coords=old_pair(b),
                                        in_orf=bool(old_pair(b)[0] in cov or old_pair(b)[1] in cov)) for h, a, b in steps]))
    return out


def main():
    g = oww()
    res = {}
    for name, ea in (("OWW-2", 258), ("OWW-1", 208)):
        for T in (37.0, 25.0):
            res[f"{name}|{T}"] = analyse(name, g[name], T, ea)
    json.dump(res, open(RESXR / "xr2a_rod.json", "w"), indent=1)
    for k, r in res.items():
        print(k, "mfe", round(r["circ_mfe"], 1), "kT", round(r["total_kT_circ"], 1), "pairs", r["n_pairs"],
              "paired", round(r["paired_fraction"], 3), "multiloops", r["n_multiloops"], "top-level", r["n_top_level_pairs"],
              "hairpins", r["n_hairpin_loops"], "unbranched", r["unbranched_rod"], "ORF", r["orf"]["aa_len"],
              r["orf"]["matches_measured_length"], "G2a", r["G2a_accessible_site_exists"], r["G2a_best_dd_w8_terminal"])


if __name__ == "__main__":
    main()
