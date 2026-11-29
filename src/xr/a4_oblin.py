"""A4 (PLAN_xreader.md QUEUE 3, row XR9): Oblin-channel closure. Registered before this code ran. READ-ONLY on the obelisk repo.
Control structures are public PDB entries in a scratch directory passed on the command line (untrusted: parsed here, never executed).
Usage: python -m src.xr.a4_oblin <control_dir>
Operationalisations of the registered text (stated here so they can be checked, not tuned): a "mouth" is a 26-connected group of component points whose
convex-hull depth lies in [3, 5) A; a channel needs >= 2 mouth groups with centroids >= 15 A apart and the component must reach depth >= 5 A.
"""
import json, re, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree, ConvexHull
from scipy import ndimage
from src.xr.xr_common import ROOT, RESXR, OBELISK

THREE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
         'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
SEED = 20261130


# ------------------------------------------------------------------ parsing
def parse_pdb(path, first_model_only=True):
    atoms, res_order, seen = [], [], {}
    chain_seq = {}
    with open(path, errors="ignore") as f:
        for l in f:
            if l.startswith("ENDMDL") and first_model_only:
                break
            if not l.startswith("ATOM"):
                continue
            rn = l[17:20]
            if rn not in THREE:
                continue
            if l[16] not in " A":
                continue
            el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
            if el not in VDW:
                continue
            key = (l[21], int(l[22:26]), l[26])
            if key not in seen:
                seen[key] = len(res_order); res_order.append((key, THREE[rn]))
            atoms.append((float(l[30:38]), float(l[38:46]), float(l[46:54]), VDW[el], seen[key], float(l[60:66])))
    A = np.array(atoms)
    seq = "".join(a for _, a in res_order)
    chains = [k[0] for k, _ in res_order]
    return dict(xyz=A[:, :3], rad=A[:, 3], res=A[:, 4].astype(int), bfac=A[:, 5], seq=seq, chains=chains, n_res=len(res_order))


# ------------------------------------------------------------------ motifs
WA_STRICT = re.compile(r"(?=(G.{4}GK[ST]))")
WB_STRICT = re.compile(r"(?=([ILVMFAC]{4}D[DE]))")
WB_RELAX = re.compile(r"(?=([ILVMFAC]{3,4}D[DEQNST]))")


def walker_a_relaxed(s):
    hits = []
    for i in range(len(s) - 7):
        w = s[i:i + 8]
        sc = (w[0] == "G") + (w[5] == "G") + (w[6] == "K") + (w[7] in "ST")
        if sc >= 3:                       # 7 of 8 positions (the four x positions always match)
            hits.append((i, w))
    return hits


def scan(s):
    return dict(WA_strict=[(m.start(), m.group(1)) for m in WA_STRICT.finditer(s)], WA_relaxed=walker_a_relaxed(s),
                WB_strict=[(m.start(), m.group(1)) for m in WB_STRICT.finditer(s)], WB_relaxed=[(m.start(), m.group(1)) for m in WB_RELAX.finditer(s)])


def null_rate(window, n=10000, seed=SEED):
    rng = np.random.default_rng(seed)
    arr = np.array(list(window))
    c = {k: 0 for k in ("WA_strict", "WA_relaxed", "WB_strict", "WB_relaxed")}
    for _ in range(n):
        rng.shuffle(arr)
        r = scan("".join(arr))
        for k in c:
            c[k] += bool(r[k])
    return {k: v / n for k, v in c.items()}


def central_slice(n):
    pos = np.arange(1, n + 1)
    rel = (pos - 0.5) / n
    m = (rel >= 0.3) & (rel <= 0.6)
    return int(pos[m][0]), int(pos[m][-1])           # 1-based inclusive


# ------------------------------------------------------------------ geometry
def fib_dirs(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)


def build_grid(P, margin=8.0, h=1.0):
    lo = P["xyz"].min(0) - margin
    hi = P["xyz"].max(0) + margin
    shape = np.ceil((hi - lo) / h).astype(int) + 1
    return lo, shape


def clearance_grid(P, lo, shape, h=1.0):
    tree = cKDTree(P["xyz"])
    gx = np.stack(np.meshgrid(*[np.arange(s) for s in shape], indexing="ij"), -1).reshape(-1, 3) * h + lo
    out = np.empty(len(gx), dtype=np.float32)
    for s in range(0, len(gx), 400_000):
        d, i = tree.query(gx[s:s + 400_000], k=8, workers=-1)
        out[s:s + 400_000] = (d - P["rad"][i]).min(1)
    return out.reshape(shape), gx


def hull_depth(P, pts):
    hull = ConvexHull(P["xyz"])
    eq = hull.equations                                   # n . x + d <= 0 inside
    out = np.empty(len(pts), dtype=np.float32)
    for s in range(0, len(pts), 200_000):
        out[s:s + 200_000] = -(pts[s:s + 200_000] @ eq[:, :3].T + eq[:, 3]).max(1)
    return out


STRUCT26 = np.ones((3, 3, 3), dtype=int)


def channel_test(P, clear, gx, shape, lo, r0, depth_all=None, h=1.0):
    acc = (clear >= r0).reshape(-1)
    idx = np.flatnonzero(acc)
    d = hull_depth(P, gx[idx])
    inner = np.zeros(acc.shape, bool); inner[idx[d >= 3.0]] = True
    depth = np.full(acc.shape, -99.0, np.float32); depth[idx] = d
    lab, n = ndimage.label(inner.reshape(shape), structure=STRUCT26)
    lab = lab.reshape(-1)
    best = dict(found=False, n_components=int(n))
    comps = []
    for c in range(1, n + 1):
        pts = np.flatnonzero(lab == c)
        if len(pts) < 20:
            continue
        dm = depth[pts]
        if dm.max() < 5.0:
            continue
        band = pts[(dm >= 3.0) & (dm < 5.0)]
        bm = np.zeros(acc.shape, bool); bm[band] = True
        bl, bn = ndimage.label(bm.reshape(shape), structure=STRUCT26)
        cents = [gx[np.flatnonzero(bl.reshape(-1) == g)].mean(0) for g in range(1, bn + 1)]
        sep = max((np.linalg.norm(a - b) for i, a in enumerate(cents) for b in cents[i + 1:]), default=0.0)
        comps.append(dict(label=c, n_points=int(len(pts)), max_depth=float(dm.max()), n_mouth_groups=int(bn), max_mouth_separation=float(sep),
                          is_channel=bool(bn >= 2 and sep >= 15.0), pts=pts))
    ch = [c for c in comps if c["is_channel"]]
    best["found"] = bool(ch)
    best["n_candidate_components"] = len(comps)
    best["components"] = [{k: v for k, v in c.items() if k != "pts"} for c in sorted(comps, key=lambda z: -z["n_points"])[:5]]
    best["_channel_points"] = [gx[c["pts"]] for c in ch]
    return best


def lining(P, pts, cutoff=4.0):
    tree = cKDTree(P["xyz"])
    hit = set()
    for s in range(0, len(pts), 50_000):
        for lst in tree.query_ball_point(pts[s:s + 50_000], cutoff):
            for j in lst:
                hit.add(int(P["res"][j]))
    return sorted(hit)


def groove_test(P, clear, gx, shape, lo, aa_seq, central_res, h=1.0):
    dirs = fib_dirs(62)
    cand = np.flatnonzero((clear.reshape(-1) >= 2.0) & (clear.reshape(-1) <= 8.0))
    pts = gx[cand]
    blocked = np.zeros(len(cand))
    for d in dirs:
        hit = np.zeros(len(cand), bool)
        for step in range(1, 13):
            q = pts + d * step
            ii = np.rint((q - lo) / h).astype(int)
            ok = np.all((ii >= 0) & (ii < np.array(shape)), axis=1)
            val = np.full(len(cand), 99.0)
            val[ok] = clear[ii[ok, 0], ii[ok, 1], ii[ok, 2]]
            hit |= val < 0
        blocked += hit
    bur = blocked / len(dirs)
    keep = (bur >= 0.35) & (bur <= 0.70)
    mask = np.zeros(clear.size, bool); mask[cand[keep]] = True
    lab, n = ndimage.label(mask.reshape(shape), structure=STRUCT26)
    lab = lab.reshape(-1)
    out = []
    for c in range(1, n + 1):
        sel = np.flatnonzero(lab == c)
        if len(sel) < 150:
            continue
        X = gx[sel]; Xc = X - X.mean(0)
        u, s, vt = np.linalg.svd(Xc, full_matrices=False)
        proj = Xc @ vt[:2].T
        e1 = float(np.ptp(proj[:, 0])); e2 = float(np.ptp(proj[:, 1]))
        lin = lining(P, X)
        kr = sum(aa_seq[r] in "KR" for r in lin)
        cen = sum(r in central_res for r in lin)
        out.append(dict(n_points=int(len(sel)), extent1=e1, extent2=e2, lining_residues=len(lin), lining_KR=int(kr), lining_central=int(cen),
                        is_groove=bool(e1 >= 20 and 8 <= e2 <= 20 and kr >= 3), counts_against_closure=bool(e1 >= 20 and 8 <= e2 <= 20 and kr >= 3 and cen >= 3)))
    out.sort(key=lambda z: -z["n_points"])
    return dict(n_clusters=len(out), clusters=out[:8], any_groove=any(c["is_groove"] for c in out), any_groove_central=any(c["counts_against_closure"] for c in out))


def analyse_structure(path, central_range=None, offset_map=None, do_groove=True, plddt_cut=None, label=""):
    P = parse_pdb(path)
    if plddt_cut is not None:
        keep = P["bfac"] >= plddt_cut
        for k in ("xyz", "rad", "res", "bfac"):
            P[k] = P[k][keep]
    seq = P["seq"]
    # central-third residues, as indices into the model's residue list
    if offset_map is not None:
        n_prot, off = offset_map
        pos = np.arange(P["n_res"]) - off + 1
        rel = (pos - 0.5) / n_prot
        central = {int(i) for i in np.flatnonzero((pos >= 1) & (pos <= n_prot) & (rel >= 0.3) & (rel <= 0.6))}
    else:
        n = P["n_res"]
        central = {int(i) for i in np.flatnonzero((((np.arange(n) + 1) - 0.5) / n >= 0.3) & ((((np.arange(n) + 1) - 0.5) / n) <= 0.6))}
    lo, shape = build_grid(P)
    clear, gx = clearance_grid(P, lo, shape)
    res = dict(label=label, path=str(path), n_res=P["n_res"], n_atoms=int(len(P["xyz"])), plddt_cut=plddt_cut)
    for r0 in (4.0, 5.0, 6.0):
        t = channel_test(P, clear, gx, shape, lo, r0)
        chp = t.pop("_channel_points")
        if chp:
            lin = sorted(set(lining(P, np.concatenate(chp))))
            t["lining_central"] = int(sum(r in central for r in lin)); t["lining_total"] = len(lin)
        res[f"channel_r{r0}"] = t
    if do_groove:
        res["groove"] = groove_test(P, clear, gx, shape, lo, seq, central)
    res["_seq"] = seq
    return res


def strip(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


def main(ctrl_dir):
    ctrl = Path(ctrl_dir)
    out = dict(step1_models={}, sequence={}, controls={}, structures={}, comparators={})
    # ---- Step 1: which models
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner(); al.mode = "global"; al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5
    fa = {}; name = None
    for l in open(OBELISK / "OWW_oblin1.faa"):
        l = l.strip()
        if l.startswith(">"):
            name = l[1:].split()[0]; fa[name] = ""
        else:
            fa[name] += l
    o1, o2 = fa["OWW-1_Oblin-1"], fa["OWW-2_Oblin-1"]
    for fn in ("oblin1_af.pdb", "OWW1_oblin_rank_001.pdb"):
        P = parse_pdb(OBELISK / fn)
        row = dict(n_res=P["n_res"], bfactor_all_zero=bool(np.all(P["bfac"] == 0)), plddt_range=[float(P["bfac"].min()), float(P["bfac"].max())])
        for nm, f in (("OWW-1", o1), ("OWW-2", o2)):
            a = al.align(P["seq"], f)[0]
            ident = sum(1 for (i0, i1), (j0, j1) in zip(*a.aligned) for x, y in zip(P["seq"][i0:i1], f[j0:j1]) if x == y)
            row[f"identical_to_{nm}"] = int(ident); row[f"len_{nm}"] = len(f)
            row[f"contains_{nm}_exactly"] = f in P["seq"]
        out["step1_models"][fn] = row
    # ---- sequence arm
    seqs = {"OWW-1_Oblin-1": o1, "OWW-2_Oblin-1": o2}
    for c in ("5P21", "2REB"):
        seqs[f"control_{c}"] = parse_pdb(ctrl / f"{c}.pdb")["seq"]
    comp_dir = OBELISK / "external_data" / "Supplement_hsObl" / "representative_structures_obl1"
    comp_files = sorted(p for p in comp_dir.glob("*_model.pdb"))
    for p in comp_files:
        seqs[f"hsObl_{p.name.split('__')[0]}"] = parse_pdb(p)["seq"]
    for k, s in seqs.items():
        a, b = central_slice(len(s))
        win = s[a - 1:b]
        row = dict(length=len(s), central_range=[a, b], whole=scan(s), central=scan(win))
        if k.startswith("OWW") or k.startswith("hsObl"):
            row["null_central_P_ge1_hit"] = null_rate(win, 10000, SEED + len(s))
            row["null_whole_P_ge1_hit"] = null_rate(s, 3000, SEED + 7 * len(s))
        out["sequence"][k] = row
    out["sequence_controls_pass"] = bool(all(out["sequence"][f"control_{c}"]["whole"]["WA_strict"] for c in ("5P21", "2REB")))
    # ---- structural arm
    off = P_off = None
    Pm = parse_pdb(OBELISK / "OWW1_oblin_rank_001.pdb")
    off = Pm["seq"].find(o1)
    out["step1_models"]["OWW1_oblin_rank_001.pdb"]["exact_offset_of_208aa"] = int(off)
    structs = {"OWW-1_model": dict(path=OBELISK / "OWW1_oblin_rank_001.pdb", offset_map=(208, off), groove=True)}
    for p in comp_files:
        structs[f"hsObl_{p.name.split('__')[0]}"] = dict(path=p, offset_map=None, groove=True)
    ctl = {"7AHL": dict(groove=False), "1PLQ": dict(groove=False), "5P21": dict(groove=True), "1CDW": dict(groove=True)}
    for k, v in ctl.items():
        r = analyse_structure(ctrl / f"{k}.pdb", None, None, v["groove"], None, k)
        out["controls"][k] = strip(r)
    for k, v in structs.items():
        r = analyse_structure(v["path"], None, v["offset_map"], v["groove"], None, k)
        out["structures" if k.startswith("OWW") else "comparators"][k] = strip(r)
        if k.startswith("OWW"):
            r2 = analyse_structure(v["path"], None, v["offset_map"], v["groove"], 50.0, k + " (pLDDT>=50)")
            out["structures"][k + "_plddt50"] = strip(r2)
    C = out["controls"]
    out["control_verdicts"] = dict(
        channel_positive_7AHL=C["7AHL"]["channel_r5.0"]["found"], channel_positive_1PLQ=C["1PLQ"]["channel_r5.0"]["found"], channel_negative_5P21=not C["5P21"]["channel_r5.0"]["found"],
        groove_positive_1CDW=C["1CDW"]["groove"]["any_groove"], groove_negative_5P21=not C["5P21"]["groove"]["any_groove"])
    cv = out["control_verdicts"]
    out["channel_arm_validated"] = bool(cv["channel_positive_7AHL"] and cv["channel_positive_1PLQ"] and cv["channel_negative_5P21"])
    out["groove_arm_status"] = ("VALIDATED" if cv["groove_positive_1CDW"] and cv["groove_negative_5P21"] else
                                "NOT VALIDATED (positive control fails)" if not cv["groove_positive_1CDW"] else "NOT SPECIFIC (negative control passes)")
    # ---- verdict
    seq_ok = out["sequence_controls_pass"]
    strict_central = {k: bool(v["central"]["WA_strict"] or v["central"]["WB_strict"]) for k, v in out["sequence"].items() if k.startswith("OWW")}
    m = out["structures"]["OWW-1_model"]
    ch_central = any(m[f"channel_r5.0"].get("found") and m["channel_r5.0"].get("lining_central", 0) >= 3 for m in (out["structures"]["OWW-1_model"], out["structures"]["OWW-1_model_plddt50"]))
    gr_central = any(mm["groove"]["any_groove_central"] for mm in (out["structures"]["OWW-1_model"], out["structures"]["OWW-1_model_plddt50"]))
    if not seq_ok or not out["channel_arm_validated"]:
        v = "INCONCLUSIVE"
    elif any(strict_central.values()) or ch_central or (gr_central and out["groove_arm_status"] == "VALIDATED"):
        v = "POSITIVE"
    else:
        v = "NEGATIVE"
    out["verdict"] = v
    out["verdict_inputs"] = dict(sequence_controls_pass=seq_ok, strict_motif_in_central_third=strict_central, channel_with_central_lining=bool(ch_central),
                                 groove_with_central_lining=bool(gr_central), groove_arm_status=out["groove_arm_status"], channel_arm_validated=out["channel_arm_validated"])
    json.dump(out, open(RESXR / "a4_oblin.json", "w"), indent=1)
    print(json.dumps(dict(verdict=v, **out["verdict_inputs"], control_verdicts=cv), indent=1))


def amend(ctrl_dir):
    """A4-1 (post hoc, registered in PLAN before this ran): add the 2POL ring control and read the channel at r0 = 4.0."""
    ctrl = Path(ctrl_dir)
    out = json.load(open(RESXR / "a4_oblin.json"))
    r = analyse_structure(ctrl / "2POL.pdb", None, None, False, None, "2POL")
    out["controls"]["2POL"] = strip(r)
    C = out["controls"]
    cv = dict(channel_positive_7AHL_r4=C["7AHL"]["channel_r4.0"]["found"], channel_positive_2POL_r4=C["2POL"]["channel_r4.0"]["found"],
              channel_negative_5P21_r4=not C["5P21"]["channel_r4.0"]["found"])
    valid = bool(all(cv.values()))
    st = out["structures"]
    ch4 = any(m["channel_r4.0"].get("found") and m["channel_r4.0"].get("lining_central", 0) >= 3 for m in (st["OWW-1_model"], st["OWW-1_model_plddt50"]))
    gr = any(m["groove"]["any_groove_central"] for m in (st["OWW-1_model"], st["OWW-1_model_plddt50"]))
    strict = out["verdict_inputs"]["strict_motif_in_central_third"]
    if not out["sequence_controls_pass"] or not valid:
        v = "INCONCLUSIVE"
    elif any(strict.values()) or ch4 or (gr and out["groove_arm_status"] == "VALIDATED"):
        v = "POSITIVE"
    else:
        v = "NEGATIVE"
    comp = {}
    for k, m in out["comparators"].items():
        comp[k] = dict(channel_r4=m["channel_r4.0"]["found"], channel_r4_central_lining=m["channel_r4.0"].get("lining_central"),
                       groove_any=m["groove"]["any_groove"], groove_with_central_lining=m["groove"]["any_groove_central"],
                       strict_motif_central=bool(out["sequence"][k]["central"]["WA_strict"] or out["sequence"][k]["central"]["WB_strict"]))
    out["amendment_A4_1"] = dict(control_verdicts_r4=cv, channel_arm_validated_r4=valid, amended_verdict=v, comparators=comp,
                                 registered_verdict_unchanged=out["verdict"])
    json.dump(out, open(RESXR / "a4_oblin.json", "w"), indent=1)
    print(json.dumps(out["amendment_A4_1"], indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "amend":
        amend(sys.argv[2])
    else:
        main(sys.argv[1])
