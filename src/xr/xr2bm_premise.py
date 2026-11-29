"""2b-main-axis, PREMISE STEP ONLY (no landscape). Confirms from the stored fold file (results/xr/xr2a_rod.json, 37 C):
  (1) the longest-path pair fraction, by BRUTE FORCE over all leaf pairs (independent of xr2a_ensemble.main_axis);
  (2) which loops are the two ends of the main axis and whether each is an accessible cut site (dd_w8 <= 5 kcal/mol, the XR2A threshold).
Definition used (registered in PLAN_xreader.md A2b-1): main axis = path of maximum number of base pairs between two leaf loops
of the loop tree of the MFE circular fold. Nodes: exterior loop 'X' (weight 0) and one node per pair (weight 1)."""
import sys, json
sys.dont_write_bytecode = True
from src.xr.xr_common import RESXR
from src.xr.xr2a_rod import loop_tree


def tree(db):
    pr, ch, top = loop_tree(db)
    nb = {"X": [("p", p) for p in top]}
    for p in pr:
        nb[("p", p)] = [("p", c) for c in ch[p]]
    adj = {}
    for a, bs in nb.items():
        for b in bs:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
    return pr, adj


def longest(db):
    pr, adj = tree(db)
    leaves = [n for n, v in adj.items() if len(v) == 1 and n != "X"]
    if len(adj.get("X", [])) == 1:
        leaves.append("X")
    w = lambda n: 1
    best = (-1, None, None, None)
    for s in leaves:
        prev = {s: None}
        dist = {s: w(s)}
        st = [s]
        while st:
            u = st.pop()
            for v in adj[u]:
                if v not in prev:
                    prev[v] = u
                    dist[v] = dist[u] + w(v)
                    st.append(v)
        for t in leaves:
            if t != s and dist[t] > best[0]:
                path = []
                n = t
                while n is not None:
                    path.append(n)
                    n = prev[n]
                best = (dist[t], s, t, path[::-1])
    return pr, best, leaves


def main():
    r = json.load(open(RESXR / "xr2a_rod.json"))
    h = json.load(open(RESXR / "xr2a_ensemble.json"))
    out = {}
    for name in ("OWW-2", "OWW-1"):
        R = r[f"{name}|37.0"]
        pr, (wt, a, b, path), leaves = longest(R["structure"])
        wt = wt - 1                         # pairs are EDGES between loop nodes: k nodes -> k-1 pairs (A2b-2)
        frac = wt / len(pr)
        stored = h[name]["mfe_axis"]["axis_fraction"]
        ends = []
        for end in (a, b):
            if end == "X":
                site = [s for s in R["cut_sites"] if s["kind"] == "exterior"][0]
            else:
                site = [s for s in R["cut_sites"] if s["kind"] == "hairpin" and tuple(s["pair"]) == end[1]][0]
            ends.append(dict(kind=site["kind"], pair=site["pair"], loop_size=site["loop_size"], centre=site["centre"],
                             dd_w8=site["dd_w8"], eligible=bool(site["dd_w8"] <= 5.0)))
        out[name] = dict(axis_pairs=wt, total_pairs=len(pr), axis_fraction=frac, stored_fraction=stored,
                         matches_stored=bool(abs(frac - stored) < 1e-9), n_leaves=len(leaves), ends=ends)
        print(name, json.dumps(out[name]))
    json.dump(out, open(RESXR / "xr2bm_premise.json", "w"), indent=1)
    if not all(v["matches_stored"] for v in out.values()):
        print("PREMISE FAILED: axis fraction does not reproduce; STOP and report.")
        sys.exit(2)


if __name__ == "__main__":
    main()
