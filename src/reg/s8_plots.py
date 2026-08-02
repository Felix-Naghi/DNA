"""Session-8 plots. Reads the ckpt8 JSONs, writes to plots8/."""
from __future__ import annotations

import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .s8_common import PLOTS8, CKPT8, log  # noqa: E402


def _rows(d, key):
    return d[key]


def _get(rows, tag, key, default=np.nan):
    m = [r for r in rows if r["tag"] == tag]
    return float(m[0].get(key, default)) if m else default


def plot_partV(name="s8_partV"):
    d = json.loads((CKPT8 / f"{name}.json").read_text())
    ra, rb, v2 = d["v3a_dwell"], d["v3b_decoder"], d["v2_rows"]
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # (1) accuracy vs dwell CV
    cvs = [1.5, 1.0, 0.6, 0.3, 0.15, 0.05]
    tags = ["cv1.5", "cv1", "cv0.6", "cv0.3", "cv0.15", "cv0.05"]
    for key, lab, mk in (("acc_hmm", "session-7 iid HMM", "o"),
                         ("acc_oracle_clock", "perfect clock recovery", "s"),
                         ("acc_genie", "1-look genie (level table)", "^")):
        ax[0].plot(cvs, [_get(ra, t, key) for t in tags], mk + "-", label=lab)
    ax[0].axhspan(0.95, 0.99, color="tab:green", alpha=0.15,
                  label="real ONT simplex (ASSUMED)")
    ax[0].set_xscale("log"); ax[0].invert_xaxis()
    ax[0].set_xlabel("ratchet dwell CV"); ax[0].set_ylabel("base accuracy")
    ax[0].set_title("V3a  dwell regularity\n(ONT-nominal, 10.6 samples/base)")
    ax[0].set_ylim(0.35, 1.02); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=7)

    # (2) accuracy vs samples per base (two ways)
    stags = ["spb0005", "spb0011", "spb0021", "spb0032", "spb0064"]
    sx = [_get(rb, t, "spb_decoded") for t in stags]
    ax[1].plot(sx, [_get(rb, t, "acc_hmm") for t in stags], "o-",
               label="iid HMM, f_s swept")
    ax[1].plot(sx, [_get(rb, t, "acc_oracle_clock") for t in stags], "s-",
               label="perfect clock, f_s swept")
    dtags = ["dec_t0002", "dec_t0004", "dec_t0008", "dec_t0016", "dec_t0032"]
    dx = [_get(rb, t, "spb_decoded") for t in dtags]
    ax[1].plot(dx, [_get(rb, t, "acc_hmm") for t in dtags], "o--",
               label="iid HMM, decimation at f_s=13.6k")
    ax[1].plot(dx, [_get(rb, t, "acc_oracle_clock") for t in dtags], "s--",
               label="perfect clock, decimation")
    ax[1].axhspan(0.95, 0.99, color="tab:green", alpha=0.15)
    ax[1].set_xscale("log", base=2)
    ax[1].set_xlabel("samples per base seen by the decoder")
    ax[1].set_ylabel("base accuracy")
    ax[1].set_title("V3b  more samples do not fix the HMM\n"
                    "(session 7's '32 samples/base' is a decoder artefact)")
    ax[1].set_ylim(0.35, 1.02); ax[1].grid(alpha=0.3); ax[1].legend(fontsize=7)

    # (3) gap ladder
    lad = [("session-7 HMM\n(as run in Part A)", _get(v2, "nominal", "acc_hmm")),
           ("+ matched transition\nprobabilities", _get(rb, "L1_hmm_matched_q", "acc_hmm")),
           ("+ dwell CV 0.6->0.15", _get(ra, "cv0.15", "acc_hmm")),
           ("+ perfect clock\nrecovery", _get(v2, "nominal", "acc_oracle_clock")),
           ("+ best channel in\nthe ONT anchor box",
            _get(d["v3c_missing"], "C4_best_+w5", "acc_oracle_clock"))]
    ax[2].barh(range(len(lad)), [v for _, v in lad], color="tab:blue")
    ax[2].set_yticks(range(len(lad)))
    ax[2].set_yticklabels([k for k, _ in lad], fontsize=7)
    ax[2].axvspan(0.95, 0.99, color="tab:green", alpha=0.2)
    for i, (_, v) in enumerate(lad):
        ax[2].text(v + 0.01, i, f"{v:.3f}", va="center", fontsize=8)
    ax[2].set_xlim(0, 1.12); ax[2].invert_yaxis()
    ax[2].set_xlabel("base accuracy")
    ax[2].set_title("V4  the gap is decoder-side,\nnot channel-side")
    ax[2].grid(alpha=0.3, axis="x")

    fig.suptitle("PART V -- session-7 channel validated against an ONT-class "
                 "instrument (all ONT anchors ASSUMED)", fontsize=11)
    fig.tight_layout()
    p = PLOTS8 / "v_ont_validation.png"
    fig.savefig(p, dpi=130); plt.close(fig)
    log(f"  wrote {p}")
    return p


def plot_part0(name="s8_part0"):
    d = json.loads((CKPT8 / f"{name}.json").read_text())
    fig = plt.figure(figsize=(15.5, 8.6))
    gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.28)

    # (a) RO2
    ax = fig.add_subplot(gs[0, 0])
    t = d["a_ro2"]["table"]
    for dec, c in (("iid HMM", "tab:blue"), ("perfect clock", "tab:orange")):
        vals = [r["R-Bcvm"] for r in t if r["decoder"] == dec]
        ax.plot(range(len(vals)), vals, "o-", color=c, label=dec, ms=4)
    s6 = [r["s6 R-Bcvm"] for r in t if r["decoder"] == "iid HMM"]
    ax.plot(range(len(s6)), s6, "k^--", ms=4, label="session 6")
    ax.axhspan(-0.05, 0.05, color="tab:green", alpha=0.15, label="RO2 gate")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("operating point (v x SNR x f_c)")
    ax.set_ylabel("acc(ratchet) - acc(brake, CV matched)")
    ax.set_title("0a  RO2: the enzyme is not a pawl\nCONFIRMED on session 7's channel")
    ax.legend(fontsize=7); ax.grid(alpha=0.3)

    # (b,c) RO10 gradient heatmaps
    tb = d["b_ro10"]["table"]
    FCS = sorted({r["f_c"] for r in tb})
    SNRS = sorted({r["SNR"] for r in tb})
    for idx, (arm, ttl) in enumerate([("snr2x", "SNR x2"),
                                      ("brake2x", "braking x2")]):
        for i, dec in enumerate(("iid HMM", "perfect clock")):
            ax = fig.add_subplot(gs[i, 1 + idx])
            M = np.full((len(SNRS), len(FCS)), np.nan)
            for r in tb:
                if r["decoder"] != dec:
                    continue
                M[SNRS.index(r["SNR"]), FCS.index(r["f_c"])] = r[arm]
            im = ax.imshow(M, cmap="RdBu_r", vmin=-0.28, vmax=0.28,
                           origin="lower", aspect="auto")
            ax.set_xticks(range(len(FCS)))
            ax.set_xticklabels([f"{f:g}" for f in FCS], fontsize=7)
            ax.set_yticks(range(len(SNRS)))
            ax.set_yticklabels([f"{s:g}" for s in SNRS], fontsize=7)
            ax.set_xlabel("f_c (Hz)"); ax.set_ylabel("SNR_raw")
            for a in range(len(SNRS)):
                for b in range(len(FCS)):
                    ax.text(b, a, f"{M[a,b]:+.2f}", ha="center", va="center",
                            fontsize=7)
            ax.set_title(f"0b  d(acc) from {ttl}\n{dec}", fontsize=9)
            fig.colorbar(im, ax=ax, fraction=0.04)

    # (d) enzyme advantage over the CV-1.5 brake -- the part that is real
    ax = fig.add_subplot(gs[1, 0])
    for dec, c in (("iid HMM", "tab:blue"), ("perfect clock", "tab:orange")):
        vals = [r["R-B1.5"] for r in t if r["decoder"] == dec]
        ax.plot(range(len(vals)), vals, "o-", color=c, label=dec, ms=4)
    ax.axhline(0.1155, color="k", ls="--", lw=0.9, label="session 6 mean +0.115")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("operating point (v x SNR x f_c)")
    ax.set_ylabel("acc(ratchet) - acc(brake, CV 1.5)")
    ax.set_title("0a  the enzyme advantage that IS real:\ndwell regularity",
                 fontsize=9)
    ax.legend(fontsize=7); ax.grid(alpha=0.3)

    fig.suptitle("PART 0 -- re-derivation on session 7's channel "
                 "(session-6 numbers overlaid)", fontsize=11)
    p = PLOTS8 / "p0_corrections.png"
    fig.savefig(p, dpi=130, bbox_inches="tight"); plt.close(fig)
    log(f"  wrote {p}")

    # homopolymer figure, separate
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    S = d["c_homopolymer"]["summary"]
    Ls = list(range(1, 11))
    for i, dec in enumerate(("hmm", "oracle_clock")):
        for k, v in S.items():
            if not k.startswith(dec + "|"):
                continue
            ax[i].plot(Ls, [v["p_correct"][str(L)] if str(L) in v["p_correct"]
                            else v["p_correct"][L] for L in Ls], "o-",
                       label=k.split("|", 1)[1], ms=4)
        ax[i].axhline(0.9, color="k", ls=":", lw=0.8)
        ax[i].set_xlabel("true homopolymer run length")
        ax[i].set_ylabel("P(called length == true length)")
        ax[i].set_ylim(-0.03, 1.05); ax[i].grid(alpha=0.3)
        ax[i].legend(fontsize=6.5)
        ax[i].set_title({"hmm": "0c  iid HMM (operative)",
                         "oracle_clock": "0c  perfect clock recovery\n"
                         "(definitionally favourable: it is TOLD the dwell "
                         "count)"}[dec], fontsize=9)
    fig.suptitle("PART 0c -- homopolymer counting is a CLOCK problem, "
                 "not a level problem", fontsize=11)
    fig.tight_layout()
    p2 = PLOTS8 / "p0_homopolymer.png"
    fig.savefig(p2, dpi=130); plt.close(fig)
    log(f"  wrote {p2}")
    return p, p2


def plot_dprime(name="s8_dprime"):
    d = json.loads((CKPT8 / f"{name}.json").read_text())
    ph = d["d3_v1000"]
    FC = sorted({float(r["tag"].split("|")[1]) for r in ph["rows"]})
    SN = sorted({float(r["tag"].split("|")[2]) for r in ph["rows"]})
    G = {(float(r["tag"].split("|")[1]), float(r["tag"].split("|")[2])): r
         for r in ph["rows"]}
    decs = [("hmm", "session 6/7 iid HMM\n(the decoder that drew SNR>=14)"),
            ("hmm_tuned", "matched transition priors\n(a FREE decoder fix)"),
            ("oracle_clock", "perfect clock recovery\n(the ceiling)")]
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.2))
    X, Y = np.meshgrid(np.log10(FC), np.log10(SN), indexing="ij")
    for i, (k, ttl) in enumerate(decs):
        M = np.array([[G[(f, s)].get(f"acc_{k}", np.nan) for s in SN]
                      for f in FC])
        im = ax[i].pcolormesh(X, Y, M, cmap="viridis", vmin=0.3, vmax=1.0,
                              shading="nearest")
        cs = ax[i].contour(X, Y, M, levels=[0.90], colors="w", linewidths=2.4)
        ax[i].clabel(cs, fmt="0.90", fontsize=8)
        ax[i].contour(X, Y, M, levels=[0.95], colors="w", linewidths=1.0,
                      linestyles=":")
        ax[i].set_xticks(np.log10(FC))
        ax[i].set_xticklabels([f"{f:g}" for f in FC], rotation=45, fontsize=7)
        ax[i].set_yticks(np.log10(SN))
        ax[i].set_yticklabels([f"{s:g}" for s in SN], fontsize=7)
        ax[i].set_xlabel("1/f corner frequency f_c (Hz)")
        ax[i].set_ylabel("SNR_raw (level spread / in-band noise)")
        ax[i].set_title(ttl, fontsize=9)
        ax[i].axhline(np.log10(14.0), color="r", lw=1.0, ls="--")
        ax[i].axvline(np.log10(300.0), color="r", lw=1.0, ls="--")
        fig.colorbar(im, ax=ax[i], fraction=0.045)
        # real pores, placed by their PHYSICAL parameters at this band
        for nm, p in PORE_PTS.items():
            ax[i].plot(np.log10(p[0]), np.log10(p[1]), "o", ms=7,
                       mfc="none", mec="w", mew=1.6)
            if i == 2:
                ax[i].annotate(nm, (np.log10(p[0]), np.log10(p[1])),
                               textcoords="offset points", xytext=(7, 4),
                               fontsize=6.5, color="w")
    fig.suptitle("PART D3 -- the (f_c, SNR) phase diagram redrawn. Red dashed = "
                 "Part A's box (f_c <= 300 Hz, SNR >= 14). "
                 "v = 1000 b/s, 30 kSPS.", fontsize=11)
    fig.tight_layout()
    p = PLOTS8 / "d3_phase_redrawn.png"
    fig.savefig(p, dpi=130); plt.close(fig)
    log(f"  wrote {p}")

    # contour comparison
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    for k, lab, st in (("hmm", "session 6/7 iid HMM", "o-"),
                       ("hmm_tuned", "matched transition priors (free)", "s-"),
                       ("oracle_clock", "perfect clock recovery", "^-")):
        c = ph["contours"][k]
        xs = [float(f) for f in c]
        ys = [c[f] if np.isfinite(c[f]) else np.nan for f in c]
        ax.plot(xs, ys, st, label=lab)
        miss = [float(f) for f in c if not np.isfinite(c[f])]
        if miss:
            ax.plot(miss, [60] * len(miss), "x", color="k", ms=6)
    ax.axhline(14.0, color="r", ls="--", lw=1.2,
               label="Part A requirement SNR >= 14")
    ax.axvline(300.0, color="r", ls=":", lw=1.2, label="Part A wall f_c <= 300 Hz")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("1/f corner frequency f_c (Hz)")
    ax.set_ylabel("SNR_raw needed for 90% base accuracy")
    ax.set_title("D3 -- the 90% contour. x = unreachable at any SNR <= 45")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)
    fig.tight_layout()
    p2 = PLOTS8 / "d3_contour.png"
    fig.savefig(p2, dpi=130); plt.close(fig)
    log(f"  wrote {p2}")
    return p, p2


# (f_c Hz, SNR_raw at the v=1000 b/s / 30 kSPS band) -- MEASURED from the
# physical pore parameters in s8_dprime.PORES, all of which are ASSUMED.
PORE_PTS = {
    "ONT protein": (50.0, 1.61),
    "protein, best": (10.0, 2.44),
    "SiN untreated": (5.0e3, 1.28),
    "SiN treated": (500.0, 3.40),
    "SiN low-cap": (100.0, 5.97),
    "nanopipette": (1.0e3, 1.05),
}


if __name__ == "__main__":
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "D"):
        plot_dprime()
    if which in ("all", "V"):
        plot_partV()
    if which in ("all", "0"):
        plot_part0()


def plot_bce():
    """Part B re-read contours and Part E training curve."""
    b = json.loads((CKPT8 / "s8_partB.json").read_text())
    e = json.loads((CKPT8 / "s8_ctc.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))

    cont = b["b5"]["contours"]
    Ns = b["b5"]["Ns"]
    FCS = b["b5"]["FCS"]
    for fc in FCS:
        ys = [cont[str(N)][str(fc)] if str(fc) in cont[str(N)]
              else cont[str(N)][fc] for N in Ns]
        ys = [y if np.isfinite(y) else np.nan for y in ys]
        ax[0].plot(Ns, ys, "o-", label=f"f_c = {float(fc):g} Hz")
    ax[0].axhline(14.0, color="r", ls="--", lw=1.1, label="Part A: SNR >= 14")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("re-reads N"); ax[0].set_ylabel("SNR_raw for 90%")
    ax[0].set_title("B5  re-reading MOVES the box\n(compute substituting for hardware)",
                    fontsize=9)
    ax[0].grid(alpha=0.3, which="both"); ax[0].legend(fontsize=7)

    rows = b["b1_b3"]["rows"]
    for lab, mk in (("substitutions only  p=0.20", "o"),
                    ("deletions only      p=0.20", "s"),
                    ("realistic  sub.05/del.20/ins.02", "^")):
        sub = [r for r in rows if r["errors"] == lab]
        ax[1].plot([r["N"] for r in sub], [r["session 6"] for r in sub],
                   mk + "--", color="tab:red", alpha=0.8,
                   label=f"s6: {lab.split()[0]}")
        ax[1].plot([r["N"] for r in sub], [r["session 8 soft"] for r in sub],
                   mk + "-", color="tab:blue",
                   label=f"s8: {lab.split()[0]}")
    sub = [r for r in rows if r["errors"].startswith("substitutions")]
    ax[1].plot([r["N"] for r in sub], [r["majority bound"] for r in sub],
               "k:", lw=1.6, label="exact majority bound")
    ax[1].set_xscale("log")
    ax[1].set_xlabel("re-reads N"); ax[1].set_ylabel("consensus accuracy")
    ax[1].set_title("B1/B3  session 6 saturates on DELETIONS\n"
                    "(synthetic errors, no channel)", fontsize=9)
    ax[1].grid(alpha=0.3); ax[1].legend(fontsize=6)

    h = e.get("e2_history") or []
    if h:
        ax[2].plot([r["epoch"] for r in h], [r["train"] for r in h], "o-",
                   label="train")
        ax[2].plot([r["epoch"] for r in h], [r["val"] for r in h], "s-",
                   label="val")
    ax[2].axhline(1.13, color="r", ls="--", lw=1.2,
                  label="session 6 plateau 1.13")
    ax[2].axhline(np.log(4), color="k", ls=":", lw=1.0, label="ln 4 (prior)")
    ax[2].set_xlabel("epoch"); ax[2].set_ylabel("CTC loss, nats/base")
    ax[2].set_title("E2  session 6's plateau was the DATA,\nnot the architecture",
                    fontsize=9)
    ax[2].grid(alpha=0.3); ax[2].legend(fontsize=7)

    fig.tight_layout()
    p = PLOTS8 / "bce_summary.png"
    fig.savefig(p, dpi=130); plt.close(fig)
    log(f"  wrote {p}")
    return p
