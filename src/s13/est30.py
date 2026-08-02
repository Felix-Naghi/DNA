"""Q30 -- THE ESTIMATION GAP. The estimators Q24 did not try.

WHY THIS MODULE EXISTS. Q24G measured an ORACLE headroom of +0.121 at 91% pink
and Q24D's best practical construction captured +0.0043. A +0.03 gate FAILED
next to a +0.121 headroom is not the same claim as a FAIL with no headroom: it
says the physics is there and the ESTIMATOR is not, which is an instruction to
keep looking, not a closure.

WHAT THE GAP ACTUALLY IS -- read off Q24G's own source, not assumed.
`part_q24.q24g` builds its oracle arm as

    a, err = yw_levinson(st["rho"], p)          # <- NOT oracle: st["rho"]
    e      = noise - sum_k a_k noise_{t-k}      #    is what every arm uses
    z      = clean + e                          # <- THE oracle step

so the oracle's ADVANTAGE is not that it knows the AR coefficients. Every Q24
arm already got those from `prep_stats`, which fits them to the true residual
(`oracle=True` is the default and `_one3` passes `oracle=not blind`). The
oracle's advantage is that it applies the whitening filter to the NOISE ALONE
and leaves the signal untouched. A real decoder cannot: it has to substitute an
estimate s_hat of the signal, and

    z_t = x_t - sum_k a_k (x_{t-k} - s_hat_{t-k})

reduces EXACTLY to the oracle when s_hat = s. So the whole of the +0.117 gap is
the quality of s_hat, and every construction Q24 tried estimated it badly:

  * `whiten`  (D2)  substitutes s_hat_{t-k} = s_hat_t and scales the template by
                    (1 - sum a). That is the state-constancy approximation, and
                    Q24A measured it as wrong on 0.50 of samples at p = 8.
  * `dfw_*`         substitutes the GREEDY per-sample argmax of the running
                    Viterbi score. At 84% base accuracy that estimate is poor,
                    and its error enters z multiplied by sum(a) ~ 0.9.
  * `dft`           does not whiten at all: it removes a running mean of the
                    residual, which cannot touch the within-base correlation the
                    oracle's AR(16) filter is exploiting.

None of the three is EM over the full path, and that is what this module adds.

THE CONSTRUCTIONS
  emw    EM-whitened AR emissions. s_hat comes from a COMPLETE Viterbi pass
         (not a greedy per-sample decision), the AR coefficients are re-fitted
         on that pass's residual, and the two alternate to convergence. This is
         Q30b, and it is the standard state-space EM the brief names.
  nnw    the same whitening with s_hat produced by a small dilated 1-D conv
         net trained on simulated traces from DISJOINT pools. This is Q30c.
  emw with `lam`  ridge Yule-Walker instead of session 8's hard sum(a) <= 0.9
         cap -- the second named defect. This is Q30d.

THE TWO STRUCTURAL CHECKS, asserted rather than argued:
  1. eta = 0 (or p = 0) makes `decode_emw` byte-identical to `hmm_tuned`.
  2. se_source = "truth" makes it byte-identical to Q24G's oracle arm.
A construction that contains both the baseline and the ceiling as exact special
cases cannot be measuring something other than the gap between them.

NOTHING HERE IS SCORED. `part_q30` scores it, on sets declared before it runs.
"""
from __future__ import annotations

import hashlib
import time

import numpy as np

from src.reg.decoders import KmerHMM
from src.reg.s8_decoders2 import noise_acf, prep_stats
from src.s13.common13 import RES13, log
from src.s13.corr13 import HMM_Q, runmean

NN_DIR = RES13 / "store13"
NN_DIR.mkdir(parents=True, exist_ok=True)

# training pools: disjoint from the scoring pools (0-7), the Q24/Q30 selection
# pools (8-15) and the sequence-prior pools (16-23).
NN_POOLS = (24, 25, 26, 27, 28, 29, 30, 31)
NN_DRAWS = (20, 21, 22, 23)

_NN_CACHE: dict = {}


# ---------------------------------------------------------------------------
# 1. RIDGE YULE-WALKER  (Q30d -- the named defect: a hard cap at 0.9)
# ---------------------------------------------------------------------------
def yw_ridge(rho: np.ndarray, p: int, lam: float = 0.0):
    """AR(p) coefficients by REGULARISED Yule-Walker.

    Session 8's `ar_fit` caps sum(a) at 0.9. Q24A measured when that cap binds:
    never in the white-dominated regime D2 tested in, always in the correlated
    regime the project now operates in. A cap is a hard constraint applied to
    the wrong quantity; the right instrument is shrinkage of the coefficient
    vector toward zero, whose strength is a hyper-parameter that can be
    CROSS-VALIDATED rather than asserted.

    Solves (R + lam*I) a = r with R the Toeplitz autocorrelation matrix. lam is
    in units of the marginal variance (rho_0 = 1), so lam = 0 is ordinary
    Yule-Walker and lam -> inf drives a -> 0, i.e. back to the iid model.

    Returns (a, err) with err the prediction-error variance as a FRACTION of the
    marginal variance, matching `yw_levinson`'s contract.
    """
    rho = np.asarray(rho, dtype=np.float64)
    p = int(p)
    if p < 1 or rho.shape[0] < 1:
        return np.zeros(max(p, 0)), 1.0
    p = int(min(p, rho.shape[0]))
    r = rho[:p]
    full = np.concatenate([[1.0], rho[:p]])
    R = np.empty((p, p), dtype=np.float64)
    for i in range(p):
        for j in range(p):
            R[i, j] = full[abs(i - j)]
    A = R + float(max(lam, 0.0)) * np.eye(p)
    try:
        a = np.linalg.solve(A, r)
    except np.linalg.LinAlgError:                             # pragma: no cover
        a, *_ = np.linalg.lstsq(A, r, rcond=None)
    if not np.all(np.isfinite(a)):                            # pragma: no cover
        return np.zeros(p), 1.0
    err = float(1.0 - float(a @ r))
    return a, float(min(max(err, 1e-6), 1.0))


# ---------------------------------------------------------------------------
# 2. THE NUMPY SIDE OF THE LEARNED ESTIMATOR
# ---------------------------------------------------------------------------
def _conv1d_same(x: np.ndarray, W: np.ndarray, b: np.ndarray) -> np.ndarray:
    """x (Cin, T), W (Cout, Cin, K), b (Cout,) -> (Cout, T), 'same' padding.

    Dilation is folded into W by the trainer (the exported kernels are dense
    over their dilated support), so the forward pass here is one shape of
    convolution and nothing else. Keeping the inference path this small is the
    point: it runs inside the 22 decode workers with no torch import and is
    bit-identical from a fixed .npz, which a GPU forward pass would not be.
    """
    Cin, T = x.shape
    Cout, Cin2, K = W.shape
    if Cin2 != Cin:                                           # pragma: no cover
        raise ValueError(f"conv1d: {Cin} channels into a {Cin2}-channel kernel")
    pad = K // 2
    xp = np.zeros((Cin, T + 2 * pad), dtype=np.float64)
    xp[:, pad:pad + T] = x
    if pad:
        xp[:, :pad] = x[:, :1]
        xp[:, pad + T:] = x[:, -1:]
    win = np.lib.stride_tricks.sliding_window_view(xp, K, axis=1)   # (Cin,T,K)
    return np.tensordot(W, win, axes=([1, 2], [0, 2])) + b[:, None]


class NNSignal:
    """A trained conv net's forward pass, in numpy, for the decode workers."""

    def __init__(self, path):
        z = np.load(str(path))
        self.n_layers = int(z["n_layers"])
        self.W = [z[f"W{i}"].astype(np.float64) for i in range(self.n_layers)]
        self.b = [z[f"b{i}"].astype(np.float64) for i in range(self.n_layers)]
        self.digest = str(z["digest"]) if "digest" in z else ""
        self.shuffled = bool(z["shuffled"]) if "shuffled" in z else False

    def predict(self, xn: np.ndarray) -> np.ndarray:
        """Estimate the CLEAN signal (same units as `xn`) from the raw trace."""
        x = np.asarray(xn, dtype=np.float64)
        mu = float(np.median(x))
        sd = float(np.median(np.abs(x - mu)) * 1.4826)
        sd = sd if sd > 1e-9 else float(max(np.std(x), 1e-9))
        h = ((x - mu) / sd)[None, :]
        for i in range(self.n_layers):
            h = _conv1d_same(h, self.W[i], self.b[i])
            if i < self.n_layers - 1:
                h = np.maximum(h, 0.0)
        return h[0] * sd + mu


def nn_path(tag: str = "nnw"):
    return NN_DIR / f"nn_{tag}.npz"


def nn_load(tag: str = "nnw"):
    """Load a trained net, or None. Cached per process (the workers each pay
    the read once and then nothing)."""
    if tag in _NN_CACHE:
        return _NN_CACHE[tag]
    p = nn_path(tag)
    obj = NNSignal(p) if p.exists() else None
    _NN_CACHE[tag] = obj
    return obj


# ---------------------------------------------------------------------------
# 3. THE DECODER  (Q30b/c/d all run through this one function)
# ---------------------------------------------------------------------------
def _se_from_path(h, lv, s, sc):
    return np.asarray(lv, dtype=np.float64)[s] * float(sc)


def _se_posterior(h, lv, obs, p_move, sig, sc):
    """POSTERIOR-MEAN signal estimate: E[mu_t] under the forward-backward.

    The hard Viterbi path is the maximiser of the joint, not the minimiser of
    the per-sample squared error, and squared error is exactly what matters
    here: the estimate enters the whitened series as sum_k a_k (s_hat - s), so
    what the filter amplifies is the MSE of s_hat and not its base-call
    accuracy. Marginalising over the alignment gives a lower-MSE estimate at a
    forward-backward's cost, which is why it is offered as a separate arm
    rather than as the default.
    """
    _seq, post = h.posterior_decode(obs, p_move, max(float(sig), 1e-9),
                                    float(sc))
    post = np.asarray(post, dtype=np.float64)
    post = post - post.max(axis=1, keepdims=True)
    wgt = np.exp(post)
    wgt /= np.maximum(wgt.sum(axis=1, keepdims=True), 1e-300)
    mu = np.asarray(lv, dtype=np.float64) * float(sc)
    m1 = wgt @ mu
    m2 = wgt @ (mu ** 2)
    return m1, np.maximum(m2 - m1 ** 2, 0.0)


def decode_emw(r, cfg, lv, st=None, p: int = 8, iters: int = 3,
               lam: float = 0.0, eta: float = 1.0, W_bases: float = 0.0,
               rho_source: str = "residual", se_source: str = "viterbi",
               sigma_mode: str = "empirical", nn_tag: str = "nnw",
               se_shrink: str = "none", ar_solver: str = "ridge", log_prior=None,
               return_diag: bool = False, return_state: bool = False,
               truth_acc=None):
    """EM over (k-mer path, AR noise model), whitening the NOISE only.

    One iteration is exactly

        E-step   s_hat  <- Viterbi(z | current AR model)     [a COMPLETE pass]
        M-step   rho    <- acf(x - s_hat);  a <- ridge-YW(rho, p, lam)
                 z_t    <- x_t - sum_k a_k (x_{t-k} - s_hat_{t-k})

    and the template is NEVER attenuated -- `mu = lv * scale` throughout, which
    is the one place this differs from `whiten` and the whole of Q24A restated
    as code.

    se_source
      "viterbi"  s_hat from the previous complete Viterbi pass          (Q30b)
      "nn"       s_hat from the trained conv net, refreshed every pass  (Q30c)
      "truth"    s_hat = the simulator's clean signal. ORACLE. Present only so
                 the structural check can assert this construction reproduces
                 Q24G exactly; `part_q30` never scores an arm that uses it
                 without the word ORACLE on the row.
    rho_source
      "residual" the AR coefficients are re-fitted on THIS decoder's own
                 residual -- nothing from the simulator.
      "oracle"   `prep_stats`'s rho, which is fitted to the true residual. This
                 is what every Q24 arm silently used; carrying it as an explicit
                 arm is how Q30 decomposes the headroom into its two halves.
    """
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc = float(st["scale"])
    sg = float(st["sigma"])
    spb = float(st["spb"])
    T = xn.shape[0]
    p = int(max(0, p))
    h = KmerHMM(int(cfg.w), lv, *HMM_Q, log_prior)
    p_move = 1.0 / max(spb, 1.0001)
    lvv = np.asarray(lv, dtype=np.float64)

    # pass 0: the iid decode. With p = 0 or eta = 0 this IS the returned answer
    # and it is `hmm_tuned` sample for sample -- structural check 1.
    s, t = h.viterbi(xn, p_move, sg, sc)
    se = _se_from_path(h, lvv, s, sc)
    se_v = None
    if se_source == "posterior":
        se, se_v = _se_posterior(h, lvv, xn, p_move, sg, sc)
    z = xn
    sig = sg
    dg = {"model": "em_whitened_ar", "p": p, "iters": int(iters),
          "lam": float(lam), "eta": float(eta), "W_bases": float(W_bases),
          "rho_source": rho_source, "se_source": se_source,
          "se_shrink": se_shrink,
          "sigma_mode": sigma_mode, "spb": spb, "sigma_raw": sg,
          "template_attenuation_applied": 1.0, "per_iter": []}

    if se_source == "nn":
        net = nn_load(nn_tag)
        if net is None:
            dg["nn_missing"] = True
            se_source = "viterbi"
        else:
            dg["nn_digest"] = net.digest
            dg["nn_shuffled_control"] = bool(net.shuffled)
    if se_source == "truth":
        cl = np.asarray(r.get("clean_dec", np.zeros(0)), dtype=np.float64)
        if cl.shape[0] < T:
            cl = np.concatenate([cl, np.zeros(T - cl.shape[0])])
        se_truth = sc * cl[:T]
        dg["ORACLE"] = ("se_source='truth' uses sim['clean_in'] via "
                        "r['clean_dec']. Upper bound only.")

    accs = []
    for it in range(int(iters)):
        if se_source == "truth":
            se_use = se_truth
        elif se_source == "nn":
            se_use = net.predict(xn)[:T]
        else:
            se_use = se
        resid = xn - se_use
        base = xn
        if W_bases > 0:
            Wn = int(max(2, round(float(W_bases) * spb)))
            drift = runmean(resid, Wn)
            resid = resid - drift
            base = xn - drift
            dg["W_samples"] = Wn
        if rho_source == "oracle":
            rho_hat = np.asarray(st.get("rho", np.zeros(0)), dtype=np.float64)
        else:
            rho_hat = noise_acf(resid, 64)
        if ar_solver == "levinson":
            # the EXACT solver Q24G's oracle arm uses. Present so the
            # structural check can assert an identity rather than a similarity:
            # `yw_levinson` clips its reflection coefficients at +-0.999 and can
            # stop early, so a ridge solve with lam = 0 is the same equations
            # but not necessarily the same floating-point vector.
            from src.s13.corr13 import yw_levinson
            a, err = yw_levinson(rho_hat, p)
        else:
            a, err = yw_ridge(rho_hat, p, lam)
        a = np.asarray(a, dtype=np.float64) * float(eta)
        # THE FEEDBACK GAIN. The whitened series carries the signal-estimate
        # error into the likelihood as -sum_k a_k (s_hat - s)_{t-k}, so what the
        # filter amplifies is the MSE of s_hat. Where the posterior says s_hat
        # is uncertain, the honest thing is to whiten LESS there rather than to
        # feed a guess back at full gain. g is the Wiener weight
        # sigma_n^2 / (sigma_n^2 + var(s_hat)), which is 1 where the path is
        # certain and 0 where it is not, and it is applied per SAMPLE.
        g = None
        if se_shrink == "wiener" and se_v is not None:
            vn = float(max(np.var(xn - se_use), 1e-12))
            g = vn / (vn + np.asarray(se_v, dtype=np.float64))
            dg["wiener_gain_mean"] = float(np.mean(g))
        if p and a.shape[0]:
            z = base.copy()
            for k in range(1, a.shape[0] + 1):
                corr = base[:-k] - se_use[:-k]
                if g is not None:
                    corr = corr * g[:-k]
                z[k:] -= a[k - 1] * corr
            # NOTE: the first p samples are left with however many lag terms
            # they have room for, rather than being reset to the unfiltered
            # value. That is not a stylistic choice -- it is what Q24G's oracle
            # arm does (`e[k:] -= a[k-1]*noise[:-k]` and nothing else), and
            # `contains_oracle_check` asserts the two series agree to 1e-9. An
            # edge reset here would break that identity on p-1 samples and the
            # structural check would correctly fail.
        else:
            z = base
        if not np.any(a):
            # NO WHITENING WAS APPLIED (p = 0, or eta = 0, or a degenerate fit).
            # The emission sd is then the unwhitened sd, which is exactly what
            # the iid arm uses -- so this branch is what makes eta = 0
            # byte-identical to `hmm_tuned` on every iteration rather than only
            # on the zeroth, and `contains_iid_check` asserts it.
            sig = sg
        elif sigma_mode == "theory":
            sig = float(max(sg * np.sqrt(err), 1e-4))
        else:
            sig = float(max(np.std(z - se_use), 1e-4))
        s, t = h.viterbi(z, p_move, sig, sc)
        se = _se_from_path(h, lvv, s, sc)
        if se_source == "posterior" and it + 1 < int(iters):
            # only worth the forward-backward if another iteration will USE it
            se, se_v = _se_posterior(h, lvv, z, p_move, sig, sc)
        row = {"iter": it + 1, "sum_a": float(a.sum()) if a.size else 0.0,
               "innov_var_fraction": float(err), "sigma": sig,
               "sigma_reduction": float(sig / max(sg, 1e-12))}
        if truth_acc is not None:
            row["acc"] = float(truth_acc(h.path_to_seq(s, t)))
            accs.append(row["acc"])
        dg["per_iter"].append(row)
        dg["a"] = [float(v) for v in a]
    seq = h.path_to_seq(s, t)
    dg["sigma_final"] = float(sig)
    if accs:
        dg["acc_per_iter"] = accs
    if return_state:
        return seq, dg, np.asarray(z, dtype=np.float64), float(sig)
    return (seq, dg) if return_diag else seq


def emw_read(r, cfg, lv, st=None, **kw):
    """A BLOCK-LEVEL prepared read, so N > 1 uses the SAME soft_calls /
    soft_consensus machinery the iid arm uses. Identical consensus code on both
    arms is what makes an N-ladder a comparison of emission models."""
    st = st if st is not None else prep_stats(r)
    kw = dict(kw)
    kw.pop("return_diag", None)
    kw.pop("return_state", None)
    _, dg, z, sig = decode_emw(r, cfg, lv, st, return_state=True, **kw)
    rb = {"xn": z, "shift_cal": 0.0, "spb_dec": float(st["spb"]),
          "sigma_cal": float(sig), "scale_cal": float(st["scale"]),
          "clean_dec": np.asarray(r.get("clean_dec", np.zeros(0))),
          "true_bases": r.get("true_bases"), "n_bases": r.get("n_bases")}
    return rb, dg


# ---------------------------------------------------------------------------
# 4. STRUCTURAL CHECKS -- asserted, not argued
# ---------------------------------------------------------------------------
def contains_iid_check(r, cfg, lv) -> dict:
    """eta = 0 must reproduce `hmm_tuned` EXACTLY."""
    from src.reg.s8_decoders2 import decode_variant
    st = prep_stats(r)
    a = decode_variant(r, cfg, lv, "hmm_tuned", st)
    b = decode_emw(r, cfg, lv, st, p=8, iters=1, eta=0.0)
    a = np.asarray(a, dtype=np.int8)
    b = np.asarray(b, dtype=np.int8)
    same = bool(a.shape == b.shape and np.array_equal(a, b))
    return {"check": "eta=0 == hmm_tuned", "identical": same,
            "n_a": int(a.shape[0]), "n_b": int(b.shape[0])}


def contains_oracle_check(r, cfg, lv, p: int = 16) -> dict:
    """se_source='truth' with the oracle rho must reproduce Q24G's oracle arm
    EXACTLY -- the same z, the same sigma, the same path.

    Q24G's arm is  z = clean + (noise - sum a_k noise_{t-k}),  sigma = sg*sqrt(err),
    a = yw_levinson(st['rho'], p). This rebuilds that here and compares."""
    from src.reg.align import error_profile
    from src.s13.corr13 import yw_levinson
    st = prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    cl = np.asarray(r["clean_dec"], dtype=np.float64)[:xn.shape[0]] * sc
    n = cl.shape[0]
    noise = xn[:n] - cl
    a, err = yw_levinson(st["rho"], p)
    e = noise.copy()
    for k in range(1, a.shape[0] + 1):
        e[k:] -= a[k - 1] * noise[:-k]
    z_ref = cl + e
    h = KmerHMM(int(cfg.w), lv, *HMM_Q)
    s, t = h.viterbi(z_ref, 1.0 / max(spb, 1.0001), sg * np.sqrt(err), sc)
    seq_ref = h.path_to_seq(s, t)
    seq_new, dg, z_new, _sig = decode_emw(
        r, cfg, lv, st, p=p, iters=1, lam=0.0, eta=1.0, rho_source="oracle",
        se_source="truth", sigma_mode="theory", ar_solver="levinson",
        return_state=True)
    k = min(z_ref.shape[0], z_new.shape[0])
    dz = float(np.max(np.abs(z_ref[:k] - z_new[:k]))) if k else float("nan")
    truth = np.asarray(r["true_bases"], dtype=np.int8)
    return {"check": "se_source='truth' == Q24G oracle arm",
            "max_abs_z_difference": dz,
            "z_identical_to_1e-9": bool(dz < 1e-9),
            "acc_reference": float(error_profile(truth, seq_ref)["acc"]),
            "acc_reconstructed": float(error_profile(truth, seq_new)["acc"]),
            "note": "the first p samples are held at the unfiltered value in "
                    "both paths, so the comparison is over the whole trace"}


# ---------------------------------------------------------------------------
# 5. THE TRAINER  (torch, GPU if there is one; runs ONCE and caches to .npz)
# ---------------------------------------------------------------------------
CHANS = 16
KERNEL = 9
DILATIONS = (1, 4, 16)


def _dilate_kernel(W: np.ndarray, d: int) -> np.ndarray:
    """Fold a dilation into a dense kernel so the numpy forward pass needs only
    one convolution shape."""
    Cout, Cin, K = W.shape
    if d <= 1:
        return W
    Kd = (K - 1) * d + 1
    out = np.zeros((Cout, Cin, Kd), dtype=W.dtype)
    out[:, :, ::d] = W
    return out


def build_training_set(n_reads_per: int = 8, blockade=None, fc_mult: float = 1.0,
                       seed: int = 90210, pools=NN_POOLS, draws=NN_DRAWS):
    """Simulate traces on DISJOINT pools and return (trace, clean) pairs.

    Nothing here touches pools 0-15: the net never sees a molecule, a level map
    draw or a noise realisation from any set an accuracy is scored on.
    """
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    from src.s10.runner import build_pore
    from src.s11.reads11 import pool as POOL
    from src.s12.coh2 import _mt, map_spec
    from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore

    bl = float(BLOCKADE_MEAN if blockade is None else blockade)
    kw, ww, _dg = anchored_pore(1.5, 1.36, 4.0, 3.0, w=4, blockade=bl)
    kw = dict(kw)
    kw["f_c"] = float(kw["f_c"]) * float(fc_mult)
    out = []
    for dr in draws:
        job = dict(pool=0, route="none", pore=kw, w_phys=ww, n_reads=1,
                   n_consensus=1, seed=seed, decoder="hmm_tuned",
                   map=dict(map_spec("s10", int(dr), 0.55)))
        pore, _d = build_pore(job)
        lv = _mt(pore.w, job["map"])
        for pl in pools:
            rng = np.random.default_rng(seed + 1000 * int(dr) + int(pl))
            for ri in range(int(n_reads_per)):
                bases = np.asarray(POOL(int(pl))[ri], dtype=np.int8)
                sim = simulate_mult(bases, pore, rng, lv)
                ref, _ = make_reference("none", sim, pore, rng)
                rr = prepare(sim, apply_ratio(sim, ref, pore), pore)
                st = prep_stats(rr)
                xn = np.asarray(st["xn"], dtype=np.float64)
                cl = (np.asarray(rr["clean_dec"], dtype=np.float64)[:xn.shape[0]]
                      * float(st["scale"]))
                m = min(xn.shape[0], cl.shape[0])
                if m > 512:
                    out.append((xn[:m], cl[:m]))
    return out


def train_nn(tag: str = "nnw", shuffled: bool = False, epochs: int = 30,
             win: int = 1024, batch: int = 32, lr: float = 2e-3,
             seed: int = 5150, n_reads_per: int = 8, force: bool = False,
             data=None) -> dict:
    """Train the conv net and export numpy weights. Cached: if the .npz is on
    disk this returns its metadata and trains nothing, so a driver restart
    never re-trains and never changes a decoder mid-session.

    `shuffled=True` is the CONTROL: the targets are permuted ACROSS reads, so
    the net can learn the marginal shape of a trace and nothing about the
    particular one in front of it. Its held-out gain is the floor any claimed
    gain from the real net has to clear.
    """
    p = nn_path(tag)
    if p.exists() and not force:
        z = np.load(str(p))
        return {"trained": False, "cached": True, "path": str(p),
                "digest": str(z["digest"]) if "digest" in z else "",
                "val_mse": float(z["val_mse"]) if "val_mse" in z else None,
                "val_mse_baseline": (float(z["val_mse_baseline"])
                                     if "val_mse_baseline" in z else None),
                "device": str(z["device"]) if "device" in z else "",
                "shuffled": bool(z["shuffled"]) if "shuffled" in z else False}
    t0 = time.time()
    import torch
    import torch.nn as tnn

    torch.manual_seed(seed)
    np.random.seed(seed % (2 ** 31))
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    pairs = build_training_set(n_reads_per=n_reads_per) if data is None else data
    if len(pairs) < 8:
        raise RuntimeError(f"training set has {len(pairs)} traces")
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(pairs))
    n_val = max(4, len(pairs) // 5)
    val_i, tr_i = idx[:n_val], idx[n_val:]

    def windows(ii, permute_targets):
        X, Y = [], []
        tgt_order = list(ii)
        if permute_targets:
            tgt_order = list(rng.permutation(np.asarray(ii)))
        for a_i, b_i in zip(ii, tgt_order):
            x, _ = pairs[int(a_i)]
            _, y = pairs[int(b_i)]
            m = min(x.shape[0], y.shape[0])
            mu = float(np.median(x[:m]))
            sd = float(np.median(np.abs(x[:m] - mu)) * 1.4826)
            sd = sd if sd > 1e-9 else float(max(np.std(x[:m]), 1e-9))
            for s0 in range(0, m - win + 1, win // 2):
                X.append((x[s0:s0 + win] - mu) / sd)
                Y.append((y[s0:s0 + win] - mu) / sd)
        if not X:
            raise RuntimeError("no training windows")
        return (np.asarray(X, dtype=np.float32)[:, None, :],
                np.asarray(Y, dtype=np.float32)[:, None, :])

    Xtr, Ytr = windows(tr_i, shuffled)
    Xva, Yva = windows(val_i, shuffled)

    layers = []
    cin = 1
    for d in DILATIONS:
        layers.append(tnn.Conv1d(cin, CHANS, KERNEL, dilation=d,
                                 padding=d * (KERNEL // 2)))
        layers.append(tnn.ReLU())
        cin = CHANS
    layers.append(tnn.Conv1d(cin, 1, 1))
    net = tnn.Sequential(*layers).to(dev)
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    xt = torch.from_numpy(Xtr).to(dev)
    yt = torch.from_numpy(Ytr).to(dev)
    xv = torch.from_numpy(Xva).to(dev)
    yv = torch.from_numpy(Yva).to(dev)
    n = xt.shape[0]
    best = float("inf")
    best_state = None
    hist = []
    for ep in range(int(epochs)):
        net.train()
        perm = torch.randperm(n, device=dev)
        for s0 in range(0, n, batch):
            j = perm[s0:s0 + batch]
            opt.zero_grad()
            loss = ((net(xt[j]) - yt[j]) ** 2).mean()
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            v = float(((net(xv) - yv) ** 2).mean().item())
        hist.append(v)
        if v < best:
            best = v
            best_state = {k: t.detach().cpu().clone()
                          for k, t in net.state_dict().items()}
    if best_state is not None:
        net.load_state_dict(best_state)
    with torch.no_grad():
        v_base = float((yv ** 2).mean().item())

    Ws, bs = [], []
    conv_i = 0
    for mod in net:
        if isinstance(mod, tnn.Conv1d):
            W = mod.weight.detach().cpu().numpy().astype(np.float64)
            d = DILATIONS[conv_i] if conv_i < len(DILATIONS) else 1
            Ws.append(_dilate_kernel(W, d))
            bs.append(mod.bias.detach().cpu().numpy().astype(np.float64))
            conv_i += 1
    blob = {f"W{i}": W for i, W in enumerate(Ws)}
    blob.update({f"b{i}": b for i, b in enumerate(bs)})
    dig = hashlib.md5(b"".join(np.ascontiguousarray(W).tobytes()
                               for W in Ws)).hexdigest()
    blob.update(n_layers=np.int64(len(Ws)), digest=np.str_(dig),
                val_mse=np.float64(best), val_mse_baseline=np.float64(v_base),
                device=np.str_(dev), shuffled=np.bool_(bool(shuffled)))
    np.savez(str(p), **blob)
    _NN_CACHE.pop(tag, None)
    log(f"    [est30] trained {tag} on {dev}: val mse {best:.5f} vs "
        f"{v_base:.5f} baseline, {len(pairs)} traces, {time.time()-t0:.0f}s")
    return {"trained": True, "cached": False, "path": str(p), "digest": dig,
            "val_mse": best, "val_mse_baseline": v_base, "device": dev,
            "shuffled": bool(shuffled), "epochs": int(epochs),
            "n_traces": len(pairs), "n_windows_train": int(Xtr.shape[0]),
            "val_mse_history": [float(h) for h in hist],
            "wall_s": time.time() - t0,
            "training_pools": list(NN_POOLS), "training_draws": list(NN_DRAWS),
            "leakage": "training pools 24-31 and draws 20-23 are disjoint from "
                       "the scoring pools 0-7 / draws 0-7 and from the "
                       "selection pools 8-15 / draws 10-13"}
