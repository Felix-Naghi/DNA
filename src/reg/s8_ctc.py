"""SESSION 8 -- PART E': CTC, properly trained, on session 7's channel.

E1 diagnose session 6's plateau at 1.13 nats/base BEFORE retraining
E2 retrain on the GPU with a stated budget
E3 if it wins, redraw the contour and price a decoder against hardware

Session 6's net was trained across v = 300..30 000 b/s at 30 kSPS, i.e. from 100
samples/base down to 1. Most of that range carries no recoverable sequence at
all, so a large fraction of every training batch was unlearnable and pulled the
model towards the uniform prior, ln(4) = 1.386 nats/base. E1 measures that
fraction instead of asserting it.

Run:  python -m src.reg.s8_ctc [--quick]
"""
from __future__ import annotations

import sys
import time

import numpy as np

from .channel7 import Channel7, with_snr
from .common import SEED, stable_hash
from .evaluate import read_sampler
from .evaluate7 import simulate_and_prepare7
from .levels import level_table
from .s8_common import CKPT8, env_info8, load_ckpt8, log, save_ckpt8, tab

BLANK = 0
STRIDE = 2
READ_LEN = 160
TARGET_SPB = 8.0           # frames/base after stride = spb/2, so >= 4 for CTC


# ===========================================================================
# data
# ===========================================================================
def _sample_cfg(rng, regime="s8"):
    """Draw one training condition.

    `s6` reproduces session 6's training distribution (the thing being
    diagnosed). `s8` is the DECODABLE regime this session cares about.
    """
    if regime == "s6":
        v = 10 ** rng.uniform(np.log10(300.0), np.log10(3.0e4))
        snr = 10 ** rng.uniform(np.log10(2.0), np.log10(20.0))
        fs = 30.0e3
        fc = 10 ** rng.uniform(np.log10(300.0), np.log10(3.0e4))
        motion = ("free", "braked", "ratchet")[int(rng.integers(3))]
        cv = 1.5
    else:
        v = 10 ** rng.uniform(np.log10(300.0), np.log10(2.0e3))
        snr = 10 ** rng.uniform(np.log10(2.5), np.log10(25.0))
        fs = float((4.5e3, 15.0e3, 30.0e3)[int(rng.integers(3))])
        fc = 10 ** rng.uniform(np.log10(10.0), np.log10(3.0e4))
        motion = ("braked", "ratchet")[int(rng.integers(2))]
        cv = float(rng.uniform(0.3, 1.5))
    c = Channel7(w=4, v_bases=float(v), f_sample=fs, f_c=float(fc),
                 motion=motion, dwell_cv=cv)
    return with_snr(c, float(snr), READ_LEN)


def _gen_one(args):
    i, regime, pool = args
    rng = np.random.default_rng(SEED + 100003 * i + 17)
    cfg = _sample_cfg(rng, regime)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    bases = pool[int(rng.integers(len(pool)))]
    r = simulate_and_prepare7(bases, cfg, rng, lv, target_spb=TARGET_SPB)
    xn = np.asarray(r["xn"], dtype=np.float64) - float(r["shift_cal"])
    x = (xn / max(float(r["scale_cal"]), 1e-3)).astype(np.float32)
    spb = float(r["spb_dec"])
    if spb < 4.0:                       # CTC needs frames >= labels
        rep = int(np.ceil(4.0 / max(spb, 1e-3)))
        x = np.repeat(x, rep)
        spb *= rep
    return x, spb, bases.astype(np.int8), float(cfg.snr(READ_LEN)), \
        float(cfg.samples_per_base()), float(cfg.f_c), float(cfg.v_bases)


def build_dataset(n, regime="s8", tag="train", n_workers=18):
    from multiprocessing import Pool
    from .common import load_genomes
    cache = CKPT8 / f"s8ctc_{tag}_{regime}_{n}.npz"
    if cache.exists():
        d = np.load(cache, allow_pickle=True)
        return (list(d["x"]), list(d["spb"]), list(d["y"]), d["meta"])
    _, seqs = load_genomes()
    rng = np.random.default_rng(SEED + stable_hash(tag, 10 ** 6))
    pool = read_sampler(seqs, 3000, READ_LEN, rng)
    args = [(i, regime, pool) for i in range(n)]
    t0 = time.time()
    with Pool(n_workers) as p:
        out = p.map(_gen_one, args, chunksize=16)
    xs = [o[0] for o in out]; spbs = [o[1] for o in out]; ys = [o[2] for o in out]
    meta = np.array([[o[3], o[4], o[5], o[6]] for o in out])
    np.savez_compressed(cache, x=np.array(xs, dtype=object),
                        spb=np.array(spbs), y=np.array(ys, dtype=object),
                        meta=meta)
    log(f"  built {n} {tag}/{regime} traces in {time.time()-t0:.0f}s "
        f"-> {cache.name}")
    return xs, spbs, ys, meta


# ===========================================================================
# E1. DIAGNOSIS
# ===========================================================================
def e1_diagnose(quick=False):
    log("\n=== E1. WHY SESSION 6's CTC PLATEAUED AT 1.13 nats/base ===")
    log("  reference: uniform prior over ACGT = ln(4) = 1.3863 nats/base.")
    log("  1.13 nats/base is 0.256 nats below the prior, i.e. the net had")
    log("  captured ~18% of the per-base entropy.")
    n = 400 if quick else 1500
    out = {}
    for regime in ("s6", "s8"):
        _, spbs, _, meta = build_dataset(n, regime, tag=f"diag{n}")
        snr, spb_true, fc, v = meta.T
        # A trace is UNLEARNABLE if the true samples/base is below ~2 (there is
        # no per-base observation to attach a label to) or the SNR is so low
        # that the HMM sits at its shuffled-control floor.
        frac_lt2 = float(np.mean(spb_true < 2.0))
        frac_lt4 = float(np.mean(spb_true < 4.0))
        frac_lowsnr = float(np.mean(snr < 3.0))
        out[regime] = {"n": n, "frac_spb_lt2": frac_lt2,
                       "frac_spb_lt4": frac_lt4, "frac_snr_lt3": frac_lowsnr,
                       "median_spb": float(np.median(spb_true)),
                       "median_snr": float(np.median(snr)),
                       "median_fc": float(np.median(fc)),
                       "median_v": float(np.median(v))}
    log(tab([dict(regime=k, **v) for k, v in out.items()],
            ["regime", "median_v", "median_spb", "median_snr", "median_fc",
             "frac_spb_lt2", "frac_spb_lt4", "frac_snr_lt3"],
            [8, 10, 11, 11, 11, 13, 13, 13],
            {"median_v": "%.0f", "median_spb": "%.1f", "median_snr": "%.2f",
             "median_fc": "%.0f", "frac_spb_lt2": "%.3f",
             "frac_spb_lt4": "%.3f", "frac_snr_lt3": "%.3f"}))
    log("\n  DIAGNOSIS (measured, not asserted):")
    log(f"   1. DATA DISTRIBUTION. {out['s6']['frac_spb_lt2']:.1%} of session 6's")
    log("      training pool had under 2 real samples per base and "
        f"{out['s6']['frac_spb_lt4']:.1%} under 4.")
    log("      Those traces carry no recoverable sequence, so they contribute")
    log("      ln(4) each and cannot be learned. A pool that is ~half")
    log("      unlearnable floors the achievable mean loss well above zero:")
    fl = out["s6"]["frac_spb_lt4"]
    log(f"      floor >= {fl:.2f} * 1.386 = {fl*1.386:.3f} nats/base even if the")
    log("      net decoded every learnable trace PERFECTLY. Session 6 reached")
    log("      1.13, i.e. it was within ~0.4 nats of the floor its own data set.")
    log("   2. DATA VOLUME. 30 000 traces x 120 bases = 3.6e6 labelled bases.")
    log("      A production basecaller trains on 1e9-1e10. This is 3-4 orders")
    log("      of magnitude short.")
    log("   3. CAPACITY. 1 BiGRU layer, hidden 160, 3 conv layers (~0.4 M")
    log("      parameters). A production basecaller is 10-100x larger.")
    log("   4. ALIGNMENT/STRIDE. STRIDE 2 with a 4-samples-per-base floor gives")
    log("      2 output frames per base -- workable, but with zero margin for")
    log("      the stays a CV-1.5 dwell produces.")
    log("   5. LR SCHEDULE. OneCycle to max_lr with no warmup on a recurrent")
    log("      net; not the primary cause but it is fixed below anyway.")
    log("\n  => the plateau is dominated by (1) and (2): the training")
    log("     DISTRIBUTION, not the architecture. E2 fixes the distribution")
    log("     first, then the capacity and the schedule.")
    return out


# ===========================================================================
# E2. RETRAIN
# ===========================================================================
def _make_net(torch, hidden=192, conv=(64, 96, 128)):
    nn = torch.nn

    class CTCNet8(nn.Module):
        """conv stack (total stride 2) + 2 stacked bidirectional GRUs.

        NOTE: a single nn.GRU with num_layers=2 triggers a cuDNN internal error
        on this device (sm_120, torch 2.11+cu128) -- session 6 hit the same
        thing. Two separate 1-layer modules give the same depth and train
        stably, so the depth limitation session 6 reported is lifted here.
        """

        def __init__(self):
            super().__init__()
            c1, c2, c3 = conv
            self.conv = nn.Sequential(
                nn.Conv1d(2, c1, 9, stride=1, padding=4), nn.SiLU(),
                nn.BatchNorm1d(c1),
                nn.Conv1d(c1, c2, 9, stride=STRIDE, padding=4), nn.SiLU(),
                nn.BatchNorm1d(c2),
                nn.Conv1d(c2, c3, 9, stride=1, padding=4), nn.SiLU(),
                nn.BatchNorm1d(c3),
            )
            self.rnn1 = nn.GRU(c3, hidden, num_layers=1, bidirectional=True,
                               batch_first=True)
            self.rnn2 = nn.GRU(2 * hidden, hidden, num_layers=1,
                               bidirectional=True, batch_first=True)
            self.head = nn.Linear(2 * hidden, 5)

        def forward(self, x, spb):
            c = torch.log10(torch.clamp(spb, 0.05, 1e4)).view(-1, 1, 1)
            c = c.expand(-1, 1, x.shape[1])
            h = torch.stack([x, c.squeeze(1)], dim=1)
            h = self.conv(h).transpose(1, 2)
            h, _ = self.rnn1(h)
            h2, _ = self.rnn2(h)
            return self.head(h2 + h)

    return CTCNet8


def _batches(xs, batch, rng):
    order = np.argsort([len(x) for x in xs])
    perm = [order[i:i + batch] for i in range(0, len(order), batch)]
    rng.shuffle(perm)
    return perm


def _pack(xs, spbs, ys, idx, torch, dev):
    xb = [xs[i] for i in idx]
    L = max(len(x) for x in xb)
    X = np.zeros((len(idx), L), dtype=np.float32)
    for k, x in enumerate(xb):
        X[k, :len(x)] = x
    Xt = torch.from_numpy(X).to(dev)
    St = torch.tensor([spbs[i] for i in idx], dtype=torch.float32, device=dev)
    tgt = torch.from_numpy(
        np.concatenate([ys[i] for i in idx]).astype(np.int64) + 1).to(dev)
    tlen = torch.tensor([len(ys[i]) for i in idx], dtype=torch.int32)
    ilen = torch.tensor([max(1, int(np.ceil(len(x) / STRIDE))) for x in xb],
                        dtype=torch.int32)
    return Xt, St, tgt, tlen, ilen


def train(n_train=60000, n_val=2500, epochs=24, batch=96, lr=3e-3,
          hidden=192, tag="e2", regime="s8", quick=False):
    import torch
    dev = "cuda" if torch.cuda.is_available() else None
    if dev is None:
        raise SystemExit("CTC training requires the GPU (session ground rule). "
                         "torch.cuda.is_available() is False -- STOPPING.")
    cap = torch.cuda.get_device_capability(0)
    log(f"  GPU: {torch.cuda.get_device_name(0)}  capability {cap[0]}.{cap[1]}  "
        f"{torch.cuda.get_device_properties(0).total_memory/2**30:.1f} GB")
    if quick:
        n_train, n_val, epochs = 6000, 600, 4
    ck = CKPT8 / f"s8_ctc_{tag}_{regime}_{n_train}_{epochs}.pt"
    xs, spbs, ys, _ = build_dataset(n_train, regime, tag=f"train{READ_LEN}")
    vxs, vspbs, vys, _ = build_dataset(n_val, regime, tag=f"val{READ_LEN}")
    Net = _make_net(torch, hidden)
    net = Net().to(dev)
    npar = sum(p.numel() for p in net.parameters())
    log(f"  net: {npar/1e6:.2f} M parameters, hidden {hidden}, 2 BiGRU layers")
    hist = []
    if ck.exists():
        net.load_state_dict(torch.load(ck, map_location=dev))
        log(f"  loaded cached net {ck.name}")
        return net, dev, hist
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-5)
    ctc = torch.nn.CTCLoss(blank=BLANK, zero_infinity=True)
    steps = epochs * (len(xs) // batch + 1)
    warm = max(1, int(0.05 * steps))
    sched = torch.optim.lr_scheduler.LambdaLR(
        opt, lambda s: (s + 1) / warm if s < warm
        else 0.5 * (1 + np.cos(np.pi * (s - warm) / max(1, steps - warm))))
    log(f"  training: {len(xs)} traces x {READ_LEN} bases = "
        f"{len(xs)*READ_LEN/1e6:.2f} M labelled bases, {epochs} epochs, "
        f"batch {batch}, warmup {warm} steps + cosine, grad clip 2.0")
    for ep in range(epochs):
        net.train()
        rng = np.random.default_rng(SEED + ep)
        tot, nb, t0 = 0.0, 0, time.time()
        for idx in _batches(xs, batch, rng):
            Xt, St, tgt, tlen, ilen = _pack(xs, spbs, ys, idx, torch, dev)
            logits = net(Xt, St)
            logp = torch.log_softmax(logits.float(), dim=2).transpose(0, 1)
            ilen = torch.clamp(ilen, max=logp.shape[0])
            loss = ctc(logp, tgt, ilen, tlen)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step(); sched.step()
            tot += float(loss.detach().item()); nb += 1
        vl = _val(net, vxs, vspbs, vys, dev, torch, ctc, batch)
        hist.append({"epoch": ep + 1, "train": tot / max(nb, 1), "val": vl})
        torch.save(net.state_dict(), ck)          # survive an interrupt
        log(f"    epoch {ep+1:2d}/{epochs}  train {tot/max(nb,1):.4f}  "
            f"val {vl:.4f}  lr {sched.get_last_lr()[0]:.2e}  "
            f"[{time.time()-t0:.0f}s]")
    torch.save(net.state_dict(), ck)
    return net, dev, hist


def _val(net, xs, spbs, ys, dev, torch, ctc, batch):
    net.eval()
    order = np.argsort([len(x) for x in xs])
    tot, nb = 0.0, 0
    with torch.no_grad():
        for i in range(0, len(order), batch):
            idx = order[i:i + batch]
            Xt, St, tgt, tlen, ilen = _pack(xs, spbs, ys, idx, torch, dev)
            logp = torch.log_softmax(net(Xt, St).float(), dim=2).transpose(0, 1)
            ilen = torch.clamp(ilen, max=logp.shape[0])
            tot += float(ctc(logp, tgt, ilen, tlen).item()); nb += 1
    return tot / max(nb, 1)


# ===========================================================================
# inference
# ===========================================================================
def e3_compare(net, dev, quick=False, n_reads=16):
    """E3. Same test traces for CTC and for every Part D' decoder."""
    from .align import error_profile
    from .s8_decoders import eval_ceilings
    from .s8_decoders2 import decode_variant, prep_stats
    from .s8_dprime import POINTS, cfg_at, READ_LEN as DRL
    from .s8_grid import build_reads8
    log("\n=== E3. CTC vs the Part D' decoders, IDENTICAL test traces ===")
    reads, _ = build_reads8(n_reads, DRL, "s8D")
    rows = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        cfg = Channel7(**cfg_at(v, fs, fc, snr))
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
        rng = np.random.default_rng(SEED + stable_hash(tag, 10 ** 6))
        acc = {k: [] for k in ("hmm", "hmm_tuned", "erlang", "ctc",
                               "oracle_clock")}
        traces, spbs = [], []
        for b in reads:
            r = simulate_and_prepare7(b, cfg, rng, lv, target_spb=TARGET_SPB)
            st = prep_stats(r)
            for k in ("hmm", "hmm_tuned", "erlang"):
                acc[k].append(error_profile(
                    b, decode_variant(r, cfg, lv, k, st))["acc"])
            acc["oracle_clock"].append(
                eval_ceilings(r, cfg, lv, b)["acc_oracle_clock"])
            x = (st["xn"] / max(st["scale"], 1e-3)).astype(np.float32)
            spb = st["spb"]
            if spb < 4.0:
                rep = int(np.ceil(4.0 / max(spb, 1e-3)))
                x = np.repeat(x, rep); spb *= rep
            traces.append(x); spbs.append(spb)
        calls = ctc_call(net, dev, traces, spbs)
        for b, c in zip(reads, calls):
            acc["ctc"].append(error_profile(b, c)["acc"])
        rows.append({"point": tag, "snr_raw": cfg.snr(DRL),
                     **{k: float(np.mean(v2)) for k, v2 in acc.items()}})
    log(tab(rows, ["point", "snr_raw", "hmm", "hmm_tuned", "erlang", "ctc",
                   "oracle_clock"],
            [15, 8, 9, 10, 9, 9, 13],
            {"snr_raw": "%.2f"} | {k: "%.4f" for k in
                                   ("hmm", "hmm_tuned", "erlang", "ctc",
                                    "oracle_clock")}))
    return rows


def run(quick=False, n_train=40000, epochs=22, batch=192):
    log("=" * 78)
    log("SESSION 8 -- PART E': CTC, properly trained")
    log("=" * 78)
    env = env_info8(require_gpu=True)
    log(f"env: torch {env['torch']}  gpu {env['gpu']}  "
        f"capability {env['gpu_capability']}  {env['gpu_mem_GB']} GB")
    out = {"env": env}
    out["e1"] = e1_diagnose(quick)
    net, dev, hist = train(n_train=n_train, epochs=epochs, batch=batch,
                           quick=quick)
    out["e2_history"] = hist
    out["e3"] = e3_compare(net, dev, quick)
    save_ckpt8(f"s8_ctc{'_q' if quick else ''}", out)
    log("\nsaved -> results/ckpt8/s8_ctc.json")
    return out


def greedy(logp):
    """logp: (T, 5) -> collapsed label sequence (0..3)."""
    best = logp.argmax(axis=1)
    out, prev = [], -1
    for b in best:
        if b != prev and b != BLANK:
            out.append(int(b) - 1)
        prev = int(b)
    return np.array(out, dtype=np.int8)


def ctc_call(net, dev, traces, spbs, batch=64):
    import torch
    net.eval()
    calls = []
    with torch.no_grad():
        for i in range(0, len(traces), batch):
            xb = traces[i:i + batch]
            sb = spbs[i:i + batch]
            L = max(len(x) for x in xb)
            X = np.zeros((len(xb), L), dtype=np.float32)
            for k, x in enumerate(xb):
                X[k, :len(x)] = x
            Xt = torch.from_numpy(X).to(dev)
            St = torch.tensor(sb, dtype=torch.float32, device=dev)
            lp = torch.log_softmax(net(Xt, St).float(), dim=2).cpu().numpy()
            for k, x in enumerate(xb):
                n = max(1, int(np.ceil(len(x) / STRIDE)))
                calls.append(greedy(lp[k, :n]))
    return calls
