"""PART 4b -- neural CTC basecaller (1D conv + BiGRU), trained on the GPU.

This is what Oxford Nanopore actually uses and what this project has never
tested. The point is that CTC never registers: it emits a per-frame
distribution over {blank, A, C, G, T} and the loss marginalises over EVERY
alignment of frames to bases. Nothing in it knows how many bases went past.

Training regime: a single "universal" net is trained across randomised
conditions (v_bases, f_sample, SNR, motion model), like a real basecaller that
ships one model for one chemistry. It is given the nominal samples-per-base as
a conditioning channel -- a real device knows its ADC rate and nominal
velocity -- but is NOT told the SNR or which motion model produced a read.
This makes it a conservative comparison: a net trained per operating point
would do at least as well.
"""
from __future__ import annotations

import time

import numpy as np

from .channel import ChannelConfig
from .common import CKPT, log, rng_for, SEED
from .evaluate import SPB_CAP, simulate_and_prepare
from .levels import level_table

BLANK = 0          # CTC blank; bases are 1..4
STRIDE = 2         # total temporal stride of the conv stack
MIN_SPB_NET = 4.0  # frames per base = spb/STRIDE, so keep spb >= 4


def prep_for_ctc(x, spb):
    """Resample so the net always sees at least MIN_SPB_NET samples per base.

    CTC cannot emit more labels than it has frames, so an under-sampled trace
    is sample-repeated up to the minimum. This adds no information -- it only
    gives the network enough output frames to place the labels.
    """
    x = np.asarray(x, dtype=np.float32)
    if spb >= MIN_SPB_NET or spb <= 0:
        return x, float(spb)
    rep = int(np.ceil(MIN_SPB_NET / max(spb, 1e-3)))
    return np.repeat(x, rep), float(spb * rep)


def _gen_one(args):
    (i, w, read_len, v_lo, v_hi, snr_lo, snr_hi, f_choices, motions,
     bases_pool) = args
    rng = np.random.default_rng(SEED + 100003 * i + 17)
    v = 10 ** rng.uniform(np.log10(v_lo), np.log10(v_hi))
    snr = 10 ** rng.uniform(np.log10(snr_lo), np.log10(snr_hi))
    f = float(f_choices[rng.integers(len(f_choices))])
    motion = motions[int(rng.integers(len(motions)))]
    bases = bases_pool[int(rng.integers(len(bases_pool)))]
    cfg = ChannelConfig(w=w, v_bases=float(v), f_sample=f, snr=float(snr),
                        motion=motion)
    lv = level_table(w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(bases, cfg, rng, lv)
    xn = r["xn"]
    scale = max(r["scale_cal"], 1e-3)
    x = (xn / scale).astype(np.float32)          # levels ~ unit scale
    spb_real = float(r["spb_dec"])
    x, spb = prep_for_ctc(x, spb_real)
    return x, spb, bases.astype(np.int8), spb_real


def build_dataset(n, w=4, read_len=200, v_lo=300.0, v_hi=3e4, snr_lo=2.0,
                  snr_hi=20.0, f_choices=(30e3,),
                  motions=("free", "braked", "ratchet"), n_workers=18,
                  tag="train", min_spb=1.5):
    """Simulate a training pool in parallel. Cached to disk.

    The net is trained on the DECODABLE regime (>= min_spb real samples per
    base, SNR >= snr_lo). Configurations with well under one sample per base
    carry no recoverable sequence, and training on them collapses the model
    onto the blank/prior solution -- the loss simply sits at ln(4) per base.
    Evaluation still covers the entire grid, including those regimes.
    """
    from multiprocessing import Pool
    from .grid import build_reads
    cache = CKPT / f"ctc_{tag}_{n}_{w}.npz"
    if cache.exists():
        d = np.load(cache, allow_pickle=True)
        return list(d["x"]), list(d["spb"]), list(d["y"])
    # a large pool of DISTINCT real sequences: with only a handful the net can
    # memorise the sequences instead of learning to read the signal
    pool_reads, _ = build_reads(2000, read_len, seed_tag=f"ctc_{tag}")
    args = [(i, w, read_len, v_lo, v_hi, snr_lo, snr_hi, list(f_choices),
             list(motions), pool_reads) for i in range(int(n * 1.6))]
    t0 = time.time()
    with Pool(n_workers) as p:
        out = p.map(_gen_one, args, chunksize=16)
    out = [o for o in out if o[3] >= min_spb][:n]      # filter on the REAL spb
    xs = [o[0] for o in out]; spbs = [o[1] for o in out]; ys = [o[2] for o in out]
    np.savez_compressed(cache, x=np.array(xs, dtype=object),
                        spb=np.array(spbs), y=np.array(ys, dtype=object))
    log(f"  built {n} {tag} traces in {time.time()-t0:.0f}s -> {cache.name}")
    return xs, spbs, ys


def _make_net(torch):
    nn = torch.nn

    class CTCNet(nn.Module):
        def __init__(self, hidden=128, layers=1):
            super().__init__()
            self.conv = nn.Sequential(
                nn.Conv1d(2, 48, 9, stride=1, padding=4), nn.SiLU(),
                nn.Conv1d(48, 80, 9, stride=STRIDE, padding=4), nn.SiLU(),
                nn.Conv1d(80, 96, 9, stride=1, padding=4), nn.SiLU(),
            )
            self.rnn = nn.GRU(96, hidden, num_layers=layers, bidirectional=True,
                              batch_first=True)
            self.head = nn.Linear(2 * hidden, 5)

        def forward(self, x, spb):
            # x: (B, T)  spb: (B,)
            c = torch.log10(torch.clamp(spb, 0.05, 1e4)).view(-1, 1, 1)
            c = c.expand(-1, 1, x.shape[1])
            h = torch.stack([x.unsqueeze(1).squeeze(1), c.squeeze(1)], dim=1)
            h = self.conv(h).transpose(1, 2)
            h, _ = self.rnn(h)
            return self.head(h)          # (B, T', 5) logits

    return CTCNet


def train_ctc(n_train=24000, n_val=1500, w=4, epochs=14, batch=128, lr=2e-3,
              hidden=160, device=None, tag="v1", read_len=120, amp=False):
    import torch
    dev = device or ("cuda" if torch.cuda.is_available() else "cpu")
    if dev == "cpu":
        raise SystemExit("CTC training requires the GPU (per session ground rules). "
                         "torch.cuda.is_available() is False -- STOPPING.")
    ckpt = CKPT / f"ctc_net_{tag}_w{w}.pt"
    xs, spbs, ys = build_dataset(n_train, w=w, read_len=read_len, tag=f"train{read_len}")
    vxs, vspbs, vys = build_dataset(n_val, w=w, read_len=read_len, tag=f"val{read_len}")
    Net = _make_net(torch)
    # 1 layer: the 2-layer bidirectional GRU triggers a cuDNN internal error
    # on this device (sm_120 / cuDNN with torch 2.11+cu128); 1 layer trains
    # stably and the depth is not what limits accuracy here.
    net = Net(hidden, layers=1).to(dev)
    if ckpt.exists():
        net.load_state_dict(torch.load(ckpt, map_location=dev))
        log(f"  loaded cached CTC net {ckpt.name}")
        return net, dev
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-5)
    ctc = torch.nn.CTCLoss(blank=BLANK, zero_infinity=True)
    order = np.argsort([len(x) for x in xs])          # length bucketing
    sched = torch.optim.lr_scheduler.OneCycleLR(
        opt, max_lr=lr, total_steps=epochs * (len(order) // batch + 1))
    scaler = torch.amp.GradScaler("cuda", enabled=amp)
    log(f"  training CTC net on {dev}: {n_train} traces, {epochs} epochs, "
        f"batch {batch}")
    for ep in range(epochs):
        net.train()
        perm = [order[i:i + batch] for i in range(0, len(order), batch)]
        rng = np.random.default_rng(SEED + ep)
        rng.shuffle(perm)
        tot, nb = 0.0, 0
        t0 = time.time()
        for idx in perm:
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
            with torch.autocast("cuda", dtype=torch.float16, enabled=amp):
                logits = net(Xt, St)
            # CTC loss in fp32 for numerical stability
            logp = torch.log_softmax(logits.float(), dim=2).transpose(0, 1)
            ilen = torch.tensor(
                [min(logp.shape[0], max(1, int(np.ceil(len(t) / STRIDE))))
                 for t in xb], dtype=torch.int32)
            loss = ctc(logp, tgt, ilen, tlen)
            opt.zero_grad(set_to_none=True)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            scaler.step(opt); scaler.update(); sched.step()
            tot += float(loss.detach().item()); nb += 1
        vl = _val_loss(net, vxs, vspbs, vys, dev, torch, ctc, batch)
        log(f"    epoch {ep+1:2d}/{epochs}  train {tot/max(nb,1):.4f}  "
            f"val {vl:.4f}  [{time.time()-t0:.0f}s]")
    torch.save(net.state_dict(), ckpt)
    return net, dev


def _val_loss(net, xs, spbs, ys, dev, torch, ctc, batch):
    net.eval()
    order = np.argsort([len(x) for x in xs])
    tot, nb = 0.0, 0
    with torch.no_grad():
        for i in range(0, len(order), batch):
            idx = order[i:i + batch]
            xb = [xs[j] for j in idx]
            L = max(len(x) for x in xb)
            X = np.zeros((len(idx), L), dtype=np.float32)
            for k, x in enumerate(xb):
                X[k, :len(x)] = x
            Xt = torch.from_numpy(X).to(dev)
            St = torch.tensor([spbs[j] for j in idx], dtype=torch.float32, device=dev)
            logp = torch.log_softmax(net(Xt, St), dim=2).transpose(0, 1)
            tgt = torch.from_numpy(
                np.concatenate([ys[j] for j in idx]).astype(np.int64) + 1).to(dev)
            tlen = torch.tensor([len(ys[j]) for j in idx], dtype=torch.int32)
            ilen = torch.tensor(
                [min(logp.shape[0], max(1, int(np.ceil(len(t) / STRIDE))))
                 for t in xb], dtype=torch.int32)
            tot += float(ctc(logp, tgt, ilen, tlen).item()); nb += 1
    return tot / max(nb, 1)


def ctc_logits(net, dev, traces, spbs, batch=48):
    """Return list of (T',5) log-prob arrays."""
    import torch
    net.eval()
    out = [None] * len(traces)
    order = np.argsort([len(t) for t in traces])
    with torch.no_grad():
        for i in range(0, len(order), batch):
            idx = order[i:i + batch]
            xb = [traces[j] for j in idx]
            L = max(len(x) for x in xb)
            X = np.zeros((len(idx), L), dtype=np.float32)
            for k, x in enumerate(xb):
                X[k, :len(x)] = x
            Xt = torch.from_numpy(X).to(dev)
            St = torch.tensor([spbs[j] for j in idx], dtype=torch.float32, device=dev)
            lp = torch.log_softmax(net(Xt, St), dim=2).cpu().numpy()
            for k, j in enumerate(idx):
                frames = max(1, int(np.ceil(len(traces[j]) / STRIDE)))
                out[j] = lp[k, :frames]
    return out


def greedy_decode(logp):
    """Standard CTC greedy: argmax per frame, collapse repeats, drop blanks."""
    a = logp.argmax(axis=1)
    out = []
    prev = -1
    for s in a:
        if s != prev and s != BLANK:
            out.append(int(s) - 1)
        prev = int(s)
    return np.array(out, dtype=np.int8)


def beam_decode(logp, lm=None, beam=16, lm_weight=0.6, order=5):
    """CTC prefix beam search, optionally with a Markov sequence prior (RO3).

    lm: (4**order, 4) array of log P(next | context) from real genomes.
    """
    from math import log
    NEG = -1e30

    def lse(a, b):
        if a < b:
            a, b = b, a
        if b <= NEG:
            return a
        return a + np.log1p(np.exp(b - a))

    beams = {(): (0.0, NEG, 0.0)}      # prefix -> (p_blank, p_nonblank, lm_score)
    n_ctx = 4 ** order if lm is not None else 0
    for t in range(logp.shape[0]):
        nxt = {}
        # prune to the most probable symbols for speed
        cand = np.argsort(logp[t])[::-1][:5]
        for pref, (pb, pnb, lms) in beams.items():
            ptot = lse(pb, pnb)
            for s in cand:
                p = float(logp[t, s])
                if s == BLANK:
                    e = nxt.get(pref, (NEG, NEG, lms))
                    nxt[pref] = (lse(e[0], ptot + p), e[1], lms)
                    continue
                c = int(s) - 1
                if pref and pref[-1] == c:
                    # repeat without blank extends the same symbol
                    e = nxt.get(pref, (NEG, NEG, lms))
                    nxt[pref] = (e[0], lse(e[1], pnb + p), lms)
                    npref = pref + (c,)
                    add = 0.0
                    if lm is not None:
                        ctx = 0
                        for b in pref[-order:]:
                            ctx = ctx * 4 + b
                        if len(pref) >= order:
                            add = lm_weight * float(lm[ctx % n_ctx, c])
                    e2 = nxt.get(npref, (NEG, NEG, lms + add))
                    nxt[npref] = (e2[0], lse(e2[1], pb + p), lms + add)
                else:
                    npref = pref + (c,)
                    add = 0.0
                    if lm is not None and len(pref) >= order:
                        ctx = 0
                        for b in pref[-order:]:
                            ctx = ctx * 4 + b
                        add = lm_weight * float(lm[ctx % n_ctx, c])
                    e2 = nxt.get(npref, (NEG, NEG, lms + add))
                    nxt[npref] = (e2[0], lse(e2[1], ptot + p), lms + add)
        scored = sorted(nxt.items(),
                        key=lambda kv: -(lse(kv[1][0], kv[1][1]) + kv[1][2]))
        beams = dict(scored[:beam])
    best = max(beams.items(), key=lambda kv: lse(kv[1][0], kv[1][1]) + kv[1][2])[0]
    return np.array(best, dtype=np.int8)
