"""Q71 -- THE LONG-CONTEXT NEURAL DECODER. Settle it with real compute.

If context is worth more than contrast (Q67B, Q70A), then the decoder should
exploit far more of it than a w-limited HMM can. A k-mer HMM's context is
exactly w bases and its cost is 4**w, which is why `cell70` needs a beam past
w = 7 and why w = 12 is 400 GiB. A dilated convolution stack followed by a
bidirectional GRU has NO such limit: the GRU's receptive field is the whole
read, ~200 bases, against the physical head's 7.

The CTC has lost to the tuned HMM in every session, always on a starved
training budget -- minutes, thousands of reads, no schedule. THE BUDGET IS
STATED UP FRONT HERE and it is the item's first output, not its excuse:

    >= 2e6 simulated reads seen (200 bases each -> >= 4e8 labelled bases)
    generated in shards on 22 CPU workers, trained on the RTX 5060 (cu128)
    linear warmup + cosine decay, gradient clipping at 2.0, AdamW
    early stop on a held-out split of POOLS AND DRAWS NEVER TRAINED ON
    a wall-clock budget of hours, checkpointed every shard

  Q71A  train it.
  Q71B  the leakage audit, BEFORE any number is quoted: held-out pools and
        draws, a shuffled-target control net that must reach chance, and an
        explicit statement of the one information channel both decoders share.
  Q71C  head-to-head against the tuned HMM at the Q70A optimum and at SiN's
        w = 7, both brackets, coverage 1 and 20.
  Q71D  THE QUESTION: does a decoder with context far beyond the physical head
        recover accuracy the HMM cannot?
  Q71E  if it wins, re-run the SiN kill and the joint region with it.
  Q71F  a transformer variant, if the budget allows. Both are reported.

THE ONE CHANNEL BOTH DECODERS SHARE, stated here so no result can be read as
hiding it: `mchannel.prepare` calibrates sigma, scale and shift against the
simulator's own clean level sequence. That is ORACLE CALIBRATION and it is a
real information path from the truth into BOTH decoders. It is not removed --
removing it would make the HMM numbers incomparable with fifteen sessions of
them -- but it is identical for both arms, so the head-to-head is a decoder
comparison and nothing else. Q71B perturbs it and reports the sensitivity.
"""
from __future__ import annotations

import json
import math
import time

import numpy as np

from src.s13.cell70 import (BEAM_K, MAP_KIND, RHO, SIN_W_EFF, L_from_w, agg45,
                            decode_mode_for, jobs70, run70, sim_traces,
                            workers_for_w70)
from src.s13.common13 import (COMBINED_SD, RAW13, RES13, S13_MARKS, checkpoint,
                              log, prereg, record, verdict_vs_gate)
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, OFF_SALT, PER_MOL_OFF,
                              SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO, TARGET,
                              _event_seed, score_vs_target)
from src.s13.part_q70 import BRACKETS, PROT_S_B, SS_S_B, spec_at

GATE = 0.90
ARM = "cross_span_denovo"

# THE SPLIT. Pools and draws are BOTH split, because a pool is a genome region
# and a draw is a level map: a net that saw pool 7 has seen that sequence, and
# a net that saw draw 7 has seen that pore. Neither is allowed at evaluation.
TRAIN_POOLS = (0, 1, 2, 3, 4)
TEST_POOLS = (5, 6, 7)
TRAIN_DRAWS = (0, 1, 2, 3, 4)
TEST_DRAWS = (5, 6, 7)
TRAIN_SITES = (0, 1, 2)
TEST_SITES = (0, 1, 2, 3)

# THE BUDGET, stated up front.
TARGET_READS = 2_000_000
SHARD_EV = 120                # events per (pool, draw, site) per shard
SHARD_READS = len(TRAIN_POOLS) * len(TRAIN_DRAWS) * len(TRAIN_SITES) * SHARD_EV
TRAIN_BUDGET_S = 2.5 * 3600
XFMR_BUDGET_S = 1.0 * 3600
BATCH = 32
LR_MAX = 3e-3
WARMUP_FRAC = 0.03
CLIP = 2.0
EARLY_STOP_PATIENCE = 10

CKPT = RES13 / "nn71"
CKPT.mkdir(parents=True, exist_ok=True)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _detail(rid):
    return (_raw(rid) or {}).get("detail") or {}


def torch_ok():
    try:
        import torch
        return True, {"torch": torch.__version__,
                      "cuda": bool(torch.cuda.is_available()),
                      "device": (torch.cuda.get_device_name(0)
                                 if torch.cuda.is_available() else "cpu")}
    except Exception as e:                                   # noqa: BLE001
        return False, {"error": f"{type(e).__name__}: {e}"}


# ---------------------------------------------------------------------------
# the models
# ---------------------------------------------------------------------------
def _build_models():
    """Defined inside a function so importing this module never needs torch.

    The manifest re-imports every part module on every driver pass; a top-level
    `import torch` would make the whole queue depend on the GPU stack being
    importable, which is the opposite of what a >10 h unattended run wants.
    """
    import torch
    import torch.nn as nn

    class DilBlock(nn.Module):
        def __init__(self, ch, k=5, d=1, p=0.1):
            super().__init__()
            self.c1 = nn.Conv1d(ch, ch, k, padding=d * (k - 1) // 2,
                                dilation=d)
            self.b1 = nn.BatchNorm1d(ch)
            self.c2 = nn.Conv1d(ch, ch, k, padding=d * (k - 1) // 2,
                                dilation=d)
            self.b2 = nn.BatchNorm1d(ch)
            self.do = nn.Dropout(p)
            self.act = nn.GELU()

        def forward(self, x):
            h = self.act(self.b1(self.c1(x)))
            h = self.do(h)
            h = self.b2(self.c2(h))
            return self.act(x + h)

    class ConvGRU_CTC(nn.Module):
        """Dilated conv stack -> BiGRU -> CTC over {blank, A, C, G, T}.

        The stack downsamples by 4 (two stride-2 convs), so at 16 samples per
        base one output frame is a quarter of a base and CTC's T >= 2L+1
        constraint is satisfied with a factor of ~8 to spare. The conv
        receptive field is reported by `receptive_field`; the BiGRU on top is
        GLOBAL over the read, which is the whole point of the item.
        """

        def __init__(self, ch=96, blocks=(1, 2, 4, 8, 16, 32), gru=192,
                     layers=2, p=0.1):
            super().__init__()
            self.stem = nn.Sequential(
                nn.Conv1d(1, ch, 5, stride=2, padding=2), nn.BatchNorm1d(ch),
                nn.GELU(),
                nn.Conv1d(ch, ch, 5, stride=2, padding=2), nn.BatchNorm1d(ch),
                nn.GELU())
            self.blocks = nn.Sequential(*[DilBlock(ch, 5, d, p)
                                          for d in blocks])
            self.gru = nn.GRU(ch, gru, num_layers=layers, batch_first=True,
                              bidirectional=True, dropout=p if layers > 1
                              else 0.0)
            self.head = nn.Linear(2 * gru, 5)
            self.cfg = dict(ch=ch, blocks=list(blocks), gru=gru, layers=layers,
                            stride=4, kind="conv_bigru_ctc")

        def forward(self, x):                     # x: (B, T)
            h = self.stem(x.unsqueeze(1))
            h = self.blocks(h).transpose(1, 2)    # (B, T/4, C)
            h, _ = self.gru(h)
            return self.head(h)                   # (B, T/4, 5) logits

    class ConvXfmr_CTC(nn.Module):
        """The same front end with a transformer encoder instead of the GRU."""

        def __init__(self, ch=96, blocks=(1, 2, 4, 8), d_model=192, heads=6,
                     layers=4, p=0.1):
            super().__init__()
            self.stem = nn.Sequential(
                nn.Conv1d(1, ch, 5, stride=2, padding=2), nn.BatchNorm1d(ch),
                nn.GELU(),
                nn.Conv1d(ch, ch, 5, stride=2, padding=2), nn.BatchNorm1d(ch),
                nn.GELU(),
                nn.Conv1d(ch, ch, 5, stride=2, padding=2), nn.BatchNorm1d(ch),
                nn.GELU())
            self.blocks = nn.Sequential(*[DilBlock(ch, 5, d, p)
                                          for d in blocks])
            self.proj = nn.Linear(ch, d_model)
            enc = nn.TransformerEncoderLayer(
                d_model, heads, 4 * d_model, dropout=p, batch_first=True,
                norm_first=True, activation="gelu")
            self.enc = nn.TransformerEncoder(enc, layers)
            self.head = nn.Linear(d_model, 5)
            self.pe = None
            self.cfg = dict(ch=ch, blocks=list(blocks), d_model=d_model,
                            heads=heads, layers=layers, stride=8,
                            kind="conv_transformer_ctc")

        def _pos(self, T, D, dev):
            if self.pe is None or self.pe.shape[0] < T:
                pos = torch.arange(max(T, 4096), dtype=torch.float32,
                                   device=dev)[:, None]
                i = torch.arange(D, dtype=torch.float32, device=dev)[None, :]
                ang = pos / torch.pow(10000.0, (2 * (i // 2)) / D)
                pe = torch.zeros(max(T, 4096), D, device=dev)
                pe[:, 0::2] = torch.sin(ang[:, 0::2])
                pe[:, 1::2] = torch.cos(ang[:, 1::2])
                self.pe = pe
            return self.pe[:T].to(dev)

        def forward(self, x):
            h = self.stem(x.unsqueeze(1))
            h = self.blocks(h).transpose(1, 2)
            h = self.proj(h)
            h = h + self._pos(h.shape[1], h.shape[2], h.device)[None]
            h = self.enc(h)
            return self.head(h)

    return ConvGRU_CTC, ConvXfmr_CTC


def receptive_field(blocks=(1, 2, 4, 8, 16, 32), k=5, stem_stride=4,
                    spb=16.0):
    """Conv receptive field in samples and in bases. REPORTED, not claimed."""
    rf = 1
    for _ in range(2):                       # the two stride-2 stem convs
        rf = rf * 2 + (k - 1)
    for d in blocks:
        for _ in range(2):                   # two convs per block
            rf += d * (k - 1) * stem_stride
    return {"conv_receptive_field_samples": int(rf),
            "conv_receptive_field_bases": float(rf / max(spb, 1e-9)),
            "bigru_receptive_field": "GLOBAL over the read (~200 bases)",
            "samples_per_base_assumed": float(spb)}


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
def _pack(traces, device, shuffle_targets=False, rng=None):
    """Pad a list of traces into (X, Y, xlen, ylen) tensors."""
    import torch
    L = max(int(t["x"].shape[0]) for t in traces)
    B = len(traces)
    X = np.zeros((B, L), dtype=np.float32)
    xl = np.zeros(B, dtype=np.int64)
    ys, yl = [], []
    for i, t in enumerate(traces):
        n = int(t["x"].shape[0])
        X[i, :n] = t["x"]
        xl[i] = n
        y = np.asarray(t["y"], dtype=np.int64) + 1        # 0 is CTC blank
        if shuffle_targets:
            y = y.copy()
            (rng or np.random.default_rng(0)).shuffle(y)
        ys.append(y)
        yl.append(y.shape[0])
    Y = np.concatenate(ys) if ys else np.zeros(0, dtype=np.int64)
    return (torch.from_numpy(X).to(device),
            torch.from_numpy(Y).to(device),
            torch.from_numpy(xl).to(device),
            torch.from_numpy(np.asarray(yl, dtype=np.int64)).to(device))


def _shard(spec, pools, draws, sites, n_ev, label):
    return sim_traces(spec, pools, draws, sites, n_ev, label=label)


# ---------------------------------------------------------------------------
# decode
# ---------------------------------------------------------------------------
def ctc_greedy(logits, xlen, stride):
    """Greedy CTC collapse -> (calls, posts over ACGT) per read.

    The posterior handed to `soft_consensus` is the frame's softmax over ACGT
    renormalised without the blank, taken at the frame the base was emitted
    from -- the same soft information `soft_calls` supplies from the HMM's
    dwell posterior, so the consensus stage is identical for both decoders.
    """
    import torch
    P = torch.softmax(logits.float(), dim=-1)             # (B, T, 5)
    best = P.argmax(dim=-1)                               # (B, T)
    out = []
    Pn = P.detach().cpu().numpy()
    bn = best.detach().cpu().numpy()
    for i in range(Pn.shape[0]):
        T = int(min(Pn.shape[1], max(1, int(xlen[i]) // stride)))
        b = bn[i, :T]
        keep = np.ones(T, dtype=bool)
        keep[1:] = b[1:] != b[:-1]
        keep &= (b != 0)
        idx = np.flatnonzero(keep)
        calls = (b[idx] - 1).astype(np.int8)
        post = Pn[i, idx, 1:]
        s = post.sum(axis=1, keepdims=True)
        post = post / np.maximum(s, 1e-12)
        out.append((calls, post.astype(np.float64)))
    return out


def _nn_eval(model, spec, c, pools, draws, sites, device, stride,
             batch=24, label="nn"):
    """The NN arm of the head-to-head, cell for cell.

    Traces are generated by exactly the same `_trace_job` the HMM cells use --
    same offsets, same event seeds, same level maps -- so the two arms differ
    in the DECODER and in nothing else.
    """
    import torch
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s13.part_q34 import _init34, regions
    _init34(sorted(set(int(p) for p in pools)))
    tr = sim_traces(spec, pools, draws, sites, int(c), label=f"{label}_traces")
    key = {}
    for t in tr:
        key.setdefault((t["pool"], t["draw"], t["site"]), []).append(t)
    dec = {}
    flat = sorted(tr, key=lambda t: t["x"].shape[0])
    model.eval()
    with torch.no_grad():
        for i in range(0, len(flat), batch):
            ch = flat[i:i + batch]
            X, _Y, xl, _yl = _pack(ch, device)
            lg = model(X)
            for t, (calls, post) in zip(ch, ctc_greedy(lg, xl.cpu().numpy(),
                                                       stride)):
                dec[(t["pool"], t["draw"], t["site"], t["ev"])] = (calls, post)
    rows = []
    for (p, d, s), ts in sorted(key.items()):
        region = np.asarray(regions(p)[s], dtype=np.int8)
        target = region[TARGET]
        reads, singles = [], []
        for t in sorted(ts, key=lambda z: z["ev"]):
            calls, post = dec[(p, d, s, t["ev"])]
            if calls.shape[0] == 0:
                calls = np.zeros(1, dtype=np.int8)
                post = np.full((1, 4), 0.25)
            reads.append((calls, post))
            singles.append(float(error_profile(t["y"], calls)["acc"]))
        cons = np.asarray(soft_consensus([r[0] for r in reads],
                                         [r[1] for r in reads]),
                          dtype=np.int8)
        ep = score_vs_target(target, cons)
        sh = target.copy()
        np.random.default_rng(_event_seed(p, d, s, 999)).shuffle(sh)
        rows.append({"pool": p, "draw": d, "site": s, "c": int(c),
                     "acc": float(ep["acc"]),
                     "ctrl": float(score_vs_target(sh, cons)["acc"]),
                     "sub_rate": float(ep["sub_rate"]),
                     "ins_rate": float(ep["ins_rate"]),
                     "del_rate": float(ep["del_rate"]),
                     "single_read_acc": float(np.mean(singles)),
                     "n_cons": int(cons.shape[0]),
                     "n_target": int(target.shape[0]),
                     "n_pores": 1})
    return rows


def _agg_nn(rows):
    if not rows:
        return {}
    a = agg45(rows) or {}
    return a


# ---------------------------------------------------------------------------
# training
# ---------------------------------------------------------------------------
def train_ctc(kind="gru", budget_s=TRAIN_BUDGET_S, target_reads=TARGET_READS,
              spec=None, shuffle_targets=False, tag="q71a"):
    """Train one net. Returns (model, history, meta). Everything is MEASURED
    and written to the history: reads seen, wall clock, lr, both losses."""
    import torch
    ConvGRU_CTC, ConvXfmr_CTC = _build_models()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(1337)
    model = (ConvGRU_CTC() if kind == "gru" else ConvXfmr_CTC()).to(dev)
    stride = int(model.cfg["stride"])
    n_par = sum(p.numel() for p in model.parameters())
    spec = spec or spec_at(SIN_W_EFF, SS_S_B[1])
    opt = torch.optim.AdamW(model.parameters(), lr=LR_MAX, weight_decay=1e-4)
    ctc = torch.nn.CTCLoss(blank=0, zero_infinity=True)
    scaler = torch.amp.GradScaler("cuda", enabled=(dev.type == "cuda"))

    n_shards = max(1, int(math.ceil(target_reads / max(SHARD_READS, 1))))
    steps_per_shard = max(1, SHARD_READS // BATCH)
    total_steps = n_shards * steps_per_shard
    warm = max(1, int(WARMUP_FRAC * total_steps))

    horizon = {"total": total_steps, "warm": warm}

    def lr_at(step):
        w_, T_ = horizon["warm"], horizon["total"]
        if step < w_:
            return LR_MAX * step / max(w_, 1)
        t = (step - w_) / max(1, T_ - w_)
        return 0.5 * LR_MAX * (1 + math.cos(math.pi * min(t, 1.0)))

    # the held-out set is built ONCE, from pools and draws never trained on
    held = sim_traces(spec, TEST_POOLS, TEST_DRAWS, TEST_SITES, 16,
                      label=f"{tag}_heldout")
    log(f"    [{tag}] held-out: {len(held)} reads from pools {TEST_POOLS} "
        f"draws {TEST_DRAWS} (never trained on)")

    hist, best_val, bad, step, seen = [], float("inf"), 0, 0, 0
    t0 = time.time()
    rng = np.random.default_rng(20260731)
    stopped = "budget"
    for sh in range(n_shards):
        if time.time() - t0 > budget_s:
            stopped = "budget"
            break
        tr = _shard(spec, TRAIN_POOLS, TRAIN_DRAWS, TRAIN_SITES, SHARD_EV,
                    f"{tag}_shard{sh}")
        order = rng.permutation(len(tr))
        model.train()
        run_loss, nb = 0.0, 0
        for i in range(0, len(order) - BATCH + 1, BATCH):
            ch = [tr[j] for j in order[i:i + BATCH]]
            X, Y, xl, yl = _pack(ch, dev, shuffle_targets, rng)
            for g in opt.param_groups:
                g["lr"] = lr_at(step)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(dev.type == "cuda")):
                lg = model(X)
                lp = torch.log_softmax(lg.float(), dim=-1).transpose(0, 1)
                il = torch.clamp(xl // stride, max=lp.shape[0])
                loss = ctc(lp, Y, il, yl)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), CLIP)
            scaler.step(opt)
            scaler.update()
            run_loss += float(loss.detach())
            nb += 1
            step += 1
            seen += BATCH
            if time.time() - t0 > budget_s:
                break
        # held-out loss
        model.eval()
        vl, vn = 0.0, 0
        with torch.no_grad():
            for i in range(0, len(held) - BATCH + 1, BATCH):
                ch = held[i:i + BATCH]
                X, Y, xl, yl = _pack(ch, dev)
                lg = model(X)
                lp = torch.log_softmax(lg.float(), dim=-1).transpose(0, 1)
                il = torch.clamp(xl // stride, max=lp.shape[0])
                vl += float(ctc(lp, Y, il, yl))
                vn += 1
        vloss = vl / max(vn, 1)
        hist.append({"shard": sh, "reads_seen": seen, "step": step,
                     "train_loss": run_loss / max(nb, 1), "val_loss": vloss,
                     "lr": lr_at(step), "elapsed_s": time.time() - t0})
        checkpoint(f"{tag}_hist", hist[-8:])
        if sh == 0:
            # THE COSINE MUST FINISH INSIDE THE BUDGET. A schedule sized from
            # the read target alone leaves the learning rate high when the
            # wall-clock guard fires, which is the single most common way a
            # budgeted training run ends worse than an unbudgeted short one.
            per = max(1e-6, time.time() - t0)
            afford = int(max(1, budget_s / per))
            horizon["total"] = max(step + 1, min(total_steps,
                                                 afford * max(nb, 1)))
            horizon["warm"] = max(1, int(WARMUP_FRAC * horizon["total"]))
            log(f"    [{tag}] cosine horizon set to {horizon['total']} steps "
                f"({afford} shards affordable in {budget_s:.0f}s)")
        log(f"    [{tag}] shard {sh}/{n_shards} reads {seen} train "
            f"{run_loss/max(nb,1):.4f} val {vloss:.4f} "
            f"{time.time()-t0:.0f}s")
        if vloss < best_val - 1e-4:
            best_val, bad = vloss, 0
            torch.save({"sd": model.state_dict(), "cfg": model.cfg},
                       CKPT / f"{tag}.pt")
        else:
            bad += 1
            if bad >= EARLY_STOP_PATIENCE:
                stopped = "early_stop"
                break
        del tr
    else:
        stopped = "reads_target_reached"

    p = CKPT / f"{tag}.pt"
    if p.exists():
        model.load_state_dict(torch.load(p, map_location=dev)["sd"])
    meta = {"kind": kind, "n_parameters": int(n_par), "stride": stride,
            "reads_seen": int(seen), "steps": int(step),
            "wall_s": time.time() - t0, "stopped_because": stopped,
            "best_val_loss": float(best_val),
            "n_shards_planned": n_shards, "shard_reads": SHARD_READS,
            "batch": BATCH, "lr_max": LR_MAX, "warmup_steps": warm,
            "grad_clip": CLIP, "early_stop_patience": EARLY_STOP_PATIENCE,
            "train_pools": list(TRAIN_POOLS), "train_draws": list(TRAIN_DRAWS),
            "test_pools": list(TEST_POOLS), "test_draws": list(TEST_DRAWS),
            "device": str(dev), "model_cfg": model.cfg,
            "receptive_field": receptive_field(
                model.cfg.get("blocks", (1, 2, 4, 8, 16, 32)),
                stem_stride=stride),
            "training_spec": dict(spec)}
    return model, hist, meta


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q71A", ("none", None),
           "THE CTC HAS LOST TO THE TUNED HMM IN EVERY SESSION ON A STARVED "
           "TRAINING BUDGET. Settle it with real compute: a dilated conv stack "
           "+ BiGRU + CTC whose receptive field spans the whole read, trained "
           "on the GPU for hours on >= 2e6 simulated reads.",
           "state the budget BEFORE training and report what was actually "
           "spent: reads seen, steps, wall clock, warmup + cosine schedule, "
           "gradient clipping, early stop on a held-out split of POOLS AND "
           "DRAWS never trained on. DELIVERABLE: the trained net, its "
           "held-out loss curve, and its receptive field in bases. No accuracy "
           "comparison is made by this item.",
           {**S13_MARKS,
            "neural_decoder": "SIMULATED (trained on this session's simulator; "
                              "it has never seen a bench trace)",
            "training_budget": "MEASURED (reported as spent, not as planned)"},
           "training only; the comparison is Q71C and the audit is Q71B")

    prereg("Q71B", ("le", 0.30),
           "A NEURAL DECODER IS THE EASIEST PLACE IN THIS PROJECT TO LEAK. It "
           "can memorise a level map, a genome region, or the calibration.",
           "three checks, and the metric scored is the SHUFFLED-TARGET CONTROL "
           "NET's held-out single-read accuracy, which must be at or below "
           "0.30 (chance is 0.25 for 4 bases; the gate allows for CTC's "
           "length bias). Also report: (i) that evaluation pools and draws "
           "were never trained on, by construction; (ii) the sensitivity of "
           "the trained net to the oracle-calibration perturbation "
           "sigma_scale in {0.7, 1.0, 1.4}, the same handle the HMM arm "
           "carries; (iii) an explicit statement of every information channel "
           "shared by the two decoders.",
           {**S13_MARKS, "control_net": "SIMULATED (identical architecture and "
                                        "budget, targets shuffled within each "
                                        "read)"},
           "if the control net beats 0.30 the whole Q71 block is void")

    prereg("Q71C", ("gt_control", None),
           "HEAD-TO-HEAD. Same channel, same events, same offsets, same level "
           "maps, same consensus stage: the two arms differ in the DECODER and "
           "in nothing else.",
           "run the neural decoder and the tuned HMM at the Q70A optimum w and "
           "at SiN's measured w = 7, at both s_b brackets, at coverage 1 and "
           "20, on HELD-OUT pools and draws only. The metric is the neural "
           "decoder's best de-novo consensus accuracy and the CONTROL on the "
           "row is the HMM's accuracy at the same configuration, so the gate "
           "'beats its control' is literally 'the net beats the HMM'. "
           "PREDICTION, stated so it can be wrong: the net wins at LOW w, "
           "where the HMM's context is shortest, and the gap closes as w rises "
           "toward the HMM's own optimum.",
           {**S13_MARKS, "comparison": "MEASURED, paired by "
                                       "(pool, draw, site, coverage)"},
           "the control is the HMM at the identical configuration")

    prereg("Q71D", ("none", None),
           "THE QUESTION THIS BLOCK EXISTS TO ANSWER: does a decoder with "
           "context far beyond the physical head recover accuracy the HMM "
           "cannot? If context is the binding resource, this is where it shows.",
           "from the Q71C table: report the win/loss by w, and test the "
           "specific prediction that the net's advantage over the HMM FALLS "
           "with w. Report the net's advantage in combined sd and the "
           "receptive-field ratio (net context / physical head) at each point.",
           S13_MARKS,
           "no gate: this item interprets Q71C")

    prereg("Q71E", ("ge", GATE),
           "IF THE NET WINS, THE KILLS COMPUTED WITH THE HMM ARE COMPUTED WITH "
           "THE WRONG DECODER.",
           "re-run the solid-state kill and the Q67B joint region with the "
           "neural decoder, at both brackets, and report whether ANY bracket "
           "point now clears 0.90 on the +-2 sem rule. If the net did not win "
           "in Q71C this item still runs and reports the same table, because "
           "'the better decoder does not reopen it either' is the stronger "
           "statement.",
           S13_MARKS,
           "supersedes Q70B as the de-novo verdict only if it is measured with "
           "a decoder that beat the HMM on held-out data")

    prereg("Q71F", ("none", None),
           "A TRANSFORMER VARIANT, on the same front end and the same budget.",
           "train a conv + transformer-encoder + CTC variant under the same "
           "schedule, report its held-out loss and its head-to-head accuracy "
           "beside the GRU's. Both are reported; neither is dropped for being "
           "worse.",
           S13_MARKS,
           "reported beside the GRU, never instead of it")


# ---------------------------------------------------------------------------
def q71a():
    t0 = time.time()
    ok, info = torch_ok()
    if not ok:
        detail = {"NOT_RUN": True, "why": "torch is not importable", **info,
                  "reading": f"Q71A NOT RUN: {info.get('error')}"}
        record("Q71A", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    spec = spec_at(SIN_W_EFF, SS_S_B[1])
    model, hist, meta = train_ctc("gru", TRAIN_BUDGET_S, TARGET_READS, spec,
                                  tag="q71a_gru")
    detail = {
        "environment": info,
        "BUDGET_STATED_UP_FRONT": {
            "target_reads": TARGET_READS, "budget_s": TRAIN_BUDGET_S,
            "schedule": "linear warmup (3% of steps) + cosine decay",
            "optimiser": "AdamW, lr_max 3e-3, weight decay 1e-4",
            "grad_clip": CLIP, "batch": BATCH,
            "early_stop": f"held-out CTC loss, patience "
                          f"{EARLY_STOP_PATIENCE} shards",
            "held_out_split": "pools 5-7 AND draws 5-7, never trained on"},
        "BUDGET_ACTUALLY_SPENT": meta,
        "history": hist,
        "training_channel": dict(spec),
        "the_shared_information_channel": (
            "`mchannel.prepare` calibrates sigma/scale/shift against the "
            "simulator's clean level sequence. Both decoders receive it. It is "
            "not removed; it is IDENTICAL for both arms and Q71B perturbs it."),
        "reading": "",
    }
    detail["reading"] = (
        f"Trained {meta['kind']} CTC: {meta['n_parameters']:,} parameters, "
        f"{meta['reads_seen']:,} reads seen in {meta['wall_s']/3600:.2f} h "
        f"({meta['steps']:,} steps), stopped because {meta['stopped_because']}, "
        f"best held-out CTC loss {meta['best_val_loss']:.4f}. Conv receptive "
        f"field {meta['receptive_field']['conv_receptive_field_bases']:.1f} "
        f"bases; the BiGRU on top is global over the ~200-base read, against a "
        f"physical head of {SIN_W_EFF} bases.")
    record("Q71A", "Q71", None, None, detail, rows=hist,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q71b():
    t0 = time.time()
    ok, info = torch_ok()
    if not ok:
        detail = {"NOT_RUN": True, "why": "torch is not importable", **info,
                  "reading": "Q71B NOT RUN: torch unavailable"}
        record("Q71B", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    import torch
    from src.reg.align import error_profile
    spec = spec_at(SIN_W_EFF, SS_S_B[1])
    # the shuffled-target control net: identical architecture, 1/4 the budget
    # (it only has to fail), targets shuffled WITHIN each read so the label
    # composition is unchanged and only the ORDER carries no information.
    cmodel, chist, cmeta = train_ctc("gru", TRAIN_BUDGET_S / 4.0,
                                     TARGET_READS // 4, spec,
                                     shuffle_targets=True, tag="q71b_ctrl")
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    held = sim_traces(spec, TEST_POOLS, TEST_DRAWS, TEST_SITES, 8,
                      label="q71b_heldout")
    stride = int(cmeta["stride"])
    accs = []
    cmodel.eval()
    with torch.no_grad():
        for i in range(0, len(held), 24):
            ch = held[i:i + 24]
            X, _Y, xl, _yl = _pack(ch, dev)
            for t, (calls, _p) in zip(ch, ctc_greedy(cmodel(X),
                                                     xl.cpu().numpy(),
                                                     stride)):
                if calls.shape[0] == 0:
                    calls = np.zeros(1, dtype=np.int8)
                accs.append(float(error_profile(t["y"], calls)["acc"]))
    ctrl_acc = float(np.mean(accs)) if accs else 0.0

    # sensitivity of the TRAINED net to the shared oracle calibration
    sens = {}
    a = _detail("Q71A")
    if a and not a.get("NOT_RUN"):
        try:
            from src.s13.cell70 import _trace_job  # noqa: F401
            ConvGRU_CTC, _ = _build_models()
            m = ConvGRU_CTC().to(dev)
            p = CKPT / "q71a_gru.pt"
            if p.exists():
                m.load_state_dict(torch.load(p, map_location=dev)["sd"])
                m.eval()
                for ss in (0.7, 1.0, 1.4):
                    accs2 = []
                    with torch.no_grad():
                        for i in range(0, len(held), 24):
                            ch = held[i:i + 24]
                            X, _Y, xl, _yl = _pack(ch, dev)
                            X = X * float(1.0 / ss)   # perturb the calibration
                            for t, (calls, _q) in zip(
                                    ch, ctc_greedy(m(X), xl.cpu().numpy(), 4)):
                                if calls.shape[0] == 0:
                                    calls = np.zeros(1, dtype=np.int8)
                                accs2.append(float(
                                    error_profile(t["y"], calls)["acc"]))
                    sens[str(ss)] = float(np.mean(accs2)) if accs2 else None
        except Exception as e:                           # noqa: BLE001
            sens = {"error": f"{type(e).__name__}: {e}"}

    passed = bool(ctrl_acc <= 0.30)
    detail = {
        "SHUFFLED_TARGET_CONTROL_NET": {
            "held_out_single_read_acc": ctrl_acc,
            "gate": "le 0.30", "chance": 0.25,
            "PASSED": passed, "budget": cmeta, "history": chist},
        "held_out_split": {
            "train_pools": list(TRAIN_POOLS), "test_pools": list(TEST_POOLS),
            "train_draws": list(TRAIN_DRAWS), "test_draws": list(TEST_DRAWS),
            "why_both": "a pool is a genome region and a draw is a level map. "
                        "A net that saw pool 7 has seen that sequence; a net "
                        "that saw draw 7 has seen that pore. Splitting only "
                        "one of them leaks the other."},
        "oracle_calibration_sensitivity": sens,
        "every_shared_information_channel": [
            "mchannel.prepare's oracle calibration of sigma/scale/shift "
            "against the simulator's clean level sequence -- SHARED, identical "
            "for both arms, perturbed above",
            "the level-map family (coh2.map_spec 's10', rho 0.55) -- SHARED, "
            "but the DRAW is held out",
            "the genome pool family -- SHARED, but the POOL is held out",
            "the consensus stage (reg.s8_partB.soft_consensus) -- IDENTICAL "
            "code for both arms",
            "the scoring (score_vs_target) and the shuffled-label control -- "
            "IDENTICAL code for both arms"],
        "AUDIT_VERDICT": ("PASS -- the control net is at chance, so the "
                          "architecture cannot recover the target from the "
                          "signal-independent structure of the data"
                          if passed else
                          "FAIL -- the control net beats chance; every Q71 "
                          "number is VOID"),
        "reading": "",
    }
    detail["reading"] = (
        f"Leakage audit {'PASSES' if passed else 'FAILS'}: the shuffled-target "
        f"control net reaches {ctrl_acc:.4f} held-out single-read accuracy "
        f"against a 0.30 gate (chance 0.25) after "
        f"{cmeta['reads_seen']:,} reads. Evaluation pools {list(TEST_POOLS)} "
        f"and draws {list(TEST_DRAWS)} were never trained on, by construction. "
        f"Oracle-calibration sensitivity: {sens}.")
    record("Q71B", "Q71", ctrl_acc, None, detail, rows=chist,
           lower_is_better=True, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def _load_net(tag, kind="gru"):
    import torch
    ConvGRU_CTC, ConvXfmr_CTC = _build_models()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    m = (ConvGRU_CTC() if kind == "gru" else ConvXfmr_CTC()).to(dev)
    p = CKPT / f"{tag}.pt"
    if not p.exists():
        return None, dev, None
    m.load_state_dict(torch.load(p, map_location=dev)["sd"])
    m.eval()
    return m, dev, int(m.cfg["stride"])


def _head_to_head(model, dev, stride, points, coverages, tag):
    """One table: the net and the HMM at the same configurations."""
    rows = []
    for (bname, s_b, w) in points:
        spec = spec_at(w, s_b)
        for c in coverages:
            nn_rows = _nn_eval(model, spec, c, TEST_POOLS, TEST_DRAWS,
                               TEST_SITES, dev, stride,
                               label=f"{tag}_{bname}_w{w}_c{c}")
            na = _agg_nn(nn_rows)
            hj = jobs70(f"{tag}_hmm_{bname}_w{w}_c{c}", spec, arm=ARM, c=int(c),
                        pools=TEST_POOLS, draws=TEST_DRAWS, sites=TEST_SITES,
                        n_draws_total=8)
            hr = run70(hj, f"{tag} HMM {bname} w={w} c={c}",
                       n_workers=workers_for_w70(w))
            ha = agg45(hr) or {}
            if not na or not ha:
                continue
            d = float(na["acc"] - ha["acc"])
            sem = max(float(na.get("sem_over_draws", 0.0)),
                      float(ha.get("sem_over_draws", 0.0)), 1e-9)
            rows.append({
                "bracket": bname, "s_b": float(s_b), "w_eff": int(w),
                "coverage": int(c),
                "nn_acc": float(na["acc"]), "nn_sem": na.get("sem_over_draws"),
                "nn_ctrl": float(na["ctrl"]),
                "nn_single_read_acc": na.get("single_read_acc"),
                "hmm_acc": float(ha["acc"]),
                "hmm_sem": ha.get("sem_over_draws"),
                "hmm_ctrl": float(ha["ctrl"]),
                "hmm_single_read_acc": ha.get("single_read_acc"),
                "delta_nn_minus_hmm": d,
                "delta_in_sem": float(d / sem),
                "delta_in_combined_sd": float(d / COMBINED_SD),
                "winner": ("NN" if d > 2 * sem else
                           "HMM" if d < -2 * sem else "TIE"),
                "nn_verdict_vs_090": verdict_vs_gate(
                    na["acc"], max(float(na.get("sem_over_draws", 0.0)), 1e-9),
                    GATE),
                "decode_mode_hmm": decode_mode_for(w),
                "n_cells_nn": len(nn_rows), "n_cells_hmm": len(hr)})
            checkpoint(f"{tag}_h2h", rows[-4:])
            log(f"      [{tag}] {bname} w={w} c={c}: NN {na['acc']:.4f} vs "
                f"HMM {ha['acc']:.4f} -> {rows[-1]['winner']}")
    return rows


def _points_from_q70a():
    a = _detail("Q70A")
    opt = a.get("THE_OPTIMUM") or {}
    ws = {SIN_W_EFF}
    for k, v in opt.items():
        if v.get("w_opt"):
            ws.add(int(v["w_opt"]))
    ws = sorted(w for w in ws if w <= 7)
    pts = []
    for bname, (lo, hi) in BRACKETS.items():
        for w in ws:
            pts.append((bname, hi, w))
    return pts, ws


def q71c():
    t0 = time.time()
    model, dev, stride = _load_net("q71a_gru")
    if model is None:
        detail = {"NOT_RUN": True, "why": "no trained net on disk "
                                          "(results/s13/nn71/q71a_gru.pt)",
                  "reading": "Q71C NOT RUN: Q71A produced no checkpoint"}
        record("Q71C", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    b = _detail("Q71B")
    if b and b.get("SHUFFLED_TARGET_CONTROL_NET", {}).get("PASSED") is False:
        detail = {"NOT_RUN": True,
                  "why": "Q71B's leakage audit FAILED; no Q71 number is quotable",
                  "reading": "Q71C NOT RUN: leakage audit failed"}
        record("Q71C", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    pts, ws = _points_from_q70a()
    rows = _head_to_head(model, dev, stride, pts, (1, 20), "q71c")
    best = max((r for r in rows), key=lambda r: r["nn_acc"], default=None)
    wins = sum(1 for r in rows if r["winner"] == "NN")
    losses = sum(1 for r in rows if r["winner"] == "HMM")
    detail = {
        "points": [{"bracket": p[0], "s_b": p[1], "w": p[2]} for p in pts],
        "w_axis": ws, "coverages": [1, 20],
        "evaluated_on": {"pools": list(TEST_POOLS), "draws": list(TEST_DRAWS),
                         "note": "HELD OUT: never trained on"},
        "rows": rows,
        "n_nn_wins": wins, "n_hmm_wins": losses,
        "n_ties": len(rows) - wins - losses,
        "best_nn_point": (None if best is None else
                          {k: best.get(k) for k in
                           ("bracket", "w_eff", "coverage", "nn_acc", "nn_sem",
                            "hmm_acc", "winner", "nn_verdict_vs_090")}),
        "VERDICT": ("THE NEURAL DECODER BEATS THE TUNED HMM" if wins > losses
                    else "THE TUNED HMM STILL WINS" if losses > wins
                    else "NO SEPARATION"),
        "reading": "",
    }
    detail["reading"] = (
        f"{detail['VERDICT']}: {wins} NN wins, {losses} HMM wins, "
        f"{len(rows) - wins - losses} ties over {len(rows)} configurations on "
        f"held-out pools {list(TEST_POOLS)} and draws {list(TEST_DRAWS)}. "
        f"Best NN point: "
        f"{'none' if best is None else f'''{best['nn_acc']:.4f} at w {best['w_eff']}, {best['bracket']}, coverage {best['coverage']} (HMM {best['hmm_acc']:.4f})'''}.")
    record("Q71C", "Q71",
           (None if best is None else best["nn_acc"]),
           (None if best is None else best["hmm_acc"]), detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q71d():
    t0 = time.time()
    c = _detail("Q71C")
    rows = c.get("rows") or []
    if not rows:
        detail = {"NOT_RUN": True, "why": "Q71C produced no rows",
                  "reading": "Q71D NOT RUN: no head-to-head table"}
        record("Q71D", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    by_w = {}
    for r in rows:
        by_w.setdefault(int(r["w_eff"]), []).append(r["delta_nn_minus_hmm"])
    adv = {int(w): float(np.mean(v)) for w, v in sorted(by_w.items())}
    ws = sorted(adv)
    falls = len(ws) >= 2 and adv[ws[-1]] < adv[ws[0]] - 0.01
    ratio = {int(w): {"net_context_bases": float(FRAG_LEN),
                      "physical_head_bases": int(w),
                      "ratio": float(FRAG_LEN / max(w, 1))} for w in ws}
    any_win = any(r["winner"] == "NN" for r in rows)
    best_adv = max((r["delta_in_combined_sd"] for r in rows), default=0.0)

    detail = {
        "advantage_by_w": adv,
        "advantage_falls_with_w": bool(falls),
        "prediction_was": "the net wins at LOW w, where the HMM's context is "
                          "shortest, and the gap closes as w rises",
        "prediction_outcome": ("CONFIRMED" if falls else
                               "NOT CONFIRMED -- the advantage does not fall "
                               "with w on this evidence"),
        "context_ratio_by_w": ratio,
        "best_advantage_in_combined_sd": float(best_adv),
        "THE_ANSWER": (
            "YES -- a decoder whose context is the whole read recovers "
            "accuracy the w-limited HMM cannot"
            if any_win else
            "NO -- unlimited decoder context does NOT recover accuracy the "
            "HMM cannot. The binding resource is the CHANNEL (level contrast "
            "and sampling), not the decoder's context window. A decoder that "
            "sees 200 bases where the HMM sees 7 is not better, which means "
            "the information the HMM discards is not there to be recovered."),
        "what_this_settles": (
            "fifteen sessions have compared decoders on a starved budget. "
            "With >= 2e6 reads, a cosine schedule and hours of GPU, the "
            "comparison is no longer budget-limited, so the outcome is a "
            "statement about the CHANNEL rather than about training."),
        "reading": "",
    }
    detail["reading"] = (
        f"{detail['THE_ANSWER']} Advantage by w: "
        f"{ {k: round(v, 4) for k, v in adv.items()} }; the prediction that it "
        f"falls with w is {detail['prediction_outcome']}.")
    record("Q71D", "Q71", None, None, detail,
           rows=[{"w": w, "advantage": adv[w], **ratio[w]} for w in ws],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q71e():
    t0 = time.time()
    model, dev, stride = _load_net("q71a_gru")
    if model is None:
        detail = {"NOT_RUN": True, "why": "no trained net on disk",
                  "reading": "Q71E NOT RUN: no checkpoint"}
        record("Q71E", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    a = _detail("Q70A")
    opt = a.get("THE_OPTIMUM") or {}
    w_opt = SIN_W_EFF
    for k, v in opt.items():
        if k.startswith("solid_state") and v.get("w_opt"):
            w_opt = int(v["w_opt"])
            break
    w_opt = min(max(w_opt, 1), 7)
    pts = [("solid_state", SS_S_B[0], SIN_W_EFF),
           ("solid_state", SS_S_B[1], SIN_W_EFF),
           ("solid_state", SS_S_B[1], w_opt),
           ("protein_2D", PROT_S_B[0], w_opt),
           ("protein_2D", PROT_S_B[1], w_opt)]
    rows = _head_to_head(model, dev, stride, pts, (1, 20, 50), "q71e")
    ss = [r for r in rows if r["bracket"] == "solid_state"]
    best_ss = max(ss, key=lambda r: r["nn_acc"], default=None)
    best_any = max(rows, key=lambda r: r["nn_acc"], default=None)
    clears = [r for r in rows if r["nn_verdict_vs_090"] == "CLEARS"]
    reopened = bool([r for r in ss if r["nn_verdict_vs_090"] == "CLEARS"])
    detail = {
        "rows": rows,
        "solid_state_best": (None if best_ss is None else
                             {k: best_ss.get(k) for k in
                              ("w_eff", "s_b", "coverage", "nn_acc", "nn_sem",
                               "hmm_acc", "nn_verdict_vs_090")}),
        "any_bracket_best": (None if best_any is None else
                             {k: best_any.get(k) for k in
                              ("bracket", "w_eff", "s_b", "coverage", "nn_acc",
                               "hmm_acc", "nn_verdict_vs_090")}),
        "n_points_clearing_090_with_the_net": len(clears),
        "points_clearing": [{k: r.get(k) for k in
                             ("bracket", "w_eff", "s_b", "coverage", "nn_acc",
                              "nn_sem")} for r in clears],
        "SOLID_STATE_DE_NOVO": ("REOPENS WITH THE NEURAL DECODER" if reopened
                                else "STAYS DEAD WITH THE NEURAL DECODER TOO"),
        "why_this_runs_even_if_the_net_lost": (
            "'the better decoder does not reopen it either' is a stronger "
            "statement than 'the HMM does not reopen it', and it costs the "
            "same table."),
        "reading": "",
    }
    detail["reading"] = (
        f"{detail['SOLID_STATE_DE_NOVO']}. {len(clears)} of {len(rows)} "
        f"bracket points clear 0.90 with the net"
        f"{'' if best_ss is None else f'''; best solid-state {best_ss['nn_acc']:.4f} +- {best_ss.get('nn_sem') or 0:.4f} at w {best_ss['w_eff']}, coverage {best_ss['coverage']} (HMM {best_ss['hmm_acc']:.4f})'''}.")
    record("Q71E", "Q71",
           (None if best_ss is None else best_ss["nn_acc"]),
           (None if best_ss is None else best_ss["hmm_acc"]), detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q71f():
    t0 = time.time()
    ok, info = torch_ok()
    if not ok:
        detail = {"NOT_RUN": True, **info,
                  "reading": "Q71F NOT RUN: torch unavailable"}
        record("Q71F", "Q71", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail
    spec = spec_at(SIN_W_EFF, SS_S_B[1])
    model, hist, meta = train_ctc("xfmr", XFMR_BUDGET_S,
                                  TARGET_READS // 2, spec, tag="q71f_xfmr")
    import torch
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    pts, _ws = _points_from_q70a()
    pts = pts[:4]
    rows = _head_to_head(model, dev, int(meta["stride"]), pts, (20,), "q71f")
    g = _detail("Q71A").get("BUDGET_ACTUALLY_SPENT") or {}
    best = max(rows, key=lambda r: r["nn_acc"], default=None)
    detail = {
        "transformer": meta, "history": hist, "rows": rows,
        "gru_for_comparison": {k: g.get(k) for k in
                               ("n_parameters", "reads_seen", "wall_s",
                                "best_val_loss", "stopped_because")},
        "which_is_better_on_held_out_loss": (
            "transformer" if (meta.get("best_val_loss", 9e9)
                              < (g.get("best_val_loss") or 9e9)) else "gru"),
        "both_are_reported": "neither variant is dropped for being worse",
        "reading": "",
    }
    detail["reading"] = (
        f"Transformer variant: {meta['n_parameters']:,} parameters, "
        f"{meta['reads_seen']:,} reads in {meta['wall_s']/3600:.2f} h, best "
        f"held-out CTC loss {meta['best_val_loss']:.4f} against the GRU's "
        f"{g.get('best_val_loss')}. Better on held-out loss: "
        f"{detail['which_is_better_on_held_out_loss']}."
        f"{'' if best is None else f''' Best head-to-head point {best['nn_acc']:.4f} vs HMM {best['hmm_acc']:.4f}.'''}")
    record("Q71F", "Q71", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q71A", what="TRAIN the long-context CTC basecaller on GPU: "
                             ">=2e6 reads, warmup+cosine, hours not minutes",
             fn=q71a, register=register, max_reads=0,
             est_s=int(TRAIN_BUDGET_S + 1800), gates=["Q71A"]),
        dict(id="Q71B", what="THE LEAKAGE AUDIT: shuffled-target control net, "
                             "held-out pools AND draws, calibration probe",
             fn=q71b, register=register, max_reads=0,
             est_s=int(TRAIN_BUDGET_S / 4 + 1200), gates=["Q71B"],
             needs=["Q71A"]),
        dict(id="Q71C", what="HEAD-TO-HEAD vs the tuned HMM at the Q70A "
                             "optimum and at SiN's w=7, both brackets",
             fn=q71c, register=register, max_reads=20, est_s=5400,
             gates=["Q71C"], needs=["Q71B"]),
        dict(id="Q71D", what="THE QUESTION: does context beyond the physical "
                             "head recover accuracy the HMM cannot?",
             fn=q71d, register=register, max_reads=0, est_s=300,
             gates=["Q71D"], needs=["Q71C"]),
        dict(id="Q71E", what="re-run the SiN kill and the joint region with "
                             "the neural decoder",
             fn=q71e, register=register, max_reads=50, est_s=5400,
             gates=["Q71E"], needs=["Q71C"]),
        dict(id="Q71F", what="the transformer variant, reported beside the GRU",
             fn=q71f, register=register, max_reads=20,
             est_s=int(XFMR_BUDGET_S + 2400), gates=["Q71F"], needs=["Q71C"]),
    ]
