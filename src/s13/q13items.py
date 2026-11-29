"""The session-13 queue manifest. Re-imported by driver13 on every pass, so
items appended here while the driver is running are picked up without a
restart, and the driver re-runs the determinism harness whenever the manifest
changes.

Each entry:
  id         state key; also the finding id unless `gates` says otherwise
  what       one line for the log
  fn         zero-argument callable that runs the item and returns a dict
  register   zero-argument callable that pre-registers the gate(s)
  max_reads  the largest per-job read count the item asks for  (pre-flight)
  est_s      wall-clock estimate                                (pre-flight)
  gates      finding ids that must be in prereg13.jsonl before it starts

ORDER MATTERS. Q18 is blocking: it re-anchors the blockade, and every later
item is measured at the new anchor. A part module that is not importable yet
is simply absent from the manifest, so the driver runs what exists and picks
the rest up on a later pass.
"""
from __future__ import annotations

import importlib

# ORDER: Q18 re-anchors and blocks everything; Q19 is the external
# validation; Q20 the geometry; the AUDIT then runs before Q21/Q22 because
# both read its inventory and its influence ranking. `needs` on each item is
# the real guarantee -- this order only keeps the deferrals cheap.
PARTS = (
         # --- appended mid-run (session 13, TWELFTH brief) ------------------
         # Q75 FIRST, and Q76 is a closure rather than a run.
         #
         # Q75 prices the front end as a component that is BUILT rather than
         # bought. It is at the very front because it bears on a purchase
         # decision and on whether to solder, which is the one thing on this
         # queue that gates physical work.
         #
         # THREE OF THE BRIEF'S FOUR JUSTIFICATIONS FOR Q75 DID NOT SURVIVE
         # being checked against the record, and the item is registered with
         # the corrections rather than with the brief's text. RO10's "+0.206,
         # the largest single gradient" is RETIRED: Q25B re-derived it at the
         # measured blockade as +0.0458, second to corner/10's +0.1008, and
         # Q28E voided the SNR ordering outright ("snr() does not order
         # accuracy, so 'doubling SNR' was never a well-defined purchase").
         # "Nobody has swept the range a careful home build reaches" is FALSE:
         # section 40b / Q55F already swept 0.010 to 0.060 at the protein
         # bracket mid at coverage 20, including 0.030 and 0.045, the two
         # points that decide Q75C's gate. And "ranks 6.2 on Sobol" misreads
         # an OAT +-50% table: i_white is RANK 5 of 11 and 6.2 is its
         # influence expressed in combined sd. What survives is section 40b
         # itself and the QUESTION -- so the PROTEIN arm is labelled a
         # REPLICATION, and the SOLID-STATE arm, the 0.120/0.015 endpoints,
         # the 6-of-8 draw criterion and the re-read axis are the blind half.
         # All four gates were registered before either run item executed.
         #
         # part_q76 RUNS NO SIMULATION. Q34D already measured cross-molecule
         # 5x minus per-molecule N=5 at -0.0017 +- 0.0018 and PASSED its
         # `ge -0.01` gate, which by its own registered text took rolling
         # circle, recapture and shuttling OUT of the BOM because N = 5 is
         # delivered by SAMPLE DEPTH. A topological stopper's best case is
         # therefore a TIE with something already free, so the item cannot
         # return a positive even in principle and is recorded as CLOSED. Its
         # 0.90 gate was deliberately never written, so that no later reader
         # concludes a gate was weakened. The compute it would have spent goes
         # to Q75. C3 -- the last proposed obelisk-to-hardware connection --
         # is dead with it, the fourth such closure.
         #
         # The W2 motion question Q76 could not settle (can an anchored
         # molecule be SCANNED rather than held at one register?) is real and
         # is NOT folded in here. It is opened separately as Q77, on its own
         # terms, so a new question never inherits a gate registered blind for
         # an old one.
         "part_q75", "part_q76",
         # --- appended mid-run (session 13, ELEVENTH brief) -----------------
         # THE ORDERING, and why this block is at the very front.
         #
         # "Run Q70 first" is explicit, it is cheap, and unlike the fourth
         # brief's opening request it is not already satisfied by anything on
         # disk: no item in fifteen sessions has swept the reading head ABOVE
         # w = 7, and Q67B's inversion -- accuracy RISING with w at fixed s_b
         # -- was measured over three points and never extended. If it keeps
         # holding, the solid-state kill was computed at the wrong end of the
         # axis, which makes Q70B the single most consequential item in the
         # run and everything behind it conditional on its answer.
         #
         # part_q74 (the build package) is SECOND, against its natural place
         # at the end, for the reason that has now cost this project twice: it
         # costs about twenty minutes in total, it is the only block whose
         # output is a set of files to act on OFFLINE, and it is entirely
         # independent of Q70-Q73 -- the BOM, the protocol, the fitters and
         # the decision tree are all downstream of Q68/Q69, which are `done`.
         # Leaving it behind a GPU job that is asked to run for hours would
         # repeat session 13's documented failure mode: a high-priority
         # appended block that was in the manifest, was written to
         # queue13.json, and still could not run that night. Q74D and Q74E
         # re-read Q70B/Q71E when they run, so placing them early costs
         # freshness in two table cells and buys the whole package.
         #
         # part_q72 (the barcode product) is THIRD because it is the
         # RECOMMENDED product and has never had one minute of compute spent
         # on it, and because Q72's analytic items (A, B, C) cost minutes
         # while its measured ones (D, E) are cheap relative to Q71.
         #
         # part_q71 (the neural decoder) is FOURTH. It is the big GPU job and
         # the brief says to run it overnight; it is placed after the cheap
         # blocks precisely so that a training run which overruns its budget
         # cannot delete them. Q71C reads Q70A's optimum, so it also wants
         # Q70 ahead of it.
         #
         # part_q73 is LAST because every one of its items reads Q70, Q71 and
         # Q72, and each degrades to a PARTIAL record naming its own missing
         # inputs rather than deferring -- so an upstream failure costs
         # resolution and not the item.
         #
         # NOTHING WAS CANCELLED AND NOTHING IN FLIGHT WAS INTERRUPTED: the
         # whole 245-item manifest was `done` when this brief arrived. No
         # existing module is edited except `report13.py`, which gains the
         # eleventh-brief sections, and this file. `cell70` is a NEW worker
         # cell and `assert_cell70_matches_cell60` proves a cell run in it is
         # bit-identical to one run in `cell60` before any Q70 number is
         # scored.
         "part_q70", "part_q74", "part_q72", "part_q71", "part_q73",
         # --- appended mid-run (session 13, TENTH brief) --------------------
         # THE ORDERING, and why this block is at the very front.
         #
         # "Run Q66 first" is explicit, it costs minutes, and unlike the fourth
         # brief's opening request it is not already satisfied by anything on
         # disk: no HANDOFF.md exists and report13.md carries no pointer to
         # one. It is also the only item in fourteen sessions whose payoff is
         # in the NEXT session rather than this one, which is exactly the kind
         # of item that never runs if it is placed behind twenty hours of
         # simulation.
         #
         # Q67 is SECOND, ahead of the rest of the ninth brief's own block
         # (Q62B-Q62E, Q63, Q65), against its natural place behind them. The
         # reason is the ninth brief's own argument turned round: Q67 is asked
         # to COMPLETE Q62A, Q63D, Q64D and Q65A, every one of those items is
         # analytic and costs minutes, and Q62A alone has just spent fifteen
         # hours. Leaving the four completions behind an unknown number of
         # further multi-hour Q62/Q63/Q65 items would repeat session 13's
         # documented failure mode -- a high-priority appended block that was
         # in the manifest, was written to queue13.json, and still could not
         # run that night.
         #
         # Q68 (the bench protocol) is independent of the path decision by
         # construction -- the front end, cell, electrodes, ADC and CBD voltage
         # path are common to every surviving path -- so it could run anywhere.
         # It is placed before Q69 because Q69F ranks its measurements and
         # Q69E's handoff names them.
         #
         # Q69 is the decision and reads everything, so it is last in the
         # block. Q69A/B/C/F carry no `needs` and degrade to a PARTIAL record
         # naming their own missing inputs rather than deferring; only Q69D
         # (needs Q69C) and Q69E (needs Q69D) declare dependencies, because a
         # recommendation written without the four-way table would be a guess
         # and a handoff written without the recommendation would be blank.
         #
         # NOTHING WAS CANCELLED AND NOTHING IN FLIGHT WAS INTERRUPTED. Q62A
         # was running under a live Pool when this brief arrived (point 13 of
         # 14) and is untouched; no existing module is edited except
         # `report13.py`, which gains the HANDOFF pointer, the tenth-brief
         # sections and the handoff13 refresh call. Q62B-Q62E, Q63 and Q65 KEEP
         # THEIR POSITIONS behind this block and still run.
         "part_q66", "part_q67", "part_q68", "part_q69",
         # --- appended mid-run (session 13, NINTH brief) --------------------
         # THE ORDERING, and why this block is at the very front.
         #
         # "Run Q60 first" is explicit, and unlike the fourth brief's opening
         # request it is not already satisfied by anything on disk: the model
         # has never simulated a membrane thinner than SiN, and `part_q24.WIN`
         # has carried a 1.36-4.00 nm reading head in every session-13
         # measurement. A single-layer MoS2 membrane is ~0.65 nm -- ONE base --
         # which is a configuration no item in fourteen sessions has run.
         #
         # part_q64 is SECOND rather than last, against its natural place at the
         # end of a feasibility block, for one reason: it is entirely analytic,
         # it costs about eight minutes in total, and Q64B can report a BLOCKING
         # item (controlled dielectric breakdown -- the process this whole
         # project was built around -- does not transfer to a monolayer). A
         # blocking item that costs eight minutes to find should not sit behind
         # twenty hours of simulation that it might make irrelevant. Q60 still
         # runs first, as instructed.
         #
         # Q61 (the ionic-liquid brake) then Q62 (the joint requirement) follow
         # in dependency order: Q62A reads Q60E and Q61B. Q63 (the Feng
         # validation) is independent of both and is placed after them because
         # it validates rather than decides. Q65 is the decision and reads
         # everything, so it is last -- and every Q65 item degrades to a PARTIAL
         # DECISION naming its own missing inputs rather than deferring, so an
         # upstream failure costs resolution and not the item.
         #
         # NOTHING WAS CANCELLED AND NOTHING IN FLIGHT WAS INTERRUPTED. Q54A was
         # running under a live Pool when this brief arrived and is untouched;
         # `cell38`, `cell45`, `cell50` and `cell59` are imported by `cell60`
         # and none of them is edited. The amended standing rule -- no item may
         # take a SiN solid-state de-novo accuracy number as its DELIVERABLE --
         # is honoured by ORDER rather than by deletion: Q54B/Q54C/Q54D keep
         # their places behind this block, where Q54C and Q54D are close-outs
         # that STOP refinement (which serves the rule) and Q54B's systematic
         # decomposition is re-measured at both w = 1 and w = 7 by Q60C, which
         # cross-checks against it. Deleting them would remove an input Q65A
         # reads.
         "part_q60", "part_q64", "part_q61", "part_q62", "part_q63",
         "part_q65",
         # --- appended mid-run (session 13, EIGHTH brief) -------------------
         # THE ORDERING, and why this block is at the very front.
         #
         # "Run Q54 first" is explicit and, unlike the fourth brief's opening
         # request, is not already satisfied by anything on disk: L_eff has
         # been 1.36 nm (CHOSEN, part_q24.WIN) in every session-13 measurement
         # while `anchor13.RIG` has carried the MEASURED 2.4 nm beside it for
         # the whole session. That is the same shape of fault as the s_b one --
         # a parameter whose value implies a different device from the one
         # being costed -- so it goes ahead of everything.
         #
         # Q59 (the parameter-to-device-class audit) is SECOND rather than
         # last, against the usual placement of an audit, because it is the
         # standing check the brief adds and it costs ~2 minutes: if any OTHER
         # parameter implies the wrong device class, every item behind it in
         # this block should know that before it runs.
         #
         # Q55 (the protein path) is the only live route to base resolution and
         # is therefore the expensive measurement worth making; Q56 is what the
         # cheap device actually delivers and is independent of it; Q57 reads
         # both and decides; Q58 is the stop condition and reads everything.
         # Every Q57/Q58 item degrades to NOT RUN rather than deferring, so an
         # upstream failure costs resolution and not the item.
         #
         # NOTHING WAS CANCELLED, because there was nothing to cancel: the
         # whole 171-item manifest was `done` at 15:22 on 2026-07-30 before
         # this brief arrived. The items that WOULD have been cancelled under
         # the brief's rule -- any whose only purpose is refining a solid-state
         # de-novo accuracy number -- are named in Q58's record.
         "part_q54", "part_q59", "part_q55", "part_q56", "part_q57",
         "part_q58",
         # --- appended mid-run (session 13, SEVENTH brief) ------------------
         # THE ORDERING, and why this block is at the very front.
         #
         # The brief says "Run Q49 first among the new items" and, unlike the
         # fourth brief's opening request, it is not already satisfied by
         # anything on disk. It is also BLOCKING by its own argument and by the
         # evidence: Q44D found four published s_b endpoints with an EMPTY
         # intersection, which means the project's most load-bearing parameter
         # is NOT IDENTIFIED. Under the standing rule no accuracy computed from
         # it may be quoted as a headline until it is stratified or bracketed,
         # so every headline this session has is on hold behind Q49A.
         #
         # Q50 follows because Q49's stratification is what makes the
         # pore-class question askable at all -- session 8's D4 chose the class
         # on an axis that held s_b constant, and Q50A needs Q49B's per-class
         # brackets to re-run it. Q51 (the shape mismatch) is independent of
         # both and could run anywhere; it is placed third because Q51A is the
         # only new item that costs real wall-clock without feeding the
         # headline, and a >10 h run should have the headline chain on disk
         # first. Q52 re-measures the consensus curve and the task ladder AT
         # the solid-state bracket, so it needs Q49B. Q53 is the close-out and
         # reads everything, so it is last -- and every one of its items
         # degrades to NOT RUN rather than deferring, so an upstream failure
         # costs resolution and not the item.
         #
         # The whole earlier queue KEEPS ITS POSITION behind this block. It is
         # entirely `done` as of 11:31 on 2026-07-30, so nothing is displaced;
         # Q53A audits what those blocks actually left open before any queue
         # time is spent re-running work that already exists.
         "part_q49", "part_q50", "part_q51", "part_q52", "part_q53",
         # --- appended mid-run (session 13, SIXTH brief) --------------------
         # THE ORDERING, and why this block is at the very front.
         #
         # Q44 is BLOCKING by the brief's own argument and by the evidence: s_b
         # was derived FROM published measurements and the model carrying it
         # then failed to reproduce those same measurements. Nothing downstream
         # of 0.7655 -- which is every headline this session has -- is
         # trustworthy until that resolves, so Q44 goes ahead of everything
         # including the legacy tail.
         #
         # Q45 follows because Q34D made coverage free, which turns the
         # project's thirteen-session question (does SINGLE-READ accuracy clear
         # 0.90?) into the wrong question, and because Q46, Q47 and Q48 all
         # READ its consensus curve. Q46 is analysis over Q45 plus one
         # resequencing run; Q47 is the pessimism accounting; Q48 is the
         # close-out and every one of its items degrades to NOT RUN rather than
         # deferring, so an upstream failure costs resolution and not the item.
         #
         # The legacy tail (N2, O1, G1, R1-R3, X1, X2, Q28*, Q29*, Q31R, Q32*)
         # KEEPS ITS POSITION and runs if time remains. Q48A audits what those
         # blocks actually left open before anything is spent re-running them:
         # the fourth brief asked to promote Q19 when Q19 had already run, and
         # the Q36/Q25/Q26/Q27 blocks this brief asks to complete are already
         # on disk.
         "part_q44", "part_q45", "part_q46", "part_q47", "part_q48",
         "part_q18",
         # --- appended mid-run (session 13, second brief) -------------------
         # Q24 IS FIRST AMONG THE APPENDED ITEMS by explicit instruction, and
         # it is placed HERE rather than at the tail for a reason that is worth
         # writing down: the 31 unstarted original items carry ~52 h of
         # wall-clock estimate between them, so a literal append would have
         # left the brief's highest-priority block unrun for the whole night.
         # It goes immediately after part_q18, whose A-block is the measured
         # anchor every later item is scored at, and immediately before
         # part_q19, which is the external validation the brief also asks to
         # have reported prominently. Nothing that was already running is
         # displaced.
         "part_q24",
         # --- appended mid-run (session 13, FOURTH brief) ------------------
         # THE ORDERING ARGUMENT FOR THIS BRIEF, written down because it is not
         # the one the brief asked for.
         #
         # The brief opens by promoting Q19 to the front of the queue on the
         # grounds that thirteen sessions have produced zero external
         # validation. Q19 ALREADY RAN, at 18:53 on 2026-07-29, a few hours
         # before the brief was written: B1-B5 are `done`, B2 PASSED its
         # pre-registered gate at 1.0000 against 0.75, and B1/B3/B5 carry the
         # noise-budget comparison, the width of the validation and the accuracy
         # ladder. Promoting it again would re-run nothing. It is left where it
         # is, and the fourth brief's own items go to the front instead.
         #
         # Q34 is first among them because it is the only item that can DELETE a
         # hardware requirement rather than price one. Q35 is second because it
         # decides whether the whole Q30 estimator programme is a lever for the
         # live spec or a duplicate of the re-read ladder -- and if it is a
         # duplicate, the ~24 h of Q30B/C/D/E/F estimate behind it should not be
         # spent first. Q36 is the open-audit sweep. Q37 (the decision and the
         # one-page handoff) is placed BEFORE the 24 h Q30 block and the ~50 h
         # legacy tail deliberately: a handoff that exists on disk at 03:00 and
         # names its own gaps is worth more than a complete one that never runs,
         # and report13_fourth re-renders it from findings13.jsonl after EVERY
         # item, so it keeps improving as later items land.
         # --- appended mid-run (session 13, FIFTH brief) --------------------
         # THE ORDERING, and why it is at the front.
         #
         # The brief says "Run Q38 first among the new items", and unlike the
         # fourth brief's opening request this one is not already satisfied by
         # something on disk: s_b has never been derived. Q38 costs $0, needs
         # no hardware, and replaces the single largest CHOSEN parameter in the
         # project -- so it is placed ahead of everything, including the
         # fourth brief's own block, which has already drained.
         #
         # Q40 follows Q38 rather than Q39 because Q40C consumes Q38C's derived
         # s_b, and because the standing rule says the marginal value of
         # external anchors is rising while the marginal value of internal
         # simulation is falling: Q40 is the external anchor and Q39 is
         # internal. Q39's own conclusion (nothing is mis-anchored) does not
         # depend on when it runs.
         #
         # Q41-Q43 are the repricing and the close-out and they READ the
         # others, so they are last among the new items. Every one of them
         # degrades to NOT RUN rather than deferring, so a failure upstream
         # costs resolution and not the item.
         "part_q38", "part_q40", "part_q39", "part_q41", "part_q42",
         "part_q43",
         # --- the fourth brief's block (drained 2026-07-30) -----------------
         "part_q34", "part_q35", "part_q36", "part_q37",
         # THEN the third brief's blocks, in that brief's own priority order.
         # Q27 is the N=5 hardening (24 draws x 16 pools, OAT +-50%, a 2000-draw
         # Latin hypercube, the 0.16 blockade tail, the re-read mechanism), which
         # Q36d also asks for; part_q31 is the roll-up that audits its coverage
         # rather than re-measuring it. Q30's estimator search is 5 items and
         # ~24 h of estimate, and it follows Q35 for the reason given above: Q35
         # measures its ORACLE ceiling at N = 1/3/5 first, so if the gain is
         # redundant with the re-read ladder that is known BEFORE the search is
         # paid for.
         "part_q27", "part_q30",
         # Q32 asks that the already-queued work not stall: Q19 (part_q19, now
         # complete), the SNR-ordering void (part_q25) and alpha_H/N_c pricing
         # (part_q26) are ahead of the remaining blocks for that reason, and
         # Q36b/Q36c depend on exactly those two.
         "part_q19", "part_q25", "part_q26",
         "part_q20", "part_audit", "part_q21",
         "part_q22", "part_q23",
         # X1/X2 (in part_q29) are the two anti-self-deception lists and cost
         # ~5 minutes between them; part_q29 also carries the opportunistic
         # sweeps, which are correctly last.
         "part_q29", "part_q28",
         # the two roll-ups run LAST in every pass, because they report on what
         # the pass achieved. Q31R defers on Q27A/Q27F; Q32's three items carry
         # no `needs` at all, so a single blocked prerequisite cannot delete the
         # coverage audit -- they run whatever happened and name their gaps.
         "part_q31", "part_q32",
         # AND THE VERY LAST ITEM IN THE MANIFEST. Q65E re-applies the Q65B
         # decision rule after every other block has drained, and supersedes
         # Q65B, which can be written early on partial evidence because the Q65
         # items deliberately carry no `needs`. See part_q65_final's docstring.
         "part_q65_final")


def _mod(name: str):
    try:
        m = importlib.import_module(f"src.s13.{name}")
        return importlib.reload(m)
    except Exception:                                        # noqa: BLE001
        import traceback
        from src.s13.common13 import RES13, append_jsonl
        import time
        append_jsonl(RES13 / "manifest_import_errors.jsonl",
                     {"module": name, "traceback": traceback.format_exc()[-3000:],
                      "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        return None


def items() -> list[dict]:
    out: list[dict] = []
    for name in PARTS:
        m = _mod(name)
        if m is not None and hasattr(m, "queue"):
            try:
                out += m.queue()
            except Exception:                                # noqa: BLE001
                pass
    return out
