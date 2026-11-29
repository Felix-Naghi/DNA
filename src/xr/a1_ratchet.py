"""A1-1 (PLAN_xreader.md): ratchet-motion rows (slips and hops). Registered before this ran. Usage: python -m src.xr.a1_ratchet"""
from src.xr import a1_protein as A

MODES = {
    "ratchet_default": dict(motion="ratchet", p_stay=0.10, p_skip=0.03, p_back=0.01),
    "ratchet_slip3x": dict(motion="ratchet", p_stay=0.10, p_skip=0.09, p_back=0.01),
    "ratchet_clean": dict(motion="ratchet", p_stay=0.0, p_skip=0.0, p_back=0.0),
}


def main():
    for sb in (A.LO, A.HI):
        for tag, ov in MODES.items():
            for c in A.COVS:
                A.run_denovo_row(0.0023, sb, "motor_live_spec", c, tag=tag, override_extra=ov)
            A.run_verif_row(0.0023, sb, "motor_live_spec", tag=tag, override_extra=ov, covs=A.VCOVS)
    for tag in ("ratchet_default",):
        for c in A.COVS:
            A.run_denovo_row(0.020, A.HI, "motor_live_spec", c, tag=tag, override_extra=MODES[tag])
        A.run_verif_row(0.020, A.HI, "motor_live_spec", tag=tag, override_extra=MODES[tag], covs=A.VCOVS)


if __name__ == "__main__":
    main()
    print("done ratchet")
