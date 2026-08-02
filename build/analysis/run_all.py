"""Run every fitter over a record directory and print one JSON blob.

    python build/analysis/run_all.py <record_dir>
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fit_conductance          # noqa: E402
import fit_dwell                # noqa: E402
import fit_levels               # noqa: E402
import fit_psd                  # noqa: E402


def main(d):
    return {"M2_conductance": fit_conductance.main(d),
            "M1_noise_psd": fit_psd.main(d),
            "M3_blocked_levels": fit_levels.main(d),
            "M4_dwell": fit_dwell.main(d)}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
