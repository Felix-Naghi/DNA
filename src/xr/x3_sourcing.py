"""X3 (PLAN_xreader.md QUEUE 2, row XR5): evidence table for the 0.015 pA/rtHz sourcing question and the registered verdict.
The INPUT rows (rms, bandwidth, price, source, mark) are the evidence as read on 2026-11-28; everything derived is computed here."""
import json, math
from src.xr.xr_common import RESXR

TARGET = 0.015        # pA/rtHz, Q75B protein-class requirement (MEASURED in simulation)
PRICE_CAP = 5000      # USD, registered
EV = [
 dict(cfg="used Axopatch 200B (capacitor-feedback headstage)", rms_pA=0.13, B_Hz=10000,
      noise_src="Molecular Devices Axopatch 200B datasheet rev B text: 'open-circuit noise of 0.13 pA rms (10 kHz)'; same figure quoted in arXiv 2504.07734 s4.1.8.2",
      noise_mark="MEASURED (vendor spec, open circuit; not a system figure)",
      price_usd=2500, price_src="project BOM line 14 / part_q62.py AMP_PRICES ('Axopatch-class instrument, used'); equipnet listing page returned 403 so the one $250 search snippet is unverified",
      price_mark="ASSUMED"),
 dict(cfg="Elements e16 (16-channel)", rms_pA=0.41, B_Hz=10000,
      noise_src="nanoscalelabs.com/current-amplifiers: 'Open input noise of 0.41 pA rms at 10 kHz, 100 kHz bandwidth, 200 ksps'",
      noise_mark="MEASURED (vendor spec, open input)", price_usd=None, price_src="request-a-quote only; no price on page", price_mark="NOT AVAILABLE"),
 dict(cfg="Elements ePatch", rms_pA=1.5, B_Hz=10000,
      noise_src="nanoscalelabs.com: 'Open input noise of 1.5 pA rms at 10 kHz'", noise_mark="MEASURED (vendor spec, open input)",
      price_usd=None, price_src="request-a-quote only", price_mark="NOT AVAILABLE"),
 dict(cfg="integrated CMOS TIA, one design in the 2025 review", rms_pA=3.46, B_Hz=10000,
      noise_src="arXiv 2504.07734: 'low noise level of 3.46pA RMS ... within a 10 kHz bandwidth'", noise_mark="MEASURED (published design, input-referred)",
      price_usd=[2000, 20000], price_src="part_q39.py cost_usd [2000, 20000] (the project's own range, 'Venta et al. route'); no price in the review", price_mark="ASSUMED"),
 dict(cfg="home-built discrete TIA (Q75C ceiling)", rms_pA=None, B_Hz=None, d_white_given=0.030,
      noise_src="Q75C: i_white >= 0.030 pA/rtHz is 'the plausible ceiling of a careful home build'", noise_mark="ASSUMED", price_usd=150, price_src="Q62 / BOM 'the $150 TIA'", price_mark="ASSUMED"),
 dict(cfg="Tecella Pico 2", rms_pA=None, B_Hz=None, noise_src="datasheet not retrievable (medicalexpo PDF 403; Elliot page has no spec)", noise_mark="NOT AVAILABLE",
      price_usd=None, price_src="Elliot Scientific page shows 0.00 GBP placeholder, 'Request Quote'", price_mark="NOT AVAILABLE"),
 dict(cfg="Elements eONE", rms_pA=None, B_Hz=None, noise_src="page gives no noise figure", noise_mark="NOT AVAILABLE", price_usd=None,
      price_src="request-a-quote only", price_mark="NOT AVAILABLE"),
]


def main():
    out = []
    for r in EV:
        r = dict(r)
        if r.get("rms_pA"):
            r["d_white"] = r["rms_pA"] / math.sqrt(r["B_Hz"]); r["d_edge"] = math.sqrt(3) * r["d_white"]
        elif r.get("d_white_given"):
            r["d_white"] = r["d_white_given"]; r["d_edge"] = r["d_white_given"]
        else:
            r["d_white"] = r["d_edge"] = None
        r["meets_density"] = (r["d_edge"] is not None) and r["d_edge"] <= TARGET
        pu = r["price_usd"]
        lo = pu if isinstance(pu, (int, float)) else (min(pu) if pu else None)
        r["price_ok_le_5000_lowest_case"] = (lo is not None) and lo <= PRICE_CAP
        r["margin_x"] = (TARGET / r["d_edge"]) if r["d_edge"] else None
        out.append(r)
    passing = [r for r in out if r["meets_density"] and r["price_ok_le_5000_lowest_case"]]
    price_measured = [r for r in passing if r["price_mark"] == "MEASURED"]
    if not passing:
        v = "KILL"
    elif price_measured:
        v = "SOURCEABLE"
    else:
        v = "SOURCEABLE (price ASSUMED)"
    S = dict(target_pA_rtHz=TARGET, price_cap_usd=PRICE_CAP, rows=out, verdict=v,
             passing=[r["cfg"] for r in passing], density_only_pass=[r["cfg"] for r in out if r["meets_density"]])
    json.dump(S, open(RESXR / "x3_sourcing.json", "w"), indent=1)
    for r in out:
        print(f"{r['cfg'][:46]:46s} d_white={r['d_white']} d_edge={r['d_edge']} meets={r['meets_density']} price={r['price_usd']} [{r['price_mark']}]")
    print("VERDICT:", v)


if __name__ == "__main__":
    main()
