# Part B index: the SiN rig, designed (2026-12-02). Nothing built, nothing ordered.

Start with `ORDER_SHEET.md` (what to buy, in what order), then `ASSEMBLY_AND_CALIBRATION.md` (what to do at the bench). Every dimension and part value traces to `datasheet_facts.json` (MEASURED = read from a datasheet or vendor page this session) or is marked ASSUMED in the file that uses it.

| item | files | status |
|---|---|---|
| B1 flow cell | `cad/flowcell.scad` (parametric source, NOT compiled here), `cad/*.stl`, `cad/flowcell_drawing.png`, `cad/FLOWCELL.md`, `cad/flowcell_report.json` | PARTIAL |
| B2 front end | `frontend/FRONTEND.md`, `schematic.png`, `headstage.net`, `headstage_parts.csv`, `noise_budget.json`, `noise_spectrum.png` | PARTIAL |
| B3 acquisition | `firmware/ads1256_stream.c` (NOT compiled or run), `acquire.py`, `detect.py`, `sinc5.py`, `simbackend.py`, `test_firmware.py` (19/19 in simulation), `a7_recheck.py`; `DECODER.md` | PARTIAL |
| B4 decoder | `analysis/decode.py`, `validate_decoder.py`, `b4_validation.json`, `B4_PREREG.md`, `DECODER.md` | CLOSED |
| B5 assembly and calibration | `ASSEMBLY_AND_CALIBRATION.md` | PARTIAL |
| B6 renders | `render/assembly.png`, `exploded.png`, `system_diagram.png` | PARTIAL |
| B7 order sheet | `ORDER_SHEET.md`, `order_sheet.csv` | CLOSED |

Regenerate the generated documents: `python build/cad/flowcell_gen.py && python build/cad/flowcell_doc.py`; `python build/frontend/noise_budget.py && python build/frontend/headstage_spec.py && python build/frontend/frontend_doc.py`; `python build/firmware/test_firmware.py`; `python build/analysis/validate_decoder.py 60`; `python build/firmware/a7_recheck.py`; `python build/decoder_doc.py`; `python build/assembly_doc.py`; `python build/render/render.py`; `python build/order_sheet.py`. The checker rows for Part B are in `src/xr/c_check.py` (called from `python -m src.xr.xr_check`).
Dependencies installed into the project venv for this work: manifold3d, trimesh, shapely, rtree, networkx, pypdf, numpy-stl.
