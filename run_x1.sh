#!/bin/bash
# X1 registered runs (PLAN_xreader.md QUEUE 2 / XR3)
set -e
PY=venv/Scripts/python.exe
$PY -m src.xr.x1_channel point 0.0 0.0
$PY -m src.xr.x1_channel point 0.01 1.0
for p in 0.0 0.005 0.01 0.02; do for h in 0.0 0.5 1.0 2.0; do
  $PY -m src.xr.x1_channel grid $p $h
done; done
$PY -m src.xr.x1_tables
