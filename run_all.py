"""End-to-end pipeline for both datasets.

PXD035289 (CSF, TMT): download -> prepare -> descriptive analysis; the
longitudinal analysis runs when the TMT channel map is present at
data/private/PXD035289_TMT_channel_map_clean.csv (not committed; see README).
PXD079127 (plasma polytrauma, DIA): download -> prepare -> confound-aware
supervised analysis on the neat-plasma and EV-enriched fractions, then a
panel audit of the raw DIA-NN reports.
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable

STEPS = [
    "src/download_data.py",        # PXD035289 SEARCH archive
    "src/prepare.py",              # PXD035289 TMT matrix + channel QC
    "src/analysis.py",             # PXD035289 descriptive (+supervised if map)
    "src/pxd079127_download.py",   # PXD079127 grouping lists + DIA-NN reports
    "src/pxd079127_prepare.py",    # PXD079127 matrices (neat + EV)
    "src/pxd079127_analysis.py",   # PXD079127 supervised analysis
]
AUDIT = [ROOT / "data/raw/pxd079127/report_conventional_final_analysis.tsv",
         ROOT / "data/raw/pxd079127/report_MagNet_final_analysis.tsv"]

for step in STEPS:
    print(f"\n=== {step} ===")
    subprocess.run([PY, str(ROOT / step)], check=True)
present = [str(p) for p in AUDIT if p.exists()]
if present:
    print("\n=== src/pxd079127_panel_audit.py ===")
    subprocess.run([PY, str(ROOT / "src/pxd079127_panel_audit.py"), *present], check=True)
print("\nDone. See results/pxd079127/analysis_summary.json and "
      "results/pxd035289/analysis_summary.json")
