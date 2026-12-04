"""End-to-end pipeline for both datasets.

PXD035289 (CSF, TMT): download -> prepare -> descriptive analysis; the
supervised layer activates automatically if
data/processed/sample_annotation.csv is supplied (see README).
PXD079127 (plasma polytrauma, DIA): download -> prepare -> supervised
analysis on the neat-plasma and EV-enriched fractions.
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

for step in STEPS:
    print(f"\n=== {step} ===")
    subprocess.run([PY, str(ROOT / step)], check=True)
print("\nDone. See results/analysis_summary.json and "
      "results/pxd079127/analysis_summary.json")
