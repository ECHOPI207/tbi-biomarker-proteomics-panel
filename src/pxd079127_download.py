"""Download the PXD079127 processed files used by this repository.

Only processed outputs are fetched (grouping lists + DIA-NN reports + logs);
the raw-file archives (~480 GB) are not. Downloads are idempotent: a file
whose size already matches the PRIDE record is left untouched.
"""
from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW = PROJECT_DIR / "data" / "raw" / "pxd079127"
BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/09/PXD079127/"
FILES = {
    "GroupingList_NeatPlasma_Analysis.txt": 7_311,
    "GroupingList_BeadTreated_Plasma_Analysis.txt": 7_519,
    "report_conventional_final_analysis.log.txt": 303_374,
    "report_conventional_final_analysis.tsv": 993_108_342,
    "report_MagNet_final_analysis.tsv": 2_919_058_391,
}


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    for name, size in FILES.items():
        dest = RAW / name
        if dest.exists() and dest.stat().st_size == size:
            print(f"present: {name} ({size} bytes)")
            continue
        print(f"downloading {name} ({size} bytes) ...")
        urllib.request.urlretrieve(BASE + name, dest)
        got = dest.stat().st_size
        print(f"  got {got} bytes" + ("" if got == size else "  SIZE MISMATCH"))
        if got != size:
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
