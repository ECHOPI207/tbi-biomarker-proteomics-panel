"""Download the PRIDE PXD035289 MaxQuant SEARCH archive (txt.7z) and extract it.

Only the processed SEARCH archive is fetched (1.78 GB). The 99 RAW files
(~100 GB) are deliberately not downloaded.

Provenance: PRIDE PXD035289, Shultz et al., J Neuroinflammation 2022
(PMID 36482407). Archive URL:
https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/03/PXD035289/txt.7z
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw"
ARCHIVE = RAW_DIR / "txt.7z"
URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/03/PXD035289/txt.7z"
EXPECTED_BYTES = 1775_800_000  # approximate; exact size recorded after download


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if ARCHIVE.exists() and ARCHIVE.stat().st_size > 1_700_000_000:
        print(f"Archive already present: {ARCHIVE} ({ARCHIVE.stat().st_size} bytes)")
        return
    print(f"Downloading {URL}")
    t0 = time.time()
    urllib.request.urlretrieve(URL, ARCHIVE)
    print(f"Downloaded {ARCHIVE.stat().st_size} bytes in {time.time()-t0:.0f}s")


def extract() -> list[str]:
    import py7zr

    with py7zr.SevenZipFile(ARCHIVE, "r") as z:
        names = z.getnames()
        z.extractall(path=RAW_DIR)
    return names


def main() -> int:
    download()
    names = extract()
    inventory = {
        "url": URL,
        "archive": ARCHIVE.relative_to(PROJECT_DIR).as_posix(),
        "archive_bytes": ARCHIVE.stat().st_size,
        "archive_sha256": sha256(ARCHIVE),
        "files": sorted(names),
        "pride_accession": "PXD035289",
        "citation": "Shultz SR et al. J Neuroinflammation 2022; PMID 36482407",
    }
    out = RAW_DIR / "provenance.json"
    out.write_text(json.dumps(inventory, indent=2))
    print(f"Extracted {len(names)} files; provenance -> {out}")
    for n in sorted(names):
        print(" ", n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
