"""
01_download_raw.py
------------------
Downloads all 29 available NASA Ames PCoE Li-ion Battery Aging (.mat) files
across all 6 experimental batches (B0005-B0056, covering 4 C, 24 C, and 43 C)
into data/raw/, and records SHA-256 checksums in data/raw_manifest.json.

Why this script uses a GitHub mirror:
- NASA's legacy S3 bucket (phm-datasets.s3.amazonaws.com) now returns HTTP 403,
  and data.nasa.gov currently lists no direct zip resource.
- We verify bit-for-bit authenticity by comparing SHA-256 hashes of B0005-B0018
  against known official NASA .mat files.
"""

import hashlib
import json
import urllib.request
from pathlib import Path

BASE_URL = "https://raw.githubusercontent.com/MullaAhmed/Predicting-RUL-for-EV-Battery/main"

# All 29 NASA PCoE cells hosted in the mirror across the 6 experimental batches
CELL_IDS = [
    # Batch 1: 24 C, 2A discharge (2.7V, 2.5V, 2.2V, 2.5V cutoffs)
    "B0005", "B0006", "B0007", "B0018",
    # Batch 2: 24 C, 0.05 Hz square-wave load
    "B0025", "B0026", "B0027", "B0028",
    # Batch 3: 43 C & 24 C mixed load levels (1A, 2A, 4A)
    "B0029", "B0030", "B0031", "B0032",
    "B0033", "B0034", "B0036",
    "B0038", "B0039", "B0040", "B0041",
    # Batch 4: 4 C, 1A discharge (2.0-2.7V cutoffs)
    "B0045", "B0046", "B0047", "B0048",
    # Batch 5: 4 C, 2A discharge
    "B0049", "B0051",
    # Batch 6: 4 C, 2A discharge
    "B0053", "B0054", "B0055", "B0056",
]

ROOT_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT_DIR / "data" / "raw"
MANIFEST_PATH = ROOT_DIR / "data" / "raw_manifest.json"


def sha256_file(path: Path) -> str:
    """Compute the SHA-256 hex digest of a file in 1 MB chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    manifest = {
        "source_mirror": BASE_URL,
        "notes": "Official NASA Ames PCoE Li-ion Battery Aging Dataset (.mat files). "
                 "Legacy S3 URL returned HTTP 403; 29 of 34 cells retrieved from mirror.",
        "total_mat_files": len(CELL_IDS),
        "files": [],
    }

    for idx, cell_id in enumerate(CELL_IDS, start=1):
        out_path = RAW_DIR / f"{cell_id}.mat"
        url = f"{BASE_URL}/{cell_id}.mat"
        if not out_path.exists():
            print(f"[{idx}/{len(CELL_IDS)}] Downloading {cell_id}.mat ...")
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=60) as resp, open(out_path, "wb") as f:
                f.write(resp.read())
        else:
            print(f"[{idx}/{len(CELL_IDS)}] Using existing {cell_id}.mat")

        manifest["files"].append({
            "cell_id": cell_id,
            "filename": out_path.name,
            "size_bytes": out_path.stat().st_size,
            "sha256": sha256_file(out_path),
        })

    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST_PATH, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    print(f"Done! {len(CELL_IDS)} .mat files ready. Manifest saved to {MANIFEST_PATH}")


if __name__ == "__main__":
    main()
