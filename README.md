# Curated, Anomaly-Flagged NASA PCoE Lithium-Ion Battery Aging Dataset (29 Cells, 6 Batches)

A standalone, model-agnostic, FAIR-compliant curation of the **NASA Ames Prognostics Center of Excellence (PCoE) Li-ion Battery Aging Dataset** across **all 6 experimental batches (29 cells, 4 °C / 24 °C / 43 °C)**.

## Why This Release Exists
Existing community conversions of the NASA `.mat` files flatten raw arrays into CSVs **without** documenting raw data anomalies, deterministic cycle pairing, or data provenance. As a result, different papers silently drop different cycles and report inconsistent cycle counts.

This release solves that with:
1. **Zero Silent Drops:** All **6,616** raw MATLAB `cycle` records across all 29 cells are preserved in `cycles_index` with explicit boolean flags and a `quality_tier` (`clean_paired`, `flagged_usable`, `excluded_anomaly`, `impedance_reference`).
2. **All 6 Batches Unified:** Covers 4 °C, 24 °C, and 43 °C operating conditions (`B0005–B0056`, 29 available `.mat` files) under one clean 4-table relational schema.
3. **Deterministic Pairing & Phase Labels:** Links each valid `charge` to its subsequent `discharge` (`paired_cycle_id`) and nearest preceding `impedance` sweep (`preceding_eis_raw_idx`), and labels `CC`, `CV`, and `discharge` phases with coulomb-counted `charge_ah`.
4. **Simple, Reproducible Pipeline:** Four short, plain-English Python scripts (`scripts/01..04`) with automated integrity checks and SHA-256 checksums.

## Quickstart (5 Lines of Python)
```python
import pandas as pd

cells = pd.read_csv("data/processed/cells.csv")
cycles = pd.read_parquet("data/processed/cycles_index.parquet")
clean_discharges = cycles[(cycles["cycle_type"] == "discharge") & (cycles["quality_tier"] == "clean_paired")]
ts = pd.read_parquet("data/processed/timeseries_cc_cv.parquet")
eis = pd.read_parquet("data/processed/eis_impedance.parquet")
```

## Repository Structure
- `data/raw_manifest.json` — SHA-256 hashes and sizes of the 29 original `.mat` files.
- `data/audit/anomaly_summary.csv` & `anomaly_details.csv` — Per-cell and per-record anomaly audit.
- `data/processed/cells.csv` — Cell-level metadata (29 rows).
- `data/processed/cycles_index.csv` & `.parquet` — Master index of all 6,616 raw records with pairing IDs & quality flags.
- `data/processed/timeseries_cc_cv.parquet` — 6,274,388 charge/discharge time-series rows with `phase` and `charge_ah`.
- `data/processed/eis_impedance.csv` & `.parquet` — 85,536 EIS frequency-sweep rows with `Re` and `Rct`.
- `scripts/` — Reproducible `01_download_raw.py` through `04_validate_and_plot.py`.
- `paper/` — Concise 3–4 page Data Descriptor (`main.tex` + figures).
- `EXPLANATION_GUIDE.md` — Plain-English guide explaining every script, threshold, and design choice.

## Attribution & License
- **Original Data Source:** B. Saha and K. Goebel (2007). *"Battery Data Set"*, NASA Prognostics Data Repository, NASA Ames Research Center, Moffett Field, CA.
- **Curated Dataset & Documentation:** Licensed under **CC-BY-4.0**.
- **Processing Scripts:** Licensed under **MIT**.
