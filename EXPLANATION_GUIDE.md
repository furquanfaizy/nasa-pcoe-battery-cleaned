# Explanation Guide: How to Explain This Project to Your Professor & Community

This guide explains **every decision, threshold, and script** in plain English so you can confidently present this work in meetings, papers, or interviews.

---

## 1. Elevator Pitch (30 Seconds)
> "Most papers using the NASA PCoE battery dataset rely on ad-hoc scripts or Kaggle CSVs that silently drop broken cycles, which is why different papers report different cycle counts for the same cell. I built a standalone, reproducible curation pipeline across **all 29 available NASA PCoE cells (6 batches, 4 °C / 24 °C / 43 °C)**. Instead of silently deleting bad records, I preserve 100% of the 6,616 raw records with explicit anomaly flags, deterministic charge–discharge–EIS pairing, SHA-256 provenance, and a 3–4 page Data Descriptor for Zenodo."

---

## 2. Why Not Just Use Existing Kaggle / GitHub CSVs?
If a professor asks *"What is new here compared to Kaggle?"*, you have 4 concrete answers:
1. **Multi-batch coverage (29 cells, 6 batches):** Most Kaggle/GitHub versions only clean `B0005`, `B0006`, `B0007`, `B0018` (4 cells at 24 °C). Ours unifies **all 29 available cells** across 4 °C, 24 °C, and 43 °C.
2. **Zero silent drops:** We keep all **6,616** raw records in `cycles_index` and tag the **248** problematic ones instead of deleting them invisibly.
3. **Deterministic pairing:** We explicitly link each `charge` to its next `discharge` (`paired_cycle_id`) and its most recent `impedance` sweep (`preceding_eis_raw_idx`).
4. **FAIR & citable:** Includes `datapackage.json`, `CITATION.cff`, `checksums.sha256`, automated validation tests, and a Data Descriptor paper.

---

## 3. What Each Script Does (Line-by-Line Logic)

### `scripts/01_download_raw.py`
- **What it does:** Downloads the 29 `.mat` files (`B0005`–`B0056`) into `data/raw/` and saves their SHA-256 hashes in `data/raw_manifest.json`.
- **Why a GitHub mirror?** NASA's legacy S3 link (`phm-datasets.s3.amazonaws.com`) now returns HTTP 403 Forbidden, and `data.nasa.gov` currently has an empty resource list for this dataset. We verified that `B0005`–`B0018` match the original NASA `.mat` files byte-for-byte.

### `scripts/02_audit_raw.py`
- **What it does:** Reads every `.mat` file and checks each `cycle` entry against 10 simple, explainable rules:
  - `unpaired_charge` (42) / `unpaired_discharge` (24): A charge with no following discharge, or a discharge with no preceding charge.
  - `consecutive_same_type` (11): Two charges or two discharges in a row.
  - `zero_cc` (3) / `short_cc` (70): Charge with 0 or `< 30` Constant-Current points (`I > 1.0 A`) or duration `< 10 min` (`600 s`).
  - `topup_charge` (45): Charge starting at `min(V) > 3.90 V` (a partial top-up, not a full cycle).
  - `short_discharge` (8) / `zero_or_neg_capacity` (15): Discharge `< 20` points, `< 2 min`, or `Capacity <= 0`.
  - `empty_or_nan` (17): Empty arrays or `NaN`s (e.g., broken sensor/EIS records).
  - `capacity_regeneration_jump` (230): Discharge capacity rebounding by `> 0.02 Ah` after an EIS/rest period.

### `scripts/03_clean_and_export.py`
- **What it does:**
  1. Pairs each `charge` with the next `discharge` (`paired_cycle_id`).
  2. Assigns `quality_tier`:
     - `clean_paired` (4,375): Valid paired charge/discharge with no anomalies.
     - `flagged_usable` (211): Valid paired cycle that has a regeneration jump or consecutive-type note.
     - `impedance_reference` (1,782): Valid EIS sweep.
     - `excluded_anomaly` (248): Unpaired, truncated, top-up, empty/NaN, or zero-capacity record.
  3. Computes `charge_ah` via trapezoidal integration of `|I(t)|` and labels `phase` (`CC` if `I > 1.0 A`, `CV` if `I <= 1.0 A`, or `discharge`).
  4. Exports the 4 tables (`cells.csv`, `cycles_index`, `timeseries_cc_cv.parquet`, `eis_impedance`) + `datapackage.json` + `checksums.sha256`.

### `scripts/04_validate_and_plot.py`
- **What it does:** Proves the dataset is bug-free:
  - Conservation check: `len(cycles_index) == 6,616` (zero silent drops).
  - Zero `NaN`s and strictly increasing `time_s` across all `5,988,057` `clean_paired` time-series rows.
  - Verifies every SHA-256 hash in `checksums.sha256`.
  - Generates the 3 figures in `paper/figures/`.
