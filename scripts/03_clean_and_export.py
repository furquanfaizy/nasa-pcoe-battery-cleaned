"""
03_clean_and_export.py
----------------------
Reads all raw .mat files in data/raw/ and the audit log in data/audit/,
pairs charge -> discharge -> preceding EIS cycles, labels CC/CV/discharge phases,
computes coulomb-counted charge_ah, and exports the 4 clean tables to data/processed/.

Outputs:
- data/processed/cells.csv
- data/processed/cycles_index.csv & .parquet
- data/processed/timeseries_cc_cv.parquet
- data/processed/eis_impedance.csv & .parquet
- datapackage.json & checksums.sha256
"""

import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.io as sio

ROOT_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT_DIR / "data" / "raw"
AUDIT_DIR = ROOT_DIR / "data" / "audit"
PROC_DIR = ROOT_DIR / "data" / "processed"

RATED_CAPACITY_AH = 2.0
EOL_CAPACITY_AH = 1.4  # 30% fade from 2.0 Ah

# Map each cell_id to its NASA PCoE experimental batch
BATCH_MAP = {
    **{c: "Batch1_24C_2A" for c in ["B0005", "B0006", "B0007", "B0018"]},
    **{c: "Batch2_24C_SquareWave" for c in ["B0025", "B0026", "B0027", "B0028"]},
    **{c: "Batch3_43C_24C_Mixed" for c in [
        "B0029", "B0030", "B0031", "B0032", "B0033", "B0034",
        "B0036", "B0038", "B0039", "B0040", "B0041"
    ]},
    **{c: "Batch4_4C_1A" for c in ["B0045", "B0046", "B0047", "B0048"]},
    **{c: "Batch5_4C_2A_a" for c in ["B0049", "B0051"]},
    **{c: "Batch6_4C_2A_b" for c in ["B0053", "B0054", "B0055", "B0056"]},
}

FATAL_FLAGS = {
    "empty_or_nan",
    "nonmonotonic_time",
    "unpaired_charge",
    "unpaired_discharge",
    "zero_cc",
    "short_cc",
    "topup_charge",
    "short_discharge",
    "zero_or_neg_capacity",
}


def to_array(x, complex_ok: bool = False) -> np.ndarray:
    if x is None:
        return np.array([], dtype=float)
    arr = np.atleast_1d(np.asarray(x)).ravel()
    if complex_ok:
        return arr.astype(complex)
    return np.real(arr).astype(float)


def scalar_or_nan(obj, attr: str) -> float:
    if not hasattr(obj, attr):
        return float("nan")
    val = np.asarray(getattr(obj, attr)).ravel()
    if val.size == 0:
        return float("nan")
    return float(np.real(val[0]))


def format_matlab_time(t_vec) -> str:
    """Convert MATLAB 6-element date vector [Y, M, D, h, m, s] to ISO string."""
    arr = np.atleast_1d(np.asarray(t_vec, dtype=float)).ravel()
    if arr.size < 6:
        return ""
    y, mo, d, h, mi = int(arr[0]), int(arr[1]), int(arr[2]), int(arr[3]), int(arr[4])
    s = int(round(arr[5]))
    if s >= 60:
        s = 59
    return f"{y:04d}-{mo:02d}-{d:02d} {h:02d}:{mi:02d}:{s:02d}"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    details_df = pd.read_csv(AUDIT_DIR / "anomaly_details.csv")
    flags_lookup = {
        (row.cell_id, int(row.raw_idx)): str(row.anomaly_flags)
        for row in details_df.itertuples(index=False)
    }

    cell_rows = []
    cycle_rows = []
    ts_chunks = []
    eis_chunks = []

    mat_files = sorted(RAW_DIR.glob("B*.mat"))
    for mat_path in mat_files:
        cell_id = mat_path.stem
        mat = sio.loadmat(str(mat_path), squeeze_me=True, struct_as_record=False)
        cycles = np.atleast_1d(mat[cell_id].cycle)

        # Pass 1: Determine deterministic charge -> discharge pairing
        pair_id_map = {}
        pending_charge_idx = None
        pair_counter = 0
        for idx, c in enumerate(cycles):
            ctype = str(c.type).strip()
            if ctype == "charge":
                pending_charge_idx = idx
            elif ctype == "discharge":
                if pending_charge_idx is not None:
                    pair_counter += 1
                    pair_id_map[pending_charge_idx] = pair_counter
                    pair_id_map[idx] = pair_counter
                    pending_charge_idx = None

        # Check if either member of a pair has a fatal flag
        pair_has_fatal = {}
        for idx, pid in pair_id_map.items():
            fl = set(flags_lookup.get((cell_id, idx), "").split(";")) - {""}
            if fl & FATAL_FLAGS:
                pair_has_fatal[pid] = True

        # Pass 2: Build cycles_index, timeseries_cc_cv, and eis_impedance
        last_valid_eis_idx = None
        amb_temps = []
        disch_caps = []
        clean_disch_caps = []
        eol_cycle_idx = None
        clean_paired_count = 0

        for idx, c in enumerate(cycles):
            ctype = str(c.type).strip()
            d = c.data
            amb_t = scalar_or_nan(c, "ambient_temperature")
            if not np.isnan(amb_t):
                amb_temps.append(amb_t)
            start_ts = format_matlab_time(getattr(c, "time", []))
            raw_flags_str = flags_lookup.get((cell_id, idx), "")
            fl_set = set(raw_flags_str.split(";")) - {""}
            pid = pair_id_map.get(idx, None)
            is_paired = pid is not None

            n_pts = 0
            dur_s = 0.0
            cap_ah = float("nan")
            is_valid_cc = False

            if ctype in ("charge", "discharge"):
                t = to_array(getattr(d, "Time", None))
                v = to_array(getattr(d, "Voltage_measured", None))
                i = to_array(getattr(d, "Current_measured", None))
                temp = to_array(getattr(d, "Temperature_measured", None))
                n_pts = len(t)
                if n_pts >= 2:
                    dur_s = float(t[-1] - t[0])
                if ctype == "charge":
                    is_valid_cc = not bool(fl_set & {"empty_or_nan", "zero_cc", "short_cc", "topup_charge"})
                if ctype == "discharge":
                    cap_ah = scalar_or_nan(d, "Capacity")
                    if not np.isnan(cap_ah) and cap_ah > 0:
                        disch_caps.append(cap_ah)

                # Quality tier assignment
                if (fl_set & FATAL_FLAGS) or (pid is not None and pair_has_fatal.get(pid, False)):
                    q_tier = "excluded_anomaly"
                elif fl_set & {"capacity_regeneration_jump", "consecutive_same_type"}:
                    q_tier = "flagged_usable"
                else:
                    q_tier = "clean_paired"

                if ctype == "discharge" and q_tier in ("clean_paired", "flagged_usable"):
                    clean_paired_count += 1
                    if not np.isnan(cap_ah):
                        clean_disch_caps.append((pid, cap_ah))
                        if eol_cycle_idx is None and cap_ah <= EOL_CAPACITY_AH:
                            eol_cycle_idx = pid

                # Append time-series if arrays are valid & non-empty
                if "empty_or_nan" not in fl_set and n_pts >= 2:
                    dt = np.diff(t)
                    i_abs = np.abs(i)
                    dq = np.concatenate([[0.0], np.cumsum(0.5 * (i_abs[1:] + i_abs[:-1]) * dt)]) / 3600.0
                    if ctype == "charge":
                        phase = np.where(i > 1.0, "CC", "CV")
                    else:
                        phase = np.full(n_pts, "discharge", dtype=object)

                    ts_chunks.append(pd.DataFrame({
                        "cell_id": cell_id,
                        "raw_idx": np.int32(idx),
                        "paired_cycle_id": np.float32(pid) if pid is not None else np.float32(np.nan),
                        "cycle_type": ctype,
                        "time_s": t.astype(np.float32),
                        "voltage_v": v.astype(np.float32),
                        "current_a": i.astype(np.float32),
                        "temperature_c": temp.astype(np.float32),
                        "charge_ah": dq.astype(np.float32),
                        "phase": phase,
                    }))

            elif ctype == "impedance":
                z_raw = to_array(getattr(d, "Battery_impedance", None), complex_ok=True)
                z_rect = to_array(getattr(d, "Rectified_impedance", None), complex_ok=True)
                re_val = scalar_or_nan(d, "Re")
                rct_val = scalar_or_nan(d, "Rct")
                n_pts = len(z_raw)
                if "empty_or_nan" in fl_set or n_pts == 0:
                    q_tier = "excluded_anomaly"
                else:
                    q_tier = "impedance_reference"
                    last_valid_eis_idx = idx
                    # Align lengths safely (Rectified_impedance can occasionally differ)
                    n_rect = len(z_rect)
                    rect_real = np.real(z_rect) if n_rect == n_pts else np.full(n_pts, np.nan)
                    rect_imag = np.imag(z_rect) if n_rect == n_pts else np.full(n_pts, np.nan)
                    eis_chunks.append(pd.DataFrame({
                        "cell_id": cell_id,
                        "raw_idx": np.int32(idx),
                        "freq_idx": np.arange(n_pts, dtype=np.int16),
                        "z_real_ohm": np.real(z_raw).astype(np.float32),
                        "z_imag_ohm": np.imag(z_raw).astype(np.float32),
                        "z_rect_real_ohm": rect_real.astype(np.float32),
                        "z_rect_imag_ohm": rect_imag.astype(np.float32),
                        "re_ohm": np.float32(re_val),
                        "rct_ohm": np.float32(rct_val),
                    }))
            else:
                q_tier = "excluded_anomaly"

            cycle_rows.append({
                "cell_id": cell_id,
                "raw_idx": idx,
                "cycle_type": ctype,
                "paired_cycle_id": pid,
                "preceding_eis_raw_idx": last_valid_eis_idx,
                "ambient_temp_c": round(amb_t, 2) if not np.isnan(amb_t) else None,
                "start_timestamp": start_ts,
                "duration_s": round(dur_s, 2),
                "n_points": n_pts,
                "capacity_ah": round(cap_ah, 5) if not np.isnan(cap_ah) else None,
                "soh_pct": round(100.0 * cap_ah / RATED_CAPACITY_AH, 3) if not np.isnan(cap_ah) else None,
                "is_paired": is_paired,
                "is_valid_cc": is_valid_cc,
                "anomaly_flags": raw_flags_str,
                "quality_tier": q_tier,
            })

        cell_rows.append({
            "cell_id": cell_id,
            "batch_id": BATCH_MAP.get(cell_id, "unknown"),
            "chemistry": "LiCoO2/graphite_18650",
            "nominal_capacity_ah": RATED_CAPACITY_AH,
            "ambient_temp_c": round(float(np.median(amb_temps)), 1) if amb_temps else None,
            "total_raw_records": len(cycles),
            "usable_paired_cycles": clean_paired_count,
            "initial_capacity_ah": round(clean_disch_caps[0][1], 4) if clean_disch_caps else None,
            "final_capacity_ah": round(clean_disch_caps[-1][1], 4) if clean_disch_caps else None,
            "eol_threshold_ah": EOL_CAPACITY_AH,
            "eol_cycle_idx": eol_cycle_idx,
            "is_right_censored": eol_cycle_idx is None,
        })
        print(f"Processed {cell_id}: {len(cycles)} raw -> {clean_paired_count} usable paired cycles (EoL={eol_cycle_idx})")

    cells_df = pd.DataFrame(cell_rows)
    cycles_df = pd.DataFrame(cycle_rows)
    ts_df = pd.concat(ts_chunks, ignore_index=True)
    eis_df = pd.concat(eis_chunks, ignore_index=True)

    cells_df.to_csv(PROC_DIR / "cells.csv", index=False)
    cycles_df.to_csv(PROC_DIR / "cycles_index.csv", index=False)
    cycles_df.to_parquet(PROC_DIR / "cycles_index.parquet", index=False)
    ts_df.to_parquet(PROC_DIR / "timeseries_cc_cv.parquet", index=False)
    eis_df.to_csv(PROC_DIR / "eis_impedance.csv", index=False)
    eis_df.to_parquet(PROC_DIR / "eis_impedance.parquet", index=False)

    # Write Frictionless datapackage.json
    datapackage = {
        "name": "nasa-pcoe-li-ion-battery-cleaned",
        "title": "Curated, Anomaly-Flagged NASA PCoE Lithium-Ion Battery Aging Dataset (29 Cells, 6 Batches)",
        "licenses": [{"name": "CC-BY-4.0", "title": "Creative Commons Attribution 4.0"}],
        "resources": [
            {"name": "cells", "path": "data/processed/cells.csv", "format": "csv"},
            {"name": "cycles_index", "path": "data/processed/cycles_index.parquet", "format": "parquet"},
            {"name": "timeseries_cc_cv", "path": "data/processed/timeseries_cc_cv.parquet", "format": "parquet"},
            {"name": "eis_impedance", "path": "data/processed/eis_impedance.parquet", "format": "parquet"},
        ],
    }
    with open(ROOT_DIR / "datapackage.json", "w", encoding="utf-8") as f:
        json.dump(datapackage, f, indent=2)

    # Write SHA-256 checksums for all processed files
    lines = []
    for p in sorted(PROC_DIR.glob("*")):
        lines.append(f"{sha256_file(p)}  data/processed/{p.name}")
    (ROOT_DIR / "checksums.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\nExported all 4 tables to {PROC_DIR}:")
    print(f"  cells.csv: {len(cells_df)} rows")
    print(f"  cycles_index: {len(cycles_df)} rows")
    print(f"  timeseries_cc_cv.parquet: {len(ts_df):,} rows")
    print(f"  eis_impedance: {len(eis_df):,} rows")


if __name__ == "__main__":
    main()
