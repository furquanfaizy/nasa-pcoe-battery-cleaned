"""
02_audit_raw.py
---------------
Reads every raw .mat file in data/raw/ and checks every single cycle record
for data-quality anomalies without modifying or dropping anything.

Outputs:
- data/audit/anomaly_summary.csv  (per-cell counts of each anomaly)
- data/audit/anomaly_details.csv  (every flagged record with exact reason)
"""

from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.io as sio

ROOT_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT_DIR / "data" / "raw"
AUDIT_DIR = ROOT_DIR / "data" / "audit"

# Simple, transparent thresholds (in plain English):
CC_CURRENT_MIN_A = 1.0      # Samples above 1.0 A count as Constant-Current (CC)
MIN_CC_POINTS = 30          # Fewer than 30 CC samples -> truncated / short CC
MIN_CHARGE_DUR_S = 600.0    # Charge shorter than 10 min -> truncated / aborted
TOPUP_MIN_V = 3.90          # Charge starting above 3.90 V -> top-up, not full cycle
MIN_DISCH_POINTS = 20       # Fewer than 20 discharge samples -> truncated
MIN_DISCH_DUR_S = 120.0     # Discharge shorter than 2 min -> truncated
CAP_JUMP_AH = 0.02          # Discharge capacity rebound > 0.02 Ah -> regeneration jump


def to_array(x, complex_ok: bool = False) -> np.ndarray:
    """Safely convert a MATLAB field to a 1D numpy array."""
    if x is None:
        return np.array([], dtype=float)
    arr = np.atleast_1d(np.asarray(x)).ravel()
    if complex_ok:
        return arr.astype(complex)
    return np.real(arr).astype(float)


def scalar_or_nan(obj, attr: str) -> float:
    """Safely extract a scalar float attribute (real part if complex) from a MATLAB struct."""
    if not hasattr(obj, attr):
        return float("nan")
    val = np.asarray(getattr(obj, attr)).ravel()
    if val.size == 0:
        return float("nan")
    return float(np.real(val[0]))


def main() -> None:
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    mat_files = sorted(RAW_DIR.glob("B*.mat"))
    if not mat_files:
        raise FileNotFoundError(f"No .mat files found in {RAW_DIR}. Run 01_download_raw.py first.")

    summary_rows = []
    detail_rows = []

    for mat_path in mat_files:
        cell_id = mat_path.stem
        mat = sio.loadmat(str(mat_path), squeeze_me=True, struct_as_record=False)
        cycles = np.atleast_1d(mat[cell_id].cycle)

        flag_counts = Counter()
        type_counts = Counter()
        prev_type = None
        prev_disch_cap = None

        # Precompute pairing status: a charge pairs with the next discharge
        # (ignoring any impedance sweeps in between) unless another charge comes first.
        seq = [str(c.type).strip() for c in cycles]
        paired_charge_indices = set()
        paired_disch_indices = set()
        pending_charge_idx = None
        for idx, ctype in enumerate(seq):
            if ctype == "charge":
                pending_charge_idx = idx
            elif ctype == "discharge":
                if pending_charge_idx is not None:
                    paired_charge_indices.add(pending_charge_idx)
                    paired_disch_indices.add(idx)
                    pending_charge_idx = None

        for idx, c in enumerate(cycles):
            ctype = str(c.type).strip()
            type_counts[ctype] += 1
            flags = []
            d = c.data

            if prev_type == ctype and ctype in ("charge", "discharge"):
                flags.append("consecutive_same_type")

            n_pts = 0
            dur_s = 0.0
            cap_ah = float("nan")

            if ctype == "charge":
                if idx not in paired_charge_indices:
                    flags.append("unpaired_charge")
                t = to_array(getattr(d, "Time", None))
                v = to_array(getattr(d, "Voltage_measured", None))
                i = to_array(getattr(d, "Current_measured", None))
                temp = to_array(getattr(d, "Temperature_measured", None))
                n_pts = len(t)
                if n_pts < 2 or np.isnan(t).any() or np.isnan(v).any() or np.isnan(i).any() or np.isnan(temp).any():
                    flags.append("empty_or_nan")
                else:
                    dur_s = float(t[-1] - t[0])
                    if np.any(np.diff(t) < 0):
                        flags.append("nonmonotonic_time")
                    cc_pts = int(np.sum(i > CC_CURRENT_MIN_A))
                    if cc_pts == 0:
                        flags.append("zero_cc")
                    elif cc_pts < MIN_CC_POINTS or dur_s < MIN_CHARGE_DUR_S:
                        flags.append("short_cc")
                    if float(np.min(v)) > TOPUP_MIN_V:
                        flags.append("topup_charge")

            elif ctype == "discharge":
                if idx not in paired_disch_indices:
                    flags.append("unpaired_discharge")
                t = to_array(getattr(d, "Time", None))
                v = to_array(getattr(d, "Voltage_measured", None))
                i = to_array(getattr(d, "Current_measured", None))
                temp = to_array(getattr(d, "Temperature_measured", None))
                cap_ah = scalar_or_nan(d, "Capacity")
                n_pts = len(t)
                if n_pts < 2 or np.isnan(t).any() or np.isnan(v).any() or np.isnan(i).any() or np.isnan(temp).any() or np.isnan(cap_ah):
                    flags.append("empty_or_nan")
                else:
                    dur_s = float(t[-1] - t[0])
                    if np.any(np.diff(t) < 0):
                        flags.append("nonmonotonic_time")
                    if n_pts < MIN_DISCH_POINTS or dur_s < MIN_DISCH_DUR_S:
                        flags.append("short_discharge")
                    if cap_ah <= 0:
                        flags.append("zero_or_neg_capacity")
                    if prev_disch_cap is not None and (cap_ah - prev_disch_cap) > CAP_JUMP_AH:
                        flags.append("capacity_regeneration_jump")
                    prev_disch_cap = cap_ah

            elif ctype == "impedance":
                z = to_array(getattr(d, "Battery_impedance", None), complex_ok=True)
                n_pts = len(z)
                re_val = scalar_or_nan(d, "Re")
                rct_val = scalar_or_nan(d, "Rct")
                if n_pts == 0 or np.isnan(re_val) or np.isnan(rct_val):
                    flags.append("empty_or_nan")

            if flags:
                for fl in flags:
                    flag_counts[fl] += 1
                detail_rows.append({
                    "cell_id": cell_id,
                    "raw_idx": idx,
                    "cycle_type": ctype,
                    "anomaly_flags": ";".join(flags),
                    "n_points": n_pts,
                    "duration_s": round(dur_s, 2),
                    "capacity_ah": round(cap_ah, 5) if not np.isnan(cap_ah) else None,
                })

            prev_type = ctype

        summary_rows.append({
            "cell_id": cell_id,
            "total_records": len(cycles),
            "charges": type_counts["charge"],
            "discharges": type_counts["discharge"],
            "impedances": type_counts["impedance"],
            "unpaired_charge": flag_counts["unpaired_charge"],
            "unpaired_discharge": flag_counts["unpaired_discharge"],
            "consecutive_same_type": flag_counts["consecutive_same_type"],
            "zero_cc": flag_counts["zero_cc"],
            "short_cc": flag_counts["short_cc"],
            "topup_charge": flag_counts["topup_charge"],
            "short_discharge": flag_counts["short_discharge"],
            "empty_or_nan": flag_counts["empty_or_nan"],
            "nonmonotonic_time": flag_counts["nonmonotonic_time"],
            "zero_or_neg_capacity": flag_counts["zero_or_neg_capacity"],
            "capacity_regeneration_jump": flag_counts["capacity_regeneration_jump"],
        })
        print(f"{cell_id}: {len(cycles)} records | charges={type_counts['charge']}, "
              f"discharges={type_counts['discharge']}, eis={type_counts['impedance']} | "
              f"flagged={sum(flag_counts.values())}")

    pd.DataFrame(summary_rows).to_csv(AUDIT_DIR / "anomaly_summary.csv", index=False)
    pd.DataFrame(detail_rows).to_csv(AUDIT_DIR / "anomaly_details.csv", index=False)
    print(f"\nSaved audit tables to {AUDIT_DIR}")


if __name__ == "__main__":
    main()
