"""
04_validate_and_plot.py
-----------------------
Runs automated integrity checks on the exported 4-table dataset and
generates 3 clean, publication-ready figures for the 3-4 page Data Descriptor.
"""

import hashlib
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT_DIR = Path(__file__).resolve().parent.parent
AUDIT_DIR = ROOT_DIR / "data" / "audit"
PROC_DIR = ROOT_DIR / "data" / "processed"
FIG_DIR = ROOT_DIR / "paper" / "figures"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def run_validation() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cells = pd.read_csv(PROC_DIR / "cells.csv")
    cycles = pd.read_parquet(PROC_DIR / "cycles_index.parquet")
    ts = pd.read_parquet(PROC_DIR / "timeseries_cc_cv.parquet")
    eis = pd.read_parquet(PROC_DIR / "eis_impedance.parquet")
    audit = pd.read_csv(AUDIT_DIR / "anomaly_summary.csv")

    # 1. Zero-silent-drop conservation check
    assert len(cycles) == int(audit["total_records"].sum()), "Record count mismatch vs raw audit!"

    # 2. Foreign-key checks
    valid_cells = set(cells["cell_id"])
    assert set(cycles["cell_id"]).issubset(valid_cells)
    assert set(ts["cell_id"]).issubset(valid_cells)
    assert set(eis["cell_id"]).issubset(valid_cells)

    # 3. Clean time-series integrity (no NaNs, monotonic time_s)
    clean_keys = set(
        cycles.loc[cycles["quality_tier"] == "clean_paired", ["cell_id", "raw_idx"]]
        .itertuples(index=False, name=None)
    )
    ts_clean = ts[ts.set_index(["cell_id", "raw_idx"]).index.isin(clean_keys)]
    assert not ts_clean[["time_s", "voltage_v", "current_a", "temperature_c", "charge_ah"]].isna().any().any(), \
        "NaNs found in clean_paired time-series!"

    # Check monotonic time_s on every clean cycle
    non_mono = ts_clean.groupby(["cell_id", "raw_idx"])["time_s"].apply(lambda s: (s.diff().dropna() < 0).any())
    assert not non_mono.any(), "Non-monotonic time_s found in clean_paired time-series!"

    # 4. SHA-256 verification
    for line in (ROOT_DIR / "checksums.sha256").read_text(encoding="utf-8-sig").strip().splitlines():
        expected_hash, rel_path = line.split("  ", 1)
        actual_hash = sha256_file(ROOT_DIR / rel_path)
        assert actual_hash == expected_hash, f"Checksum mismatch for {rel_path}"

    print("ALL VALIDATION CHECKS PASSED:")
    print(f"  - Conserved {len(cycles):,} / {len(cycles):,} raw records (zero silent drops)")
    print(f"  - Verified {len(ts_clean):,} clean_paired time-series rows (zero NaNs, monotonic time)")
    print(f"  - Verified {len(eis):,} EIS rows and SHA-256 checksums")
    return cells, cycles, ts, eis


def make_figures(cells: pd.DataFrame, cycles: pd.DataFrame, eis: pd.DataFrame) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Figure 1: Capacity fade across temperatures (4 C, 24 C, 43 C) for usable paired discharges
    fig, ax = plt.subplots(figsize=(6.5, 3.6), dpi=300)
    disch = cycles[(cycles["cycle_type"] == "discharge") & (cycles["quality_tier"].isin(["clean_paired", "flagged_usable"]))]
    temp_colors = {4.0: "#1f77b4", 24.0: "#2ca02c", 43.0: "#d62728"}
    labeled = set()
    for (cid, temp), grp in disch.groupby(["cell_id", "ambient_temp_c"]):
        c_key = min(temp_colors.keys(), key=lambda k: abs(k - float(temp)))
        lbl = f"{int(c_key)} °C" if c_key not in labeled else None
        labeled.add(c_key)
        ax.plot(grp["paired_cycle_id"], grp["capacity_ah"], color=temp_colors[c_key], alpha=0.65, lw=1.1, label=lbl)
    ax.axhline(1.4, color="black", ls="--", lw=1.0, label="EoL (1.4 Ah / 70% SoH)")
    ax.set_xlabel("Paired Cycle Index")
    ax.set_ylabel("Discharge Capacity (Ah)")
    ax.set_title("Usable Discharge Capacity Trajectories Across 29 NASA PCoE Cells")
    ax.legend(frameon=False, loc="lower left", ncol=2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_capacity_fade.pdf")
    fig.savefig(FIG_DIR / "fig1_capacity_fade.png")
    plt.close(fig)

    # Figure 2: Anomaly breakdown across all 29 cells
    audit = pd.read_csv(AUDIT_DIR / "anomaly_summary.csv")
    anom_cols = [
        "unpaired_charge", "unpaired_discharge", "consecutive_same_type",
        "zero_cc", "short_cc", "topup_charge", "short_discharge",
        "empty_or_nan", "zero_or_neg_capacity", "capacity_regeneration_jump"
    ]
    totals = audit[anom_cols].sum().sort_values(ascending=True)
    fig, ax = plt.subplots(figsize=(6.5, 3.4), dpi=300)
    ax.barh(totals.index, totals.values, color="#4c72b0")
    for idx, val in enumerate(totals.values):
        ax.text(val + 2, idx, str(int(val)), va="center", fontsize=8)
    ax.set_xlabel("Flagged Record Count (Across 29 Cells)")
    ax.set_title("Raw Data Anomaly Counts Identified by Automated Audit")
    ax.set_xlim(0, totals.max() * 1.15)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_anomaly_breakdown.pdf")
    fig.savefig(FIG_DIR / "fig2_anomaly_breakdown.png")
    plt.close(fig)

    # Figure 3: Example cell B0005 capacity regeneration aligned with preceding EIS sweeps
    b5 = cycles[(cycles["cell_id"] == "B0005") & (cycles["cycle_type"] == "discharge") & (cycles["capacity_ah"].notna())]
    b5_jumps = b5[b5["anomaly_flags"].fillna("").str.contains("capacity_regeneration_jump")]
    fig, ax = plt.subplots(figsize=(6.5, 3.2), dpi=300)
    ax.plot(b5["raw_idx"], b5["capacity_ah"], color="#2ca02c", lw=1.3, label="B0005 Discharge Capacity")
    ax.scatter(b5_jumps["raw_idx"], b5_jumps["capacity_ah"], color="#d62728", s=28, zorder=5,
               label="Regeneration Jump (>0.02 Ah)")
    ax.axhline(1.4, color="gray", ls="--", lw=0.9, label="EoL (1.4 Ah)")
    ax.set_xlabel("Raw Record Index (includes interleaved EIS sweeps)")
    ax.set_ylabel("Discharge Capacity (Ah)")
    ax.set_title("B0005 Capacity Regeneration Events Flagged in cycles_index")
    ax.legend(frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_regeneration_example.pdf")
    fig.savefig(FIG_DIR / "fig3_regeneration_example.png")
    plt.close(fig)
    print(f"Saved 3 figures to {FIG_DIR}")


if __name__ == "__main__":
    cells_df, cycles_df, ts_df, eis_df = run_validation()
    make_figures(cells_df, cycles_df, eis_df)
