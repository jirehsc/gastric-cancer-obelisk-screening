#!/usr/bin/env python3
"""Prepare cohort annotations and split SRA runs across desktop and laptop."""

import argparse
from pathlib import Path
import pandas as pd


def classify_cohort(row: pd.Series) -> tuple[str, str]:
    study = str(row.get("SRA Study", "")).strip()
    sample_name = str(row.get("Sample_name", "")).strip()
    cell_line = str(row.get("cell_line", "")).strip()

    if study == "ERP177013":
        if sample_name.startswith("GT"):
            return "Primary_Tissue", "Tumor_GT"
        if sample_name.startswith("GN"):
            return "Primary_Tissue", "Normal_GN"
        return "Primary_Tissue", "Other_Tissue"

    label = cell_line if cell_line and cell_line.lower() != "nan" else study
    return "Negative_Control_CellLine", f"CellLine_{label}"


def main() -> None:
    parser = argparse.ArgumentParser(description="Split Metadata.csv into run lists.")
    parser.add_argument("--metadata", default="data/Metadata.csv", help="Input Metadata.csv")
    parser.add_argument("--out-dir", default="data", help="Output directory for run lists")
    parser.add_argument(
        "--desktop-frac",
        type=float,
        default=0.60,
        help="Fraction of runs assigned to desktop (default: 0.60)",
    )
    args = parser.parse_args()

    meta_path = Path(args.metadata)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(meta_path)
    if "Run" not in df.columns:
        raise ValueError("Expected 'Run' column in Metadata.csv")

    groups = df.apply(classify_cohort, axis=1)
    df["Cohort_Group"] = [g[0] for g in groups]
    df["Tissue_Status"] = [g[1] for g in groups]

    # Save enriched metadata back to data/Metadata.csv
    df.to_csv(meta_path, index=False)

    # Interleave primary runs and place negative controls at the tail
    primary_runs = df[df["Cohort_Group"] == "Primary_Tissue"]["Run"].astype(str).tolist()
    negctrl_runs = df[df["Cohort_Group"] != "Primary_Tissue"]["Run"].astype(str).tolist()
    ordered_runs = primary_runs + negctrl_runs

    split_idx = int(round(len(ordered_runs) * args.desktop_frac))
    desktop_runs = ordered_runs[:split_idx]
    mac_runs = ordered_runs[split_idx:]

    (out_dir / "runs_desktop.txt").write_text("\n".join(desktop_runs) + "\n")
    (out_dir / "runs_mac.txt").write_text("\n".join(mac_runs) + "\n")

    print(f"Total runs: {len(ordered_runs)}")
    print(f"  Primary_Tissue (GT/GN): {len(primary_runs)}")
    print(f"  Negative_Control_CellLine: {len(negctrl_runs)}")
    print(f"Desktop runs ({len(desktop_runs)}) -> {out_dir / 'runs_desktop.txt'}")
    print(f"Mac runs     ({len(mac_runs)}) -> {out_dir / 'runs_mac.txt'}")


if __name__ == "__main__":
    main()
