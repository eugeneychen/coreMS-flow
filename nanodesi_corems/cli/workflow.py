#!/usr/bin/env python
"""Run the nanoDESI CoreMS workflow on RAW files and compare with MFAssign.

    nanodesi-run                                 # every .raw in paths.raw_dir
    nanodesi-run raw/sample.raw        # selected files
    nanodesi-run --config my.toml --no-compare
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import json
import warnings
from pathlib import Path

import pandas as pd

from nanodesi_corems import process_file
from nanodesi_corems.cli import load_and_report
from nanodesi_corems.compare import compare_and_write


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("raw_files", nargs="*", type=Path, help="RAW files (default: all in paths.raw_dir)")
    parser.add_argument("--config", type=Path, default=None, help="config file (default: config.toml in the current folder)")
    parser.add_argument("--no-compare", action="store_true", help="skip the MFAssign comparison")
    args = parser.parse_args()

    warnings.filterwarnings("ignore")
    cfg = load_and_report(args.config)
    raw_files = args.raw_files or sorted(Path(cfg["paths"]["raw_dir"]).glob("*.raw"))
    if not raw_files:
        parser.error(f"No .raw files found in {cfg['paths']['raw_dir']}")
    out_root = Path(cfg["paths"]["output_dir"])

    rows = []
    for raw in raw_files:
        print(f"Processing {raw.name} ...", flush=True)
        result = process_file(raw, cfg)
        s = result["summary"]
        row = {
            "sample": s["sample"], "sample_scans": s["n_sample_scans"], "peaks": s["n_peaks"],
            "formulas": s["n_formulas"], "error_rms_ppm": round(s["error_ppm_rms"], 3),
            "calibration_points": s["calibration"].get("n_points"),
        }
        for warning in s["warnings"]:
            print(f"  warning: {warning}")
        mfassign_csv = Path(cfg["paths"]["mfassign_dir"]) / f"{raw.stem}.csv"
        if not args.no_compare and mfassign_csv.exists():
            m = compare_and_write(raw.stem, result["final"], result["all"], mfassign_csv, out_root / raw.stem)["metrics"]
            row.update(
                mfassign=m["n_mfassign"], common=m["n_common"], corems_only=m["n_corems_only"],
                mfassign_only=m["n_mfassign_only"], recall=round(m["recall_of_mfassign"], 4),
                precision=round(m["precision_vs_mfassign"], 4),
            )
        rows.append(row)

    summary = pd.DataFrame(rows)
    summary.to_csv(out_root / "summary.csv", index=False)
    print()
    print(summary.to_string(index=False))
    print(f"\nResults written to {out_root}")


if __name__ == "__main__":
    main()
