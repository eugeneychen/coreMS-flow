#!/usr/bin/env python
"""Process every RAW file in a folder and combine the results.

    nanodesi-batch                           # all files in paths.raw_dir
    nanodesi-batch --raw-dir /data/run7 --output-dir results/run7
    nanodesi-batch --overwrite          # ignore existing results
    nanodesi-batch --compare            # also compare with MFAssign tables

Files already processed with the same settings are reused; a failed file is
reported and the rest of the batch continues.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import sys
import warnings
from pathlib import Path

import pandas as pd

from nanodesi_corems.cli import load_and_report
from nanodesi_corems.batch import run_batch
from nanodesi_corems.compare import compare_and_write


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, default=None, help="config file (default: config.toml in the current folder)")
    parser.add_argument("--raw-dir", type=Path, help="override paths.raw_dir")
    parser.add_argument("--output-dir", type=Path, help="override paths.output_dir")
    parser.add_argument("--overwrite", action="store_true", help="reprocess files that already have results")
    parser.add_argument("--compare", action="store_true", help="compare with MFAssign tables where available")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    cfg = load_and_report(args.config)
    if args.raw_dir:
        cfg["paths"]["raw_dir"] = str(args.raw_dir.resolve())
    if args.output_dir:
        cfg["paths"]["output_dir"] = str(args.output_dir.resolve())
    out = Path(cfg["paths"]["output_dir"])

    result = run_batch(cfg, overwrite=args.overwrite)
    summary = result["summary"]

    if args.compare:
        for sample in summary.loc[summary["status"] == "success", "sample"]:
            mfassign_csv = Path(cfg["paths"]["mfassign_dir"]) / f"{sample}.csv"
            if mfassign_csv.exists():
                final = pd.read_csv(out / sample / f"{sample}_formulas.csv")
                all_peaks = pd.read_csv(out / sample / f"{sample}_all_peaks.csv")
                m = compare_and_write(sample, final, all_peaks, mfassign_csv, out / sample)["metrics"]
                print(f"  {sample} vs MFAssign: {m['n_common']} common, "
                      f"{m['n_corems_only']} CoreMS only, {m['n_mfassign_only']} MFAssign only")

    columns = [c for c in ("sample", "status", "sample_scans", "peaks", "formulas", "error_rms_ppm",
                           "calibration_points", "scaling_factor", "warnings") if c in summary.columns]
    print()
    print(summary[columns].to_string(index=False))
    failed = summary[summary["status"] != "success"]
    for _, row in failed.iterrows():
        print(f"FAILED {row['sample']}: {row['error']}", file=sys.stderr)
    print(f"\nCombined tables written to {out / 'batch'}")
    return 1 if len(failed) else 0


if __name__ == "__main__":
    sys.exit(main())
