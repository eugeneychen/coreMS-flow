#!/usr/bin/env python
"""Sweep noise threshold, mass tolerance and background ratio against MFAssign.

Each RAW file is processed once with permissive settings. The grid is then
evaluated by filtering that result, which is equivalent to re-running the
workflow as long as log_nsigma stays below calibration.sn_threshold (the
calibrant peaks, and so the calibration, do not change).

    nanodesi-tune [--config config.toml]

Writes output/tuning/tuning_grid.csv and tuning.png and prints the best
settings shared by all samples.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import itertools
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from nanodesi_corems import process_file
from nanodesi_corems.cli import load_and_report
from nanodesi_corems.compare import compare, load_mfassign
from nanodesi_corems.workflow import final_formula_table

NSIGMA = [150, 200, 250, 300, 350, 400, 450]
PPM = [1.0, 1.25, 1.5, 1.75, 2.0, 2.5]
RATIO = [0, 10, 20, 30, 50, 100]


def evaluate(run: dict, mfassign: pd.DataFrame, nsigma: float, ppm: float, ratio: float, dbe_o: float | None) -> dict:
    tidy = run["all"]
    tidy = tidy[tidy["Peak Height"] >= nsigma * run["summary"]["baseline_noise_std"]].copy()
    outside = (tidy["peak_type"] == "monoisotopic") & (tidy["m/z Error (ppm)"].abs() > ppm)
    tidy.loc[outside, "peak_type"] = "unassigned"
    tidy["background_flag"] = tidy["sample_to_background"] < ratio
    final = final_formula_table(tidy, dbe_o)
    m = compare(final, tidy, mfassign)["metrics"]
    return {k: m[k] for k in ("n_corems", "n_common", "n_corems_only", "n_mfassign_only",
                              "recall_of_mfassign", "precision_vs_mfassign", "f1")}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, default=None, help="config file (default: config.toml in the current folder)")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    permissive = {
        "peak_picking": {"noise_method": "log", "log_nsigma": min(NSIGMA)},
        "search": {"ppm_tolerance": max(PPM)},
        "background": {"min_sample_to_background": 0.0},
    }
    cfg = load_and_report(args.config, permissive)
    cfg["samples"] = {}  # the sweep ignores per-sample overrides
    if cfg["calibration"]["sn_threshold"] < max(NSIGMA):
        raise SystemExit("calibration.sn_threshold must be >= the largest nsigma in the grid")
    limit = cfg["search"]["max_dbe_minus_o"]
    dbe_o = None if limit < 0 else limit

    rows = []
    for raw in sorted(Path(cfg["paths"]["raw_dir"]).glob("*.raw")):
        mfassign_csv = Path(cfg["paths"]["mfassign_dir"]) / f"{raw.stem}.csv"
        if not mfassign_csv.exists():
            continue
        print(f"Processing {raw.name} ...", flush=True)
        run = process_file(raw, cfg, write=False)
        mfassign = load_mfassign(mfassign_csv)
        for nsigma, ppm, ratio in itertools.product(NSIGMA, PPM, RATIO):
            rows.append({"sample": raw.stem, "log_nsigma": nsigma, "ppm_tolerance": ppm,
                         "min_sample_to_background": ratio,
                         **evaluate(run, mfassign, nsigma, ppm, ratio, dbe_o)})

    grid = pd.DataFrame(rows)
    out = Path(cfg["paths"]["output_dir"]) / "tuning"
    out.mkdir(parents=True, exist_ok=True)
    grid.to_csv(out / "tuning_grid.csv", index=False)

    keys = ["log_nsigma", "ppm_tolerance", "min_sample_to_background"]
    mean = grid.groupby(keys)[["f1", "recall_of_mfassign", "precision_vs_mfassign"]].mean().reset_index()
    best = mean.sort_values("f1", ascending=False).iloc[0]
    print("\nBest shared settings (mean F1 over samples):")
    print(mean.sort_values("f1", ascending=False).head(8).round(4).to_string(index=False))
    at_best = grid[(grid[keys] == best[keys].to_numpy()).all(axis=1)]
    print("\nPer sample at the best setting:")
    print(at_best.drop(columns=keys).round(4).to_string(index=False))

    import matplotlib.pyplot as plt

    slices = [
        ("log_nsigma", "ppm_tolerance", "min_sample_to_background"),
        ("log_nsigma", "min_sample_to_background", "ppm_tolerance"),
        ("ppm_tolerance", "min_sample_to_background", "log_nsigma"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(17, 5))
    for ax, (ykey, xkey, fixed) in zip(axes, slices):
        piv = mean[mean[fixed] == best[fixed]].pivot(index=ykey, columns=xkey, values="f1")
        im = ax.imshow(piv.to_numpy(), aspect="auto", origin="lower", cmap="viridis")
        ax.set_xticks(range(len(piv.columns)), piv.columns)
        ax.set_yticks(range(len(piv.index)), piv.index)
        for (i, j), value in np.ndenumerate(piv.to_numpy()):
            ax.text(j, i, f"{value:.3f}", ha="center", va="center", fontsize=8,
                    color="white" if value < piv.to_numpy().mean() else "black")
        ax.set(xlabel=xkey, ylabel=ykey, title=f"Mean F1 vs MFAssign ({fixed} = {best[fixed]:g})")
        fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig(out / "tuning.png", dpi=170)
    print(f"\nGrid and figure written to {out}")


if __name__ == "__main__":
    main()
