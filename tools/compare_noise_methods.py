#!/usr/bin/env python
"""Compare CoreMS's noise-threshold methods on the RAW files of this project.

    python tools/compare_noise_methods.py [--config config.toml]

Every method ends in one flat abundance threshold; they differ in how that
height is derived from the spectrum, and in the S/N values they report. Three
tests, written to <output_dir>/noise_methods/:

1. noise_estimates.csv   the noise each method measures, and whether it follows
                         the real noise when fewer scans are averaged. The
                         reference is the "reproducibility floor": the sample
                         scans are split into two interleaved halves and the
                         floor is the height above which >= 95% of the peaks
                         of one half are also found in the other.
2. method_grid.csv       the whole workflow at several settings per method:
                         threshold height, peaks, calibration points, formulas
                         and, where an MFAssign table exists, the agreement.
3. noise_methods.png     both of the above.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import copy
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from nanodesi_corems import load_config, process_file  # noqa: E402
from nanodesi_corems import workflow as wf  # noqa: E402
from nanodesi_corems.batch import discover_raw_files  # noqa: E402
from nanodesi_corems.compare import compare, load_mfassign  # noqa: E402
from nanodesi_corems.config import sample_config  # noqa: E402

# method -> (config key of its parameter, values to test)
GRID = {
    "log": ("log_nsigma", [100, 200, 300, 400, 500]),
    "minima": ("minima_nstd", [3, 6, 10, 20, 40]),
    "signal_noise": ("min_s2n", [0.03, 0.06, 0.1, 0.15, 0.25]),
    "relative_abundance": ("relative_abundance_percent", [0.01, 0.02, 0.04, 0.06, 0.1]),
    "absolute_abundance": ("absolute_abundance", [500, 1000, 1500, 2000, 3000]),
}
SCAN_COUNTS = [10, 30, 100, None]  # None = all sample scans
COLORS = {"log": "#2a9d8f", "minima": "#e9c46a", "signal_noise": "#e76f51",
          "relative_abundance": "#457b9d", "absolute_abundance": "#6c757d"}


def with_method(cfg: dict, method: str, value: float | None = None) -> dict:
    out = copy.deepcopy(cfg)
    out["peak_picking"]["noise_method"] = method
    if value is not None:
        out["peak_picking"][GRID[method][0]] = value
    return out


def evenly_spaced(scans: list[int], n: int | None) -> list[int]:
    if n is None or n >= len(scans):
        return scans
    return [scans[i] for i in np.linspace(0, len(scans) - 1, n).round().astype(int)]


def peak_table(reader, scans: list[int], cfg: dict) -> tuple[np.ndarray, np.ndarray]:
    wf.apply_peak_picking_settings(cfg)
    spectrum = wf.average_spectrum(reader, scans, cfg)
    return (np.array([p.mz_exp for p in spectrum.mspeaks]), np.array([p.abundance for p in spectrum.mspeaks]))


def reproducibility_floor(reader, scans: list[int], cfg: dict, ppm: float = 2.0, level: float = 0.95) -> float:
    """Height above which peaks of one half of the scans recur in the other."""
    low = with_method(cfg, "log", 3)
    mz_a, h_a = peak_table(reader, scans[0::2], low)
    mz_b, _ = peak_table(reader, scans[1::2], low)
    mz_b = np.sort(mz_b)
    pos = np.clip(np.searchsorted(mz_b, mz_a), 1, len(mz_b) - 1)
    nearest = np.minimum(np.abs(mz_b[pos] - mz_a), np.abs(mz_b[pos - 1] - mz_a))
    matched = nearest / mz_a * 1e6 <= ppm
    edges = np.logspace(np.log10(h_a.min()), np.log10(h_a.max()), 60)
    which = np.digitize(h_a, edges)
    floor = edges[0]
    for b in range(len(edges), 0, -1):  # walk down from the most intense bin
        in_bin = which == b
        if in_bin.sum() >= 5 and matched[in_bin].mean() < level:
            floor = edges[min(b, len(edges) - 1)]
            break
    return float(floor)


def noise_estimates(raw: Path, cfg: dict) -> list[dict]:
    """What each method measures, for several numbers of averaged scans."""
    reader = wf.open_reader(raw, cfg)
    rows = []
    try:
        scans = wf.select_scans(wf.scan_table(reader, cfg), cfg)
        sample_scans = scans.loc[scans["role"] == "sample", "scan"].tolist()
        for n in SCAN_COUNTS:
            subset = evenly_spaced(sample_scans, n)
            floor = reproducibility_floor(reader, subset, cfg)
            for method in GRID:
                m_cfg = with_method(cfg, method)
                wf.apply_peak_picking_settings(m_cfg)
                spectrum = wf.average_spectrum(reader, subset, m_cfg)
                rows.append({
                    "sample": raw.stem, "n_scans": len(subset), "method": method,
                    "noise": float(spectrum.baseline_noise), "noise_std": float(spectrum.baseline_noise_std),
                    "base_peak": float(np.max(spectrum.abundance_profile)),
                    "reproducibility_floor": floor,
                })
    finally:
        reader.close_file()
    return rows


def grid_row(raw: Path, cfg: dict, method: str, value: float, mfassign: pd.DataFrame | None) -> dict:
    row = {"sample": raw.stem, "method": method, "parameter": GRID[method][0], "value": value}
    try:
        result = process_file(raw, with_method(cfg, method, value), write=False)
    except Exception as exc:
        return {**row, "error": f"{type(exc).__name__}: {exc}"}
    s = result["summary"]
    row.update(threshold=s["noise_threshold_height"], peaks=s["n_peaks"],
               calibration_points=s["calibration"].get("n_points", 0),
               calibration_shift_ppm=s["calibration"]["max_shift_ppm"],
               formulas=s["n_formulas"], error_rms_ppm=s["error_ppm_rms"],
               median_sn=float(result["final"]["S/N"].median()))
    if mfassign is not None:
        m = compare(result["final"], result["all"], mfassign)["metrics"]
        row.update(common=m["n_common"], corems_only=m["n_corems_only"],
                   mfassign_only=m["n_mfassign_only"], f1=m["f1"])
    return row


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    pd.set_option("display.width", 250)

    import matplotlib.pyplot as plt

    cfg = load_config(args.config)
    cfg["samples"] = {}  # one setting for every file is the point of the test
    raw_files = discover_raw_files(cfg["paths"]["raw_dir"], cfg["batch"]["recursive"])
    out = Path(cfg["paths"]["output_dir"]) / "noise_methods"
    out.mkdir(parents=True, exist_ok=True)

    estimates, grid = [], []
    for raw in raw_files:
        print(f"{raw.name}: noise estimates ...", flush=True)
        estimates += noise_estimates(raw, sample_config(cfg, raw.stem))
        mfassign_csv = Path(cfg["paths"]["mfassign_dir"]) / f"{raw.stem}.csv"
        mfassign = load_mfassign(mfassign_csv) if mfassign_csv.exists() else None
        print(f"{raw.name}: workflow grid ...", flush=True)
        for method, (_, values) in GRID.items():
            grid += [grid_row(raw, cfg, method, value, mfassign) for value in values]

    estimates = pd.DataFrame(estimates)
    grid = pd.DataFrame(grid)
    estimates.to_csv(out / "noise_estimates.csv", index=False)
    grid.to_csv(out / "method_grid.csv", index=False)

    print("\n1. Noise each method measures (noise_std is what S/N and the threshold are built on)")
    wide = estimates.pivot_table(index=["sample", "n_scans"], columns="method", values="noise_std")
    wide["reproducibility_floor"] = estimates.groupby(["sample", "n_scans"])["reproducibility_floor"].first()
    print(wide.round(1).to_string())

    print("\n2. Workflow results per method and setting")
    print(grid.drop(columns=["parameter"]).round(3).to_string(index=False))

    if "f1" in grid:
        print("\n3. Best single setting for all files (mean F1 against MFAssign)")
        mean = grid.groupby(["method", "value"])["f1"].agg(["mean", "min"]).reset_index()
        best = mean.loc[mean.groupby("method")["mean"].idxmax()].sort_values("mean", ascending=False)
        print(best.rename(columns={"mean": "mean_f1", "min": "worst_file_f1"}).round(4).to_string(index=False))

    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    ax = axes[0]
    for (sample, method), g in estimates.groupby(["sample", "method"]):
        if method in ("relative_abundance", "absolute_abundance"):
            continue  # these two do not estimate noise
        ax.plot(g["n_scans"], g["noise_std"], marker="o", color=COLORS[method],
                ls="-" if sample == estimates["sample"].iloc[0] else "--", label=f"{method}, {sample}")
    for i, (sample, g) in enumerate(estimates.drop_duplicates(["sample", "n_scans"]).groupby("sample")):
        ax.plot(g["n_scans"], g["reproducibility_floor"], marker="s", color="black",
                ls="-" if i == 0 else "--", label=f"reproducibility floor, {sample}")
    ax.set(xscale="log", yscale="log", xlabel="Scans averaged", ylabel="Abundance",
           title="Noise estimate vs. scans averaged")
    ax.legend(frameon=False, fontsize=7)

    ok = grid.dropna(subset=["threshold"]) if "threshold" in grid else grid.iloc[0:0]
    for ax, column, title in ((axes[1], "formulas", "Formulas vs. threshold height"),
                              (axes[2], "calibration_points", "Calibration points vs. threshold height")):
        for (sample, method), g in ok.groupby(["sample", "method"]):
            ax.plot(g["threshold"], g[column], marker="o", color=COLORS[method],
                    ls="-" if sample == grid["sample"].iloc[0] else "--",
                    label=method if sample == grid["sample"].iloc[0] else None)
        ax.set(xscale="log", xlabel="Threshold height (abundance)", ylabel=column.replace("_", " "), title=title)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "noise_methods.png", dpi=170)
    print(f"\nTables and figure written to {out}")


if __name__ == "__main__":
    main()
