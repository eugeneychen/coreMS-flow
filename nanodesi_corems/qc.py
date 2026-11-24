"""Diagnostic figure for one processed file.

Four panels, one per decision the workflow makes:

* noise threshold: profile spectrum in the busiest 1 Da window with the
  threshold and the picked peaks;
* calibration: error of the reference-list matches before and after;
* background: sample/background ratio of the assigned peaks and the cutoff;
* assignment: assigned and unassigned peaks by intensity.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def load_reference_list(path: str | Path) -> pd.DataFrame:
    """Reference mass list in the Bruker-style .ref format CoreMS uses."""
    ref = pd.read_csv(path, sep=r"\s+", comment="#", header=None, usecols=[0, 1], names=["formula", "mz"])
    return ref.sort_values("mz").reset_index(drop=True)


def reference_matches(tidy: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Calibrant peaks matched to the reference list, with errors in ppm."""
    c = cfg["calibration"]
    peaks = tidy.drop_duplicates("Index")
    peaks = peaks.loc[peaks["S/N"] > c["sn_threshold"], ["m/z", "Calibrated m/z"]].sort_values("m/z")
    ref = load_reference_list(cfg["paths"]["reference_mass_list"])
    hit = pd.merge_asof(ref, peaks, left_on="mz", right_on="m/z", direction="nearest",
                        tolerance=c["match_tolerance_da"]).dropna(subset=["m/z"])
    hit["raw_error_ppm"] = (hit["m/z"] - hit["mz"]) / hit["mz"] * 1e6
    hit["calibrated_error_ppm"] = (hit["Calibrated m/z"] - hit["mz"]) / hit["mz"] * 1e6
    return hit


def diagnostics_plot(sample: str, profile_mz: np.ndarray, profile_abundance: np.ndarray,
                     tidy: pd.DataFrame, summary: dict, cfg: dict, path: Path) -> None:
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(14, 9))
    peaks = tidy.drop_duplicates("Index")
    threshold = summary["noise_threshold_height"]

    ax = axes[0, 0]
    nominal = int(peaks["m/z"].round().value_counts().idxmax())
    window = (profile_mz > nominal - 0.3) & (profile_mz < nominal + 0.5)
    ax.plot(profile_mz[window], np.clip(profile_abundance[window], 1e-1, None), color="#343a40", lw=0.8)
    ax.axhline(threshold, color="#e76f51", lw=1, label=f"threshold ({threshold:.0f})")
    ax.axhline(summary["baseline_noise"], color="#e9c46a", lw=1, label=f"baseline noise ({summary['baseline_noise']:.1f})")
    in_window = peaks[peaks["m/z"].between(nominal - 0.3, nominal + 0.5)]
    ax.scatter(in_window["m/z"], in_window["Peak Height"], s=22, color="#2a9d8f", zorder=3,
               label=f"picked peaks ({len(in_window)})")
    ax.set(yscale="log", xlabel="m/z", ylabel="Abundance", title=f"Noise threshold, m/z {nominal}")
    ax.legend(frameon=False, fontsize=9)

    ax = axes[0, 1]
    try:
        hit = reference_matches(tidy, cfg)
        ax.scatter(hit["mz"], hit["raw_error_ppm"], s=10, color="#adb5bd", label="before")
        ax.scatter(hit["mz"], hit["calibrated_error_ppm"], s=10, color="#2a9d8f", label="after")
        title = f"Calibration: {len(hit)} reference matches"
    except FileNotFoundError:
        title = "Calibration: reference list not found"
    ax.axhline(0, color="black", lw=0.6)
    ax.set(xlabel="Reference m/z", ylabel="Error (ppm)", title=title, ylim=(-3, 3))
    ax.legend(frameon=False, fontsize=9)

    ax = axes[1, 0]
    mono = tidy[tidy["peak_type"] == "monoisotopic"].drop_duplicates("Index")
    ratio = np.log10(mono["sample_to_background"].clip(lower=1, upper=1e5))
    ax.hist(ratio, bins=50, color="#2a9d8f")
    cutoff = cfg["background"]["min_sample_to_background"]
    if cutoff > 0:
        ax.axvline(np.log10(cutoff), color="#e76f51", lw=1.2, label=f"cutoff ({cutoff:g})")
        ax.legend(frameon=False, fontsize=9)
    ax.set(xlabel="log10 sample / background (clipped at 5)", ylabel="Assigned peaks",
           title=f"Background: {summary['n_peaks_background_flagged']} peaks flagged")

    ax = axes[1, 1]
    bins = np.linspace(np.log10(peaks["Peak Height"].min()), np.log10(peaks["Peak Height"].max()), 40)
    assigned = peaks["assigned"]
    ax.hist([np.log10(peaks.loc[assigned, "Peak Height"]), np.log10(peaks.loc[~assigned, "Peak Height"])],
            bins=bins, stacked=True, color=["#2a9d8f", "#ced4da"], label=["assigned", "unassigned"])
    ax.set(xlabel="log10 peak height", ylabel="Peaks",
           title=f"Assignment: {summary['n_peaks_assigned']} of {summary['n_peaks']} peaks, "
                 f"{100 * summary['fraction_intensity_assigned']:.0f}% of intensity")
    ax.legend(frameon=False, fontsize=9)

    fig.suptitle(f"{sample}: diagnostics", fontsize=14)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def qc_warnings(summary: dict, cfg: dict) -> list[str]:
    """Plain-language warnings for results that deserve a look."""
    out = []
    cal = summary["calibration"]
    if cfg["calibration"]["enabled"]:
        if not cal.get("calibrated"):
            out.append("calibration did not run (fewer than 2 reference matches)")
        elif cal["n_points"] < 10:
            out.append(f"only {cal['n_points']} calibration points")
        if cal.get("max_shift_ppm", 0) > 3:
            out.append(f"calibration moved peaks by up to {cal['max_shift_ppm']:.1f} ppm; check reference matching")
    if summary["n_sample_scans"] < 10:
        out.append(f"only {summary['n_sample_scans']} sample scans were averaged")
    if cfg["background"]["enabled"]:
        n_bg = summary["n_background_scans"]
        if n_bg == 0:
            out.append("no background scans found; background filter not applied")
        elif cfg["background"].get("method") == "pre_contact" and n_bg < cfg["background"]["min_scans"]:
            out.append(f"only {n_bg} pre-contact background scans; the background spectrum is noisy")
    if summary["fraction_intensity_assigned"] < 0.5:
        out.append(f"only {100 * summary['fraction_intensity_assigned']:.0f}% of peak intensity was assigned")
    if abs(summary["error_ppm_mean"]) > 0.5:
        out.append(f"mean assignment error is {summary['error_ppm_mean']:+.2f} ppm (systematic offset)")
    return out
