"""Compare CoreMS formula assignments with MFAssign results for the same sample."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

MFASSIGN_COLUMNS = ["formula", "exp_mass", "theor_mass", "abundance", "err_ppm", "SNR", "group", "DBE", "O_C", "H_C"]


def load_mfassign(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    return df[MFASSIGN_COLUMNS].sort_values("theor_mass").reset_index(drop=True)


def _nearest_peak(mz: pd.Series, peaks: pd.DataFrame, ppm: float) -> pd.DataFrame:
    """Nearest CoreMS peak (calibrated m/z) to each target m/z, within ppm."""
    peaks = peaks.sort_values("Calibrated m/z")
    targets = pd.DataFrame({"target": mz.to_numpy(), "_row": np.arange(len(mz))}).sort_values("target")
    hit = pd.merge_asof(targets, peaks, left_on="target", right_on="Calibrated m/z", direction="nearest")
    too_far = (hit["Calibrated m/z"] - hit["target"]).abs() / hit["target"] * 1e6 > ppm
    hit.loc[too_far, "Calibrated m/z"] = np.nan  # callers test this column for "no peak"
    return hit.sort_values("_row").reset_index(drop=True)


def compare(final: pd.DataFrame, all_peaks: pd.DataFrame, mfassign: pd.DataFrame, match_ppm: float = 3.0) -> dict:
    """Formula-level comparison.

    Returns ``table`` (outer join on formula with a ``status`` and, for the
    formulas found by only one tool, a ``reason``) and ``metrics``.
    """
    c = final.rename(
        columns={"Calibrated m/z": "corems_mz", "Peak Height": "corems_height",
                 "m/z Error (ppm)": "corems_err_ppm", "S/N": "corems_sn"}
    )[["formula", "class", "corems_mz", "corems_height", "corems_err_ppm", "corems_sn", "DBE", "O/C", "H/C"]]
    m = mfassign.rename(
        columns={"exp_mass": "mfassign_mz", "abundance": "mfassign_abundance",
                 "err_ppm": "mfassign_err_ppm", "SNR": "mfassign_snr"}
    )
    table = c.merge(m, on="formula", how="outer", suffixes=("", "_mfassign"))
    in_c, in_m = table["corems_mz"].notna(), table["mfassign_mz"].notna()
    table["status"] = np.select([in_c & in_m, in_c, in_m], ["both", "corems_only", "mfassign_only"], default="")
    table["class"] = table["class"].fillna(table["group"])
    table["O/C"] = table["O/C"].fillna(table["O_C"])
    table["H/C"] = table["H/C"].fillna(table["H_C"])
    table["DBE"] = table["DBE"].fillna(table["DBE_mfassign"])
    table["mz"] = table["theor_mass"].fillna(table["corems_mz"])
    table = table.drop(columns=["group", "O_C", "H_C", "DBE_mfassign"])

    # Intensity scale between the two spectra, from the shared formulas.
    both = table[table["status"] == "both"]
    scale = float((both["corems_height"] / both["mfassign_abundance"]).median()) if len(both) else 1.0
    mfassign_cutoff = float(mfassign["abundance"].min()) * scale

    # Why is a formula missing from one of the two lists?
    table["reason"] = ""
    peaks = all_peaks.sort_values("Confidence Score", ascending=False).drop_duplicates("Index")
    peaks = peaks[["Calibrated m/z", "peak_type", "formula", "background_flag"]]

    only_m = table["status"] == "mfassign_only"
    hit = _nearest_peak(table.loc[only_m, "mz"], peaks, match_ppm)
    reasons = np.select(
        [
            hit["Calibrated m/z"].isna(),
            hit["background_flag"].eq(True),
            hit["peak_type"] == "unassigned",
            hit["peak_type"] == "isotopologue",
        ],
        [
            "no CoreMS peak (below noise threshold)",
            "CoreMS peak flagged as background",
            "CoreMS peak left unassigned",
            "CoreMS assigned the peak as an isotopologue",
        ],
        default="CoreMS assigned a different formula: ",
    )
    different = reasons == "CoreMS assigned a different formula: "
    reasons = np.where(different, reasons + hit["formula"].fillna("").to_numpy(), reasons)
    table.loc[only_m, "reason"] = reasons

    only_c = table["status"] == "corems_only"
    sub = table.loc[only_c]
    in_m_range = sub["mz"].between(mfassign["theor_mass"].min(), mfassign["theor_mass"].max())
    mf_hit = pd.merge_asof(
        sub[["mz"]].reset_index().sort_values("mz"), mfassign[["theor_mass", "formula"]],
        left_on="mz", right_on="theor_mass", direction="nearest",
    ).set_index("index")
    same_peak = (mf_hit["theor_mass"] - mf_hit["mz"]).abs() / mf_hit["mz"] * 1e6 <= match_ppm
    table.loc[only_c, "reason"] = np.select(
        [
            sub["corems_height"] < mfassign_cutoff,
            ~in_m_range,
            same_peak.reindex(sub.index),
        ],
        [
            "below MFAssign intensity cutoff",
            "outside MFAssign m/z range",
            "MFAssign assigned a different formula to this peak",
        ],
        default="peak above cutoff, not in MFAssign list",
    )

    n_c, n_m, n_b = int(in_c.sum()), int(in_m.sum()), int((in_c & in_m).sum())
    metrics = {
        "n_corems": n_c,
        "n_mfassign": n_m,
        "n_common": n_b,
        "n_corems_only": n_c - n_b,
        "n_mfassign_only": n_m - n_b,
        "recall_of_mfassign": n_b / n_m if n_m else np.nan,
        "precision_vs_mfassign": n_b / n_c if n_c else np.nan,
        "f1": 2 * n_b / (n_c + n_m) if (n_c + n_m) else np.nan,
        "jaccard": n_b / (n_c + n_m - n_b) if (n_c + n_m - n_b) else np.nan,
        "mfassign_abundance_recovered": float(both["mfassign_abundance"].sum() / mfassign["abundance"].sum()),
        "corems_intensity_shared": float(both["corems_height"].sum() / final["Peak Height"].sum()),
        "intensity_ratio_corems_over_mfassign": scale,
        "log_intensity_pearson_r": float(
            np.corrcoef(np.log10(both["corems_height"]), np.log10(both["mfassign_abundance"]))[0, 1]
        ) if len(both) > 2 else np.nan,
        "corems_error_ppm_rms": float(np.sqrt((final["m/z Error (ppm)"] ** 2).mean())),
        "mfassign_error_ppm_rms": float(np.sqrt((mfassign["err_ppm"] ** 2).mean())),
        "mfassign_only_reasons": table.loc[only_m, "reason"].str.replace(r": .*", "", regex=True).value_counts().to_dict(),
        "corems_only_reasons": table.loc[only_c, "reason"].value_counts().to_dict(),
        "by_class": pd.crosstab(table["class"], table["status"]).to_dict("index"),
    }
    return {"table": table.sort_values("mz").reset_index(drop=True), "metrics": metrics}


STATUS_STYLE = {
    "both": ("#2a9d8f", "both"),
    "corems_only": ("#e76f51", "CoreMS only"),
    "mfassign_only": ("#264653", "MFAssign only"),
}


def comparison_plot(sample: str, result: dict, path: Path) -> None:
    import matplotlib.pyplot as plt

    t, m = result["table"], result["metrics"]
    fig, axes = plt.subplots(2, 2, figsize=(14, 9.5))

    ax = axes[0, 0]  # mirror spectrum
    scale = m["intensity_ratio_corems_over_mfassign"]
    for status, (color, label) in STATUS_STYLE.items():
        sub = t[t["status"] == status]
        if status != "mfassign_only":
            ax.vlines(sub["mz"], 0, sub["corems_height"], color=color, lw=0.9, label=f"{label} ({len(sub)})")
        if status != "corems_only":
            ax.vlines(sub["mz"], 0, -sub["mfassign_abundance"] * scale, color=color, lw=0.9,
                      label=f"{label} ({len(sub)})" if status == "mfassign_only" else None)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_yscale("symlog", linthresh=float(t["corems_height"].min(skipna=True)))
    ax.set(xlabel="m/z", ylabel="Intensity   (MFAssign below / CoreMS above)", title="Assigned peaks")
    ax.legend(frameon=False, fontsize=9)

    ax = axes[0, 1]  # intensity agreement
    both = t[t["status"] == "both"]
    ax.scatter(both["mfassign_abundance"], both["corems_height"], s=7, color=STATUS_STYLE["both"][0], alpha=0.6)
    lim = [both["mfassign_abundance"].min() * 0.7, both["mfassign_abundance"].max() * 1.4]
    ax.plot(lim, [x * scale for x in lim], color="black", lw=0.8, label=f"y = {scale:.2f} x")
    ax.set(xscale="log", yscale="log", xlabel="MFAssign abundance", ylabel="CoreMS peak height",
           title=f"Shared formulas, r(log) = {m['log_intensity_pearson_r']:.4f}")
    ax.legend(frameon=False)

    ax = axes[1, 0]  # mass error
    bins = np.linspace(-2, 2, 41)
    ax.hist(t["corems_err_ppm"].dropna(), bins, color="#e76f51", alpha=0.6,
            label=f"CoreMS (RMS {m['corems_error_ppm_rms']:.2f} ppm)")
    ax.hist(t["mfassign_err_ppm"].dropna(), bins, color="#264653", alpha=0.6,
            label=f"MFAssign (RMS {m['mfassign_error_ppm_rms']:.2f} ppm)")
    ax.set(xlabel="Mass error (ppm)", ylabel="Formulas", title="Assignment mass error")
    ax.legend(frameon=False)

    ax = axes[1, 1]  # Van Krevelen
    for status in ("both", "corems_only", "mfassign_only"):
        color, label = STATUS_STYLE[status]
        sub = t[t["status"] == status]
        ax.scatter(sub["O/C"], sub["H/C"], s=10 if status == "both" else 22, color=color,
                   alpha=0.45 if status == "both" else 0.9, label=label, edgecolor="none")
    ax.set(xlabel="O/C", ylabel="H/C", title="Van Krevelen")
    ax.legend(frameon=False)

    fig.suptitle(
        f"{sample}: CoreMS {m['n_corems']} vs MFAssign {m['n_mfassign']} formulas, "
        f"{m['n_common']} in common", fontsize=14,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def compare_and_write(sample: str, final: pd.DataFrame, all_peaks: pd.DataFrame, mfassign_csv: Path, out_dir: Path) -> dict:
    result = compare(final, all_peaks, load_mfassign(mfassign_csv))
    out_dir.mkdir(parents=True, exist_ok=True)
    result["table"].to_csv(out_dir / f"{sample}_vs_mfassign.csv", index=False)
    (out_dir / f"{sample}_vs_mfassign.json").write_text(json.dumps(result["metrics"], indent=2))
    comparison_plot(sample, result, out_dir / f"{sample}_vs_mfassign.png")
    return result
