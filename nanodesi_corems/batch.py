"""Batch processing: many RAW files, one set of settings, combined tables.

Every file is processed independently with :func:`process_file`. A file whose
outputs already exist and were made with the same settings is skipped, a file
that fails is recorded and the batch carries on. Afterwards the per-file
formula tables are combined into

* ``batch_summary.csv``     one row per file (counts, QC numbers, status)
* ``formulas_long.csv``     every formula of every file, stacked
* ``formula_matrix.csv``    formula x sample peak heights (0 = not detected)
* ``sample_overlap.csv``    pairwise Jaccard similarity of the formula lists
* ``internal_standards.csv`` and a normalised matrix, when enabled
* ``batch_overview.png``
"""

from __future__ import annotations

import hashlib
import json
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

from .config import sample_config
from .workflow import CLASS_COLORS, process_file


def discover_raw_files(raw_dir: str | Path, recursive: bool = True) -> list[Path]:
    raw_dir = Path(raw_dir)
    if not raw_dir.is_dir():
        raise FileNotFoundError(f"RAW folder not found: {raw_dir}")
    found = raw_dir.rglob("*") if recursive else raw_dir.glob("*")
    files = sorted(p for p in found if p.is_file() and p.suffix.lower() == ".raw")
    stems = [p.stem for p in files]
    duplicates = sorted({s for s in stems if stems.count(s) > 1})
    if duplicates:
        raise ValueError(f"RAW files with the same name in different folders: {duplicates}")
    return files


def config_signature(cfg: dict, sample: str) -> str:
    """Hash of every setting that affects this file's result."""
    effective = sample_config(cfg, sample)
    relevant = {k: v for k, v in effective.items() if k not in ("paths", "batch", "internal_standards", "output")}
    relevant["reference"] = Path(effective["paths"]["reference_mass_list"]).name
    return hashlib.sha256(json.dumps(relevant, sort_keys=True).encode()).hexdigest()[:16]


def _status_path(cfg: dict, sample: str) -> Path:
    return Path(cfg["paths"]["output_dir"]) / sample / f"{sample}_status.json"


def process_one(raw: Path, cfg: dict, overwrite: bool = False) -> dict:
    """Process one file of a batch; never raises."""
    sample = raw.stem
    status_path = _status_path(cfg, sample)
    signature = config_signature(cfg, sample)
    if status_path.exists() and not overwrite:
        previous = json.loads(status_path.read_text())
        if previous.get("status") == "success" and previous.get("config_signature") == signature:
            return {**previous, "reused": True}

    status = {"sample": sample, "raw_file": raw.name, "config_signature": signature, "reused": False}
    start = time.time()
    try:
        summary = process_file(raw, cfg)["summary"]
        status.update(status="success", warnings=summary["warnings"])
    except Exception as exc:  # one bad file must not stop the batch
        status.update(status="failed", error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc())
    status["seconds"] = round(time.time() - start, 1)
    status_path.parent.mkdir(parents=True, exist_ok=True)
    status_path.write_text(json.dumps(status, indent=2))
    return status


# --------------------------------------------------------------------------
# Combining results
# --------------------------------------------------------------------------

def summary_row(cfg: dict, status: dict) -> dict:
    sample = status["sample"]
    row = {"sample": sample, "status": status["status"], "reused": status.get("reused", False),
           "seconds": status.get("seconds")}
    if status["status"] != "success":
        row["error"] = status.get("error", "")
        return row
    s = json.loads((_status_path(cfg, sample).parent / f"{sample}_summary.json").read_text())
    row.update(
        sample_scans=s["n_sample_scans"],
        background_scans=s["n_background_scans"],
        noise_threshold=round(s["noise_threshold_height"], 1),
        peaks=s["n_peaks"],
        peaks_assigned=s["n_peaks_assigned"],
        background_flagged=s["n_peaks_background_flagged"],
        intensity_assigned=round(s["fraction_intensity_assigned"], 3),
        formulas=s["n_formulas"],
        **{f"n_{cls}": n for cls, n in s["formulas_by_class"].items()},
        error_mean_ppm=round(s["error_ppm_mean"], 3),
        error_rms_ppm=round(s["error_ppm_rms"], 3),
        calibration_points=s["calibration"].get("n_points", 0),
        warnings="; ".join(s["warnings"]),
    )
    return row


def load_formula_tables(cfg: dict, samples: list[str]) -> pd.DataFrame:
    """Final formula tables of the given samples, stacked."""
    out = Path(cfg["paths"]["output_dir"])
    frames = []
    for sample in samples:
        df = pd.read_csv(out / sample / f"{sample}_formulas.csv")
        df.insert(0, "sample", sample)
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def formula_matrix(long: pd.DataFrame, value: str = "Peak Height") -> pd.DataFrame:
    """Formula x sample matrix with the formula's descriptors in front."""
    descriptors = ["formula", "class", "Calculated m/z", "DBE", "H/C", "O/C"]
    info = long.drop_duplicates("formula")[descriptors].set_index("formula")
    wide = long.pivot(index="formula", columns="sample", values=value).fillna(0.0)
    wide = wide[sorted(wide.columns)]
    info["n_samples"] = (wide > 0).sum(axis=1)
    return info.join(wide).sort_values("Calculated m/z").reset_index()


def sample_overlap(long: pd.DataFrame) -> pd.DataFrame:
    """Pairwise Jaccard similarity of the samples' formula lists."""
    sets = {sample: set(group["formula"]) for sample, group in long.groupby("sample")}
    names = sorted(sets)
    data = [[len(sets[a] & sets[b]) / max(len(sets[a] | sets[b]), 1) for b in names] for a in names]
    return pd.DataFrame(data, index=names, columns=names)


def internal_standard_table(cfg: dict, samples: list[str]) -> pd.DataFrame:
    """Height of each internal standard in each file, and the scaling factor.

    Standards are read from the all-peaks table, so one that was not assigned
    a formula (or was flagged as background) still counts.
    """
    ist = cfg["internal_standards"]
    out = Path(cfg["paths"]["output_dir"])
    rows = []
    for sample in samples:
        peaks = pd.read_csv(out / sample / f"{sample}_all_peaks.csv",
                            usecols=["Index", "Calibrated m/z", "Peak Height"]).drop_duplicates("Index")
        row = {"sample": sample}
        for name, mz in ist["mz"].items():
            ppm = (peaks["Calibrated m/z"] - mz).abs() / mz * 1e6
            near = peaks[ppm <= ist["tolerance_ppm"]]
            row[name] = float(near["Peak Height"].max()) if len(near) else np.nan
        rows.append(row)
    table = pd.DataFrame(rows).set_index("sample")
    names = list(ist["mz"])
    ratios = table[names] / table[names].median()
    table["n_detected"] = table[names].notna().sum(axis=1)
    table["scaling_factor"] = ratios.median(axis=1).where(table["n_detected"] >= ist["min_detected"])
    return table.reset_index()


def batch_overview_plot(summary: pd.DataFrame, overlap: pd.DataFrame, path: Path) -> None:
    import matplotlib.pyplot as plt

    ok = summary[summary["status"] == "success"]
    n = len(ok)
    fig, axes = plt.subplots(1, 3, figsize=(17, max(4.5, 0.35 * n + 2.5)))
    y = np.arange(n)

    ax = axes[0]
    left = np.zeros(n)
    for col in [c for c in ok.columns if c.startswith("n_C")]:
        values = ok[col].fillna(0).to_numpy()
        cls = col[2:]
        ax.barh(y, values, left=left, color=CLASS_COLORS.get(cls, "#6c757d"), label=cls)
        left += values
    ax.set_yticks(y, ok["sample"])
    ax.invert_yaxis()
    ax.set(xlabel="Formulas", title="Formulas per sample")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=4)

    ax = axes[1]
    ax.barh(y, ok["error_rms_ppm"], color="#264653")
    ax.set_yticks(y, [])
    ax.invert_yaxis()
    ax.set(xlabel="RMS assignment error (ppm)", title="Mass accuracy")
    for i, (rms, pts) in enumerate(zip(ok["error_rms_ppm"], ok["calibration_points"])):
        ax.text(rms, i, f"  {int(pts)} cal. pts", va="center", fontsize=8)

    ax = axes[2]
    if len(overlap) > 1:
        im = ax.imshow(overlap.to_numpy(), vmin=0, vmax=1, cmap="viridis")
        ax.set_xticks(range(len(overlap)), overlap.columns, rotation=90, fontsize=8)
        ax.set_yticks(range(len(overlap)), overlap.index, fontsize=8)
        if len(overlap) <= 12:
            for (i, j), value in np.ndenumerate(overlap.to_numpy()):
                ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=8,
                        color="white" if value < 0.6 else "black")
        fig.colorbar(im, ax=ax, fraction=0.046)
        ax.set_title("Formula overlap (Jaccard)")
    else:
        ax.axis("off")

    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def combine(cfg: dict, statuses: list[dict]) -> dict:
    """Write the combined batch tables; returns them as DataFrames."""
    out = Path(cfg["paths"]["output_dir"]) / "batch"
    out.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame([summary_row(cfg, s) for s in statuses])
    samples = summary.loc[summary["status"] == "success", "sample"].tolist()
    result = {"summary": summary}

    if samples:
        long = load_formula_tables(cfg, samples)
        matrix = formula_matrix(long)
        overlap = sample_overlap(long)
        long.to_csv(out / "formulas_long.csv", index=False)
        matrix.to_csv(out / "formula_matrix.csv", index=False)
        overlap.to_csv(out / "sample_overlap.csv")
        result.update(long=long, matrix=matrix, overlap=overlap)

        ist = cfg["internal_standards"]
        if ist["enabled"]:
            if not ist["mz"]:
                raise ValueError("internal_standards.enabled is true but internal_standards.mz is empty")
            standards = internal_standard_table(cfg, samples)
            standards.to_csv(out / "internal_standards.csv", index=False)
            factor = standards.set_index("sample")["scaling_factor"]
            normalised = matrix.copy()
            for sample in samples:
                normalised[sample] = matrix[sample] / factor[sample]
            normalised.to_csv(out / "formula_matrix_normalised.csv", index=False)
            summary = summary.merge(standards[["sample", "n_detected", "scaling_factor"]].rename(
                columns={"n_detected": "standards_detected"}), on="sample", how="left")
            result.update(summary=summary, standards=standards, normalised=normalised)

        batch_overview_plot(summary, overlap, out / "batch_overview.png")

    summary.to_csv(out / "batch_summary.csv", index=False)
    return result


def run_batch(cfg: dict, raw_files: list[Path] | None = None, overwrite: bool = False,
              progress=print) -> dict:
    """Process every RAW file and write the combined tables."""
    if raw_files is None:
        raw_files = discover_raw_files(cfg["paths"]["raw_dir"], cfg["batch"]["recursive"])
    if not raw_files:
        raise FileNotFoundError(f"No .raw files found in {cfg['paths']['raw_dir']}")

    statuses = []
    for i, raw in enumerate(raw_files, 1):
        status = process_one(Path(raw), cfg, overwrite)
        note = "reused" if status["reused"] else f"{status['seconds']} s"
        detail = status.get("error", "") if status["status"] == "failed" else "; ".join(status.get("warnings", []))
        progress(f"[{i}/{len(raw_files)}] {raw.name}: {status['status']} ({note})" + (f"  ! {detail}" if detail else ""))
        statuses.append(status)

    result = combine(cfg, statuses)
    result["statuses"] = statuses
    return result
