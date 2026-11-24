"""nanoDESI-HRMS processing with CoreMS: RAW file -> molecular formula table.

Steps for one Thermo RAW file (direct-infusion style nanoDESI acquisition):

1. Build the scan table (TIC, optional tracer-ion EIC) and choose sample scans.
2. Average the sample scans (Thermo averager) into one profile spectrum.
3. Pick peaks above the noise threshold.
4. Flag peaks that are also present in the background scans (by default the
   scans before the probe reaches the sample).
5. Recalibrate the m/z axis against a reference mass list.
6. Assign molecular formulas (CoreMS formula database search).
7. Reduce to one formula per peak and export tables, a summary and plots.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .config import sample_config
from .qc import diagnostics_plot, qc_warnings
from .runtime import init_thermo_runtime

ELEMENT_ORDER = ("C", "H", "O", "N", "S", "P", "Cl", "Br", "Na", "K")


# --------------------------------------------------------------------------
# Scans
# --------------------------------------------------------------------------

def scan_table(reader: Any, cfg: dict) -> pd.DataFrame:
    """TIC (and, if needed, the tracer-ion EIC) for every MS1 scan."""
    tic = reader.get_tic(ms_type="MS", peak_detection=False, smooth=False, plot=False)[0]
    df = pd.DataFrame(
        {
            "scan": np.asarray(tic.scans, dtype=int),
            "time_min": np.asarray(tic.time, dtype=float),
            "tic": np.asarray(tic.tic, dtype=float),
        }
    )
    if cfg["scans"]["method"] == "top_n_tracer":
        reader.chromatogram_settings.eic_tolerance_ppm = float(cfg["scans"]["tracer_ppm"])
        target = float(cfg["scans"]["tracer_mz"])
        eics, _ = reader.get_eics(
            target_mzs=[target], tic_data=tic, ms_type="MS",
            peak_detection=False, smooth=False, plot=False,
        )
        eic = eics[min(eics, key=lambda k: abs(float(k) - target))]
        tracer = pd.Series(np.asarray(eic.eic, dtype=float), index=np.asarray(eic.scans, dtype=int))
        df["tracer"] = df["scan"].map(tracer).fillna(0.0)
    return df


def contact_onset(tic: np.ndarray, baseline_scans: int = 10, factor: float = 3.0, run: int = 5) -> int | None:
    """Position of the first scan with the probe on the sample, or None.

    The baseline is the median TIC of the first ``baseline_scans`` scans. Contact
    is the start of the first ``run`` consecutive scans above ``factor`` x
    baseline. None means no such rise: the file starts on the sample, or the
    probe never reaches it.
    """
    tic = np.asarray(tic, dtype=float)
    n, run = int(baseline_scans), int(run)
    if n < 1 or run < 1 or len(tic) < n + run:
        return None
    high = tic > factor * np.median(tic[:n])
    # number of high scans in every window of length ``run``
    in_window = np.convolve(high, np.ones(run, dtype=int), mode="valid")
    starts = np.flatnonzero(in_window == run)
    return int(starts[0]) if len(starts) else None


def select_scans(scans: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Add a ``role`` column: sample, background or unused."""
    s, b = cfg["scans"], cfg["background"]
    method = s["method"]
    in_time = scans["time_min"] >= s["time_start"]
    if s["time_end"] > 0:
        in_time &= scans["time_min"] <= s["time_end"]
    if method == "tic_window":
        is_sample = in_time & (scans["tic"] >= s["tic_min"])
        if s["tic_max"] > 0:
            is_sample &= scans["tic"] <= s["tic_max"]
    elif method == "top_n_tracer":
        top = scans[in_time].nlargest(int(s["top_n"]), "tracer")["scan"]
        is_sample = scans["scan"].isin(top)
    elif method == "all":
        is_sample = in_time.copy()
    else:
        raise ValueError(f"Unknown scans.method: {method}")

    out = scans.copy()
    out["role"] = "unused"
    out.loc[is_sample, "role"] = "sample"
    if b["enabled"]:
        if b["method"] == "pre_contact":
            onset = contact_onset(out["tic"].to_numpy(), b["baseline_scans"], b["onset_factor"], b["onset_run"])
            before = np.zeros(len(out), dtype=bool)
            if onset is not None:
                before[: max(onset - int(b["guard_scans"]), 0)] = True
            out.attrs["contact_onset_scan"] = None if onset is None else int(out["scan"].iloc[onset])
            out.loc[~is_sample & before, "role"] = "background"
        elif b["method"] == "tic_max":
            out.loc[~is_sample & (out["tic"] <= b["tic_max"]), "role"] = "background"
        else:
            raise ValueError(f"Unknown background.method: {b['method']}")
    if not (out["role"] == "sample").any():
        raise RuntimeError("No sample scans were selected; check the [scans] settings.")
    return out


# --------------------------------------------------------------------------
# Spectrum: averaging, peak picking, background, calibration, assignment
# --------------------------------------------------------------------------

def apply_peak_picking_settings(cfg: dict) -> None:
    """Set the global CoreMS parameters used when a spectrum is created."""
    from corems.encapsulation.factory.parameters import MSParameters

    p, c = cfg["peak_picking"], cfg["calibration"]
    ms = MSParameters.mass_spectrum
    ms.noise_threshold_method = p["noise_method"]
    ms.noise_threshold_log_nsigma = p["log_nsigma"]
    ms.noise_threshold_min_relative_abundance = p["relative_abundance_percent"]
    ms.noise_threshold_absolute_abundance = p["absolute_abundance"]
    ms.noise_threshold_min_s2n = p["min_s2n"]
    ms.noise_threshold_min_std = p["minima_nstd"]
    ms.noise_min_mz = ms.min_picking_mz = p["mz_min"]
    ms.noise_max_mz = ms.max_picking_mz = p["mz_max"]
    ms.calib_sn_threshold = c["sn_threshold"]
    ms.calib_pol_order = int(c["poly_order"])
    ms.calibration_ref_match_method = "merged"
    ms.calibration_ref_match_tolerance = c["match_tolerance_da"]
    ms.verbose_processing = False
    MSParameters.ms_peak.peak_min_prominence_percent = p["min_prominence_percent"]
    MSParameters.ms_peak.legacy_resolving_power = False  # Orbitrap data


def average_spectrum(reader: Any, scan_numbers: list[int], cfg: dict, pick_peaks: bool = True) -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        return reader.get_average_mass_spectrum_by_scanlist(
            [int(x) for x in scan_numbers], pick_peaks, float(cfg["scans"]["averaging_ppm"])
        )


def background_heights(peak_mz: np.ndarray, background: Any, ppm: float) -> np.ndarray:
    """Maximum background profile intensity within +/- ppm of each peak."""
    mz = np.asarray(background.mz_exp_profile, dtype=float)
    ab = np.asarray(background.abundance_profile, dtype=float)
    order = np.argsort(mz)
    mz, ab = mz[order], ab[order]
    lo = np.searchsorted(mz, peak_mz * (1 - ppm * 1e-6), side="left")
    hi = np.searchsorted(mz, peak_mz * (1 + ppm * 1e-6), side="right")
    return np.array([ab[i:j].max() if j > i else 0.0 for i, j in zip(lo, hi)])


def calibrate(spectrum: Any, cfg: dict) -> dict:
    from corems.mass_spectrum.calc.Calibration import MzDomainCalibration

    MzDomainCalibration(spectrum, cfg["paths"]["reference_mass_list"]).run()
    get = lambda name: getattr(spectrum, name, None)  # noqa: E731
    return {
        "calibrated": bool(get("is_calibrated")),
        "n_points": int(get("calibration_points") or 0),
        "rms_ppm": float(get("calibration_RMS") or np.nan),
        "raw_error_median_ppm": float(get("calibration_raw_error_median") or np.nan),
        "raw_error_std_ppm": float(get("calibration_raw_error_stdev") or np.nan),
    }


def assign_formulas(spectrum: Any, cfg: dict) -> None:
    from corems.molecular_id.search.molecularFormulaSearch import SearchMolecularFormulas

    s = cfg["search"]
    db = Path(cfg["paths"]["output_dir"]) / "corems_molformula.db"
    db.parent.mkdir(parents=True, exist_ok=True)

    st = spectrum.molecular_search_settings
    st.url_database = f"sqlite:///{db}"
    st.verbose_processing = False
    st.min_ppm_error, st.max_ppm_error = -abs(s["ppm_tolerance"]), abs(s["ppm_tolerance"])
    st.min_dbe, st.max_dbe = s["min_dbe"], s["max_dbe"]
    st.min_oc_filter, st.max_oc_filter = s["min_oc"], s["max_oc"]
    st.min_hc_filter, st.max_hc_filter = s["min_hc"], s["max_hc"]
    st.usedAtoms = {el: tuple(bounds) for el, bounds in s["atoms"].items()}
    st.isProtonated, st.isRadical, st.isAdduct = s["deprotonated"], s["radical"], s["adduct"]
    st.score_method = s["score_method"]
    st.use_min_peaks_filter = False
    st.use_isotopologue_filter = False
    SearchMolecularFormulas(spectrum, first_hit=False).run_worker_mass_spectrum()


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

def hill_formula(row: pd.Series) -> str:
    parts = []
    for el in ELEMENT_ORDER:
        n = row.get(el)
        if pd.notna(n) and n > 0:
            parts.append(el if int(n) == 1 else f"{el}{int(n)}")
    return "".join(parts)


def element_class(row: pd.Series) -> str:
    return "".join(el for el in ELEMENT_ORDER if pd.notna(row.get(el)) and row.get(el) > 0)


def tidy_assignments(raw: pd.DataFrame) -> pd.DataFrame:
    """Annotate CoreMS's candidate table (one row per peak/candidate pair)."""
    df = raw.copy()
    df["assigned"] = df["Molecular Formula"].notna()
    iso = df["Is Isotopologue"].fillna(0).astype(bool)
    mono = df["assigned"] & ~iso
    df["formula"] = ""
    df.loc[mono, "formula"] = df.loc[mono].apply(hill_formula, axis=1)
    df["class"] = ""
    df.loc[mono, "class"] = df.loc[mono].apply(element_class, axis=1)
    df["n_candidates"] = df["Index"].map(df.loc[mono].groupby("Index")["formula"].nunique()).fillna(0).astype(int)
    df["peak_type"] = np.select(
        [mono, df["assigned"] & iso], ["monoisotopic", "isotopologue"], default="unassigned"
    )
    # A monoisotopic assignment is supported when its 13C peak was also found.
    confirmed = set(df.loc[df["assigned"] & iso, "Mono Isotopic Index"].dropna().astype(int))
    df["has_isotopologue"] = mono & df["Index"].isin(confirmed)
    return df


def final_formula_table(tidy: pd.DataFrame, max_dbe_minus_o: float | None = None) -> pd.DataFrame:
    """One monoisotopic formula per peak, background-flagged peaks removed.

    When a peak has several candidate formulas the one with the highest CoreMS
    confidence score is kept and ``n_candidates`` records the ambiguity.
    Candidates with DBE - O above ``max_dbe_minus_o`` (highly unsaturated,
    oxygen-poor formulas, the same QA rule MFAssign applies) are discarded.
    """
    mono = tidy[(tidy["peak_type"] == "monoisotopic") & ~tidy["background_flag"]].copy()
    if max_dbe_minus_o is not None:
        mono = mono[mono["DBE"] - mono["O"].fillna(0) <= max_dbe_minus_o]
    mono["_abs_err"] = mono["m/z Error (ppm)"].abs()
    mono = mono.sort_values(["Index", "Confidence Score", "_abs_err"], ascending=[True, False, True])
    best = mono.drop_duplicates("Index").drop(columns="_abs_err")
    # The same formula can only belong to one peak: keep the most intense.
    best = best.sort_values("Peak Height", ascending=False).drop_duplicates("formula")
    keep = [
        "formula", "class", "m/z", "Calibrated m/z", "Calculated m/z", "m/z Error (ppm)",
        "Peak Height", "S/N", "Resolving Power", "Confidence Score", "DBE", "H/C", "O/C",
        "n_candidates", "has_isotopologue", "background_height", "sample_to_background",
    ]
    elements = [el for el in ELEMENT_ORDER if el in best.columns]
    out = best[keep + elements].copy()
    out[elements] = out[elements].fillna(0).astype(int)
    out["relative_abundance_percent"] = 100 * out["Peak Height"] / out["Peak Height"].max()
    return out.sort_values("Calibrated m/z").reset_index(drop=True)


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------

CLASS_COLORS = {"CHO": "#2a9d8f", "CHOS": "#e76f51", "CHON": "#457b9d", "CHONS": "#e9c46a"}


def overview_plot(sample: str, scans: pd.DataFrame, tidy: pd.DataFrame, final: pd.DataFrame, path: Path) -> None:
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(14, 9))
    colors = final["class"].map(CLASS_COLORS).fillna("#6c757d")

    ax = axes[0, 0]
    ax.plot(scans["time_min"], scans["tic"], color="#343a40", lw=1)
    for role, color in (("sample", "#2a9d8f"), ("background", "#e9c46a")):
        sel = scans[scans["role"] == role]
        ax.scatter(sel["time_min"], sel["tic"], s=10, color=color, label=f"{role} ({len(sel)} scans)", zorder=3)
    ax.set(xlabel="Time (min)", ylabel="TIC", yscale="log", title="Scan selection")
    ax.legend(frameon=False)

    ax = axes[0, 1]
    peaks = tidy.drop_duplicates("Index")
    ax.vlines(peaks["m/z"], 0, peaks["Peak Height"], color="#ced4da", lw=0.8, label="unassigned / removed")
    ax.vlines(final["m/z"], 0, final["Peak Height"], color=colors, lw=0.9)
    for cls in final["class"].unique():
        ax.plot([], [], color=CLASS_COLORS.get(cls, "#6c757d"), label=cls)
    ax.set(xlabel="m/z", ylabel="Peak height", title="Averaged spectrum")
    ax.legend(frameon=False)

    ax = axes[1, 0]
    ax.scatter(final["m/z"], final["m/z Error (ppm)"], s=8, c=colors, alpha=0.7)
    ax.axhline(0, color="#343a40", lw=0.8)
    ax.set(xlabel="m/z", ylabel="Mass error (ppm)", title="Assignment error after recalibration")

    ax = axes[1, 1]
    size = 8 + 120 * np.sqrt(final["relative_abundance_percent"] / 100)
    ax.scatter(final["O/C"], final["H/C"], s=size, c=colors, alpha=0.55, edgecolor="none")
    ax.set(xlabel="O/C", ylabel="H/C", title="Van Krevelen (marker area ~ sqrt intensity)")

    fig.suptitle(f"{sample}: {len(final)} formulas", fontsize=14)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


# --------------------------------------------------------------------------
# Complete workflow for one file
# --------------------------------------------------------------------------

def open_reader(raw_path: str | Path, cfg: dict) -> Any:
    """Open a Thermo RAW file with the CoreMS reader (apply settings first)."""
    init_thermo_runtime(cfg["paths"]["mono_lib"] or None)
    from corems.mass_spectra.input.rawFileReader import ImportMassSpectraThermoMSFileReader

    raw_path = Path(raw_path)
    if not raw_path.exists():
        raise FileNotFoundError(f"RAW file not found: {raw_path}")
    apply_peak_picking_settings(cfg)
    # resolve(): Thermo's reader cannot open a file through a symbolic link
    return ImportMassSpectraThermoMSFileReader(str(raw_path.resolve()))


def add_background_columns(tidy: pd.DataFrame, bg_by_index: dict, cfg: dict) -> pd.DataFrame:
    tidy = tidy.copy()
    tidy["background_height"] = tidy["Index"].map(bg_by_index).fillna(0.0)
    ratio = tidy["Peak Height"] / tidy["background_height"].replace(0, np.nan)
    tidy["sample_to_background"] = ratio.fillna(np.inf)
    tidy["background_flag"] = tidy["sample_to_background"] < cfg["background"]["min_sample_to_background"]
    return tidy


def summarise(sample: str, scans: pd.DataFrame, spectrum: Any, tidy: pd.DataFrame, final: pd.DataFrame,
              calibration: dict, cfg: dict) -> dict:
    peaks = tidy.drop_duplicates("Index")
    assigned_peaks = tidy.loc[tidy["assigned"]].drop_duplicates("Index")
    calibration = dict(calibration)
    calibration["max_shift_ppm"] = float(
        ((peaks["Calibrated m/z"] - peaks["m/z"]).abs() / peaks["m/z"] * 1e6).max()
    )
    summary = {
        "sample": sample,
        "n_sample_scans": int((scans["role"] == "sample").sum()),
        "n_background_scans": int((scans["role"] == "background").sum()),
        "contact_onset_scan": scans.attrs.get("contact_onset_scan"),
        "noise_threshold_height": float(spectrum.get_noise_threshold()[1][0]),
        "baseline_noise": float(spectrum.baseline_noise),
        "baseline_noise_std": float(spectrum.baseline_noise_std),
        "n_peaks": int(len(peaks)),
        "n_peaks_assigned": int(len(assigned_peaks)),
        "n_peaks_background_flagged": int(peaks["background_flag"].sum()),
        "fraction_intensity_assigned": float(assigned_peaks["Peak Height"].sum() / peaks["Peak Height"].sum()),
        "n_formulas": int(len(final)),
        "n_formulas_ambiguous": int((final["n_candidates"] > 1).sum()),
        "n_formulas_with_isotopologue": int(final["has_isotopologue"].sum()),
        "formulas_by_class": final["class"].value_counts().to_dict(),
        "error_ppm_mean": float(final["m/z Error (ppm)"].mean()) if len(final) else float("nan"),
        "error_ppm_rms": float(np.sqrt((final["m/z Error (ppm)"] ** 2).mean())) if len(final) else float("nan"),
        "calibration": calibration,
        "config": {k: v for k, v in cfg.items() if k != "paths"},
    }
    summary["warnings"] = qc_warnings(summary, cfg)
    return summary


def process_file(raw_path: str | Path, cfg: dict, write: bool = True) -> dict[str, Any]:
    """Run the whole workflow on one RAW file.

    Returns a dict with the ``scans``, ``all`` (every peak/candidate) and
    ``final`` (one formula per peak) tables and a ``summary``.
    """
    raw_path = Path(raw_path)
    sample = raw_path.stem
    cfg = sample_config(cfg, sample)
    reader = open_reader(raw_path, cfg)
    try:
        scans = select_scans(scan_table(reader, cfg), cfg)
        sample_scans = scans.loc[scans["role"] == "sample", "scan"].tolist()
        background_scans = scans.loc[scans["role"] == "background", "scan"].tolist()

        spectrum = average_spectrum(reader, sample_scans, cfg)
        if len(spectrum) == 0:
            raise RuntimeError("No peaks above the noise threshold.")
        profile_mz = np.asarray(spectrum.mz_exp_profile, dtype=float)
        profile_abundance = np.asarray(spectrum.abundance_profile, dtype=float)
        raw_mz = np.array([p.mz_exp for p in spectrum.mspeaks])

        bg_by_index: dict[int, float] = {}
        if background_scans:
            background = average_spectrum(reader, background_scans, cfg, pick_peaks=False)
            heights = background_heights(raw_mz, background, cfg["background"]["match_ppm"])
            bg_by_index = dict(enumerate(heights))
    finally:
        reader.close_file()

    calibration = {"calibrated": False}
    if cfg["calibration"]["enabled"]:
        calibration = calibrate(spectrum, cfg)
    assign_formulas(spectrum, cfg)

    tidy = add_background_columns(tidy_assignments(spectrum.to_dataframe()), bg_by_index, cfg)
    limit = cfg["search"]["max_dbe_minus_o"]
    final = final_formula_table(tidy, None if limit < 0 else limit)
    summary = summarise(sample, scans, spectrum, tidy, final, calibration, cfg)

    if write:
        out = Path(cfg["paths"]["output_dir"]) / sample
        out.mkdir(parents=True, exist_ok=True)
        scans.to_csv(out / f"{sample}_scans.csv", index=False)
        tidy.to_csv(out / f"{sample}_all_peaks.csv", index=False)
        final.to_csv(out / f"{sample}_formulas.csv", index=False)
        (out / f"{sample}_summary.json").write_text(json.dumps(summary, indent=2))
        overview_plot(sample, scans, tidy, final, out / f"{sample}_overview.png")
        if cfg["output"]["diagnostics_plot"]:
            diagnostics_plot(sample, profile_mz, profile_abundance, tidy, summary, cfg,
                             out / f"{sample}_diagnostics.png")
        if cfg["output"]["save_profile"]:
            np.savez_compressed(out / f"{sample}_profile.npz", mz=profile_mz, abundance=profile_abundance)

    return {"scans": scans, "all": tidy, "final": final, "summary": summary}
