"""Workflow configuration: defaults, deep-merged with a TOML file."""

from __future__ import annotations

import copy
import tomllib
from pathlib import Path
from typing import Any

DEFAULTS: dict[str, Any] = {
    "paths": {
        "raw_dir": "raw",
        "output_dir": "output",
        "reference_mass_list": "reference/Hawkes_neg.ref",
        "mfassign_dir": "MFAssignResults",
        "mono_lib": "",  # empty = auto-detect
    },
    # Which scans are averaged into the sample spectrum.
    "scans": {
        "method": "tic_window",  # tic_window | top_n_tracer | all
        "tic_min": 1.0e7,
        "tic_max": 0.0,  # 0 = no upper limit
        # Only scans between time_start and time_end (minutes) can be sample
        # scans, whatever the method. time_end = 0 means to the end of the file.
        "time_start": 0.0,
        "time_end": 0.0,
        "tracer_mz": 215.0234,  # used by top_n_tracer
        "tracer_ppm": 10.0,
        "top_n": 50,
        "averaging_ppm": 5.0,  # Thermo scan-averaging mass tolerance
    },
    # Solvent/substrate background, taken from off-sample scans of the same file.
    "background": {
        "enabled": True,
        # pre_contact: the scans before the probe reaches the sample, found from the
        #              file's own TIC (no absolute TIC value, so it adapts to each file)
        # tic_max:     every non-sample scan with TIC <= tic_max
        "method": "pre_contact",
        # pre_contact: the baseline is the median TIC of the first baseline_scans
        # scans; contact is the first run of onset_run consecutive scans above
        # onset_factor x baseline; guard_scans scans before it are left out.
        "baseline_scans": 10,
        "onset_factor": 3.0,
        "onset_run": 5,
        "guard_scans": 2,
        "min_scans": 10,  # warn when fewer background scans than this are found
        "tic_max": 5.0e6,  # used by method = "tic_max" only
        "min_sample_to_background": 10.0,  # peaks below this ratio are flagged
        "match_ppm": 3.0,
    },
    "peak_picking": {
        "noise_method": "log",  # log | relative_abundance | absolute_abundance | signal_noise
        "log_nsigma": 8.0,
        "relative_abundance_percent": 0.05,
        "absolute_abundance": 1500.0,
        "min_s2n": 100.0,  # signal_noise: multiple of the whole-profile std
        "minima_nstd": 6.0,  # minima: noise + n x std of the profile minima
        "mz_min": 100.0,
        "mz_max": 900.0,
        "min_prominence_percent": 0.001,
    },
    "calibration": {
        "enabled": True,
        "sn_threshold": 500.0,
        "poly_order": 1,
        # Keep this tight: at 0.002 Da the CHO reference list matches near-isobaric
        # CHOS peaks (C3 vs SH4, 3.4 mDa) in SOA spectra and the fit goes wrong.
        "match_tolerance_da": 0.0005,
    },
    "batch": {
        "recursive": True,  # also look for RAW files in sub-folders of raw_dir
    },
    # Optional intensity normalisation. Each internal standard is located by
    # m/z; a file's scaling factor is the median, over the standards, of
    # (its height in this file / its median height across the batch).
    "internal_standards": {
        "enabled": False,
        "mz": {},  # name -> m/z, e.g. { IS1 = 215.0231 }
        "tolerance_ppm": 3.0,
        "min_detected": 1,
    },
    "output": {
        "diagnostics_plot": True,
        "save_profile": False,  # also write the averaged profile spectrum (large)
    },
    # Per-file overrides, keyed by RAW file stem:
    #   [samples.MySample.peak_picking]
    #   log_nsigma = 400
    "samples": {},
    "search": {
        "ppm_tolerance": 1.5,
        "atoms": {"C": [1, 40], "H": [2, 80], "O": [1, 25], "S": [0, 1]},
        "min_dbe": 0.0,
        "max_dbe": 25.0,
        "min_oc": 0.0,
        "max_oc": 3.0,
        "min_hc": 0.3,
        "max_hc": 3.0,
        "max_dbe_minus_o": 10.0,  # negative = no limit
        "deprotonated": True,  # [M-H]- (negative) / [M+H]+ (positive)
        "radical": False,
        "adduct": False,
        "score_method": "prob_score",
    },
}


def _merge(base: dict, override: dict, where: str = "") -> dict:
    for key, value in override.items():
        if key == "samples" and not where:
            base[key] = copy.deepcopy(value)
            continue
        if key not in base:
            raise KeyError(f"Unknown config option: {where}{key}")
        if isinstance(base[key], dict) and key not in ("atoms", "mz"):
            _merge(base[key], value, f"{where}{key}.")
        else:
            base[key] = value
    return base


REPO_ROOT = Path(__file__).resolve().parent.parent
PATH_KEYS = ("raw_dir", "output_dir", "reference_mass_list", "mfassign_dir")


def find_config(path: str | Path | None = None) -> Path:
    """The config file that will be used.

    An explicit ``path`` wins. Otherwise ``config.toml`` in the current working
    directory (a project folder), and failing that the repository's own.
    """
    if path is not None:
        return Path(path).expanduser().resolve()
    local = Path.cwd() / "config.toml"
    return local.resolve() if local.exists() else REPO_ROOT / "config.toml"


def load_config(path: str | Path | None = None, overrides: dict | None = None) -> dict:
    """Defaults <- config file <- ``<name>.local.toml`` next to it <- overrides.

    With no ``path`` the file is chosen by :func:`find_config`. The optional
    ``.local.toml`` overlay is for machine- or dataset-specific settings that
    should stay out of version control (paths, per-sample overrides).
    """
    cfg = copy.deepcopy(DEFAULTS)
    path = find_config(path)
    root = path.parent
    for candidate in (path, path.with_name(path.stem + ".local.toml")):
        if candidate.exists():
            with open(candidate, "rb") as fh:
                _merge(cfg, tomllib.load(fh))
        elif candidate == path and path != REPO_ROOT / "config.toml":
            raise FileNotFoundError(f"Config file not found: {path}")
    if overrides:
        _merge(cfg, overrides)
    # Relative paths in the config are relative to the config file.
    reference = Path(cfg["paths"]["reference_mass_list"]).expanduser()
    for key in PATH_KEYS:
        cfg["paths"][key] = str((root / Path(cfg["paths"][key]).expanduser()).resolve())
    # A project folder need not carry its own copy of a bundled reference list.
    bundled = REPO_ROOT / reference
    if not reference.is_absolute() and not Path(cfg["paths"]["reference_mass_list"]).exists() and bundled.exists():
        cfg["paths"]["reference_mass_list"] = str(bundled.resolve())
    return cfg


def sample_config(cfg: dict, sample: str) -> dict:
    """The config for one RAW file, with its [samples.<stem>] overrides applied."""
    out = copy.deepcopy(cfg)
    overrides = out.pop("samples", {}).get(sample)
    if overrides:
        _merge(out, overrides, f"samples.{sample}.")
    return out
