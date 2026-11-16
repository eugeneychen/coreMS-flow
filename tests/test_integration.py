"""End-to-end test on a real RAW file; skipped when none is available."""

from pathlib import Path

import pytest

from nanodesi_corems import load_config, process_file
from nanodesi_corems.batch import discover_raw_files


def first_raw_file(cfg):
    try:
        files = discover_raw_files(cfg["paths"]["raw_dir"])
    except FileNotFoundError:
        return None
    return files[0] if files else None


@pytest.mark.filterwarnings("ignore")
def test_process_file_end_to_end(tmp_path):
    cfg = load_config()
    raw = first_raw_file(cfg)
    if raw is None:
        pytest.skip("no RAW files in paths.raw_dir")
    cfg["paths"]["output_dir"] = str(tmp_path)
    result = process_file(raw, cfg)
    summary = result["summary"]
    assert summary["n_formulas"] > 0
    assert summary["calibration"]["max_shift_ppm"] < 3
    assert abs(summary["error_ppm_mean"]) < 0.5
    assert result["final"]["formula"].is_unique
    assert (Path(tmp_path) / raw.stem / f"{raw.stem}_formulas.csv").exists()
