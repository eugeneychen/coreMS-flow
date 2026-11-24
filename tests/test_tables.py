"""Tests for the pure-Python parts (no RAW file or mono needed)."""

import numpy as np
import pandas as pd
import pytest

from nanodesi_corems import workflow as wf
from nanodesi_corems.batch import config_signature, discover_raw_files, formula_matrix, sample_overlap
from nanodesi_corems.compare import compare
from nanodesi_corems.config import DEFAULTS, load_config, sample_config


def candidates() -> pd.DataFrame:
    """CoreMS-style table: 4 peaks; peak 1 has two candidates, peak 2 is a 13C peak."""
    rows = [
        # Index, m/z, formula, C, H, O, S, iso, mono index, conf, err, height, DBE
        (0, 189.0405, "C7 H10 O6", 7, 10, 6, np.nan, 0, np.nan, 0.9, 0.1, 1000.0, 3),
        (1, 215.0231, "C5 H12 O7 S1", 5, 12, 7, 1, 0, np.nan, 0.8, 0.2, 500.0, 0),
        (1, 215.0231, "C12 H8 O4", 12, 8, 4, np.nan, 0, np.nan, 0.3, 1.2, 500.0, 9),
        (2, 190.0438, "C6 H10 O6 13C1", 6, 10, 6, np.nan, 1, 0, 0.9, 0.1, 80.0, 3),
        (3, 301.1234, None, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 50.0, np.nan),
    ]
    df = pd.DataFrame(rows, columns=["Index", "m/z", "Molecular Formula", "C", "H", "O", "S", "Is Isotopologue",
                                     "Mono Isotopic Index", "Confidence Score", "m/z Error (ppm)", "Peak Height", "DBE"])
    df["Calibrated m/z"] = df["m/z"]
    df["Calculated m/z"] = df["m/z"]
    df["S/N"], df["Resolving Power"] = 100.0, 1e5
    df["H/C"], df["O/C"] = df["H"] / df["C"], df["O"] / df["C"]
    return df


def tidy_table(bg: dict | None = None, ratio: float = 30.0) -> pd.DataFrame:
    cfg = {"background": {"min_sample_to_background": ratio}}
    return wf.add_background_columns(wf.tidy_assignments(candidates()), bg or {}, cfg)


def test_hill_formula_and_class():
    row = pd.Series({"C": 5, "H": 12, "O": 7, "S": 1, "N": np.nan})
    assert wf.hill_formula(row) == "C5H12O7S"
    assert wf.element_class(row) == "CHOS"


def test_tidy_marks_peak_types_and_isotopologue_support():
    tidy = tidy_table()
    assert tidy.drop_duplicates("Index")["peak_type"].tolist() == ["monoisotopic", "monoisotopic", "isotopologue", "unassigned"]
    assert tidy.loc[tidy["Index"] == 0, "has_isotopologue"].all()
    assert tidy.loc[tidy["Index"] == 1, "n_candidates"].eq(2).all()


def test_final_table_keeps_best_candidate_per_peak():
    final = wf.final_formula_table(tidy_table())
    assert final["formula"].tolist() == ["C7H10O6", "C5H12O7S"]
    assert final.loc[final["formula"] == "C5H12O7S", "n_candidates"].item() == 2
    assert final["relative_abundance_percent"].max() == 100


def test_background_flag_removes_peak():
    final = wf.final_formula_table(tidy_table(bg={0: 100.0}))  # 1000 / 100 = 10 < 30
    assert final["formula"].tolist() == ["C5H12O7S"]


def test_dbe_minus_o_filter_drops_candidate():
    tidy = tidy_table()
    tidy = tidy[tidy["Molecular Formula"] != "C5 H12 O7 S1"]
    assert "C12H8O4" in wf.final_formula_table(tidy)["formula"].tolist()
    assert "C12H8O4" not in wf.final_formula_table(tidy, max_dbe_minus_o=4)["formula"].tolist()


def test_select_scans_tic_window():
    scans = pd.DataFrame({"scan": [1, 2, 3, 4], "time_min": [0, 1, 2, 3], "tic": [1e6, 6e6, 2e7, 5e7]})
    cfg = {"scans": {**DEFAULTS["scans"], "tic_min": 1e7},
           "background": {**DEFAULTS["background"], "method": "tic_max", "tic_max": 5e6}}
    assert wf.select_scans(scans, cfg)["role"].tolist() == ["background", "unused", "sample", "sample"]
    cfg["scans"]["tic_min"] = 1e9
    with pytest.raises(RuntimeError):
        wf.select_scans(scans, cfg)


def test_select_scans_time_window():
    scans = pd.DataFrame({"scan": [1, 2, 3, 4, 5], "time_min": [0.0, 0.5, 1.0, 1.5, 2.5], "tic": [2e7] * 5})
    cfg = {"scans": {**DEFAULTS["scans"], "time_start": 0.4, "time_end": 2.0}, "background": {**DEFAULTS["background"], "enabled": False}}
    assert wf.select_scans(scans, cfg)["role"].tolist() == ["unused", "sample", "sample", "sample", "unused"]
    cfg["scans"]["method"] = "all"
    assert (wf.select_scans(scans, cfg)["role"] == "sample").sum() == 3


def pre_contact_cfg(**background) -> dict:
    return {"scans": {**DEFAULTS["scans"], "tic_min": 1e7}, "background": {**DEFAULTS["background"], **background}}


def test_select_scans_pre_contact():
    # 12 off-sample scans, a one-scan spike, then the sample with two low-TIC dips, then a tail
    tic = [1e6] * 6 + [8e6] + [1e6] * 5 + [2e7, 3e7, 4e6, 2e7, 2e7, 3e6, 5e7] + [1e6] * 4
    scans = pd.DataFrame({"scan": range(1, len(tic) + 1), "time_min": np.arange(len(tic)) / 100, "tic": tic})
    out = wf.select_scans(scans, pre_contact_cfg(onset_run=2))
    assert out.attrs["contact_onset_scan"] == 13
    # the 2 guard scans, the dips inside the sample and the tail are not background
    assert out["role"].tolist() == ["background"] * 10 + ["unused"] * 2 + [
        "sample", "sample", "unused", "sample", "sample", "unused", "sample"] + ["unused"] * 4


def test_select_scans_pre_contact_without_onset():
    scans = pd.DataFrame({"scan": range(1, 31), "time_min": np.arange(30) / 100, "tic": [2e7] * 30})
    out = wf.select_scans(scans, pre_contact_cfg())
    assert out.attrs["contact_onset_scan"] is None
    assert (out["role"] == "sample").all()


def test_unknown_background_method():
    scans = pd.DataFrame({"scan": [1, 2], "time_min": [0, 1], "tic": [1e6, 2e7]})
    with pytest.raises(ValueError):
        wf.select_scans(scans, pre_contact_cfg(method="nope"))


def test_background_heights_uses_ppm_window():
    class Background:
        mz_exp_profile = np.array([199.9990, 200.0000, 200.0002, 200.0100])
        abundance_profile = np.array([50.0, 7.0, 9.0, 99.0])

    heights = wf.background_heights(np.array([200.0001, 300.0]), Background(), ppm=3.0)
    assert heights.tolist() == [9.0, 0.0]


def test_config_merge_overrides_and_unknown_keys(tmp_path):
    (tmp_path / "c.toml").write_text('[peak_picking]\nlog_nsigma = 150\n[samples.A.search]\nppm_tolerance = 2.0\n')
    (tmp_path / "c.local.toml").write_text('[paths]\nraw_dir = "data"\n')
    cfg = load_config(tmp_path / "c.toml")
    assert cfg["peak_picking"]["log_nsigma"] == 150
    assert cfg["paths"]["raw_dir"] == str((tmp_path / "data").resolve())
    assert sample_config(cfg, "A")["search"]["ppm_tolerance"] == 2.0
    assert sample_config(cfg, "B")["search"]["ppm_tolerance"] == DEFAULTS["search"]["ppm_tolerance"]
    assert config_signature(cfg, "A") != config_signature(cfg, "B")
    (tmp_path / "bad.toml").write_text("[peak_picking]\nnsigma = 3\n")
    with pytest.raises(KeyError):
        load_config(tmp_path / "bad.toml")


def test_discover_raw_files(tmp_path):
    (tmp_path / "sub").mkdir()
    for name in ("b.raw", "a.RAW", "notes.txt", "sub/c.raw"):
        (tmp_path / name).touch()
    assert [p.name for p in discover_raw_files(tmp_path, recursive=False)] == ["a.RAW", "b.raw"]
    assert len(discover_raw_files(tmp_path, recursive=True)) == 3


def test_formula_matrix_and_overlap():
    long = pd.DataFrame({
        "sample": ["A", "A", "B"], "formula": ["C7H10O6", "C5H12O7S", "C7H10O6"],
        "class": ["CHO", "CHOS", "CHO"], "Calculated m/z": [189.04, 215.02, 189.04],
        "DBE": [3, 0, 3], "H/C": [1.4, 2.4, 1.4], "O/C": [0.86, 1.4, 0.86], "Peak Height": [10.0, 5.0, 20.0],
    })
    matrix = formula_matrix(long).set_index("formula")
    assert matrix.loc["C7H10O6", ["A", "B", "n_samples"]].tolist() == [10.0, 20.0, 2]
    assert matrix.loc["C5H12O7S", "B"] == 0
    assert sample_overlap(long).loc["A", "B"] == 0.5


def test_compare_counts_and_reasons():
    tidy = tidy_table()
    final = wf.final_formula_table(tidy)
    mfassign = pd.DataFrame({
        "formula": ["C7H10O6", "C10H16O4"], "exp_mass": [189.0405, 199.0976], "theor_mass": [189.0405, 199.0976],
        "abundance": [900.0, 60.0], "err_ppm": [0.1, 0.2], "SNR": [200.0, 130.0], "group": ["CHO", "CHO"],
        "DBE": [3, 3], "O_C": [0.86, 0.4], "H_C": [1.43, 1.6],
    })
    result = compare(final, tidy, mfassign)
    m = result["metrics"]
    assert (m["n_common"], m["n_corems_only"], m["n_mfassign_only"]) == (1, 1, 1)
    only_m = result["table"].query("status == 'mfassign_only'")
    assert only_m["reason"].item().startswith("no CoreMS peak")
