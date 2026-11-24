#!/usr/bin/env python
"""Look at a RAW file before processing it: scans, TIC and tracer ions.

    nanodesi-inspect raw/sample.raw
    nanodesi-inspect raw/sample.raw --mz 215.0231 187.0071

Prints the acquisition details and how the current [scans] and [background]
settings would split the scans, and saves <output_dir>/inspect/<sample>_tic.png
so that tic_min / tic_max / tracer settings can be chosen by eye.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # write figures to files, no window

import argparse
import warnings
from pathlib import Path

import numpy as np

from nanodesi_corems.cli import load_and_report
from nanodesi_corems.config import sample_config
from nanodesi_corems.workflow import open_reader, scan_table, select_scans


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("raw_file", type=Path)
    parser.add_argument("--mz", type=float, nargs="*", default=[], help="ions to trace (EIC)")
    parser.add_argument("--ppm", type=float, default=10.0, help="EIC tolerance")
    parser.add_argument("--config", type=Path, default=None, help="config file (default: config.toml in the current folder)")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    import matplotlib.pyplot as plt

    sample = args.raw_file.stem
    cfg = sample_config(load_and_report(args.config), sample)
    reader = open_reader(args.raw_file, cfg)
    try:
        raw = reader.iRawDataPlus
        filters = sorted({raw.GetFilterForScanNumber(i).ToString() for i in range(reader.start_scan, reader.end_scan + 1)})
        tic_cfg = {"scans": {**cfg["scans"], "method": "all"}}
        scans = scan_table(reader, tic_cfg)
        eics = {}
        if args.mz:
            reader.chromatogram_settings.eic_tolerance_ppm = args.ppm
            tic = reader.get_tic(ms_type="MS", peak_detection=False, smooth=False, plot=False)[0]
            found, _ = reader.get_eics(target_mzs=list(args.mz), tic_data=tic, ms_type="MS",
                                       peak_detection=False, smooth=False, plot=False)
            eics = {float(mz): (np.asarray(e.time), np.asarray(e.eic)) for mz, e in found.items()}
        instrument = raw.GetInstrumentData().Model
    finally:
        reader.close_file()

    print(f"File        {args.raw_file.name}")
    print(f"Instrument  {instrument}")
    print(f"Scans       {len(scans)}, {scans['time_min'].iloc[0]:.2f}-{scans['time_min'].iloc[-1]:.2f} min")
    for f in filters:
        print(f"Scan filter {f}")
    q = scans["tic"].quantile([0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
    print("TIC         " + "  ".join(f"p{int(100 * k)}={v:.2e}" for k, v in q.items()))

    try:
        roles = select_scans(scan_table_with_tracer(args.raw_file, cfg) if cfg["scans"]["method"] == "top_n_tracer" else scans, cfg)
        counts = roles["role"].value_counts()
        print(f"Current settings ({cfg['scans']['method']}): "
              + ", ".join(f"{counts.get(r, 0)} {r}" for r in ("sample", "background", "unused")))
    except RuntimeError as exc:
        roles = scans.assign(role="unused")
        print(f"Current settings select no sample scans: {exc}")

    fig, ax = plt.subplots(figsize=(11, 4.8))
    ax.plot(scans["time_min"], scans["tic"], color="#343a40", lw=1, label="TIC")
    for role, color in (("sample", "#2a9d8f"), ("background", "#e9c46a")):
        sel = roles[roles["role"] == role]
        ax.scatter(sel["time_min"], sel["tic"], s=12, color=color, zorder=3, label=f"{role} ({len(sel)})")
    for (mz, (time, eic)), color in zip(eics.items(), ("#e76f51", "#457b9d", "#8338ec", "#fb8500")):
        ax.plot(time, eic, lw=1, color=color, label=f"EIC {mz:.4f}")
    if cfg["scans"]["method"] == "tic_window":
        ax.axhline(cfg["scans"]["tic_min"], color="#2a9d8f", ls="--", lw=0.8)
    if cfg["background"]["enabled"] and cfg["background"]["method"] == "tic_max":
        ax.axhline(cfg["background"]["tic_max"], color="#e9c46a", ls="--", lw=0.8)
    onset = roles.attrs.get("contact_onset_scan")
    if onset is not None:
        onset_time = float(scans.loc[scans["scan"] == onset, "time_min"].iloc[0])
        ax.axvline(onset_time, color="#e9c46a", ls="--", lw=0.8)
        print(f"Contact     scan {onset} at {onset_time:.2f} min (background = the scans before it)")
    elif cfg["background"]["enabled"] and cfg["background"]["method"] == "pre_contact":
        print("Contact     not found: no background scans (see guide section 7.4)")
    ax.set(yscale="log", xlabel="Time (min)", ylabel="Intensity", title=sample)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    out = Path(cfg["paths"]["output_dir"]) / "inspect"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{sample}_tic.png", dpi=170)
    print(f"Figure      {out / f'{sample}_tic.png'}")


def scan_table_with_tracer(raw_file: Path, cfg: dict):
    reader = open_reader(raw_file, cfg)
    try:
        return scan_table(reader, cfg)
    finally:
        reader.close_file()


if __name__ == "__main__":
    main()
