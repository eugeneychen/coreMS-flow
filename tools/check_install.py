#!/usr/bin/env python
"""Check that this machine can run the workflow.

    python tools/check_install.py                 # environment only
    python tools/check_install.py raw/sample.raw  # also open a RAW file

Each line is one requirement; a failing line says what to do about it.
"""

from __future__ import annotations

import platform
import sqlite3
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

results: list[bool] = []


def check(label: str, func, fix: str = "") -> bool:
    try:
        detail = func()
        print(f"  ok    {label}" + (f": {detail}" if detail else ""))
        results.append(True)
    except Exception as exc:
        print(f"  FAIL  {label}: {type(exc).__name__}: {str(exc).splitlines()[0][:200]}")
        if fix:
            print(f"        -> {fix}")
        results.append(False)
    return results[-1]


def python_version() -> str:
    if sys.version_info < (3, 11):
        raise RuntimeError(f"Python {platform.python_version()} is too old")
    return f"{platform.python_version()} on {platform.system()} {platform.machine()}"


def corems_version() -> str:
    import corems

    return corems.__version__


def mono_library() -> str:
    from nanodesi_corems import load_config
    from nanodesi_corems.runtime import find_mono

    return find_mono(load_config()["paths"]["mono_lib"] or None)


def thermo_reader() -> str:
    from nanodesi_corems import load_config
    from nanodesi_corems.runtime import init_thermo_runtime

    init_thermo_runtime(load_config()["paths"]["mono_lib"] or None)
    from corems.mass_spectra.input.rawFileReader import ImportMassSpectraThermoMSFileReader  # noqa: F401

    return "Thermo RawFileReader assemblies loaded"


def config_and_reference() -> str:
    from nanodesi_corems import load_config
    from nanodesi_corems.qc import load_reference_list

    cfg = load_config()
    ref = load_reference_list(cfg["paths"]["reference_mass_list"])
    return f"{len(ref)} reference masses, m/z {ref['mz'].min():.0f}-{ref['mz'].max():.0f}"


def output_writable() -> str:
    from nanodesi_corems import load_config

    out = Path(load_config()["paths"]["output_dir"])
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=out, suffix=".db") as tmp:
        sqlite3.connect(tmp.name).execute("create table t (x)").connection.close()
    return str(out)


def open_raw(path: Path):
    def run() -> str:
        from nanodesi_corems import load_config
        from nanodesi_corems.workflow import open_reader, scan_table

        cfg = load_config()
        reader = open_reader(path, cfg)
        try:
            scans = scan_table(reader, {"scans": {"method": "all"}})
            scan_filter = reader.iRawDataPlus.GetFilterForScanNumber(reader.start_scan).ToString()
        finally:
            reader.close_file()
        return f"{len(scans)} scans, {scan_filter}"

    return run


def main() -> int:
    print("Environment")
    check("Python >= 3.11", python_version, "create the environment with Python 3.11 or 3.12")
    check("CoreMS", corems_version, "pip install corems")
    if sys.platform != "win32":
        check("mono runtime", mono_library, "macOS: brew install mono   (or set paths.mono_lib / MONO_LIB)")
    check("Thermo RAW reader", thermo_reader, "see docs/GUIDE.md, 'Troubleshooting'")
    print("Project")
    check("config and reference mass list", config_and_reference, "check [paths] in config.toml")
    check("output folder writable (SQLite formula database)", output_writable, "check paths.output_dir")
    for raw in sys.argv[1:]:
        print(f"RAW file {raw}")
        check("open and read scans", open_raw(Path(raw)), "is this a Thermo .raw file, fully copied?")
    ok = all(results)
    print("\nAll checks passed." if ok else "\nSome checks failed.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
