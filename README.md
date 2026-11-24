# nanodesi-corems

Molecular formula assignment for nanoDESI high-resolution mass spectrometry with
[CoreMS](https://github.com/EMSL-Computing/CoreMS): Thermo `.raw` file in, checked
formula table out.

```
RAW file -> scan selection -> averaged spectrum -> peak picking -> background flagging
         -> recalibration -> formula assignment -> tables, QC figures, batch matrix
```

It runs on macOS without Docker or a database server, processes single files or
whole folders, and can compare its results with MFAssign tables.

## Quick start (macOS)

```bash
brew install mono                                   # .NET runtime for Thermo's RAW reader
uv venv --python 3.12 .venv                         # or: python3.12 -m venv .venv
uv pip install --python .venv/bin/python -e ".[notebooks,dev]"
source .venv/bin/activate
python tools/check_install.py                       # every line should say "ok"
```

Put RAW files in `raw/`, then:

```bash
python tools/inspect_raw.py raw/my_sample.raw       # look at the TIC, choose scan settings
python run_workflow.py raw/my_sample.raw            # one file
python run_batch.py                                 # every file in raw/, plus combined tables
```

Results appear in `output/<sample>/` and `output/batch/`.

To keep each data set in its own folder, use the installed commands instead; they read
`config.toml` from the current folder:

```bash
mkdir ~/data/my_project && cd ~/data/my_project
nanodesi-init                                       # config.toml and raw/
nanodesi-batch                                      # after adding RAW files
```

**Full instructions: [docs/GUIDE.md](docs/GUIDE.md)** (installation details, setting up an
analysis, every script, reading the diagnostics, choosing parameters, troubleshooting).

## What is here

| Path | Purpose |
|---|---|
| `run_workflow.py` | process one or a few RAW files, optionally compare with MFAssign |
| `run_batch.py` | process a folder, reuse finished files, write combined tables |
| `tune_parameters.py` | sweep noise threshold, mass tolerance and background ratio against MFAssign |
| `tools/check_install.py` | verify the installation |
| `tools/inspect_raw.py` | scans, TIC and tracer ions of a RAW file |
| `tools/compare_noise_methods.py` | test CoreMS's noise-threshold methods on your data |
| `tools/compare_samples.py` | formula overlap of two processed samples |
| `notebooks/01_single_file_workflow.ipynb` | the workflow one step per cell |
| `notebooks/02_batch_processing.ipynb` | batch run and combined tables |
| `nanodesi_corems/` | the package the scripts and notebooks call |
| `nanodesi_corems/cli/` | the code behind the scripts and the `nanodesi-*` commands (guide section 3.2) |
| `config.toml` | all settings, with comments |
| `reference/Hawkes_neg.ref` | negative-mode calibration mass list |
| `tests/` | `pytest` |

## Data and privacy

`raw/`, `output/`, `MFAssignResults/`, `scripts/` and `config.local.toml` are ignored by
git: instrument files and their names can identify people, projects and institutes.
Keep dataset-specific settings in `config.local.toml`.
