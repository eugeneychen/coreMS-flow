# nanodesi-corems: full guide

1. [What the workflow does](#1-what-the-workflow-does)
2. [Installation on macOS](#2-installation-on-macos)
3. [Setting up an analysis](#3-setting-up-an-analysis)
4. [Running the workflows](#4-running-the-workflows)
5. [Outputs](#5-outputs)
6. [Diagnostics: is the result good?](#6-diagnostics-is-the-result-good)
7. [Choosing parameters](#7-choosing-parameters)
8. [Comparison with MFAssign](#8-comparison-with-mfassign)
9. [Troubleshooting](#9-troubleshooting)
10. [Limitations](#10-limitations)
11. [Development](#11-development)

---

## 1. What the workflow does

A nanoDESI acquisition is a few minutes of full-scan spectra: the probe sits on the
sample for part of the run and on clean substrate for the rest. For each RAW file the
workflow

1. reads the total ion current (TIC) of every scan and labels scans as **sample**
   (high TIC) or **background** (by default the scans before the probe reaches the
   sample);
2. averages the sample scans into one profile spectrum (Thermo's averager);
3. picks peaks above a noise threshold;
4. looks up each peak in the averaged background scans and **flags** peaks that are
   not clearly above background;
5. **recalibrates** the m/z axis against a reference mass list;
6. **assigns molecular formulas** with the CoreMS formula database search;
7. keeps one monoisotopic formula per peak and writes tables, a summary and figures.

A batch run does this for every file in a folder and combines the results into a
formula x sample matrix.

## 2. Installation on macOS

The CoreMS README assumes Docker (for a PostgreSQL formula database) and does not say
how to read Thermo RAW files on a Mac. Neither Docker nor PostgreSQL is needed here;
what is needed is a .NET runtime, because Thermo's RAW reader is a .NET library.

Tested with macOS 15 on Apple Silicon, Python 3.12, CoreMS 4.1.0, mono 6.14.1.

### 2.1 Prerequisites

- **Homebrew** (<https://brew.sh>)
- **mono**, the .NET runtime that can run Thermo's `RawFileReader` on macOS:

  ```bash
  brew install mono
  ```

  This installs `libmonosgen-2.0.dylib` under `/opt/homebrew/opt/mono/lib/` (Apple
  Silicon) or `/usr/local/opt/mono/lib/` (Intel). Both locations are found automatically.

- **Python 3.11 or 3.12.** The system Python (3.9) is too old.

> **Do not use the .NET 8 SDK/runtime ("coreclr") instead of mono on macOS.** CoreMS
> ships .NET 8 builds of the Thermo libraries, and they load, but opening a file fails
> with `Unable to access the RAW file using the RawFileReader class!`. The underlying
> error is `Named maps are not supported`: Thermo's reader uses named memory-mapped
> files, which .NET only implements on Windows. mono does support them.

### 2.2 Python environment

With [uv](https://docs.astral.sh/uv/) (fast, installs Python for you):

```bash
cd nanodesi-corems
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[notebooks,dev]"
source .venv/bin/activate
```

With plain Python:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -e ".[notebooks,dev]"
```

A conda environment works the same way (`conda create -n nanodesi python=3.12`, activate
it, then the `pip install` line); this route has not been tested here.

`pip install corems` brings `pythonnet` (the Python-to-.NET bridge) and the Thermo
libraries with it. No compiler is needed on Apple Silicon: every dependency has a wheel.

### 2.3 Check the installation

```bash
python tools/check_install.py
python tools/check_install.py raw/one_of_your_files.raw
```

Every line should read `ok`. A failing line prints what to do.

### 2.4 What happens under the hood

You do not need this to use the workflow, but it explains the errors in section 9.

- `nanodesi_corems/runtime.py` tells `pythonnet` to use mono and puts CoreMS's
  mono-compatible Thermo libraries (`site-packages/ext_lib/`, .NET Framework 4.7.1) on
  the search path, before `corems.mass_spectra.input.rawFileReader` is imported. With
  mono installed in a standard Homebrew location, a plain `import` of the CoreMS reader
  also works; the explicit setup matters when mono is somewhere else.
- If mono is in a non-standard place, set `paths.mono_lib` in the config or the
  `MONO_LIB` environment variable to the full path of `libmonosgen-2.0.dylib`.
- The formula database is a **SQLite file**, `output/corems_molformula.db`. CoreMS
  fills it the first time a set of element ranges is searched, so the first run with
  new `[search] atoms` takes longer (seconds to minutes, depending on the ranges);
  later runs reuse it. Delete the file to rebuild it.
- macOS quarantine flags on downloaded RAW files do not matter.

### 2.5 Other platforms

Not tested. On Linux, install `mono-complete` and the same Python steps should apply.
On Windows no mono is needed (pythonnet uses the .NET Framework); `runtime.py` skips the
mono setup there.

## 3. Setting up an analysis

### 3.1 Folder layout

```
raw/                 your .raw files (sub-folders allowed for batches)
output/              results, created automatically
reference/           calibration mass list(s)
MFAssignResults/     optional: <raw file stem>.csv tables to compare against
config.toml          settings (tracked by git)
config.local.toml    your local settings (not tracked), merged on top of config.toml
```

Other locations are fine: set them under `[paths]`, relative to the config file or
absolute.

### 3.2 One installation, several project folders

Install once (section 2). Each data set then gets its own folder holding only its
settings and data; the code stays in the clone.

```bash
mkdir ~/data/my_project && cd ~/data/my_project
nanodesi-init            # copies the default config.toml, creates raw/
# put RAW files in raw/, edit config.toml
nanodesi-batch
```

Installing the package puts these commands on the path of the environment:

| Command | Same as | Purpose |
|---|---|---|
| `nanodesi-init [folder]` | | set up a project folder |
| `nanodesi-check [file.raw]` | `tools/check_install.py` | verify the installation |
| `nanodesi-inspect file.raw` | `tools/inspect_raw.py` | scans, TIC, tracer ions |
| `nanodesi-run [files]` | `run_workflow.py` | one or a few files |
| `nanodesi-batch` | `run_batch.py` | a folder, with combined tables |
| `nanodesi-tune` | `tune_parameters.py` | sweep settings against MFAssign |
| `nanodesi-compare-samples A B` | `tools/compare_samples.py` | overlap of two samples |
| `nanodesi-noise-methods` | `tools/compare_noise_methods.py` | noise-method test |

Which config file is used, in this order: `--config`, then `config.toml` in the
current folder, then the one in the clone. Each command prints the file it chose.
Paths in a config are relative to that config file, so `raw/`, `output/` and the
formula database belong to the project folder. A relative `reference_mass_list` that
does not exist in the project folder is taken from the clone, so the bundled list need
not be copied.

The scripts in the clone (`python run_batch.py` and so on) still work and take the same
options; sections 4 onward show them in that form.

The notebooks work the same way: copy one into the project folder, next to its
`config.toml` or one folder below it (for example `my_project/notebooks/`), and open it
there. Its settings cell prints the folder whose `config.toml` it loaded. A copy does
not follow later changes to the notebook in the clone.

All projects share the code in the clone. After updating it, results in older project
folders are not redone on their own (reuse is decided by settings only); use
`nanodesi-batch --overwrite` to refresh them. If the commands are missing after
`git pull`, rerun `pip install -e ".[notebooks,dev]"`.

### 3.3 Settings

All settings are in `config.toml`, with comments. Layers, later ones win:

1. defaults in `nanodesi_corems/config.py`
2. `config.toml` (or the file given with `--config`)
3. `config.local.toml` next to it (for `--config my.toml`: `my.local.toml`)
4. `[samples.<raw file stem>.<section>]` blocks, applied to that file only

An unknown option name is an error, so typos do not pass silently.

Per-file override, typically kept in `config.local.toml`:

```toml
[samples.MySample_01.peak_picking]
log_nsigma = 400.0
```

### 3.4 Steps for a new data set

1. **Look at a file.**

   ```bash
   python tools/inspect_raw.py raw/my_sample.raw --mz 215.0231
   ```

   It prints the instrument, scan filter and TIC percentiles, reports how the current
   settings split the scans, and saves a TIC plot (with the EIC of any `--mz` ions).
   Set `scans.tic_min` between the background and sample plateaus. To leave out part of
   a run (a spike, a second pass over the sample), limit the sample scans to a time
   window with `scans.time_start` / `scans.time_end` (minutes), usually as a per-file
   override. The background
   scans are found per file (the scans before the contact line in the plot, section
   7.4); check that the line sits at the TIC step. Other scans are unused.

2. **Polarity and mass range.** `peak_picking.mz_min/mz_max` should cover the ions of
   interest. For positive mode use a positive-mode reference list and keep
   `search.deprotonated = true` (it means [M+H]+ there); enable `search.adduct` for
   sodium/potassium adducts.

3. **Elements.** `[search] atoms` sets the element ranges. Add nitrogen with e.g.
   `N = [0, 2]`; every element widens the search and raises the chance of wrong
   formulas, so add only what the chemistry calls for.

4. **Run one file in the notebook** (`notebooks/01_single_file_workflow.ipynb`) and
   look at each step, then read the diagnostics (section 6).

5. **Run the batch.**

## 4. Running the workflows

With the environment active, run the scripts from the clone as shown below, or the
equivalent `nanodesi-*` commands from any project folder (section 3.2).

### 4.1 One file

```bash
python run_workflow.py raw/my_sample.raw
python run_workflow.py                      # every .raw directly in paths.raw_dir
python run_workflow.py --config other.toml --no-compare
```

If `MFAssignResults/<stem>.csv` exists the comparison is written as well.

Notebook: `jupyter lab notebooks/01_single_file_workflow.ipynb`. It performs the same
steps with the same functions, one per cell, with a plot after each.

From Python:

```python
from nanodesi_corems import load_config, process_file
result = process_file("raw/my_sample.raw", load_config())
result["final"]      # one formula per peak
result["all"]        # every peak and candidate
result["summary"]    # counts, QC numbers, warnings
```

### 4.2 Batch

```bash
python run_batch.py
python run_batch.py --raw-dir /data/campaign --output-dir results/campaign
python run_batch.py --overwrite             # redo everything
python run_batch.py --compare               # also compare with MFAssign tables
```

- RAW files are found recursively (`batch.recursive`). File names must be unique.
- A file is **reused** when its results exist and were made with identical settings
  (a hash of the effective settings is stored in `<sample>_status.json`). Change a
  setting and only the affected files are reprocessed.
- A file that **fails** is recorded with its error and traceback in its status file;
  the batch continues and the script exits with status 1.
- Files are processed one after another (about 3-10 s each for a 2.5 min acquisition).

Notebook: `notebooks/02_batch_processing.ipynb`.

**Internal-standard normalisation** (optional). List the standards by m/z:

```toml
[internal_standards]
enabled = true
tolerance_ppm = 3.0
min_detected = 2
mz = { IS1 = 215.0231, IS2 = 187.0071 }
```

Each standard's peak height is read from every file (from the all-peaks table, so it
counts even if unassigned or flagged as background). A file's scaling factor is the
median over the standards of *height in this file / median height in the batch*.
`formula_matrix_normalised.csv` holds peak heights divided by that factor;
`internal_standards.csv` holds the heights and factors. A file with fewer than
`min_detected` standards gets no factor and empty normalised values.

### 4.3 Tuning against MFAssign

```bash
python tune_parameters.py
```

Sweeps `log_nsigma`, `ppm_tolerance` and `min_sample_to_background` for every file that
has an MFAssign table, prints the best shared setting and writes
`output/tuning/tuning_grid.csv` and `tuning.png`. Each file is processed once with
permissive settings and the grid is evaluated by filtering that result, which gives the
same numbers as rerunning (checked) as long as `log_nsigma` stays below
`calibration.sn_threshold`.

### 4.4 Noise-method test

```bash
python tools/compare_noise_methods.py
```

Runs every CoreMS noise-threshold method on your files; see section 7.1.

### 4.5 Comparing two samples

```bash
python tools/compare_samples.py SampleA SampleB
```

Formula overlap, class breakdown and a figure, from the two samples' formula tables.

## 5. Outputs

### Per file: `output/<sample>/`

| File | Content |
|---|---|
| `<sample>_formulas.csv` | **the result**: one monoisotopic formula per peak, background-flagged peaks removed |
| `<sample>_all_peaks.csv` | every picked peak and every candidate formula, with flags |
| `<sample>_scans.csv` | scan, time, TIC and role (sample / background / unused) |
| `<sample>_summary.json` | counts, noise level, calibration statistics, warnings, settings used |
| `<sample>_overview.png` | scan selection, spectrum, mass error, Van Krevelen |
| `<sample>_diagnostics.png` | noise threshold, calibration, background, assignment (section 6) |
| `<sample>_status.json` | batch bookkeeping: success/failed, settings hash, error |
| `<sample>_vs_mfassign.*` | comparison table, metrics and figure, if an MFAssign table exists |
| `<sample>_profile.npz` | averaged profile spectrum, if `output.save_profile = true` |

Columns of `<sample>_formulas.csv`:

| Column | Meaning |
|---|---|
| `formula`, `class` | neutral formula (Hill order) and element class (CHO, CHOS, ...) |
| `m/z`, `Calibrated m/z`, `Calculated m/z` | measured, recalibrated and theoretical ion m/z |
| `m/z Error (ppm)` | recalibrated minus theoretical |
| `Peak Height`, `relative_abundance_percent` | intensity, and percent of the largest assigned peak |
| `S/N` | peak height / baseline noise standard deviation |
| `Resolving Power`, `Confidence Score` | from CoreMS |
| `DBE`, `H/C`, `O/C`, element counts | formula descriptors |
| `n_candidates` | formulas that fitted this peak; above 1 the best-scoring one was kept |
| `has_isotopologue` | the formula's 13C peak was also found |
| `background_height`, `sample_to_background` | intensity at this m/z in the background scans, and the ratio |

`<sample>_all_peaks.csv` additionally has `peak_type` (monoisotopic / isotopologue /
unassigned) and `background_flag`, and lists all candidates of ambiguous peaks.

### Batch: `output/batch/`

| File | Content |
|---|---|
| `batch_summary.csv` | one row per file: status, scans, peaks, formulas by class, error, calibration points, warnings |
| `formula_matrix.csv` | one row per formula, one column per sample (peak height, 0 = not detected), plus `n_samples` |
| `formulas_long.csv` | all formula tables stacked, with a `sample` column |
| `sample_overlap.csv` | pairwise Jaccard similarity of the formula lists |
| `batch_overview.png` | formulas per sample, mass accuracy, overlap heat map |
| `internal_standards.csv`, `formula_matrix_normalised.csv` | when normalisation is enabled |

## 6. Diagnostics: is the result good?

Start with the `warnings` column of `batch_summary.csv` (or the warnings printed by
`run_workflow.py`), then open `<sample>_diagnostics.png` for any file that stands out.

### The four panels

**Noise threshold.** Profile spectrum (log scale) in the busiest 1 Da window, with the
threshold and the picked peaks. Picked peaks should be clean, resolved peaks; if obvious
peaks sit below the line, lower `log_nsigma`; if shoulders and ripples are picked, raise it.

**Calibration.** Error of the reference matches before (grey) and after (green). After
should be centred on zero within about +/-0.3 ppm. Signs of trouble: few points; two
separate bands (wrong matches: lower `match_tolerance_da`); a clear slope left after
calibration (try `poly_order = 2`).

**Background.** Histogram of sample/background for assigned peaks with the cutoff. Real
sample signal typically forms a hump at 100-10 000 (and a spike at the right edge for
peaks with no background at all); background ions pile up near 1. The cutoff belongs in
the valley between them. If the sample hump sits at 10-30, the background scans contain
sample signal (section 7.4).

**Assignment.** Assigned and unassigned peaks by intensity. Intense unassigned peaks
mean the element set or adduct settings do not cover something abundant in the sample.

### Numbers to check

| Quantity | Typical for good data | Look closer when |
|---|---|---|
| sample scans | tens to hundreds | fewer than 10 (warning) |
| calibration points | 50-150 | fewer than 10 (warning) |
| calibration RMS | under 0.3 ppm | above 0.5 ppm |
| largest calibration shift | under 1 ppm | above 3 ppm (warning): wrong reference matches |
| mean assignment error | within +/-0.15 ppm | beyond +/-0.5 ppm (warning): systematic offset |
| RMS assignment error | 0.3-0.5 ppm | approaching the tolerance |
| intensity assigned | 70-90% | under 50% (warning) |
| ambiguous formulas | 0 for CHOS at 1.5 ppm | many: tolerance or element set too wide |

### Warnings

| Warning | Meaning and action |
|---|---|
| `calibration did not run` | fewer than 2 reference matches; check polarity/reference list, lower `calibration.sn_threshold` |
| `only N calibration points` | fit is weakly constrained; same actions |
| `calibration moved peaks by up to X ppm` | the fit used wrong matches; lower `match_tolerance_da` |
| `only N sample scans were averaged` | `scans.tic_min` too high for this file, or a failed acquisition |
| `no background scans found` | no TIC rise was found (the file starts on the sample), or `background.tic_max` is too low with `method = "tic_max"`; the background filter was not applied |
| `only N pre-contact background scans` | the acquisition started just before contact; the ratios are noisy. Start acquiring earlier, or use a blank |
| `only X% of peak intensity was assigned` | elements/adducts missing, or calibration failed |
| `mean assignment error is X ppm` | calibration problem; see the calibration panel |

## 7. Choosing parameters

### 7.1 Noise-threshold method: use `log`

CoreMS offers five methods. All of them end in a single flat abundance threshold; they
differ in how its height is derived and in the S/N they attach to each peak.
`tools/compare_noise_methods.py` tested them on two nanoDESI Orbitrap files (isoprene
SOA and trimethylbenzene SOA, about 280-300 averaged scans each):

| Method | Threshold is | "Noise" it measured (two files) | Outcome |
|---|---|---|---|
| `log` | n x noise sd, sd from the mode of the log-intensity histogram | 3.2, 6.2 | **recommended** |
| `minima` | noise + n x sd of the profile's local minima | 890, 1470 | threshold at n = 3 is already 2700-4400; a fifth of the reference formulas are lost |
| `signal_noise` | n x sd of the *whole profile* | 11 800, 17 100 | works as a cutoff only with n around 0.1; S/N meaningless |
| `relative_abundance` | percent of the base peak | (same as above) | depends on one ion; S/N meaningless |
| `absolute_abundance` | fixed number | (same as above) | does not adapt to the file at all |

Why `log`:

- **It is the only method that estimates the baseline noise.** The three methods at
  the bottom report the standard deviation of the entire spectrum, signal included, so
  real peaks get S/N below 1.
- **That breaks recalibration.** Calibrant peaks are chosen by S/N. With the other four
  methods no peak passed, calibration silently did not run, the RMS assignment error
  rose from 0.37-0.38 ppm to 0.56-0.63 ppm and up to eleven reference formulas per file
  fell outside the tolerance.
- **It follows the real noise between files.** As an independent yardstick the sample
  scans were split into two interleaved halves and the height above which 95% of peaks
  recur in the other half was measured. That floor differed by a factor 2.0 between the
  two files; the `log` noise differed by 1.9, the base peak by 1.3, the whole-profile
  sd by 1.4.
- **Best agreement with MFAssign at one shared setting** (mean F1 0.947, against
  0.941 / 0.939 / 0.935 / 0.866 for the others).

Caveats. With only 10-30 scans averaged the `log` estimate was unsteady (it did not
fall smoothly as more scans were added), so check the noise panel for short acquisitions. And the
numbers are not sigmas in the statistical sense: Orbitrap profile data are already
noise-reduced by the instrument, so the residual "noise" is tiny and thresholds of
hundreds of sd are normal.

### 7.2 Threshold level (`peak_picking.log_nsigma`)

- **8** (default) is permissive: it keeps nearly every peak the `log` method can
  separate from the baseline. On the two test files it gave about 7100-7200 peaks and
  1650 formulas per file, against 2200-2500 peaks and 890-960 formulas at 300, and
  the RMS assignment error rose from 0.38-0.39 to 0.52 ppm. The number of calibration
  points did not change.
- It is well below the reproducibility floor above, which sits near **80**: many of
  the extra peaks were not found again when the scans were split in two halves. Treat
  low-intensity formulas with more scrutiny, or raise the value for a stricter list.
- **300** reproduces the intensity cutoff of the MFAssign reference results (about
  310 for one file, 395 for the other) and is conservative. Use it, per file if
  needed, when comparing with MFAssign. A value of 100 gave about 25% more formulas
  than 300.
- Keep it below `calibration.sn_threshold` so calibrants are unaffected.

### 7.3 Mass tolerance (`search.ppm_tolerance`)

After recalibration the RMS error is about 0.4 ppm, so **1.5 ppm** covers nearly four
standard deviations. Going to 2.0-2.5 ppm mainly adds formulas the reference lists do not contain (in the
tuning sweep they rise steeply above 2 ppm). Go wider only if the calibration panel shows a residual trend you cannot remove.

### 7.4 Background (`background.method`, `background.min_sample_to_background`)

Two ways to choose the background scans of a file:

- **`pre_contact`** (default): the scans before the probe reaches the sample. The
  baseline is the median TIC of the first `baseline_scans` (10) scans; contact is the
  first `onset_run` (5) consecutive scans above `onset_factor` (3) x baseline; the last
  `guard_scans` (2) scans before it are left out. Nothing is an absolute TIC value, so
  it adapts to each file. `<sample>_summary.json` records `contact_onset_scan`.
- **`tic_max`**: every non-sample scan with TIC <= `background.tic_max`. Use it only
  when the low-TIC scans are truly off the sample. Low-TIC scans inside the sampling
  period, or after it, still carry sample signal: on two alpha-pinene SOA files they
  put the sample/background ratio of real peaks at 10-20, and a cutoff of 30 then
  removed the largest peaks of the spectrum.

Cutoff with `pre_contact`: **10**. With a clean background, sample ions have ratios of
hundreds and solvent ions sit near or below 1; in between, at about 10-30, sit small
acids (C4H6O4, C5H8O3, C6H10O3, ...) that are enhanced on the sample but that
MFAssign's blank-filtered lists do not contain. Tested on four files against MFAssign:

| Cutoff | MFAssign formulas lost | Effect on formulas MFAssign does not have |
|---|---|---|
| 5 | 0-6 per file, all weak | keeps nearly all of them |
| 10 | 5-13 on the alpha-pinene files, 0-1 on TMB/ISOP | removes 10-20% of the strong ones |
| 20 | 20-40 on the alpha-pinene files (under 1% of MFAssign abundance) | removes a quarter to a half |
| 30 | 40-70 on the alpha-pinene files (1.7-2.4% of abundance), 1-3 on TMB/ISOP | removes up to two thirds |

10 keeps what is clearly sample signal. Use 20-30 for a list closer to a blank-filtered
one, after checking the background panel: the cutoff should stay below the sample hump.
With `tic_max`, 30 was the value tuned on the TMB and ISOP files.

Limits: a file that starts with the probe on the sample has no pre-contact scans (the
filter is then not applied and a warning is written), and contaminants that come with
the sample or substrate are not removed. Both need a separate blank.

### 7.5 Calibration

- `match_tolerance_da = 0.0005`. This is the setting that matters most. At 0.002 Da the
  CHO reference list matched near-isobaric CHOS peaks (C3 versus SH4, 3.4 mDa apart) in
  an organosulfate-rich sample and shifted the whole spectrum by up to 14 ppm.
- `sn_threshold = 500` restricts calibrants to strong, well-shaped peaks.
- `poly_order = 1`. The reference matches lie mostly below m/z 300, so a second-order
  fit extrapolates over most of the mass range; first order is safer.

### 7.6 Scan selection

`tic_window` (default) suits runs where the probe stays on the sample for a long
stretch. `top_n_tracer` averages the `top_n` scans with the highest signal of one
tracer ion, for short or patchy sampling. `all` averages everything.

### 7.7 Formula constraints

`max_dbe_minus_o = 10` discards candidates such as C32H20OS (DBE 23 with one oxygen),
which fit by mass but are implausible for oxidised organic aerosol. Set it negative to
switch it off, for example for soot or petroleum-like samples.

## 8. Comparison with MFAssign

`compare.py` joins the two formula lists and, for every formula found by only one tool,
gives a reason (`<sample>_vs_mfassign.csv`, column `reason`).

Result for the two reference samples at the settings above (the second with
`log_nsigma = 400`):

| Sample | CoreMS | MFAssign | Common | CoreMS only | MFAssign only |
|---|---|---|---|---|---|
| Trimethylbenzene SOA | 886 | 851 | 847 | 39 | 4 |
| Isoprene SOA | 876 | 812 | 791 | 85 | 21 |

The shared formulas carry over 99.5% of the MFAssign abundance, intensities correlate
with r > 0.999 on a log scale, and both tools reach about 0.4 ppm RMS error.

Systematic differences:

- **Saturated CHO compounds.** The MFAssign lists contain no CHO formula with
  H = 2C + 2. CoreMS assigns them, and they are prominent in the isoprene sample
  (C5H12O4, the 2-methyltetrol formula, and C5H12O6), with sub-0.1 ppm error and, for
  the intense ones, a matching 13C peak. In the isoprene sample they are 53 formulas and
  6.4% of the assigned intensity (C5H12O6 alone 2.9%, the second most intense formula),
  and they lower the intensity-weighted OSc by 0.05. They are kept. To drop them, filter
  `class == "CHO" and DBE == 0` in the formula table.
- **Background handling.** MFAssign's input had its own blank filter; the in-file
  background ratio approximates it but not exactly.
- **Edge-of-tolerance peaks.** A few high-mass formulas sit at -1.4 to -1.5 ppm in
  MFAssign and just outside 1.5 ppm here.

## 9. Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `Failed to create a default .NET runtime, which would have been "mono"` | mono is not installed | `brew install mono` |
| `mono was not found` | mono is in a non-standard location | set `paths.mono_lib` or `MONO_LIB` |
| `Unable to access the RAW file using the RawFileReader class!` with a file that exists | pythonnet is using .NET (coreclr) instead of mono, e.g. `PYTHONNET_RUNTIME=coreclr` is set | unset `PYTHONNET_RUNTIME` / `DOTNET_ROOT`; run `tools/check_install.py` |
| same error, mono in use | not a Thermo file, or an incomplete copy/cloud placeholder | re-copy the file; make sure it is downloaded locally |
| `No module named 'nanodesi_corems'` | environment not active or package not installed | `source .venv/bin/activate`, `pip install -e .` |
| `No module named 'tomllib'` | Python older than 3.11 | recreate the environment with 3.11 or 3.12 |
| `Unknown config option: ...` | typo in the config | fix the name; valid options are in `nanodesi_corems/config.py` |
| `No sample scans were selected` | `scans.tic_min` above this file's TIC | `tools/inspect_raw.py`, lower `tic_min` |
| `No peaks above the noise threshold` | threshold far too high, or empty m/z range | lower `log_nsigma`, check `mz_min/mz_max` |
| first run is slow | CoreMS is building the SQLite formula database | wait; later runs reuse it |
| assignments shifted by several ppm, odd formulas | wrong calibration matches | lower `calibration.match_tolerance_da`; check the calibration panel |
| a batch file keeps being reprocessed | its previous run failed | read `error` in `<sample>_status.json` |
| a batch file is not reprocessed after you changed something | the change does not affect results (paths, output options), or it was a code change | `--overwrite` |
| many deprecation warnings from CoreMS in notebooks | CoreMS internals | harmless; the scripts silence them |

When reporting a problem, include the output of `python tools/check_install.py <file>`.

## 10. Limitations

- **One flat noise threshold per spectrum.** No m/z-dependent noise model.
- **Calibration reference coverage.** With the supplied list, matches are concentrated
  below m/z 300. A residual of about -0.5 ppm remained between m/z 340 and 450 in the
  test files (an instrument step a single polynomial cannot follow). It stays inside
  the 1.5 ppm tolerance, but a reference list suited to your samples would do better.
- **Background from the same file.** It needs scans before the probe reaches the
  sample, removes solvent ions only, and is not a substitute for a substrate blank.
- **Ambiguity is resolved by score.** With wider element sets, check `n_candidates`.
- **Isotopologues** are used as supporting evidence (`has_isotopologue`), not as a filter.
- **Sequential batches.** No parallel processing.
- **Tested** on negative-mode Orbitrap data on Apple Silicon only.
- Thresholds were tuned on two samples; treat them as starting points for other data.

## 11. Development

```bash
pytest                 # unit tests; the end-to-end test runs if raw/ has a file
```

| Module | Content |
|---|---|
| `nanodesi_corems/workflow.py` | processing steps and `process_file()` |
| `nanodesi_corems/batch.py` | file discovery, reuse, failure handling, combined tables |
| `nanodesi_corems/qc.py` | diagnostics figure and warnings |
| `nanodesi_corems/compare.py` | MFAssign comparison |
| `nanodesi_corems/config.py` | defaults and config loading |
| `nanodesi_corems/runtime.py` | mono setup |

Notebooks are stored without outputs; clear them before committing
(`jupyter nbconvert --clear-output --inplace notebooks/*.ipynb`) so sample names and
paths do not end up in the repository.
