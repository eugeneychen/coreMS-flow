# Handoff: nanodesi-corems

Written 2026-11-16, after the first commit (`f2f9fa4`) was pushed to the private
GitHub repo. Next step: the owner tests the workflow on a work machine and comes
back with feedback.

Updated 2026-11-23: installed `nanodesi-*` commands were added (`67f735a`) so one
installation serves any number of project folders. The test plan below uses them.

## Where things stand

- The workflow runs end to end on one machine (Apple-silicon Mac, Python 3.12,
  CoreMS 4.1.0, mono 6.14 from Homebrew). 16 tests pass.
- It has been run on two negative-mode nanoDESI files (Orbitrap, full MS
  m/z 100-1200), called "TMB" and "ISOP" below, and on two alpha-pinene SOA files
  (Orbitrap Exploris, m/z 100-1000), called "AS seed" and "no seed" below.
- The `nanodesi-*` commands were run from a project folder outside the clone on that
  same machine and gave the reference counts below. `nanodesi-tune` and
  `nanodesi-noise-methods` were only checked with `--help` in that form.
- Not tested anywhere else: Intel Mac, Windows, Linux, conda, positive mode, other
  instruments, batches larger than two files.
- The work machine has an older CoreMS (4.0.x) in an existing conda environment. The
  workflow needs `corems>=4.1`, so the plan is a separate environment
  (`conda create -n nanodesi python=3.12`) and not an upgrade of the existing one.
- No LICENSE file yet. That is the owner's decision.

Updated 2026-11-23 (later): two more files were processed and compared with MFAssign
(section "Results on the alpha-pinene SOA files"). That led to two changes:

- `211df1c`: the background scans are now the pre-contact scans of each file
  (`background.method = "pre_contact"`; was low-TIC scans, cutoff 30). The ratio
  cutoff was first set to 5 and then to 10 after the TMB/ISOP rerun (see "Rerun of TMB
  and ISOP").
- `fb87dfe`: `scans.time_start` / `scans.time_end` limit the sample scans to a time
  window.

The TMB/ISOP reference table below was obtained with the old background method.

## Reference results to reproduce

These were obtained with `log_nsigma = 300` (TMB) and `400` (ISOP), and with
`background.method = "tic_max"`, `min_sample_to_background = 30`. Both defaults have
changed since (`log_nsigma` to 8, the background to `pre_contact` with cutoff 10), so
reproducing the table needs the overrides described below. The counts with the new
background default are in "Rerun of TMB and ISOP".

| File | CoreMS formulas | MFAssign formulas | In both | CoreMS only | MFAssign only |
|---|---|---|---|---|---|
| TMB | 886 | 851 | 847 | 39 | 4 |
| ISOP | 876 | 812 | 791 | 85 | 21 |

RMS assignment error is 0.37-0.38 ppm, with 61 and 113 calibration points. If the
work machine gives different counts from the same RAW files and settings, that is
a finding worth reporting.

## Results on the alpha-pinene SOA files (2026-11-23)

Two files, with and without ammonium sulfate seed, run at the defaults
(`log_nsigma = 8`, `ppm_tolerance = 1.5`, m/z 100-900). The MFAssign reference was one
aligned table for both samples (formula, theoretical mass and one abundance column per
sample; no measured masses or S/N).

| File | Background rule | CoreMS | MFAssign | In both | CoreMS only | MFAssign only |
|---|---|---|---|---|---|---|
| AS seed | `tic_max` 5e6, cutoff 30 | 1630 | 1593 | 1285 | 345 | 308 |
| AS seed | `pre_contact`, cutoff 5 | 2206 | 1593 | 1568 | 638 | 25 |
| No seed | `tic_max` 5e6, cutoff 30 | 774 | 1522 | 444 | 330 | 1078 |
| No seed | `pre_contact`, cutoff 5 | 2101 | 1522 | 1504 | 597 | 18 |
| No seed | `pre_contact`, cutoff 5, `time_end = 2.0` | 2118 | 1522 | 1506 | 612 | 16 |
| AS seed | `pre_contact`, cutoff 10 (current default) | 2143 | 1593 | 1561 | 582 | 32 |
| No seed | `pre_contact`, cutoff 10, `time_end = 2.0` | 2081 | 1522 | 1504 | 577 | 18 |

What was learned:

- **The low-TIC background rule failed on these files.** Low-TIC scans inside the
  sampling period, and the tail after it, still carry sample signal. Real peaks had
  sample/background of 10-20, and the cutoff of 30 removed the largest peaks of the
  spectrum: 289 and 1063 formulas that MFAssign has. The no-seed result held 2% of the
  MFAssign abundance.
- **Pre-contact background.** Contact was found at 0.24 min (23 background scans) and
  0.43 min (44). With that background, formulas in the MFAssign list have ratios of
  hundreds or no background signal at all. Cutoff 5 loses 6 and 3 weak MFAssign
  formulas; cutoff 30 would lose 71 and 42.
- **By intensity the tools agree** (numbers for cutoff 5; at 10 they move by less than
  0.5 points). CoreMS assigns 99.96% or more of the MFAssign
  abundance, and shared formulas correlate at r = 0.999 (log intensity; CoreMS heights
  are 1.4-1.5 x the MFAssign abundances). 96% of the CoreMS intensity is in shared
  formulas (no seed: with the time limit). Intensity-weighted O/C, H/C and OSc agree
  within 0.01.
- **The formula counts overstate the difference.** About 460-485 CoreMS-only formulas
  per file are weaker than MFAssign's lowest abundance (about 80) and carry 0.15% of
  the intensity. They follow from `log_nsigma = 8`.
- **A TIC spike can dominate the difference.** The no-seed file has a signal dropout
  and a spike at 2.2-2.3 min. Averaged in, it added alkyl sulfates (C14H30O4S alone
  3.8% of the intensity), doubled the CHOS share and moved OSc by 0.06. With
  `time_end = 2.0` they are gone and the rest of the spectrum is unchanged. Look at the
  TIC plot for such events before trusting bulk properties.
- **The remaining MFAssign-only formulas** are above m/z 900 (6 and 8; MFAssign goes to
  m/z 937 and C42, the defaults stop at 900 and C40), peaks left unassigned, or weak
  peaks flagged as background.

Still open from these files:

- About 125-135 CoreMS-only formulas per file are above MFAssign's cutoff and carry
  3.3-3.6% of the intensity, led by small acids (C4H6O4, C5H8O3, C6H10O3, C9H14O3,
  each about 0.3%). They are enhanced on the sample (ratio 12-25). Why the MFAssign
  table lacks them is not known; a blank subtraction upstream is a guess.
- The comparison used scripts kept with the data, because `nanodesi_corems.compare`
  expects one MFAssign table per sample with measured masses. Supporting the aligned
  format in the package has not been done.
- The per-file override used for the no-seed file, in `config.local.toml` of the
  project folder:

  ```toml
  [samples.<no-seed raw file stem>.scans]
  time_end = 2.0
  ```

## Rerun of TMB and ISOP with the pre-contact background (2026-11-23)

At the reference noise settings (`log_nsigma` 300 and 400):

| File | Background rule | CoreMS | MFAssign | In both | CoreMS only | MFAssign only |
|---|---|---|---|---|---|---|
| TMB | `tic_max`, cutoff 30 (reference table) | 886 | 851 | 847 | 39 | 4 |
| TMB | `pre_contact`, cutoff 5 | 944 | 851 | 849 | 95 | 2 |
| TMB | `pre_contact`, cutoff 10 (current default) | 928 | 851 | 849 | 79 | 2 |
| ISOP | `tic_max`, cutoff 30 (reference table) | 876 | 812 | 791 | 85 | 21 |
| ISOP | `pre_contact`, cutoff 5 | 955 | 812 | 799 | 156 | 13 |
| ISOP | `pre_contact`, cutoff 10 (current default) | 939 | 812 | 798 | 141 | 14 |

At the current defaults (`log_nsigma = 8`, cutoff 10): TMB 1793 formulas, 849 in
common, 2 MFAssign only; ISOP 1862, 800 and 12.

- Contact is found at scan 53 (TMB, 49 background scans) and 78 (ISOP, 75). The old
  rule's low-TIC scans were mostly pre-contact in these files too, so the difference
  comes from the cutoff, not from the choice of scans.
- No MFAssign formula is flagged as background any more (was 2 and 8).
- Lowering the cutoff from 30 to 5 added 58 and 79 formulas, of which only 2 and 8 are
  in the MFAssign lists. The rest are mostly small acids (C5H8O3, C6H10O3, C7H10O2)
  with sample/background of 11-30: the same species that were unexplained on the
  alpha-pinene files. MFAssign's blank filter probably removed them.
- The cutoff was therefore raised to 10 as a default. The sweep on all four files is in
  guide section 7.4; 20-30 gives a list closer to MFAssign's at the cost of 1-2% of
  its abundance on the alpha-pinene files.

Intensity carried by the CoreMS-only formulas (reference noise settings, cutoff 5):

| Group | TMB | ISOP |
|---|---|---|
| Fully saturated CHO (H = 2C + 2) | 0.01% (1 formula) | 6.4% (53) |
| Strong, sample/background 5-30 | 1.2% (53) | 2.5% (56) |
| Strong, sample/background 30 or more | 0.3% (28) | 1.7% (42) |
| Weaker than MFAssign's cutoff | 0.06% (13) | 0.03% (5) |
| Total | 1.6% | 10.6% |

- **TMB:** bulk properties agree with MFAssign within 0.01 (O/C, H/C, OSc).
- **ISOP:** the saturated CHO polyols are the difference. C5H12O6 is 2.9% of the
  assigned intensity and the second most intense formula of the spectrum, C5H12O4
  1.0%, C8H18O9 0.5%; the C5 polyols together are 4.2%. The intense ones have a 13C
  peak, sub-0.1 ppm error and no background signal. MFAssign assigns 69 saturated CHOS
  formulas in this file but no saturated CHO. With them CoreMS reads OSc 0.10 against
  MFAssign's 0.15, H/C 1.83 against 1.81, and a CHOS share of 25.5% against 28.3%.
  A higher background cutoff does not change this.
- At `log_nsigma = 8` the extra 900-960 weak formulas per file carry 1.0-1.4% of the
  intensity.

## What is not in the repo and has to be copied by hand

| Item | Why it is not tracked | Needed for |
|---|---|---|
| `raw/*.raw` | instrument files; names identify a project | everything |
| `MFAssignResults/<raw file stem>.csv` | same naming issue | `--compare`, `nanodesi-tune` |
| `config.local.toml` | names a data file | reproducing the ISOP numbers |
| `scripts/` | legacy notebooks contain personal paths | nothing; reference only |

To reproduce the table, `config.local.toml` next to `config.toml` needs:

```toml
[background]
method = "tic_max"
min_sample_to_background = 30.0

[samples.<TMB raw file stem>.peak_picking]
log_nsigma = 300.0

[samples.<ISOP raw file stem>.peak_picking]
log_nsigma = 400.0
```

Without them a file runs at the default 8 and gives far more formulas than the table
above: about 1650 per file, with an RMS error near 0.52 ppm. `output/` and the formula database (`output/corems_molformula.db`) are
rebuilt on the first run; the first file takes longer because of that.

## Test plan for the work machine

Steps 1-5 run in the clone, with the hand-copied files in place.

1. Install following `docs/GUIDE.md` section 2 (mono, virtual environment,
   `pip install -e ".[notebooks,dev]"`). The install must be editable (`-e`);
   `nanodesi-init` and the bundled reference list depend on it. In a clone made
   before `67f735a`, `git pull` and rerun the `pip install` line once.
2. `nanodesi-check` — every line should say "ok". Add a RAW path as argument to
   test that a file opens.
3. `pytest` — 11 unit tests always run; the integration test runs only when a RAW
   file is in `raw/`.
4. `nanodesi-batch --overwrite --compare` — compare the printed counts with the
   table above.
5. Open both notebooks and run all cells.
6. Set up a separate project folder for new files (guide section 3.2):
   `mkdir <folder> && cd <folder>`, `nanodesi-init`, copy RAW files into `raw/`,
   `nanodesi-inspect raw/<file>.raw` to choose the scan settings, then
   `nanodesi-batch`. Ideally a larger batch. Look at each
   `<sample>_diagnostics.png` and the `warnings` in `<sample>_summary.json`.

Every command prints the config file it used: `--config` first, then `config.toml`
in the current folder, then the one in the clone. The old forms
(`python run_batch.py`, `python tools/check_install.py`, ...) still work.

| Command | Purpose |
|---|---|
| `nanodesi-init [folder]` | copy the default `config.toml`, create `raw/` |
| `nanodesi-check [file.raw]` | verify the installation |
| `nanodesi-inspect file.raw` | scans, TIC, tracer ions |
| `nanodesi-run [files]` | one or a few files |
| `nanodesi-batch` | a folder, with combined tables |
| `nanodesi-tune` | sweep settings against MFAssign |
| `nanodesi-compare-samples A B` | formula overlap of two samples |
| `nanodesi-noise-methods` | noise-method test |

## Feedback that would be most useful

- **Install:** OS, chip, Python version, and any step in the guide that was wrong,
  missing or unclear. Paste the full `nanodesi-check` output if anything fails.
  Say whether conda or uv was used; the conda route is untested.
- **Numbers:** do the counts match the reference table?
- **New files:** noise threshold height, number of calibration points, and whether
  the default `log_nsigma = 8` and `tic_min = 1e7` suit them. `tic_min` was tuned on
  two files only; `log_nsigma = 8` was the owner's choice and has not been tuned.
- **Batch:** run time per file, anything odd in `batch_summary.csv`, whether the
  combined tables have the columns you need.
- **Project folders:** whether `nanodesi-init` and running from a folder outside the
  clone worked, and whether the right config file was picked up.
- **Usability:** output columns or plots you want added, removed or renamed.

## Decisions already made (do not reopen without a reason)

- **Noise method is `log`.** It was the only one of CoreMS's five that estimates
  baseline noise; with the others S/N is below 1 and calibration silently does not
  run. Evidence: `tools/compare_noise_methods.py`, guide section 7.
- **Default `log_nsigma` is 8** (was 300), set by the owner on 2026-11-23 to keep
  low-intensity peaks. It roughly doubles the formulas on the two test files.
- **Fully saturated CHO formulas (H = 2C + 2) are kept.** MFAssign never assigns
  them; they account for 50 of ISOP's 85 CoreMS-only formulas and 6.4% of its
  assigned intensity. The owner chose to
  keep them.
- **Calibration matching is tight** (`match_tolerance_da = 0.0005`, `poly_order = 1`).
  A looser tolerance matched reference masses to CHOS near-isobars and shifted
  peaks by up to 14 ppm.
- **Background is `pre_contact`, cutoff 10** (was `tic_max` at 5e6, cutoff 30), chosen by
  the owner on 2026-11-23. The cutoff was 5 for a few hours and was raised after the
  TMB/ISOP rerun. On two alpha-pinene SOA files the low-TIC scans carried
  sample signal and the old filter removed 289 and 1063 formulas that MFAssign has.
- **mono, not .NET 8,** reads the RAW files on macOS. The .NET 8 runtime cannot
  open them there.
- **Formula database is local SQLite,** so no Docker or PostgreSQL is needed.
- **The commit author email** was left as configured, by the owner's choice.

## Known limitations and open items

- A residual calibration step of -0.5 to -0.8 ppm remains at m/z 340-450, because
  the reference matches are concentrated below m/z 300. A segmented or
  higher-mass reference list might remove it.
- With only 10-30 scans averaged the `log` noise estimate was unsteady.
- The pre-contact background removes solvent ions only. Contaminants that arrive with
  the sample or substrate need a separate blank file, which the workflow cannot use yet.
- A file that starts with the probe on the sample has no pre-contact scans; the
  background filter is then skipped with a warning.
- `log_nsigma = 8` is below the reproducibility floor (near 80), so the formula lists
  include low-intensity peaks that did not recur between two halves of the scans.
  300 copies MFAssign's cutoff and is conservative.
- Elements are limited to C, H, O and S. No N, no adducts, no isotopologue
  filtering beyond what CoreMS does by default.
- Windows uses a different runtime path in `nanodesi_corems/runtime.py` that has
  never been exercised.
- Choose a licence before sharing the repo.

## Where to look

- `docs/GUIDE.md` — full instructions; section 3.2 covers project folders and the
  commands, section 9 is troubleshooting, section 10 limitations.
- `nanodesi_corems/cli/` — the code behind the commands and the scripts.
- `nanodesi_corems/workflow.py` — `process_file` is the whole pipeline.
- `nanodesi_corems/config.py` — every setting and its default.
