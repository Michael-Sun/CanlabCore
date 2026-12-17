# Checking an fMRI dataset with `canlab_fmri_qc`: how-to

Some faults cost power or bias results without raising an error: onsets that are a few seconds off, events counted
twice, rating labels that were swapped, models that no longer match their events files, and single trials that cannot be
estimated. `canlab_fmri_qc` looks for them in a BIDS dataset with one call.

It only reports. It never changes events files, models or images. It also never reads image data or betas, so no trial
is judged by its brain response. It does not repeat fMRIPrep or MRIQC, and it reads SPM models only.

Prerequisites: CanlabCore on your path. SPM is not needed. Reading BIOPAC `.acq` files is optional and needs Python with
`bioread` (`pip install bioread`).

## Quick start

```matlab
QC = canlab_fmri_qc('/data/mystudy/bids', ...
        'models', '/data/mystudy/derivatives/firstlevel', ...
        'runs',   '/data/mystudy/code/run_files.csv', ...
        'outdir', '/data/mystudy/derivatives/fmri_qc');
```

To try it without data, use a synthetic dataset with planted faults:

```matlab
B  = canlab_qc_sim_dataset(tempname, 'faults', {'restart', 'swapped_labels', 'censored_trial'});
QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files);
```

`canlab_fmri_qc_workflow.m` (in `CanlabCore/diagnostics/fmri_qc`) goes through the steps below as a script to copy.

## The file you write: `run_files.csv`

Stimulus logs and raw physio files have no standard names, so you list them. One row per run:

| sub | ses | task | run | log_file | physio_file | physio_fs | acq_file |
|---|---|---|---|---|---|---|---|
| 01 | 02 | pain | 1 | logs/p01_s2_block1.csv | | | raw/p01_s2.acq |

- `sub`, `task` and `run` are required; add `ses` and `acq` if your dataset uses them.
- Leave a cell empty when a run has no such file. Paths can be relative to the CSV file.
- BIDS physio files (`*_physio.tsv.gz` with a `.json`) are found without this table.
- `trigger_column`, `n_volumes` and `TR` are optional columns. The last two are read from the image header otherwise.

## What is checked

| Check | Needs | Finds |
|---|---|---|
| `events` | events.tsv | empty files, missing onsets or ratings, repeated rows, events after the scan |
| `log` | events.tsv, stimulus log | constant offset, a jump, drift, rows paired wrongly, swapped labels, different values |
| `pulses` | physio with a scanner trigger channel | pulses that do not equal volumes, lost samples, a file cut late |
| `restarts` | `.acq` file, Python | recordings that were stopped and restarted during a scan |
| `model` | SPM.mat, events.tsv | onsets that differ, events counted twice, a different number of volumes |
| `trials` | SPM.mat | single trials to exclude or to treat with caution |

Each run gets `ok`, `warning`, `fault`, `skipped` or `error` per check, in `QC.coverage`. **Skipped is not ok**: the reason
is in `QC.skipped`.

## Reading timing faults

| Pulses | Onset - log | Likely cause |
|---|---|---|
| fewer than volumes, evenly spaced | constant, same size as the missing pulses | the physio file was cut late; onsets are early |
| one odd interval | jumps at the same time | the recording was restarted; onsets on one side are wrong |
| equal to volumes | constant | the log's clock did not start with the scanner; onsets are fine |
| equal to volumes | drifts | a wrong sampling rate, or a slow clock |

If your setup has a known trigger latency, give it as `'log_offset', 0.08` (seconds).

## Single trials: exclude, caution, ok

The rule uses only the design.

- **Exclude**: at least half of the volumes that the response covers are censored or missing, or the whitened VIF is above 10.
  Missing volumes are those the response would have covered after the scan ended (`n_missing` in `QC.trials`), so a
  trial cut short by an early stop is excluded although its VIF can look normal. To count them, each trial's regressor
  is rebuilt from its onset, duration and `SPM.xBF` and continued past the end of the run.
- **Caution**: the raw VIF is above 2.5. The trial also gets a likely cause and a suggestion.
- **ok**: neither.

| Likely cause | Suggestion |
|---|---|
| censored volumes | Exclude; too little of the response was measured |
| scan ended | Exclude; the scan stopped before the response ended |
| spike regressors | Keep only if results hold without the trial |
| motion or other nuisance regressors | Look for movement locked to the stimulus; use fewer nuisance regressors |
| overlap with other events | Check for repeated or very close events; consider one model per trial (LSS) |
| identical regressor | Remove the repeated event and refit |
| whitening | Refit the run with AR(1) instead of FAST before dropping trials |

**Two VIFs, two cutoffs.** The variance inflation factor (VIF) says how much overlap with other regressors inflates the
variance of a trial's beta. Published single-trial studies drop trials at 2 to 5, most often 2.5 (for example Woo et al.
2017, [10.1038/ncomms14211](https://doi.org/10.1038/ncomms14211); Kohoutová et al. 2020,
[10.1038/s41596-019-0289-5](https://doi.org/10.1038/s41596-019-0289-5), which names `getvif.m`). Those cutoffs suit the raw
design matrix. SPM estimates betas on a filtered and whitened design, where VIFs are usually larger, so 2.5 there would drop
many usable trials. The report lists how many trials each cutoff would drop in your data.

**When a whole run has high whitened VIFs** but ordinary raw ones, the noise model is at fault, not the trials. The run is
reported as `whitening`. Refit it with AR(1) and compare before excluding anything.

Change the rule with `'censor_cutoff'`, `'vif_cutoff'` and `'vif_caution'`. Choose the values before looking at brain
results, and report them. Use `'trial_conditions', 'pain'` to judge only the trials of matching conditions.

## Using the result

```matlab
T    = QC.trials;
keep = T(~T.exclude, :);                              % beta images to use: beta_col is the beta number
T(T.status ~= "ok", {'participant', 'run', 'regressor', 'VIF_raw', 'status', 'reason', 'suggestion'})
```

## Large datasets

Only the design is read from each `SPM.mat`, so an 800 MB file takes a second or two. Giving the `SPM.mat` paths is faster
than giving a folder to search on a network drive. Physio text files are read in full; run those checks where the data are.

## Limits

- Swapped labels can only be found with a stimulus log to compare with.
- The tool says that two clocks disagree, and which is likely wrong. It does not prove it: check before you shift onsets.
- For models with several basis functions, trials are judged by the first one.
- A single-trial regressor is recognised by its name (`_trial0001`); set `'trial_regexp'` if yours differ.
