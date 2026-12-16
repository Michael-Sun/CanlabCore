%% canlab_fmri_qc_workflow.m  Check the timing, events and models of an fMRI dataset
%
% Copy this script into your project and edit the settings. As it stands it runs
% on a small synthetic dataset with planted faults, so you can see what each step shows.
%
% The tool changes nothing. Fix faults in your own conversion and modelling
% scripts, with a backup, then run this again.
%
% How-to: docs/workflows/fmri_qc_howto.md

%% Settings
% For your own data, replace this block with paths like these:
%
%   bids_dir   = '/data/mystudy/bids';
%   models_dir = '/data/mystudy/derivatives/firstlevel';        % or a cell array of SPM.mat paths
%   run_files  = '/data/mystudy/code/run_files.csv';            % [] if you have no logs or extra physio files
%   out_dir    = '/data/mystudy/derivatives/fmri_qc';

out_dir = fullfile(tempdir, ['canlab_fmri_qc_demo_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))]);
B = canlab_qc_sim_dataset(fullfile(out_dir, 'data'), 'faults', {'late_cut', 'shifted_ratings', 'censored_trial', 'motion_trial'});
bids_dir = B.bids_dir;  models_dir = B.models_dir;  run_files = B.run_files;

%% 1. Name each run's stimulus log and physio file
% This table is the only dataset-specific input. One row per run; leave a cell empty if a run lacks the file.
% Columns: sub, task, run (and ses, acq if used), log_file, physio_file, physio_fs, trigger_column, acq_file.
disp(run_files)

%% 2. Before modelling: events, logs and physio
QC = canlab_fmri_qc(bids_dir, 'runs', run_files, 'checks', {'events', 'log', 'pulses', 'restarts'}, 'outdir', fullfile(out_dir, 'qc_before_models'));

% Read the faults first. A short pulse count and a constant offset from the log, of the same size, mean that
% the physio file was cut late: every onset of that run is early.
disp(QC.findings(:, {'participant', 'task', 'run', 'severity', 'issue', 'message'}))

% Skipped is not the same as ok
disp(QC.skipped)

%% 3. Look at one run in detail
i = find(QC.coverage.log == "fault", 1);
if ~isempty(i)
    [~, info] = canlab_qc_log_timing(QC.runs.events_file(i), QC.runs.log_file(i));
    figure('Color', 'w');  plot(info.pairs.onset, info.pairs.onset - info.pairs.log_onset, 'o');
    xlabel('Onset in the events file (s)');  ylabel('Onset - log (s)');
    title(sprintf('sub-%s run-%d', QC.runs.participant(i), QC.runs.run(i)));
end

%% 4. After modelling: do the models match the events, and can each trial be estimated?
QC = canlab_fmri_qc(bids_dir, 'models', models_dir, 'runs', run_files, 'outdir', fullfile(out_dir, 'qc_all'));

% Trials to exclude or to treat with caution, the likely cause, and what to do about it
T = QC.trials;
disp(T(T.status ~= "ok", {'participant', 'run', 'regressor', 'frac_censored', 'VIF_raw', 'VIF_whitened', 'status', 'reason', 'suggestion'}))

% A run whose whitening is at fault should be refitted, not emptied of trials
disp(QC.model_runs(:, {'participant', 'run', 'model', 'n_trials', 'n_exclude', 'n_caution', 'median_VIF_raw', 'median_VIF_whitened', 'whitening_problem'}))

%% 5. Use the result
% Single-trial betas to keep. beta_col is the column of SPM.xX.X, and so the number of the beta image.
% Decide on the cutoffs before you look at any brain result, and report them.
keep = T(~T.exclude, {'participant', 'session', 'run', 'model', 'regressor', 'beta_col'});
keep.beta_file = compose("beta_%04d.nii", keep.beta_col);
fprintf('%d of %d trials kept\n', height(keep), height(T));

% Sensitivity check: the stricter set, without the trials marked caution
strict = T(T.status == "ok", :);
fprintf('%d trials in the strict set\n', height(strict));

%% 6. Report
fprintf('Report, tables and figures: %s\n', fullfile(out_dir, 'qc_all'));
