function tests = canlab_test_fmri_qc
%CANLAB_TEST_FMRI_QC Planted-fault tests for canlab_fmri_qc and its checks.
%
% Each fault is planted in participant 02, run 2 of a small synthetic dataset
% (canlab_qc_sim_dataset). The tool must report exactly the issues that the fault
% causes, in that run only, and nothing at all for the clean dataset.
% Needs no real data, SPM or toolboxes.

tests = functiontests(localfunctions);
end


function setupOnce(tc)
tc.TestData.root = tempname;
mkdir(tc.TestData.root);
end


function teardownOnce(tc)
rmdir(tc.TestData.root, 's');
end


% =====================================================================
% Whole tool
% =====================================================================
function test_clean_dataset_has_no_findings(tc)
[QC, B] = run_qc(tc, {});
tc.verifyEqual(height(QC.findings), 0);
tc.verifyEqual(height(QC.coverage), 4);
st = QC.coverage{:, {'events', 'log', 'pulses', 'model', 'trials'}};
tc.verifyTrue(all(st(:) == "ok"));
tc.verifyTrue(all(QC.coverage.restarts == "skipped"));              % no .acq file: skipped, not ok
tc.verifyTrue(any(QC.skipped.check == "restarts" & QC.skipped.reason == "no .acq file given"));
tc.verifyEqual(height(QC.trials), 4 * 14);
tc.verifyFalse(any(QC.trials.exclude));
tc.verifyEqual(numel(B.spm_files), 2);
end


function test_each_planted_fault_is_found(tc)
% fault, and every issue it must raise (no more, no less)
cases = {
    'restart',           {'recording_break', 'offset_change', 'rows_mispaired'}
    'late_cut',          {'too_few_pulses', 'offset'}
    'log_offset',        {'offset'}
    'log_drift',         {'drift', 'rows_mispaired'}
    'mispaired_rows',    {'rows_mispaired'}
    'swapped_labels',    {'label_mismatch', 'onsets_differ'}
    'shifted_ratings',   {'value_mismatch'}
    'missing_ratings',   {'missing_ratings'}
    'missing_onset',     {'missing_onset', 'onsets_differ'}       % the model still has that onset
    'empty_events',      {'empty_file'}
    'stale_model',       {'onsets_differ'}
    'duplicated_onsets', {'duplicated_onsets', 'identical_columns', 'exclude_trials'}
    'extra_volumes',     {'too_few_pulses', 'n_volumes_differ'}
    'censored_trial',    {'exclude_trials'}
    'scan_ended',        {'after_scan_end', 'onset_after_end', 'scan_ended', 'exclude_trials'}
    'motion_trial',      {'caution_trials'}
    'bad_whitening',     {'whitening', 'exclude_trials'}
    };
for i = 1:size(cases, 1)
    QC = run_qc(tc, cases(i, 1));
    H = QC.findings;
    found = sort(unique(H.issue));
    want = string(cases{i, 2});
    tc.verifyEqual(found(:)', sort(want(:)'), ['fault: ' cases{i, 1}]);
    tc.verifyTrue(all(H.participant == "02" & H.run == 2), ['wrong run for fault: ' cases{i, 1}]);
    tc.verifyTrue(all(strlength(H.message) > 0 & strlength(H.suggestion) > 0));
end
end


function test_missing_inputs_are_skipped_not_passed(tc)
B = canlab_qc_sim_dataset(newdir(tc));
QC = canlab_fmri_qc(B.bids_dir, 'noplot', 'noverbose');
tc.verifyTrue(all(QC.coverage.events == "ok"));
tc.verifyTrue(all(QC.coverage.pulses == "ok"));                     % found by BIDS names
for c = ["log", "restarts", "model", "trials"], tc.verifyTrue(all(QC.coverage.(c) == "skipped"), c); end
tc.verifyEqual(sort(QC.skipped.check)', ["log", "model", "restarts", "trials"]);
end


function test_newer_events_file_with_same_onsets_is_a_warning(tc)
B = canlab_qc_sim_dataset(newdir(tc));
pause(1.1);  f = B.faulty.events_file;  txt = fileread(f);  fid = fopen(f, 'w');  fwrite(fid, txt);  fclose(fid);
F = canlab_qc_model(B.faulty.spm_file, B.faulty.model_events);
tc.verifyEqual(F.issue, "older_than_events");
tc.verifyEqual(F.severity, "warning");
tc.verifyEqual(F.run_index, 2);
end


function test_trial_conditions_option(tc)
B = canlab_qc_sim_dataset(newdir(tc));
T = canlab_qc_trials(B.spm_files{1}, 'trial_conditions', 'high');
tc.verifyEqual(unique(T.condition), "pain_high");
A = canlab_qc_trials(B.spm_files{1});
tc.verifyEqual(T.VIF_raw, A.VIF_raw(A.condition == "pain_high"), 'RelTol', 1e-9);   % same design, fewer rows
end


function test_selection_and_relative_paths(tc)
B = canlab_qc_sim_dataset(newdir(tc), 'faults', {'log_offset'});
M = B.run_files;  root = fileparts(B.bids_dir);
M.log_file = erase(M.log_file, [root filesep]);
f = fullfile(root, 'run_files.csv');  writetable(M, f);
QC = canlab_fmri_qc(B.bids_dir, 'runs', f, 'subjects', {'sub-02'}, 'checks', {'log'}, 'noplot', 'noverbose');
tc.verifyEqual(height(QC.coverage), 2);
tc.verifyEqual(QC.coverage.log', ["ok", "fault"]);
tc.verifyTrue(all(QC.coverage.events == "skipped"));
tc.verifyEqual(QC.runs.log_offset(2), 5, 'AbsTol', .02);
end


function test_report_files_and_no_change_to_the_dataset(tc)
B = canlab_qc_sim_dataset(newdir(tc), 'faults', {'restart', 'censored_trial'});
before = fingerprint(fileparts(B.bids_dir));
out = newdir(tc);
QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files, 'outdir', out, 'noplot', 'noverbose');
tc.verifyEqual(fingerprint(fileparts(B.bids_dir)), before);
txt = fileread(fullfile(out, 'fmri_qc_report.md'));
tc.verifySubstring(txt, 'recording break');
tc.verifySubstring(txt, 'Single trials');
R = readtable(fullfile(out, 'fmri_qc_trials.csv'));
tc.verifyEqual(height(R), height(QC.trials));
end


function test_figures(tc)
tc.assumeTrue(usejava('jvm') && feature('ShowFigureWindows'), 'no display');
B = canlab_qc_sim_dataset(newdir(tc), 'faults', {'motion_trial'});
out = newdir(tc);
canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files, 'outdir', out, 'noverbose');
for f = ["fmri_qc_trials", "fmri_qc_runs"], tc.verifyTrue(isfile(fullfile(out, f + ".png")), f); end
end


% =====================================================================
% Single checks
% =====================================================================
function test_vif_matches_textbook_definition(tc)
B = canlab_qc_sim_dataset(newdir(tc));
d = canlab_qc_read_spm_design(B.spm_files{2});
T = canlab_qc_trials(d);
for i = [1 9 20]
    s = d.Sess(T.run_index(i));  X = d.X(s.row, s.col);  j = find(s.col == T.beta_col(i));
    y = X(:, j);  Z = [ones(numel(s.row), 1) X(:, setdiff(1:end, j))];
    r = y - Z * (Z \ y);  yc = y - mean(y);
    tc.verifyEqual(T.VIF_raw(i), sum(yc .^ 2) / sum(r .^ 2), 'RelTol', 1e-6);
end
end


function test_trial_rule_boundaries(tc)
B = canlab_qc_sim_dataset(newdir(tc), 'faults', {'censored_trial', 'motion_trial'});
T = canlab_qc_trials(B.faulty.spm_file);
tc.verifyEqual(T.exclude, T.frac_censored >= .5 | T.VIF_whitened > 10);
tc.verifyEqual(T.status == "caution", ~T.exclude & T.VIF_raw > 2.5);
tc.verifyTrue(all(strlength(T.suggestion(T.status ~= "ok")) > 0));
% stricter options drop at least as many trials
T2 = canlab_qc_trials(B.faulty.spm_file, 'vif_cutoff', 1.2, 'censor_cutoff', .2);
tc.verifyTrue(all(T2.exclude(T.exclude)));
tc.verifyGreaterThan(sum(T2.exclude), sum(T.exclude));
end


function test_volumes_after_the_scan_count_as_censored(tc)
% The scan stops 8 s after the last pain onset: that trial's response is cut short
B = canlab_qc_sim_dataset(newdir(tc), 'faults', {'scan_ended'});
[T, F, R] = canlab_qc_trials(B.faulty.spm_file);
cut = T.run_index == 2 & T.n_missing > 0;
tc.verifyEqual(sum(cut), 1);
tc.verifyFalse(any(isnan(T.n_missing)));                             % every regressor was rebuilt
tc.verifyEqual(T.frac_censored, (T.n_censored + T.n_missing) ./ (T.n_covered + T.n_missing), 'AbsTol', 1e-12);
tc.verifyTrue(T.exclude(cut));
tc.verifyEqual(T.reason(cut), "scan ended");
tc.verifyLessThan(T.VIF_whitened(cut), 10);                          % the VIF alone would keep it
tc.verifyEqual(F.issue(F.run_index == 2)', ["scan_ended", "exclude_trials"]);
tc.verifyEqual(R.n_cut_short', [0 1]);
% the same trial when the full scan was acquired: nothing missing
B0 = canlab_qc_sim_dataset(newdir(tc));  C = canlab_qc_trials(B0.faulty.spm_file);
tc.verifyEqual(C.n_missing, zeros(height(C), 1));
% without a basis function the rule still runs, says so and counts censored volumes only
S = load(B.spm_files{1});  SPM = S.SPM;  SPM.xBF = rmfield(SPM.xBF, 'bf');
[T0, F0] = canlab_qc_trials(SPM);
tc.verifyTrue(all(isnan(T0.n_missing)));
tc.verifyEqual(F0.issue, "no_rebuild");
end


function test_unestimated_model_uses_raw_vif(tc)
B = canlab_qc_sim_dataset(newdir(tc));
S = load(B.spm_files{1});  SPM = S.SPM;  SPM.xX = rmfield(SPM.xX, 'xKXs');
[T, F] = canlab_qc_trials(SPM);
tc.verifyTrue(all(isnan(T.VIF_whitened)));
tc.verifyEqual(F.issue, "not_estimated");
end


function test_hdf5_reader_matches_load(tc)
B = canlab_qc_sim_dataset(newdir(tc));
S = load(B.spm_files{2});
a = canlab_qc_read_spm_design(B.spm_files{2});  b = canlab_qc_read_spm_design(S.SPM);
for f = {'X', 'Xw', 'name', 'iB', 'nscan', 'RT', 'UNITS', 'xBF', 'Sess'}, tc.verifyEqual(a.(f{1}), b.(f{1}), f{1}); end
end


function test_acq_restart_judgement(tc)
TR = .46;
R = @(lost, before, after) struct('channel', 'TR', 'restarts', struct('time', 100, 'lost', lost, 'label', 'Segment 2', 'before', before, 'after', after));
b = 100 - .413 - TR * (9:-1:0);  a = 100 + .294 + TR * (0:9);
[F, info] = canlab_qc_acq_restarts(R(4.761, b, a));
tc.verifyEqual(F.issue, "restart_in_scan");
tc.verifyEqual(info.restarts.lost_whole_TRs, 12 * TR - .707, 'AbsTol', 1e-9);
tc.verifyEqual(height(canlab_qc_acq_restarts(R(300, b - 20, a + 20))), 0);       % restart between scans
F = canlab_qc_acq_restarts(R(343, b, []));
tc.verifyEqual(F.issue, "stopped_in_scan");
end


function test_physio_special_cases(tc)
fs = 100;  nv = 200;  t = (0:nv * fs - 1)' / fs;  x = 5 * (mod(round(t * fs), fs) < 3);
issue = @(F) reshape(F.issue, 1, []);
tc.verifyEmpty(canlab_qc_physio(x, fs, 'n_volumes', nv, 'TR', 1));
slices = 5 * (mod(round(t * fs), 10) < 3);                                        % ten pulses per volume
tc.verifyEmpty(canlab_qc_physio(slices, fs, 'n_volumes', nv, 'TR', 1));
y = x;  y(t > 49.9 & t < 50.2) = 0;                                               % one pulse dropped, time intact
tc.verifyEqual(issue(canlab_qc_physio(y, fs, 'n_volumes', nv, 'TR', 1)), ["missed_pulses", "too_few_pulses"]);
tc.verifyEqual(issue(canlab_qc_physio(zeros(1000, 1), fs, 'n_volumes', nv, 'TR', 1)), "no_pulses");
tc.verifyEqual(issue(canlab_qc_physio([zeros(50, 1); x], fs, 'n_volumes', nv, 'TR', 1)), "first_pulse");
tc.verifyEqual(issue(canlab_qc_physio(x, fs, 'n_volumes', nv - 5, 'TR', 1)), "too_many_pulses");
end


function test_log_with_other_names_and_lengths(tc)
on = cumsum(8 + 3 * sin(1:20))';  lab = repmat(["heat"; "warm"], 10, 1);
E = table(on, ones(20, 1), lab, 'VariableNames', {'onset', 'duration', 'trial_type'});
L = table(on - .08, repmat(["1"; "2"], 10, 1), 'VariableNames', {'onset', 'condition'});
L(5, :) = [];                                                                      % an entry is missing; others must still pair
[F, info] = canlab_qc_log_timing(E, L);
tc.verifyEmpty(F);
tc.verifyEqual(info.n_matched, 19);
tc.verifyEqual(info.offset, .08, 'AbsTol', 1e-6);
L.condition(9) = "1";                                                              % event 10, "warm", is otherwise "2"
F = canlab_qc_log_timing(E, L);
tc.verifyEqual(F.issue, "label_inconsistent");
end


function test_events_special_cases(tc)
E = table([1; 2; 2; 500], [1; 1; 1; -1], ["a"; "b"; "b"; "a"], 'VariableNames', {'onset', 'duration', 'trial_type'});
F = canlab_qc_events(E, 'scan_duration', 300);
tc.verifyEqual(sort(F.issue)', ["after_scan_end", "negative_duration", "repeated_row"]);
E = table(1, 1, "TODO -- fill in rows", 'VariableNames', {'onset', 'duration', 'trial_type'});  E.onset = NaN;
tc.verifyEqual(canlab_qc_events(E).issue, "empty_file");
E = table([1; 5], [1; 1], ["heat"; "rate_pain"], 'VariableNames', {'onset', 'duration', 'trial_type'});
tc.verifyEmpty(canlab_qc_events(E));
F = canlab_qc_events(E, 'rating_rows', '^rate');
tc.verifyEqual(F.issue, "missing_ratings");  tc.verifyEqual(F.severity, "fault");
end


% =====================================================================
% Helpers
% =====================================================================
function d = newdir(tc)
d = tempname(tc.TestData.root);
end


function [QC, B] = run_qc(tc, faults)
B = canlab_qc_sim_dataset(newdir(tc), 'faults', faults);
QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files, 'row_columns', {'onset_log', 'trial_type_log'}, 'noplot', 'noverbose');
end


function s = fingerprint(d)
q = dir(fullfile(d, '**', '*'));  q = q(~[q.isdir]);
s = sortrows(table(string(fullfile({q.folder}, {q.name}))', [q.bytes]', [q.datenum]'));
end
