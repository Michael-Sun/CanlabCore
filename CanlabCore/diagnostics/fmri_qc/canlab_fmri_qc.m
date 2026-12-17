function QC = canlab_fmri_qc(bids_dir, varargin)
% Check the timing, events and first-level models of a BIDS fMRI dataset in one call
%
% :Usage:
% ::
%
%     QC = canlab_fmri_qc(bids_dir, [optional inputs])
%
% Finds faults that cost power or bias results but raise no error: onsets that are
% off, events counted twice, labels or ratings that do not match the stimulus log,
% models that no longer match their events files, and single trials that cannot be
% estimated. It prints a summary, writes a report, and returns everything in one structure.
%
% It only reports. It never changes an events file, a model or an image, and it
% does not read image data or betas, so no trial is judged by its brain response.
%
% The checks, and what each needs:
%
%   - events: events.tsv. Empty files, missing onsets, missing ratings, events after the scan
%   - log: events.tsv and the stimulus log. Constant offset, jump, drift, wrong pairing,
%     swapped labels, values that differ
%   - pulses: physio with a scanner trigger channel. Pulses vs. volumes, lost samples
%   - restarts: BIOPAC .acq file, and Python with bioread. Recordings restarted during a scan
%   - model: SPM.mat and events.tsv. Onsets that differ, events counted twice, volumes, file dates
%   - trials: SPM.mat. For each single trial: exclude, caution or ok, with the reason and a suggestion
%
% A check that lacks its input is listed as skipped, with the reason. Skipped is not the same as ok.
%
% ..
%     Author and copyright information:
%
%     Copyright (C) 2026  Michael Sun / CANlab
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     (at your option) any later version.
% ..
%
% :Inputs:
%
%   **bids_dir:**
%        BIDS folder with sub-*/[ses-*/]func/*_events.tsv and *_bold.nii[.gz].
%
% :Optional Inputs:
%
%   **'models', [char or cellstr]:**
%        Folder that holds first-level models (searched for SPM.mat files), or the SPM.mat paths.
%        Giving the paths is faster on a network drive.
%
%   **'runs', [char or table]:**
%        CSV file or table that names files BIDS has no place for, one row per run. Columns: sub, task, run, and ses
%        or acq if the dataset has them; then any of log_file, physio_file, physio_fs, trigger_column, acq_file,
%        n_volumes, TR. Relative paths are relative to the CSV file.
%
%   **'outdir', [char]:**
%        Folder for the report, tables and figures. Default '' = write nothing.
%
%   **'subjects', 'sessions', 'tasks', [cellstr]:**
%        Restrict to these, with or without the 'sub-' / 'ses-' prefix. Default: all.
%
%   **'checks', [cellstr]:**
%        Default {'events', 'log', 'pulses', 'restarts', 'model', 'trials'}.
%
%   **'censor_cutoff', [scalar]:**
%        Exclude a trial when at least this share of the volumes its response covers is censored, or missing
%        because the scan ended first. Default 0.5.
%
%   **'vif_cutoff', [scalar]:**
%        Exclude a trial when its whitened VIF is above this. Default 10.
%
%   **'vif_caution', [scalar]:**
%        Mark a trial with caution when its raw VIF is above this. Default 2.5. See canlab_qc_trials.
%
%   **'trial_regexp', [char]:**
%        Regular expression of single-trial regressor names. Default '_trial\d+$'.
%
%   **'trial_conditions', [char]:**
%        Regular expression of the conditions whose trials are judged, e.g. 'pain'. Default '' = all, which
%        includes cues and ratings if those were modelled one by one.
%
%   **'rating_rows', 'rating_columns':**
%        Which events should have a rating, and in which columns. See canlab_qc_events.
%
%   **'row_columns', 'log_columns', 'log_offset':**
%        Events columns copied from the log, names of the log's columns, and the normal onset - log difference in s.
%        See canlab_qc_log_timing (there, log_offset is 'expected_offset').
%
%   **'onset_columns', [cellstr]:**
%        Events columns that model onsets may come from. Default {'onset'}. See canlab_qc_model.
%
%   **'trigger_column', [char]:**
%        Name or regular expression of the trigger column in physio files. Default 'trigger'.
%
%   **'python', [char]:**
%        Python program with bioread, for .acq files. Default 'python'.
%
%   **'doplot', [logical flag]:**
%        Make figures; default = true. 'noplot' to turn off. Saved if outdir is given.
%
%   **'verbose', [logical flag]:**
%        Print the summary; default = true. 'noverbose' to turn off.
%
% :Outputs:
%
%   **QC:**
%        Structure with tables:
%          - findings: one row per problem, with the run, model, check, severity (fault or warning), issue, message and suggestion
%          - coverage: run x check, each 'ok', 'warning', 'fault', 'skipped' or 'error'
%          - skipped: why checks were skipped, and for how many runs
%          - trials: one row per single trial, with its status, reason, suggestion and exclude (true or false)
%          - model_runs: one row per model x run, with trial counts and median VIFs
%          - runs: the files used for each run, with pulse counts and log offsets
%        and settings, the options used.
%
% :Examples:
% ::
%
%     % A small synthetic dataset with three planted faults
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'restart', 'swapped_labels', 'censored_trial'});
%     QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files);
%
%     QC.findings(:, {'participant', 'run', 'severity', 'message'})
%     QC.coverage
%     QC.trials(QC.trials.status ~= "ok", {'regressor', 'VIF_raw', 'status', 'reason', 'suggestion'})
%
%     % Events and scan lengths only, and a report in a folder
%     QC = canlab_fmri_qc(B.bids_dir, 'checks', {'events'}, 'outdir', fullfile(tempname, 'qc'));
%
% :See also:
%   canlab_qc_events, canlab_qc_log_timing, canlab_qc_physio, canlab_qc_acq_restarts, canlab_qc_model,
%   canlab_qc_trials, canlab_qc_report, canlab_qc_sim_dataset, scn_spm_design_check

% ..
%    Programmers' notes:
%    2026 Michael Sun - created, from the checks used to audit a multi-session pain dataset.
% ..

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------

% Parse special command keywords and remove them before inputParser
doplot = true;
w = strcmpi(varargin, 'noplot');
if any(w), doplot = false;  varargin(w) = []; end

verbose = true;
w = strcmpi(varargin, 'noverbose');
if any(w), verbose = false;  varargin(w) = []; end

all_checks = ["events", "log", "pulses", "restarts", "model", "trials"];
txt = @(x) ischar(x) || isstring(x);
lst = @(x) isempty(x) || ischar(x) || iscellstr(x) || isstring(x);
num = @(x) isnumeric(x) && isscalar(x);

p = inputParser;
p.addRequired('bids_dir', txt);
p.addParameter('models', {}, lst);
p.addParameter('runs', [], @(x) isempty(x) || istable(x) || txt(x));
p.addParameter('outdir', '', txt);
p.addParameter('subjects', {}, lst);
p.addParameter('sessions', {}, lst);
p.addParameter('tasks', {}, lst);
p.addParameter('checks', all_checks, @(x) all(ismember(string(x), all_checks)));
p.addParameter('censor_cutoff', .5, num);
p.addParameter('vif_cutoff', 10, num);
p.addParameter('vif_caution', 2.5, num);
p.addParameter('trial_regexp', '_trial\d+$', txt);
p.addParameter('trial_conditions', '', txt);
p.addParameter('rating_rows', '', txt);
p.addParameter('rating_columns', {'rating', 'response', 'intensity', 'value'}, lst);
p.addParameter('row_columns', {}, lst);
p.addParameter('log_columns', {'', '', ''}, lst);
p.addParameter('log_offset', 0, num);
p.addParameter('onset_columns', {'onset'}, lst);
p.addParameter('trigger_column', 'trigger', txt);
p.addParameter('python', 'python', txt);

% Special key/value pairs that we have potentially set with optional keywords
p.addParameter('doplot', doplot, @(x) islogical(x) || isnumeric(x));
p.addParameter('verbose', verbose, @(x) islogical(x) || isnumeric(x));

p.parse(bids_dir, varargin{:});
o = p.Results;
o.checks = all_checks(ismember(all_checks, string(o.checks)));
bids_dir = char(bids_dir);
if ~isfolder(bids_dir), error('canlab_fmri_qc:noFolder', 'Folder not found: %s', bids_dir); end

% -------------------------------------------------------------------------
% Runs and their files
% -------------------------------------------------------------------------
runs = find_runs(bids_dir, o);
if height(runs) == 0, error('canlab_fmri_qc:noRuns', 'No *_events.tsv or *_bold.nii files match in %s', bids_dir); end
runs = add_run_files(runs, o.runs);
n = height(runs);
say(o, 'canlab_fmri_qc: %d runs of %d participants in %s\n', n, numel(unique(runs.participant)), bids_dir);

st = repmat("skipped", n, numel(all_checks));              % status of run x check
why = strings(n, numel(all_checks));                        % reason it was skipped
why(:, ~ismember(all_checks, o.checks)) = "not requested";
H = table();                                                % findings

for i = 1:n
    if isnan(runs.n_volumes(i)) && runs.bold_file(i) ~= ""
        try
            [nv, tr] = qc_bold_info(runs.bold_file(i));
            runs.n_volumes(i) = nv;  if isnan(runs.TR(i)), runs.TR(i) = tr; end
        catch
        end
    end
end

% -------------------------------------------------------------------------
% Checks on one run at a time
% -------------------------------------------------------------------------
acq_done = strings(0);  acq_status = strings(0);
for i = 1:n
    ev = runs.events_file(i);  dur = runs.n_volumes(i) * runs.TR(i);  noev = "no events file";
    emptyev = false;

    if ismember("events", o.checks)
        if ev == "", why(i, 1) = noev;
            if ~strcmpi(runs.task(i), 'rest'), report(i, "events", qc_finding('events', 'warning', 'no_events_file', 'The run has no events file.', 'Add one, unless this is a resting-state run.'), ""); end
        else
            run_check(i, "events", @() canlab_qc_events(ev, 'scan_duration', dur, 'rating_rows', o.rating_rows, 'rating_columns', o.rating_columns));
        end
    end
    if ev ~= "", E = qc_read_table(ev);  emptyev = height(E) == 0; end

    if ismember("log", o.checks)
        lf = runs.log_file(i);  rowlog = ~isempty(o.row_columns) && ev ~= "" && ~isempty(qc_num(E, string(o.row_columns(1))));
        if ev == "" || emptyev, why(i, 2) = "no events to compare";
        elseif lf == "" && ~rowlog, why(i, 2) = "no stimulus log given";
        elseif lf ~= "" && ~isfile(lf), why(i, 2) = "the stimulus log was not found";
        else
            L = [];  if lf ~= "", L = lf; end
            rc = {};  if rowlog, rc = o.row_columns; end
            info = run_check(i, "log", @() canlab_qc_log_timing(ev, L, 'row_columns', rc, 'log_columns', o.log_columns, 'value_columns', o.rating_columns, 'expected_offset', o.log_offset));
            if ~isempty(info), runs.log_offset(i) = info.offset; end
        end
    end

    if ismember("pulses", o.checks)
        pf = split(runs.physio_file(i), "|");  pf = pf(pf ~= "");
        if isempty(pf), why(i, 3) = "no physio file"; end
        for f = reshape(pf, 1, [])                          % a run can have several recordings; use the one with a trigger
            if ~isfile(f), why(i, 3) = "the physio file was not found"; continue, end
            tc = runs.trigger_column(i);  if tc == "", tc = string(o.trigger_column); end
            info = run_check(i, "pulses", @() canlab_qc_physio(f, runs.physio_fs(i), 'n_volumes', runs.n_volumes(i), 'TR', runs.TR(i), 'trigger_column', tc));
            if ~isempty(info) && isempty(info.skipped), runs.n_pulses(i) = info.n_pulses;  runs.n_pulses_expected(i) = info.n_expected; break, end
        end
    end

    if ismember("restarts", o.checks)
        af = runs.acq_file(i);  j = find(acq_done == af, 1);
        if af == "", why(i, 4) = "no .acq file given";
        elseif ~isempty(j)                                  % one recording often holds several runs; read it once
            st(i, 4) = extractBefore(acq_status(j) + "|", "|");  why(i, 4) = extractAfter(acq_status(j), "|");
        else
            run_check(i, "restarts", @() canlab_qc_acq_restarts(af, 'python', o.python));
            acq_done(end + 1) = af;  acq_status(end + 1) = st(i, 4) + "|" + why(i, 4); %#ok<AGROW>
            if height(H) > 0
                w = H.check == "restarts" & H.row == i;  ns = sum(runs.acq_file == af);
                if ns > 1, H.message(w) = H.message(w) + sprintf(' The file holds %d runs; see which one covers that time.', ns);  H.run(w) = NaN;  H.task(w) = "(whole recording)"; end
            end
        end
    end
end

% -------------------------------------------------------------------------
% Checks on models
% -------------------------------------------------------------------------
QC.trials = table();  QC.model_runs = table();
files = strings(0);
domodel = ismember("model", o.checks);  dotrials = ismember("trials", o.checks);
if domodel || dotrials
    files = find_models(o.models, runs);
    say(o, '%d first-level models\n', numel(files));
    if domodel, why(:, 5) = "no first-level model covers the run"; end
    if dotrials, why(:, 6) = "no first-level model covers the run"; end
end
for m = reshape(files, 1, [])
    mname = model_name(m);
    say(o, '  %s\n', m);
    try
        d = canlab_qc_read_spm_design(m);
    catch ME
        add_findings(struct('participant', "", 'session', "", 'task', "", 'run', NaN), 0, mname, qc_finding('model', 'fault', 'unreadable', ...
            "The SPM.mat file could not be read: " + ME.message, 'The estimation may have been interrupted.'));
        continue
    end
    ix = zeros(1, numel(d.Sess));
    for k = 1:numel(d.Sess), ix(k) = which_run(runs, d.Sess(k).scan); end
    use = find(ix > 0);
    if isempty(use), continue, end
    evf = repmat({''}, 1, numel(ix));  nv = nan(1, numel(ix));
    evf(use) = cellstr(runs.events_file(ix(use)));  nv(use) = runs.n_volumes(ix(use));

    if domodel
        try
            F = canlab_qc_model(d, evf, 'n_volumes', nv, 'onset_columns', o.onset_columns, 'trial_regexp', o.trial_regexp);
            model_findings("model", F, evf(use) ~= "");
        catch ME
            model_error("model", ME);
        end
    end
    if dotrials
        try
            [T, F, R] = canlab_qc_trials(d, 'censor_cutoff', o.censor_cutoff, 'vif_cutoff', o.vif_cutoff, 'vif_caution', o.vif_caution, 'trial_regexp', o.trial_regexp, ...
                'trial_conditions', o.trial_conditions);
            hastr = ismember(use, R.run_index(R.n_trials > 0)');
            model_findings("trials", F, hastr);
            QC.trials = [QC.trials; label_rows(T, ix, mname)];
            if height(R) > 0, R.spm_file = repmat(string(m), height(R), 1); end
            QC.model_runs = [QC.model_runs; label_rows(R, ix, mname)];
        catch ME
            model_error("trials", ME);
        end
    end
end

% -------------------------------------------------------------------------
% Collect
% -------------------------------------------------------------------------
idv = {'participant', 'session', 'task', 'run'};
if height(H) > 0
    [~, k] = sortrows([H.severity == "warning", H.row]);
    H = removevars(H(k, :), 'row');
else
    H = [cell2table(cell(0, 5), 'VariableNames', [idv {'model'}]), removevars(qc_finding(), 'run_index')];
end
QC.findings = H;
QC.coverage = [runs(:, idv), array2table(st, 'VariableNames', cellstr(all_checks))];
QC.skipped = skipped_table(st, why, all_checks);
QC.runs = runs;
QC.settings = rmfield(o, 'runs');
QC.settings.date = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
QC = orderfields(QC, {'findings', 'coverage', 'skipped', 'trials', 'model_runs', 'runs', 'settings'});

if o.verbose, canlab_qc_report(QC, '', 'doplot', false); end
if strlength(o.outdir) > 0 || o.doplot, canlab_qc_report(QC, o.outdir, 'doplot', o.doplot, 'noverbose'); end
if o.verbose && strlength(o.outdir) > 0, fprintf('Report: %s\n', fullfile(char(o.outdir), 'fmri_qc_report.md')); end


% -------------------------------------------------------------------------
% Nested functions: they share the status tables above
% -------------------------------------------------------------------------
    function info = run_check(row, check, fun)
        % Run one check on one run, and record its findings and status
        info = [];  c = find(all_checks == check);
        try
            [F1, info] = fun();
        catch ME1
            st(row, c) = "error";  why(row, c) = "could not be run: " + ME1.message;  return
        end
        if isfield(info, 'skipped') && ~isempty(info.skipped), st(row, c) = "skipped";  why(row, c) = string(info.skipped);  return, end
        why(row, c) = "";
        st(row, c) = "ok";
        report(row, check, F1, "");
    end

    function report(row, check, F1, model)
        c = find(all_checks == check);
        if height(F1) > 0
            if any(F1.severity == "fault"), st(row, c) = "fault"; elseif st(row, c) ~= "fault", st(row, c) = "warning"; end
            add_findings(table2struct(runs(row, {'participant', 'session', 'task', 'run'})), row, model, F1);
        end
    end

    function add_findings(id, row, model, F1)
        nf = height(F1);
        A = table(repmat(string(id.participant), nf, 1), repmat(string(id.session), nf, 1), repmat(string(id.task), nf, 1), repmat(id.run, nf, 1), repmat(string(model), nf, 1), ...
            repmat(row, nf, 1), 'VariableNames', {'participant', 'session', 'task', 'run', 'model', 'row'});
        H = [H; A, removevars(F1, 'run_index')];
    end

    function model_findings(check, F1, checked)
        % checked: for each run in use, whether the model could be judged there
        c = find(all_checks == check);
        for q = 1:numel(use)
            row = ix(use(q));  fr = F1(F1.run_index == use(q), :);
            if checked(q) && ismember(st(row, c), ["skipped", "error"]), st(row, c) = "ok";  why(row, c) = ""; end
            if ~checked(q) && st(row, c) == "skipped"
                if check == "model", why(row, c) = "no events file"; else, why(row, c) = "the model has no single-trial regressors"; end
            end
            report(row, check, fr, mname);
        end
        fr = F1(isnan(F1.run_index), :);
        if height(fr) > 0, add_findings(struct('participant', runs.participant(ix(use(1))), 'session', runs.session(ix(use(1))), 'task', runs.task(ix(use(1))), 'run', NaN), ix(use(1)), mname, fr); end
    end

    function model_error(check, ME1)
        c = find(all_checks == check);
        for row = ix(use)
            if st(row, c) == "skipped", st(row, c) = "error";  why(row, c) = "could not be run: " + ME1.message; end
        end
    end

    function T1 = label_rows(T1, ix1, model)
        if height(T1) == 0, T1 = table(); return, end
        r1 = ix1(T1.run_index);  T1 = T1(r1 > 0, :);  r1 = r1(r1 > 0);
        T1 = [runs(r1, {'participant', 'session', 'task', 'run'}), table(repmat(string(model), numel(r1), 1), 'VariableNames', {'model'}), T1];
    end
end


% -------------------------------------------------------------------------
% Local functions
% -------------------------------------------------------------------------
function say(o, varargin)
if o.verbose, fprintf(varargin{:}); end
end

function tf = wanted(x, list, prefix)
list = string(list);
tf = isempty(list) || any(erase(list(:), prefix) == string(x));
end

function runs = find_runs(bids_dir, o)
% One row per run that has an events file or an image
q = dir(fullfile(bids_dir, 'none-*'));                                      % an empty listing
for s = dir(fullfile(bids_dir, 'sub-*'))'                                  % only open the folders asked for
    if ~s.isdir || ~wanted(erase(s.name, 'sub-'), o.subjects, "sub-"), continue, end
    sd = fullfile(bids_dir, s.name);
    q = [q; dir(fullfile(sd, 'func'))]; %#ok<AGROW>
    for e = dir(fullfile(sd, 'ses-*'))'
        if e.isdir && wanted(erase(e.name, 'ses-'), o.sessions, "ses-"), q = [q; dir(fullfile(sd, e.name, 'func'))]; end %#ok<AGROW>
    end
end
q = q(~[q.isdir]);
key = strings(0, 1);  V = cell(0, 5);  f = strings(0, 3);                  % files: events, bold, physio
for i = 1:numel(q)
    t = regexp(q(i).name, '_(events\.tsv|bold\.nii|bold\.nii\.gz|physio\.tsv|physio\.tsv\.gz)$', 'tokens', 'once');
    if isempty(t), continue, end
    e = qc_entities(q(i).name);
    if ~wanted(e.sub, o.subjects, "sub-") || ~wanted(e.ses, o.sessions, "ses-") || ~wanted(e.task, o.tasks, "task-"), continue, end
    k = strjoin(string({e.sub, e.ses, e.task, e.acq, num2str(e.run)}), '|');
    j = find(key == k, 1);
    if isempty(j), key(end + 1, 1) = k;  j = numel(key);  V(j, :) = {e.sub, e.ses, e.task, e.acq, e.run};  f(j, 1:3) = ""; end %#ok<AGROW>
    file = string(fullfile(q(i).folder, q(i).name));
    switch t{1}(1)
        case 'e', f(j, 1) = file;
        case 'b', if f(j, 2) == "", f(j, 2) = file; end                   % further echoes have the same length
        case 'p', f(j, 3) = strip(f(j, 3) + "|" + file, "|");
    end
end
w = find(any(f(:, 1:min(2, end)) ~= "", 2));
n = numel(w);  z = strings(n, 1);  x = nan(n, 1);
if n == 0, runs = table(); return, end
runs = table(string(V(w, 1)), string(V(w, 2)), string(V(w, 3)), string(V(w, 4)), cell2mat(V(w, 5)), f(w, 1), f(w, 2), f(w, 3), z, z, z, x, x, x, x, x, x, ...
    'VariableNames', {'participant', 'session', 'task', 'acq', 'run', 'events_file', 'bold_file', 'physio_file', 'log_file', 'acq_file', 'trigger_column', ...
    'physio_fs', 'n_volumes', 'TR', 'n_pulses', 'n_pulses_expected', 'log_offset'});
runs = sortrows(runs, {'participant', 'session', 'task', 'run'});
end

function runs = add_run_files(runs, M)
% Fill in files and settings from the user's table
if isempty(M), return, end
base = '';
if ~istable(M), base = fileparts(char(M));  M = qc_read_table(M); end
vn = M.Properties.VariableNames;
if ~all(ismember({'sub', 'task', 'run'}, vn)), error('canlab_fmri_qc:runs', 'The runs table needs the columns sub, task and run.'); end
hit = false(height(M), 1);
for i = 1:height(M)
    w = runs.participant == erase(string(M.sub(i)), "sub-") & runs.task == erase(string(M.task(i)), "task-");
    r = str2double(erase(string(M.run(i)), "run-"));  w = w & (runs.run == r | (isnan(runs.run) & isnan(r)));
    if ismember('ses', vn), w = w & runs.session == erase(string(M.ses(i)), "ses-"); end
    if ismember('acq', vn), w = w & runs.acq == erase(string(M.acq(i)), "acq-"); end
    hit(i) = any(w);
    for v = {'log_file', 'physio_file', 'acq_file', 'trigger_column'}
        if ~ismember(v{1}, vn), continue, end
        x = string(M.(v{1})(i));
        if ismissing(x) || x == "", continue, end
        if ~strcmp(v{1}, 'trigger_column') && ~isempty(base) && ~isfile(x) && isfile(fullfile(base, x)), x = string(fullfile(base, x)); end
        runs.(v{1})(w) = x;
    end
    for v = {'physio_fs', 'n_volumes', 'TR'}
        if ismember(v{1}, vn), x = str2double(string(M.(v{1})(i)));  if ~isnan(x), runs.(v{1})(w) = x; end, end
    end
end
if ~any(hit), warning('canlab_fmri_qc:runs', 'No row of the runs table matches a run in the dataset.'); end
end

function files = find_models(models, runs)
% SPM.mat paths that can belong to the selected participants and sessions, judged by their folder names
files = strings(0, 1);
for m = reshape(string(models), 1, [])
    if m == "", continue, end
    if isfolder(m)
        q = dir(fullfile(m, '**', 'SPM.mat'));
        files = [files; string(fullfile({q.folder}, {q.name}))']; %#ok<AGROW>
    elseif isfile(m), files = [files; m]; %#ok<AGROW>
    else, warning('canlab_fmri_qc:models', 'Not found: %s', m);
    end
end
files = unique(files, 'stable');
keep = true(size(files));
for i = 1:numel(files)
    e = qc_entities(fullfile(fileparts(files(i)), 'x'));
    if ~isempty(e.sub), keep(i) = any(runs.participant == e.sub); end
    if ~isempty(e.ses), keep(i) = keep(i) && any(runs.session == e.ses); end
end
files = files(keep);
end

function s = model_name(f)
% Name of the model: the innermost folder of its path that is not a participant or session folder
s = split(strrep(string(fileparts(f)), '\', '/'), '/');
s = s(s ~= "" & ~startsWith(s, ["sub-", "ses-"]));
if isempty(s), s = "model"; else, s = s(end); end
end

function i = which_run(runs, scan)
% Row of runs that an image of the model belongs to, by its BIDS entities; 0 if none or several fit
i = 0;
if isempty(scan), return, end
e = qc_entities(scan);
w = runs.participant == e.sub & runs.task == e.task & (runs.run == e.run | (isnan(runs.run) & isnan(e.run)));
if ~isempty(e.ses) || any(runs.session ~= ""), w = w & runs.session == e.ses; end
if sum(w) > 1, w = w & runs.acq == e.acq; end
if sum(w) == 1, i = find(w); end
end

function S = skipped_table(st, why, checks)
c = strings(0, 1);  r = c;  s = c;  n = zeros(0, 1);
for k = 1:numel(checks)
    w = ismember(st(:, k), ["skipped", "error"]);
    [u, ~, j] = unique(st(w, k) + "|" + why(w, k));
    for q = 1:numel(u)
        c(end + 1, 1) = checks(k);  s(end + 1, 1) = extractBefore(u(q), "|");  r(end + 1, 1) = extractAfter(u(q), "|");  n(end + 1, 1) = sum(j == q); %#ok<AGROW>
    end
end
S = table(c, s, r, n, 'VariableNames', {'check', 'status', 'reason', 'n_runs'});
end
