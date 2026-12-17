function B = canlab_qc_sim_dataset(outdir, varargin)
% Write a small synthetic fMRI dataset, clean or with chosen faults, to try canlab_fmri_qc on
%
% :Usage:
% ::
%
%     B = canlab_qc_sim_dataset(outdir, [optional inputs])
%
% Two participants with two runs each (300 volumes, TR = 1 s, 14 stimuli and 14
% ratings per run): images, events files, stimulus logs, physio with scanner
% pulses, and a single-trial SPM model per participant. The images hold no
% signal. All planted faults go into participant 02, run 2; everything else is clean.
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
%   **outdir:**
%        Folder to write to. It must not exist yet, or must be empty.
%
% :Optional Inputs:
%
%   **'faults', [cellstr]:**
%        Any of:
%          - 'restart': 3.3 s of the physio recording are lost mid-run, so later onsets are early
%          - 'late_cut': the physio file starts 3 volumes late, so all onsets are early
%          - 'log_offset', 'log_drift': the log's clock starts 5 s late, or runs at another speed
%          - 'mispaired_rows': log columns in the events file slip by one row
%          - 'swapped_labels', 'shifted_ratings': two rating labels swapped, ratings one event off
%          - 'missing_ratings', 'missing_onset', 'empty_events'
%          - 'stale_model': onsets were corrected by 2 s after the model was fitted
%          - 'duplicated_onsets': the model holds every event twice
%          - 'extra_volumes': the image has 5 volumes more than the model and the physio
%          - 'censored_trial': spike regressors cover most of one trial
%          - 'scan_ended': the scan stops 8 s after the last pain onset, so that trial's response is cut short
%          - 'motion_trial': a nuisance regressor resembles one trial's response
%          - 'bad_whitening': whitening makes the run's regressors almost identical
%
%   **'seed', [scalar]:**
%        Random seed. Default 1. The global random stream is not touched.
%
% :Outputs:
%
%   **B:**
%        Structure: bids_dir, models_dir, run_files (table for the 'runs' input), spm_files, and faulty, with the
%        events_file, log_file, physio_file, spm_file, model_events and run_index of participant 02, run 2.
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'restart', 'censored_trial'});
%     QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files);
%
% :See also:
%   canlab_fmri_qc

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
known = {'restart', 'late_cut', 'log_offset', 'log_drift', 'mispaired_rows', 'swapped_labels', 'shifted_ratings', 'missing_ratings', 'missing_onset', ...
    'empty_events', 'stale_model', 'duplicated_onsets', 'extra_volumes', 'censored_trial', 'scan_ended', 'motion_trial', 'bad_whitening'};
p = inputParser;
p.addRequired('outdir', @(x) ischar(x) || isstring(x));
p.addParameter('faults', {}, @(x) isempty(x) || all(ismember(cellstr(x), known)));
p.addParameter('seed', 1, @(x) isnumeric(x) && isscalar(x));
p.parse(outdir, varargin{:});
outdir = char(outdir);
faults = cellstr(p.Results.faults);  if isempty(p.Results.faults), faults = {}; end
rs = RandStream('mt19937ar', 'Seed', p.Results.seed);

if isfolder(outdir) && numel(dir(outdir)) > 2, error('canlab_qc:notEmpty', 'The folder is not empty: %s', outdir); end
B.bids_dir = fullfile(outdir, 'bids');  B.models_dir = fullfile(outdir, 'firstlevel');  logdir = fullfile(outdir, 'logs');
mkdir(logdir);

nvol = 300;  TR = 1;  ntr = 14;  fs = 50;
rows = cell(0, 6);  B.spm_files = {};
for s = 1:2
    sub = sprintf('sub-%02d', s);
    fdir = fullfile(B.bids_dir, sub, 'func');  mkdir(fdir);
    S = struct('ons', {}, 'lab', {}, 'dur', {}, 'faults', {}, 'scan', {}, 'nvol', {});
    evf = cell(2, 1);
    for r = 1:2
        f = {};  if s == 2 && r == 2, f = faults; end
        has = @(x) any(strcmp(f, x));
        stem = sprintf('%s_task-pain_run-%02d', sub, r);

        % ---- true event times ----
        t = 10 + 19 * (0:ntr - 1)' + .5 * rand(rs, ntr, 1);
        cond = repmat(["pain_high"; "pain_low"], ntr / 2, 1);  cond = cond(randperm(rs, ntr));
        rlab = repmat(["intensity_rating"; "unpleasantness_rating"], ntr / 2, 1);
        ons = reshape([t, t + 11]', [], 1);  lab = reshape([cond, rlab]', [], 1);
        dur = repmat([6; 3], ntr, 1);
        val = nan(2 * ntr, 1);  val(2:2:end) = round(100 * rand(rs, ntr, 1), 1);
        nvr = nvol;  if has('scan_ended'), nvr = floor(t(end) / TR) + 8; end      % the scan was stopped early

        % ---- stimulus log: the program's own clock ----
        lon = ons + .004 * randn(rs, numel(ons), 1);
        if has('log_offset'), lon = lon - 5; end
        lg = table(lon, dur, lab, val, 'VariableNames', {'onset', 'duration', 'condition', 'response'});
        logf = fullfile(logdir, sprintf('p%d_block%d.csv', s, r));
        writetable(lg, logf);

        % ---- physio, and onsets measured from it ----
        n = nvr * TR * fs;  x = (0:n - 1)' / fs;
        P = [sin(2 * pi * 1.1 * x), sin(2 * pi * .25 * x), 5 * (mod(round(x * fs), TR * fs) < 2)];
        eon = ons;
        if has('restart')
            g = t(7) + 14.3;  P(x >= g & x < g + 3.3, :) = [];  eon(ons > g) = ons(ons > g) - 3.3;
        end
        if has('late_cut'), P(x < 3 * TR, :) = [];  eon = ons - 3 * TR; end
        if has('log_drift'), eon = ons * 1.005; end
        pf = fullfile(fdir, [stem '_physio.tsv']);
        fid = fopen(pf, 'w');  fprintf(fid, '%.4f\t%.4f\t%g\n', P');  fclose(fid);
        gzip(pf);  delete(pf);
        put_json(fullfile(fdir, [stem '_physio.json']), struct('SamplingFrequency', fs, 'StartTime', 0, 'Columns', {{'cardiac', 'respiratory', 'trigger'}}));

        % ---- image: header and zeros only ----
        nv = nvr + 5 * has('extra_volumes');
        put_nifti(fullfile(fdir, [stem '_bold.nii']), nv, TR);
        if s == 1, gzip(fullfile(fdir, [stem '_bold.nii']));  delete(fullfile(fdir, [stem '_bold.nii'])); end
        put_json(fullfile(fdir, [stem '_bold.json']), struct('RepetitionTime', TR, 'TaskName', 'pain'));

        % ---- events file ----
        E = table(eon, dur, lab, val, lon, lab, 'VariableNames', {'onset', 'duration', 'trial_type', 'rating', 'onset_log', 'trial_type_log'});
        if has('mispaired_rows'), E{15:end - 1, {'onset_log'}} = lon(16:end);  E.trial_type_log(15:end - 1) = lab(16:end);  E.onset_log(end) = NaN;  E.trial_type_log(end) = "n/a"; end
        if has('swapped_labels')
            i = lab == "intensity_rating";  u = lab == "unpleasantness_rating";
            E.trial_type(i) = "unpleasantness_rating";  E.trial_type(u) = "intensity_rating";
        end
        if has('shifted_ratings'), E.rating(2:2:end) = circshift(E.rating(2:2:end), 1); end
        if has('missing_ratings'), E.rating(4:4:end) = NaN; end
        if has('missing_onset'), E.onset(9) = NaN; end
        evf{r} = fullfile(fdir, [stem '_events.tsv']);
        if has('empty_events'), E = E([], :); end
        put_events(evf{r}, E);

        mon = eon;  if has('stale_model'), mon = eon - 2; end
        S(r) = struct('ons', mon, 'lab', lab, 'dur', dur, 'faults', {f}, 'scan', sprintf('/data/derivatives/%s/func/%s_desc-preproc_bold.nii', sub, stem), 'nvol', nvr);
        rows(end + 1, :) = {sprintf('%02d', s), 'pain', r, logf, 'trigger', NaN}; %#ok<AGROW>
        if s == 2 && r == 2
            B.faulty = struct('events_file', evf{r}, 'log_file', logf, 'physio_file', [pf '.gz'], 'spm_file', '', 'model_events', {{}}, 'run_index', 2);
            redo = has('stale_model');  Elast = E;
        end
    end

    % ---- single-trial model ----
    SPM = make_spm(S, TR, rs);
    mdir = fullfile(B.models_dir, sub, 'pain_singletrial');  mkdir(mdir);
    B.spm_files{s, 1} = fullfile(mdir, 'SPM.mat');
    if s == 1, save(B.spm_files{s}, 'SPM', '-v7'); else, save(B.spm_files{s}, 'SPM', '-v7.3'); end
    if s == 2
        B.faulty.spm_file = B.spm_files{s};  B.faulty.model_events = evf;
        if redo, pause(1.1);  put_events(evf{2}, Elast); end                 % the events file is now newer than the model
    end
end
B.run_files = cell2table(rows, 'VariableNames', {'sub', 'task', 'run', 'log_file', 'trigger_column', 'physio_fs'});
end


% -------------------------------------------------------------------------
function SPM = make_spm(S, TR, rs)
xBF = struct('UNITS', 'secs', 'dt', TR / 16, 'T', 16, 'T0', 8, 'order', 1);  xBF.bf = hrf(xBF.dt);
X = [];  names = {};  Xw = [];
nr = numel(S);  blocks = cell(nr, 1);  wblocks = blocks;
for r = 1:nr
    has = @(x) any(strcmp(S(r).faults, x));
    nvol = S(r).nvol;
    U = struct('name', {}, 'ons', {}, 'dur', {});
    ispain = startsWith(S(r).lab, "pain");  rep = 1 + has('duplicated_onsets');
    for c = ["pain_high", "pain_low"]
        j = 0;
        for i = find(ispain & S(r).lab == c)'
            for q = 1:rep, j = j + 1;  U(end + 1) = struct('name', {{sprintf('%s_trial%04d ', c, j)}}, 'ons', S(r).ons(i), 'dur', S(r).dur(i)); end %#ok<AGROW>
        end
    end
    for c = ["intensity_rating", "unpleasantness_rating"]
        i = S(r).lab == c;  U(end + 1) = struct('name', {{[char(c) ' ']}}, 'ons', repmat(S(r).ons(i), rep, 1), 'dur', repmat(S(r).dur(i), rep, 1)); %#ok<AGROW>
    end
    nu = numel(U);  x = zeros(nvol, nu);
    for u = 1:nu
        y = qc_full_response(U(u), xBF, TR, nvol);  x(:, u) = y(1:nvol);           % as SPM builds it
    end

    M = filter(ones(5, 1) / 5, 1, randn(rs, nvol, 6));
    sp = [2 nvol - 2];
    if has('censored_trial'), v = find(x(:, 5) > .1 * max(x(:, 5)));  sp = unique([sp v(1:round(.7 * numel(v)))']); end
    if has('motion_trial'), M(:, 1) = x(:, 8) / max(x(:, 8)) + .12 * randn(rs, nvol, 1); end
    K = eye(nvol);  N = [M K(:, sp)];  N = N - mean(N, 1);
    blocks{r} = [x N];

    w = [blocks{r} ones(nvol, 1)];
    w = [w(1, :) * sqrt(1 - .3 ^ 2); w(2:end, :) - .3 * w(1:end - 1, :)];         % AR(1) whitening
    if has('bad_whitening')
        tt = (0:nvol - 1)' / 24.8 * 2 * pi;  q = orth([cos(tt) sin(tt)]);
        w = w + 60 * q * (q' * w);                                             % one frequency amplified, as when SPM's noise model rings
    end
    wblocks{r} = w;

    SPM.Sess(r) = struct('row', size(X, 1) + (1:nvol), 'col', size(X, 2) + (1:nu + size(N, 2)), 'U', U, 'C', struct('C', N, 'name', {cell(1, size(N, 2))}));
    X = blkdiag(X, blocks{r});
    names = [names, cellfun(@(z) sprintf('Sn(%d) %s*bf(1)', r, z{1}), {U.name}, 'UniformOutput', false), ...
        arrayfun(@(z) sprintf('Sn(%d) R%d', r, z), 1:size(N, 2), 'UniformOutput', false)]; %#ok<AGROW>
end
X = X(:, :);
nc = size(X, 2);
for r = 1:nr
    row = SPM.Sess(r).row;  col = SPM.Sess(r).col;
    Xw(row, [col nc + r]) = wblocks{r}; %#ok<AGROW>
    X(row, nc + r) = 1;
    names{end + 1} = sprintf('Sn(%d) constant', r); %#ok<AGROW>
end
SPM.xX = struct('X', X, 'name', {names}, 'iB', nc + (1:nr), 'xKXs', struct('X', Xw));
SPM.nscan = [S.nvol];
SPM.xBF = xBF;
P = {};  for r = 1:nr, P = [P; arrayfun(@(v) sprintf('%s,%d', S(r).scan, v), (1:S(r).nvol)', 'UniformOutput', false)]; end %#ok<AGROW>
SPM.xY = struct('P', char(P), 'RT', TR);
end

function h = hrf(dt)
% difference of two gamma densities (peak near 5 s, undershoot near 15 s), without toolboxes
t = (0:dt:32)';
g = @(a) t .^ (a - 1) .* exp(-t) / gamma(a);
h = g(6) - g(16) / 6;  h = h / sum(h);
end

function put_events(f, E)
fid = fopen(f, 'w');
fprintf(fid, '%s\n', strjoin(E.Properties.VariableNames, sprintf('\t')));
for i = 1:height(E)
    c = cell(1, width(E));
    for j = 1:width(E)
        v = E{i, j};
        if isstring(v), c{j} = char(v); elseif isnan(v), c{j} = 'n/a'; else, c{j} = sprintf('%.4f', v); end
    end
    fprintf(fid, '%s\n', strjoin(c, sprintf('\t')));
end
fclose(fid);
end

function put_json(f, s)
fid = fopen(f, 'w');  fprintf(fid, '%s', jsonencode(s));  fclose(fid);
end

function put_nifti(f, nvol, TR)
% minimal NIfTI-1 file of 2 x 2 x 2 voxels
h = zeros(1, 352, 'uint8');
put = @(h, at, v) [h(1:at), typecast(v, 'uint8'), h(at + numel(typecast(v, 'uint8')) + 1:end)];
h = put(h, 0, int32(348));
h = put(h, 40, int16([4 2 2 2 nvol 1 1 1]));
h = put(h, 70, int16([4 16]));                              % int16 data
h = put(h, 76, single([1 3 3 3 TR 0 0 0]));
h = put(h, 108, single([352 1 0]));
h(124) = 10;                                                % mm and s
h(345:348) = uint8(['n+1' 0]);
fid = fopen(f, 'w');  fwrite(fid, h, 'uint8');  fwrite(fid, zeros(8 * nvol, 1), 'int16');  fclose(fid);
end
