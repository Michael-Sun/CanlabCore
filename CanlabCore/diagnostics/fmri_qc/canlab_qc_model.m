function [F, info] = canlab_qc_model(SPM, events, varargin)
% Compare the onsets in an SPM first-level model with the events files it should have been built from
%
% :Usage:
% ::
%
%     [F, info] = canlab_qc_model(SPM, events, [optional inputs])
%
% Finds onsets that are no longer in the events file, events counted twice, a
% number of volumes that differs from the image, and models older than their
% events files. Single-trial regressors (<condition>_trial0001, ...) are pooled
% by condition first.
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
%   **SPM:**
%        Path of an SPM.mat file, an SPM structure, or the output of canlab_qc_read_spm_design.
%
%   **events:**
%        Cell array with one events.tsv path per run of the model, in the model's
%        order; '' for a run whose events file is not known.
%
% :Optional Inputs:
%
%   **'n_volumes', [vector]:**
%        Number of volumes of each run's image. Default [] (not compared).
%
%   **'onset_columns', [cellstr]:**
%        Events columns the model's onsets may come from. Default {'onset'}. Use this if, for
%        example, stimulus onsets were modelled from a trigger column.
%
%   **'tolerance', [scalar]:**
%        Largest difference in s that is not reported. Default 0.1.
%
%   **'trial_regexp', [char]:**
%        Suffix of single-trial regressor names. Default '_trial\d+$'.
%
% :Outputs:
%
%   **F:**
%        Table of findings; run_index is the run within the model (NaN for the whole model).
%
%   **info:**
%        Structure: conditions (table, one row per run x condition: n_model, n_repeated, n_events, max_diff).
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'duplicated_onsets'});
%     [F, info] = canlab_qc_model(B.faulty.spm_file, B.faulty.model_events);
%     disp(F(:, {'run_index', 'issue', 'message'}));  disp(info.conditions)
%
% :See also:
%   canlab_fmri_qc, canlab_qc_trials, canlab_qc_read_spm_design

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
p.addRequired('SPM', @(x) isstruct(x) || ischar(x) || isstring(x));
p.addRequired('events', @(x) iscell(x) || isstring(x));
p.addParameter('n_volumes', [], @isnumeric);
p.addParameter('onset_columns', {'onset'}, @(x) iscellstr(x) || isstring(x));
p.addParameter('tolerance', .1, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('trial_regexp', '_trial\d+$', @(x) ischar(x) || isstring(x));
p.parse(SPM, events, varargin{:});
o = p.Results;  tol = o.tolerance;

d = canlab_qc_read_spm_design(SPM);
events = cellstr(events);
if numel(events) ~= numel(d.Sess), error('canlab_qc:nRuns', 'The model has %d runs, but %d events files were given.', numel(d.Sess), numel(events)); end

F = qc_finding();  C = cell(0, 6);
for k = 1:numel(d.Sess)
    U = d.Sess(k).U;
    if isempty(U), continue, end
    sc = 1;  if strcmpi(strtrim(d.UNITS), 'scans'), sc = d.RT; end
    base = regexprep(string({U.name}), char(o.trial_regexp), '');
    cond = unique(base, 'stable');

    E = [];
    if ~isempty(events{k}) && isfile(events{k}), E = qc_read_table(events{k}); end
    if ~isempty(E) && (height(E) == 0 || isempty(qc_num(E, 'onset'))), E = []; end
    if ~isempty(E)
        eo = [];  for c = reshape(string(o.onset_columns), 1, []), v = qc_num(E, c);  if ~isempty(v), eo = [eo v]; end, end %#ok<AGROW>
        lab = qc_str(E, 'trial_type');  if isempty(lab), lab = repmat("", height(E), 1); end
    end

    rep = strings(0);  off = strings(0);  few = strings(0);  far = strings(0);  nrep = 0;  shift = [];  nother = 0;
    for c = cond
        ons = sort(cat(1, U(base == c).ons) * sc);
        dup = [false; diff(ons) < tol];
        uo = ons(~dup);
        if any(dup), rep(end + 1) = c;  nrep = nrep + sum(dup); end %#ok<AGROW>
        ne = NaN;  mx = NaN;
        if ~isempty(E)
            w = clean(lab) == clean(c);  named = any(w);
            pool = eo;  if named, pool = eo(w, :);  ne = sum(~isnan(eo(w, 1))); end
            dif = arrayfun(@(x) nearest(pool, x), uo);  mx = max(abs(dif));
            if mx > tol
                if named
                    off(end + 1) = c;  shift = [shift; dif]; %#ok<AGROW>
                    nother = nother + sum(arrayfun(@(x) abs(nearest(eo(~w, :), x)), uo(abs(dif) > tol)) <= tol);
                else, far(end + 1) = c; %#ok<AGROW>
                end
            end
            if named && numel(uo) < ne, few(end + 1) = sprintf('%s (%d of %d)', c, numel(uo), ne); end %#ok<AGROW>
        end
        C(end + 1, :) = {k, c, numel(ons), sum(dup), ne, mx}; %#ok<AGROW>
    end

    if ~isempty(rep)
        F = [F; qc_finding('model', 'fault', 'duplicated_onsets', sprintf('Repeated onsets: %d, in %d of %d conditions (%s).', nrep, numel(rep), numel(cond), qc_list(rep)), ...
            'Events are counted twice: betas of pooled conditions are too small, and twin single-trial regressors split the response. Remove the repeats and refit.', k)]; %#ok<AGROW>
    end
    newer = '';
    if ~isempty(events{k}) && ~isnan(d.datenum)
        q = dir(events{k});
        if ~isempty(q) && q(1).datenum > d.datenum, newer = sprintf('The events file (%s) is newer than the model (%s).', day(q(1).datenum), day(d.datenum)); end
    end
    if ~isempty(off)
        m = median(shift);
        if nother > 0, newer = strtrim(sprintf('%d of these onsets match an event that now has another label. %s', nother, newer)); end
        F = [F; qc_finding('model', 'fault', 'onsets_differ', sprintf('Onsets in %d of %d conditions differ from the events file by up to %.2f s (median %+.2f s; %s). %s', numel(off), numel(cond), max(abs(shift)), m, qc_list(off), newer), ...
            'The events file was probably corrected after the model was fitted; then refit. If labels or onsets were changed on purpose when the model was built, check that rule. If onsets came from another column, name it in ''onset_columns''.', k)]; %#ok<AGROW>
    end
    if ~isempty(far)
        F = [F; qc_finding('model', 'warning', 'onsets_not_in_events', sprintf('%d conditions have names that are not in the events file, and onsets that match none of its events (%s).', numel(far), qc_list(far)), ...
            'Check where these onsets came from.', k)]; %#ok<AGROW>
    end
    if ~isempty(few)
        F = [F; qc_finding('model', 'warning', 'events_not_modelled', sprintf('Some events are not in the model: %s.', qc_list(few)), 'Fine if they were left out on purpose.', k)]; %#ok<AGROW>
    end

    last = max(cat(1, U.ons)) * sc;
    if last > d.nscan(k) * d.RT
        F = [F; qc_finding('model', 'fault', 'onset_after_end', sprintf('The last onset (%.2f s) is after the end of the scan (%.2f s).', last, d.nscan(k) * d.RT), ...
            'Check that onsets and images are from the same run, and that the model''s units (scans or secs) are right.', k)]; %#ok<AGROW>
    end
    if numel(o.n_volumes) >= k && o.n_volumes(k) > 0 && o.n_volumes(k) ~= d.nscan(k)
        F = [F; qc_finding('model', 'fault', 'n_volumes_differ', sprintf('The model has %d volumes; the image has %d.', d.nscan(k), o.n_volumes(k)), ...
            'If dummy scans were dropped, onsets must have been shifted to match. If not, the model used another version of the image.', k)]; %#ok<AGROW>
    end
    if ~isempty(newer) && isempty(off)
        F = [F; qc_finding('model', 'warning', 'older_than_events', [newer ' Its onsets still match.'], ...
            'Refit only if other columns that the model uses have changed.', k)]; %#ok<AGROW>
    end
end
info.conditions = cell2table(C, 'VariableNames', {'run_index', 'condition', 'n_model', 'n_repeated', 'n_events', 'max_diff'});
end


% -------------------------------------------------------------------------
function s = clean(s)
% names as compared: lower case, letters and digits only (SPM and MATLAB change other characters)
s = regexprep(lower(string(s)), '[^a-z0-9]', '');
end

function y = nearest(pool, x)
[~, i] = min(abs(pool(:) - x));
if isempty(i), y = NaN; else, y = x - pool(i); end
end

function s = day(d)
s = char(datetime(d, 'ConvertFrom', 'datenum', 'Format', 'yyyy-MM-dd'));
end
