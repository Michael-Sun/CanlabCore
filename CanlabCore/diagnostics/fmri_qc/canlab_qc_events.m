function [F, info] = canlab_qc_events(events, varargin)
% Check one BIDS events file: empty file, missing onsets, missing ratings, impossible times
%
% :Usage:
% ::
%
%     [F, info] = canlab_qc_events(events, [optional inputs])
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
%   **events:**
%        Path of an events.tsv file, or a table with its columns.
%
% :Optional Inputs:
%
%   **'scan_duration', [scalar]:**
%        Length of the scan in s (volumes x TR); onsets after it are faults. Default NaN (not checked).
%
%   **'rating_rows', [char]:**
%        Regular expression of the trial_type values that should carry a rating.
%        Default '' = any trial_type that contains "rating"; missing values are
%        then a warning, because such a row may be meant to have none. When you
%        give the expression yourself, missing values are a fault.
%
%   **'rating_columns', [cellstr]:**
%        Columns that can hold the rating. Default {'rating', 'response', 'intensity', 'value'}.
%
% :Outputs:
%
%   **F:**
%        Table of findings: check, severity, issue, message, suggestion, run_index. Empty if there are none.
%
%   **info:**
%        Structure: n_rows, n_rating_rows, n_ratings, and the events table (.table).
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'missing_ratings'});
%     F = canlab_qc_events(B.faulty.events_file);
%     disp(F(:, {'severity', 'issue', 'message'}))
%
% :See also:
%   canlab_fmri_qc, canlab_qc_log_timing

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
p.addRequired('events', @(x) istable(x) || ischar(x) || isstring(x));
p.addParameter('scan_duration', NaN, @(x) isnumeric(x) && isscalar(x));
p.addParameter('rating_rows', '', @(x) ischar(x) || isstring(x));
p.addParameter('rating_columns', {'rating', 'response', 'intensity', 'value'}, @(x) iscellstr(x) || isstring(x));
p.parse(events, varargin{:});
o = p.Results;

F = qc_finding();
info = struct('n_rows', 0, 'n_rating_rows', 0, 'n_ratings', 0, 'table', table());
if istable(events), T = events; else, T = qc_read_table(events); end
info.table = T;  info.n_rows = height(T);

ons = qc_num(T, 'onset');  dur = qc_num(T, 'duration');  lab = qc_str(T, 'trial_type');
if width(T) == 0 || height(T) == 0 || (~isempty(ons) && all(isnan(ons)) && (isempty(lab) || all(contains(lab, "TODO") | lab == "")))
    F = qc_finding('events', 'fault', 'empty_file', 'The events file has no events.', ...
        'Create it from the stimulus log, or list the run as aborted.');
    return
end
if isempty(ons)
    F = qc_finding('events', 'fault', 'no_onset_column', 'The events file has no "onset" column.', 'BIDS requires onset and duration columns.');
    return
end
if isempty(lab)
    F = [F; qc_finding('events', 'warning', 'no_trial_type', 'There is no trial_type column, so events cannot be told apart by condition.', 'Add a trial_type column.')];
    lab = repmat("(no label)", height(T), 1);
end

w = isnan(ons);
if any(w)
    F = [F; qc_finding('events', 'fault', 'missing_onset', sprintf('Rows without an onset: %d of %d (%s).', sum(w), numel(w), qc_list(unique(lab(w)))), ...
        'These events cannot be modelled. Recover the onsets from the stimulus log or the physio markers.')];
end
if isempty(dur) || all(isnan(dur))
    F = [F; qc_finding('events', 'warning', 'no_duration', 'No event has a duration.', 'BIDS requires a duration column; models need it for anything but brief events.')];
elseif any(dur < 0)
    F = [F; qc_finding('events', 'fault', 'negative_duration', sprintf('Events with a negative duration: %d.', sum(dur < 0)), 'Check how durations were computed.')];
end

if any(diff(ons(~w)) < 0)
    F = [F; qc_finding('events', 'warning', 'not_in_order', 'Rows are not in order of onset.', 'Sort the file by onset; code that pairs rows by position will go wrong.')];
end
w = ons > o.scan_duration;
if any(w)
    F = [F; qc_finding('events', 'fault', 'after_scan_end', sprintf('Events that start after the scan ends: %d (scan %.2f s; last onset %.2f s).', sum(w), o.scan_duration, max(ons)), ...
        'The scan was stopped early, or the events belong to another run.')];
end

% the same event listed twice
key = lab + "|" + compose('%.3f', ons);  key = key(~isnan(ons));
nrep = numel(key) - numel(unique(key));
if nrep > 0
    F = [F; qc_finding('events', 'fault', 'repeated_row', sprintf('Rows that repeat an event with the same label and onset: %d.', nrep), ...
        'Remove the repeats; a model built from this file counts those events twice.')];
end

% ratings
given = strlength(o.rating_rows) > 0;
expr = 'rating';  if given, expr = char(o.rating_rows); end
r = ~cellfun(@isempty, regexpi(cellstr(lab), expr, 'once'));
if ~given, r = r & ~contains(lower(lab), "instruct"); end
info.n_rating_rows = sum(r);
if any(r)
    has = false(height(T), 1);
    for c = reshape(string(o.rating_columns), 1, []), v = qc_num(T, c);  if ~isempty(v), has = has | ~isnan(v); end, end
    info.n_ratings = sum(has & r);
    miss = r & ~has;
    sev = 'warning';  if given, sev = 'fault'; end
    if any(miss)
        F = [F; qc_finding('events', sev, 'missing_ratings', sprintf('Rating rows without a value: %d of %d (%s).', sum(miss), sum(r), qc_list(unique(lab(miss)))), ...
            'Look for the values in the stimulus log, matching events by time. A missed response is a normal reason for a few blanks.')];
    end
end
end
