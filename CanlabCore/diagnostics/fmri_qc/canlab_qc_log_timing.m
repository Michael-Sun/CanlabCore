function [F, info] = canlab_qc_log_timing(events, log_events, varargin)
% Compare the onsets, labels and values of an events file with the stimulus program's own log
%
% :Usage:
% ::
%
%     [F, info] = canlab_qc_log_timing(events, log_events, [optional inputs])
%
% Events are matched to log entries by time, never by row number. The clock
% offset is the difference shared by the most pairs, so the two lists need not
% have the same length or order. Three timing faults are told apart:
%
%   - offset: all onsets differ from the log by the same amount
%   - offset_change: the difference jumps at one point, as when a recording was
%     stopped and restarted
%   - drift: the difference grows steadily, as when a sampling rate is wrong
%
% After matching, labels and values of each pair are compared. Labels need not
% be spelled the same way. If the two files share their labels, a pair with two
% different shared labels is a mismatch (for example, swapped). If not, each
% events label should always go with the same log label.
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
%   **log_events:**
%        Path (.tsv or .csv) or table of the log, one row per event. Use [] when
%        the log's onsets were copied into columns of the events file; see 'row_columns'.
%
% :Optional Inputs:
%
%   **'log_columns', [1 x 3 cell]:**
%        Names of the log's onset, label and value columns. Default {'', '', ''}:
%        the first that exists of onset; trial_type, condition, event; rating, response, intensity, value.
%
%   **'row_columns', [1 x 2 cell]:**
%        Columns of the events file that hold the log's onset and label for the
%        same row, e.g. {'onset_log', 'trial_type_log'}. Checks that rows were paired correctly.
%
%   **'value_columns', [cellstr]:**
%        Events columns compared with the log's value. Default {'rating', 'response', 'intensity', 'value'}.
%
%   **'expected_offset', [scalar]:**
%        Normal onset minus log difference in s, e.g. 0.08 for a known trigger latency. Default 0.
%
%   **'tolerance', [scalar]:**
%        Largest timing difference in s that is not reported. Default 0.25.
%
% :Outputs:
%
%   **F:**
%        Table of findings: check, severity, issue, message, suggestion, run_index.
%
%   **info:**
%        Structure: offset (median events - log, s; if it jumps, the side further from expected_offset), drift (s over the run), n_matched, n_events, n_log,
%        pairs (table of matched rows, with the residual of each).
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'log_offset'});
%     [F, info] = canlab_qc_log_timing(B.faulty.events_file, B.faulty.log_file);
%     F.message
%     figure; plot(info.pairs.onset, info.pairs.onset - info.pairs.log_onset, 'o');
%     xlabel('Onset (s)'); ylabel('Events - log (s)');
%
% :See also:
%   canlab_fmri_qc, canlab_qc_physio

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
p.addRequired('events', @(x) istable(x) || ischar(x) || isstring(x));
p.addRequired('log_events', @(x) istable(x) || ischar(x) || isstring(x) || isempty(x));
p.addParameter('log_columns', {'', '', ''}, @(x) (iscellstr(x) || isstring(x)) && numel(x) == 3);
p.addParameter('row_columns', {}, @(x) isempty(x) || ((iscellstr(x) || isstring(x)) && numel(x) <= 2));
p.addParameter('value_columns', {'rating', 'response', 'intensity', 'value'}, @(x) iscellstr(x) || isstring(x));
p.addParameter('expected_offset', 0, @(x) isnumeric(x) && isscalar(x));
p.addParameter('tolerance', .25, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(events, log_events, varargin{:});
o = p.Results;  tol = o.tolerance;

F = qc_finding();
info = struct('offset', NaN, 'drift', NaN, 'n_matched', 0, 'n_events', 0, 'n_log', 0, 'pairs', table());

if istable(events), E = events; else, E = qc_read_table(events); end
e_on = qc_num(E, 'onset');  e_lab = qc_str(E, 'trial_type');
if isempty(e_on), error('canlab_qc:noOnset', 'The events file has no onset column.'); end
if isempty(e_lab), e_lab = repmat("", numel(e_on), 1); end

% ---- rows paired with the log inside the events file ----
r_on = [];  r_lab = [];
if ~isempty(o.row_columns)
    rc = cellstr(o.row_columns);
    r_on = qc_num(E, rc{1});
    if numel(rc) > 1, r_lab = qc_str(E, rc{2}); end
end
if ~isempty(r_on) && sum(~isnan(r_on - e_on)) >= 3
    d = e_on - r_on;  ok = ~isnan(d);  med = common_value(d(ok), tol);
    bad = ok & abs(d - med) > 2 * tol;
    if any(bad)
        F = [F; qc_finding('log', 'fault', 'rows_mispaired', sprintf(['In %d of %d rows, onset minus the log onset copied into that row is not the usual %.2f s ' ...
            '(first at %.1f s, where it is %.2f s).'], sum(bad), sum(ok), med, e_on(find(bad, 1)), d(find(bad, 1))), ...
            ['Either the log was attached by row number, so these rows carry another event''s entry, or the timing changes within the run. ' ...
            'Match again by time before using any column copied from the log.'])];
    end
end

% ---- log events ----
if isempty(log_events)
    if isempty(r_on), error('canlab_qc:noLog', 'No log was given, and the events file has no column with log onsets.'); end
    ok = ~isnan(r_on);
    L = table(r_on(ok), 'VariableNames', {'onset'});
    if ~isempty(r_lab), L.trial_type = r_lab(ok); end
elseif istable(log_events), L = log_events;
else, L = qc_read_table(log_events);
end
lc = cellstr(o.log_columns);
def = {{'onset'}, {'trial_type', 'condition', 'event'}, {'rating', 'response', 'intensity', 'value'}};
for k = 1:3, if ~isempty(lc{k}), def{k} = lc(k); end, end
l_on = qc_num(L, def{1});  l_lab = qc_str(L, def{2});  l_val = qc_num(L, def{3});
if isempty(l_on), error('canlab_qc:noLogOnset', 'The log has no onset column; name it with ''log_columns''.'); end
if isempty(l_lab), l_lab = repmat("", numel(l_on), 1); end

info.n_events = sum(~isnan(e_on));  info.n_log = sum(~isnan(l_on));
if min(info.n_events, info.n_log) < 3
    F = [F; qc_finding('log', 'warning', 'too_few_events', sprintf('Too few events to compare (%d in the events file, %d in the log).', info.n_events, info.n_log), ...
        'Check that this is the right log file.')];
    return
end

% ---- match by time ----
[ie, il, fit] = match_times(e_on, l_on, tol);
nmin = min(info.n_events, info.n_log);
info.n_matched = numel(ie);
if numel(ie) < max(3, .5 * nmin)
    F = [F; qc_finding('log', 'fault', 'log_no_match', sprintf('Only %d of %d events match the log at any single time offset.', numel(ie), nmin), ...
        'Either this is the log of another run, or the two files define events differently (for example, block onset against stimulus onset).')];
    return
end
d = e_on(ie) - l_on(il);
info.offset = median(d);
if strcmp(fit.kind, 'step')
    two = [fit.a fit.b];  [~, j] = max(abs(two - o.expected_offset));  info.offset = two(j);
end
info.drift = fit.drift;
info.pairs = table(ie, il, e_on(ie), l_on(il), e_lab(ie), l_lab(il), d - fit.pred, ...
    'VariableNames', {'events_row', 'log_row', 'onset', 'log_onset', 'label', 'log_label', 'residual'});

switch fit.kind
    case 'step'
        F = [F; qc_finding('log', 'fault', 'offset_change', sprintf('Onset minus log changes from %+.2f s to %+.2f s at about %.0f s.', round(fit.a, 2) + 0, round(fit.b, 2) + 0, fit.t), ...
            'A recording was probably stopped and restarted there. Check the physio file for a gap; onsets on one side of it are wrong.')];
    case 'drift'
        F = [F; qc_finding('log', 'fault', 'drift', sprintf('Onset minus log drifts by %+.2f s over the run.', fit.drift), ...
            'One clock runs at a different speed. Check the sampling rate used to convert physio samples to seconds.')];
    otherwise
        if abs(info.offset - o.expected_offset) > tol
            F = [F; qc_finding('log', 'fault', 'offset', sprintf('Onsets differ from the log by a constant %+.2f s (expected %+.2f s).', info.offset, o.expected_offset), ...
                ['Either the log''s clock did not start with the scanner, or the onsets are wrong (for example, physio samples lost or cut). ' ...
                'The pulse check tells which: if pulses equal volumes, trust the physio times.'])];
        end
end
nun = nmin - numel(ie);
if nun > .1 * nmin
    F = [F; qc_finding('log', 'warning', 'unmatched_events', sprintf('%d of %d events have no counterpart in the other file.', nun, nmin), ...
        'Events may be missing, merged or added in one of the files.')];
end

% ---- labels ----
a = e_lab(ie);  b = l_lab(il);  has = a ~= "" & b ~= "";
if ~isempty(intersect(a(has), b(has)))
    % the files share their labels: both labels of a pair are known to both files, yet differ
    bad = has & a ~= b & ismember(a, l_lab) & ismember(b, e_lab);
    if any(bad)
        [u, ~, j] = unique(a(bad) + " -> " + b(bad));  n = accumarray(j, 1);
        F = [F; qc_finding('log', 'fault', 'label_mismatch', sprintf('%d of %d matched events have another label in the log (events -> log: %s).', sum(bad), sum(has), ...
            qc_list(u + " x" + n)), 'Labels may be swapped. Find out which file is wrong before any analysis by condition.')];
    end
else
    bad = false(size(a));
    for u = reshape(unique(a(has)), 1, [])
        w = find(has & a == u);  if numel(w) < 4, continue, end
        [m, ~, j] = unique(b(w));  n = accumarray(j, 1);  [mx, k] = max(n);
        if mx >= .75 * numel(w), bad(w(b(w) ~= m(k))) = true; end
    end
    if any(bad)
        F = [F; qc_finding('log', 'warning', 'label_inconsistent', sprintf('%d of %d matched events go with a different log label than the other events of their condition (%s).', ...
            sum(bad), sum(has), qc_list(unique(a(bad)))), 'Check these events. The files use different names, so the link between names was inferred.')];
    end
end

% ---- values ----
if ~isempty(l_val)
    for c = reshape(string(o.value_columns), 1, [])
        v = qc_num(E, c);  if isempty(v), continue, end
        x = v(ie);  y = l_val(il);  both = ~isnan(x) & ~isnan(y);
        if ~any(both), continue, end
        bad = both & abs(x - y) > max(.01, .005 * abs(y));
        if any(bad)
            F = [F; qc_finding('log', 'fault', 'value_mismatch', sprintf('%d of %d values in "%s" differ from the log.', sum(bad), sum(both), c), ...
                'Values may be attached to the wrong event, or rescaled in one of the files.')]; %#ok<AGROW>
        end
        break
    end
end
end


% -------------------------------------------------------------------------
function m = common_value(d, w)
% Centre of the window of width 2w that holds the most values; ties go to the value nearest zero
d = sort(d(:));
n = arrayfun(@(x) sum(d >= x & d <= x + 2 * w), d);
k = find(n == max(n));
c = arrayfun(@(i) median(d(d >= d(i) & d <= d(i) + 2 * w)), k);
[~, j] = min(abs(c));  m = c(j);
end

function [ie, il, fit] = match_times(e, l, tol)
% Try the most common time differences, and keep the one that ends up matching the most events. In a design
% with regular spacing, wrong differences (one event later, one trial later) are also shared by many pairs.
maxoff = 60;
d = e - l';  d = d(abs(d) <= maxoff);
ie = zeros(0, 1);  il = ie;
fit = struct('kind', 'constant', 'pred', [], 'drift', 0, 'a', NaN, 'b', NaN, 't', NaN);
best = -1;
for c = 1:8
    if isempty(d), break, end
    c0 = common_value(d, 2 * tol);
    [a, b, f] = match_from(e, l, tol, c0, maxoff);
    score = numel(a) - 1e-3 * abs(c0);                              % near ties go to the smaller clock difference
    if score > best, best = score;  ie = a;  il = b;  fit = f; end
    d = d(abs(d - c0) > 4 * tol);
end
end

function [ie, il, fit] = match_from(e, l, tol, c0, maxoff)
% One-to-one matches of events e and log entries l, starting from the difference c0, with a constant,
% linear or one-step clock difference.
w = max(4 * tol, 1);                                                % s; the first pass uses a wide window
D = e - l';
fit = struct('kind', 'constant', 'pred', [], 'drift', 0, 'a', NaN, 'b', NaN, 't', NaN);
pred = repmat(c0, numel(e), 1);

% a slowly growing difference: start from the events near the common value and extend with a straight line
for it = 1:20
    [ie, il] = pair(D, pred, w);
    if numel(ie) < 3, return, end
    x = e(ie);  y = e(ie) - l(il);
    b = robust_line(x, y);  if abs(b(2)) > .02, b = [median(y) 0]; end
    new = b(1) + b(2) * e;
    if max(abs(new - pred), [], 'omitnan') < 1e-6, break, end
    pred = new;
end
x = e(ie);  y = e(ie) - l(il);
lin = b(1) + b(2) * x;  drift = b(2) * (max(x) - min(x));

% a jump: events that the line cannot match may share another constant difference
ue = setdiff(find(~isnan(e)), ie);  ul = setdiff(find(~isnan(l)), il);
second = {};
if numel(ue) >= 3 && numel(ul) >= 3
    D2 = D;  D2(ie, :) = NaN;  D2(:, il) = NaN;
    d2 = D2(abs(D2) <= maxoff);
    if ~isempty(d2)
        c2 = common_value(d2, tol);
        [je, jl] = pair(D2, repmat(c2, numel(e), 1), tol);
        if numel(je) >= 3 && (all(e(je) < min(x)) || all(e(je) > max(x))), second = {je, jl, c2}; end
    end
end
if ~isempty(second)
    m1 = median(y);  x2 = e(second{1});
    fit.kind = 'step';
    if max(x2) < min(x), fit.a = second{3};  fit.b = m1;  fit.t = (max(x2) + min(x)) / 2;
    else, fit.a = m1;  fit.b = second{3};  fit.t = (max(x) + min(x2)) / 2;
    end
    ie = [ie; second{1}];  il = [il; second{2}];
    fit.pred = [repmat(m1, numel(x), 1); repmat(second{3}, numel(x2), 1)];
    [ie, k] = sort(ie);  il = il(k);  fit.pred = fit.pred(k);
else
    fit.pred = repmat(median(y), numel(y), 1);
    if abs(drift) > tol
        % a small jump inside the window also tilts the line; keep whichever describes the data better
        [sse, tj, a1, b1] = one_step(x, y);
        if sse < .5 * sum((y - lin) .^ 2) && abs(b1 - a1) > tol
            fit.kind = 'step';  fit.a = a1;  fit.b = b1;  fit.t = tj;
            fit.pred = a1 + (b1 - a1) * (x > tj);
        else
            fit.kind = 'drift';  fit.pred = lin;  fit.drift = drift;
        end
    end
end
keep = abs(e(ie) - l(il) - fit.pred) <= tol;
ie = ie(keep);  il = il(keep);  fit.pred = fit.pred(keep);
end

function [ie, il] = pair(D, pred, w)
% Closest-first one-to-one matching of rows and columns with |D - pred| <= w
R = abs(D - pred);  [i, j] = find(R <= w);  [~, k] = sort(R(sub2ind(size(R), i, j)));
ue = false(size(D, 1), 1);  ul = false(size(D, 2), 1);  ie = zeros(0, 1);  il = ie;
for q = k(:)'
    if ue(i(q)) || ul(j(q)), continue, end
    ue(i(q)) = true;  ul(j(q)) = true;  ie(end + 1, 1) = i(q);  il(end + 1, 1) = j(q); %#ok<AGROW>
end
[ie, k] = sort(ie);  il = il(k);
end

function b = robust_line(x, y)
% Theil-Sen: median slope of all pairs of points
[i, j] = find(triu(true(numel(x)), 1));  dx = x(j) - x(i);  dy = y(j) - y(i);  ok = dx > 0;
if ~any(ok), b = [median(y) 0];  return, end
s = median(dy(ok) ./ dx(ok));
b = [median(y - s * x), s];
end

function [best, t, a, b] = one_step(x, y)
[x, k] = sort(x);  y = y(k);  n = numel(y);  best = Inf;  t = NaN;  a = NaN;  b = NaN;
for q = 3:n - 3
    m1 = median(y(1:q));  m2 = median(y(q + 1:end));
    s = sum((y(1:q) - m1) .^ 2) + sum((y(q + 1:end) - m2) .^ 2);
    if s < best, best = s;  t = mean(x(q:q + 1));  a = m1;  b = m2; end
end
end
