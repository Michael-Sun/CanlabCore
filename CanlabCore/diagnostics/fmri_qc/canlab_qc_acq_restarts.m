function [F, info] = canlab_qc_acq_restarts(acq, varargin)
% Find places where a BIOPAC AcqKnowledge recording was stopped and restarted while the scanner was running
%
% :Usage:
% ::
%
%     [F, info] = canlab_qc_acq_restarts(acq_file, [optional inputs])
%
% AcqKnowledge writes an "Append" marker with a clock time wherever recording
% restarts in an open file. The clock time between two markers minus the time
% recorded between them is the time that was lost. Restarts between scans are
% normal; one with scanner pulses next to it is not.
%
% Reading .acq files needs Python with the bioread package (pip install bioread).
% Without it the check is skipped. canlab_qc_physio still sees a restart inside a
% scan, as one uneven pulse interval. Only the header and 45 s around each restart are read.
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
%   **acq:**
%        Path of an .acq file, or a structure as returned in info.raw.
%
% :Optional Inputs:
%
%   **'python', [char]:**
%        Python program that has bioread. Default 'python'.
%
%   **'trigger_channel', [char]:**
%        Regular expression (Python syntax) for the name of the scanner trigger channel.
%        Default '\bTR\b|trigger|scanner'.
%
% :Outputs:
%
%   **F:**
%        Table of findings: check, severity, issue, message, suggestion, run_index.
%
%   **info:**
%        Structure: restarts (table: time, lost_s by the clock, in_scan, lost_whole_TRs), skipped (reason, if not run), raw.
%
% :Examples:
% ::
%
%     % What the reader returns for a restart at 1424.16 s, 4.76 s unrecorded, with a TR of 0.46 s
%     raw = struct('channel', 'TR', 'restarts', struct('time', 1424.16, 'lost', 4.761, 'label', 'Segment 2', ...
%         'before', 1424.16 - .413 - .46 * (5:-1:0), 'after', 1424.16 + .294 + .46 * (0:5)));
%     F = canlab_qc_acq_restarts(raw);
%     F.message
%
% :See also:
%   canlab_fmri_qc, canlab_qc_physio

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
p.addRequired('acq', @(x) isstruct(x) || ischar(x) || isstring(x));
p.addParameter('python', 'python', @(x) ischar(x) || isstring(x));
p.addParameter('trigger_channel', '\bTR\b|trigger|scanner', @(x) ischar(x) || isstring(x));
p.parse(acq, varargin{:});
o = p.Results;

F = qc_finding();
info = struct('restarts', table(), 'skipped', '', 'raw', []);
if ~isstruct(acq)
    [acq, info.skipped] = read_acq(char(acq), char(o.python), char(o.trigger_channel));
    if ~isempty(info.skipped), return, end
end
info.raw = acq;

R = acq.restarts;
if isempty(R), return, end
if isempty(acq.channel), info.skipped = 'the .acq file has no channel that looks like a scanner trigger';  return, end

n = numel(R);  [time, lost, whole] = deal(nan(n, 1));  in = false(n, 1);
for i = 1:n
    time(i) = R(i).time;
    if ~isempty(R(i).lost), lost(i) = R(i).lost; end
    b = R(i).before(:);  a = R(i).after(:);
    ip = [diff(b); diff(a)];  if isempty(ip), continue, end
    med = median(ip);
    nb = numel(b) > 2 && time(i) - b(end) < 2 * med;
    na = numel(a) > 2 && a(1) - time(i) < 2 * med;
    in(i) = nb || na;
    if nb && na && ~(lost(i) > 60)
        gap = a(1) - b(end);  whole(i) = round((lost(i) + gap) / med) * med - gap;
        F = [F; qc_finding('restarts', 'fault', 'restart_in_scan', sprintf(['Recording restarted at %.2f s of the .acq file while the scanner was running; ' ...
            '%.3f s were not recorded (%.3f s in whole TRs).'], time(i), lost(i), whole(i)), ...
            'Onsets after this point are early by that amount, up to the end of the run. Confirm with the stimulus log.')]; %#ok<AGROW>
    elseif nb
        F = [F; qc_finding('restarts', 'warning', 'stopped_in_scan', sprintf('Recording stopped at %.2f s of the .acq file while pulses were still coming; %.0f s were not recorded.', time(i), lost(i)), ...
            'The end of a scan may be missing from the recording. Compare pulses with volumes.')]; %#ok<AGROW>
    elseif na
        F = [F; qc_finding('restarts', 'warning', 'started_in_scan', sprintf('Recording restarted at %.2f s of the .acq file, less than two TRs before the first pulse seen.', time(i)), ...
            'The start of a scan may be missing from the recording. Compare pulses with volumes.')]; %#ok<AGROW>
    end
end
info.restarts = table(time, lost, in, whole, 'VariableNames', {'time', 'lost_s', 'in_scan', 'lost_whole_TRs'});
end


% -------------------------------------------------------------------------
function [S, msg] = read_acq(f, py, expr)
S = [];  msg = '';
if ~isfile(f), msg = 'the .acq file was not found'; return, end
script = fullfile(fileparts(mfilename('fullpath')), 'canlab_qc_read_acq.py');
out = [tempname '.json'];  c = onCleanup(@() delete_if(out));
cmd = sprintf('"%s" "%s" "%s" "%s" "%s"', py, script, f, out, expr);
[st, txt] = system(cmd);
if st ~= 0 || ~isfile(out)
    L = strtrim(splitlines(txt));  L = L(~cellfun(@isempty, L));
    if contains(txt, 'No module named'), msg = ['Python lacks a package: ' L{end} ' (pip install bioread)'];
    elseif contains(txt, 'Traceback'), msg = ['the .acq file could not be read: ' L{end}];
    else, msg = 'Python was not found; give its path with ''python''';
    end
    return
end
S = jsondecode(fileread(out));
end

function delete_if(f)
if isfile(f), delete(f); end
end
