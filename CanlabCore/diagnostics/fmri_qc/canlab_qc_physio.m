function [F, info] = canlab_qc_physio(trigger, fs, varargin)
% Compare the scanner pulses in one run's physio recording with the BOLD volumes
%
% :Usage:
% ::
%
%     [F, info] = canlab_qc_physio(trigger, fs, [optional inputs])
%     [F, info] = canlab_qc_physio(physio_file, fs, [optional inputs])
%
% A correctly cut recording has one pulse per volume, evenly spaced, with the
% first pulse at time 0. Fewer pulses mean that the file was cut late or that
% samples were lost; then onsets taken from that file may be early.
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
%   **trigger:**
%        Vector with the scanner trigger channel of ONE run, or the path of a physio file
%        (.tsv, .tsv.gz, .csv). For BIDS files the .json file supplies column names and timing.
%
%   **fs:**
%        Samples per second. Can be [] for a BIDS file.
%
% :Optional Inputs:
%
%   **'n_volumes', 'TR', [scalars]:**
%        Number of BOLD volumes and repetition time in s. Default NaN (not compared).
%
%   **'trigger_column', [char]:**
%        Name, or regular expression, of the trigger column. Default 'trigger'.
%
%   **'start_time', [scalar]:**
%        Time of the first sample relative to the first volume in s (BIDS StartTime). Default 0.
%
% :Outputs:
%
%   **F:**
%        Table of findings: check, severity, issue, message, suggestion, run_index.
%
%   **info:**
%        Structure: n_pulses, n_expected, interval (median, s), pulse_times, gaps (table), skipped
%        (reason, when the file has no usable trigger channel).
%
% :Examples:
% ::
%
%     fs = 100;  t = 0:1/fs:299.99;                       % 300 volumes, TR = 1 s
%     trigger = 5 * (mod(t, 1) < .02);
%     trigger(round(100.3 * fs):round(104.8 * fs)) = [];  % 4.5 s of recording lost
%     F = canlab_qc_physio(trigger, fs, 'n_volumes', 300, 'TR', 1);
%     F.message
%
% :See also:
%   canlab_fmri_qc, canlab_qc_acq_restarts, canlab_qc_log_timing

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
p.addRequired('trigger', @(x) isnumeric(x) || ischar(x) || isstring(x));
p.addRequired('fs', @(x) isnumeric(x) && numel(x) <= 1);
p.addParameter('n_volumes', NaN, @(x) isnumeric(x) && isscalar(x));
p.addParameter('TR', NaN, @(x) isnumeric(x) && isscalar(x));
p.addParameter('trigger_column', 'trigger', @(x) ischar(x) || isstring(x));
p.addParameter('start_time', 0, @(x) isnumeric(x) && isscalar(x));
p.parse(trigger, fs, varargin{:});
o = p.Results;  nv = o.n_volumes;  TR = o.TR;  t0 = o.start_time;

F = qc_finding();
info = struct('n_pulses', NaN, 'n_expected', NaN, 'interval', NaN, 'pulse_times', [], 'gaps', table(), 'skipped', '');
if isempty(fs), fs = NaN; end
if ~isnumeric(trigger)
    [trigger, fs, t0f, msg] = qc_read_trigger(trigger, char(o.trigger_column), fs);
    if ~isempty(msg), info.skipped = msg;  return, end
    if ismember('start_time', p.UsingDefaults), t0 = t0f; end
end

% ---- pulses: upward crossings of half the channel's range ----
x = double(trigger(:));  x(isnan(x)) = min(x);
info.n_pulses = 0;
if ~isempty(x) && max(x) > min(x)
    on = find(diff([false; x > (max(x) + min(x)) / 2]) == 1);
    info.pulse_times = (on - 1) / fs + t0;
    info.n_pulses = numel(on);
end
if info.n_pulses < 3
    F = qc_finding('pulses', 'fault', 'no_pulses', sprintf('The trigger channel has %d pulses.', info.n_pulses), ...
        'The trigger cable was not connected, or this is the wrong column.');
    return
end

t = info.pulse_times;  ipi = diff(t);  med = median(ipi);  info.interval = med;

% ---- pulses per volume (some scanners send one per slice, or one every few volumes) ----
per = 1;
if TR > 0
    per = TR / med;
    if per >= 1.5, per = round(per); elseif per <= .67, per = 1 / round(1 / per); else, per = 1; end
    if abs(med * per - TR) > max(.02 * TR, 2 / fs)
        F = [F; qc_finding('pulses', 'warning', 'tr_mismatch', sprintf('Pulses are %.3f s apart, which does not fit a TR of %.3f s.', med, TR), ...
            'Check the sampling rate and the TR in the image header.')];
    end
end
info.n_expected = nv * per;
missing = info.n_expected - info.n_pulses;

% ---- uneven spacing ----
tolr = max(.1 * med, 2 / fs);
k = find(abs(ipi - med) > tolr);
whole = ipi(k) > med & abs(ipi(k) / med - round(ipi(k) / med)) * med <= tolr;      % a pulse dropped out; spacing stays in step
info.gaps = table(t(k), ipi(k), whole, 'VariableNames', {'time', 'interval', 'whole_TRs'});
brk = k(~whole & ipi(k) > med);  short = k(ipi(k) < med);
if ~isempty(brk)
    est = '';
    if numel(brk) == 1 && missing > 0
        est = sprintf(' %d pulses are missing in all, so about %.3f s were lost, and later onsets are early by that much.', round(missing), (missing + 1) * med - ipi(brk));
    end
    F = [F; qc_finding('pulses', 'fault', 'recording_break', sprintf('One pulse interval is %.3f s instead of %.3f s, at %.2f s%s.%s', ipi(brk(1)), med, t(brk(1)), ...
        more(numel(brk)), est), 'Samples are missing there; the recording may have been stopped and restarted. Confirm the size of the gap with the stimulus log before shifting any onset.')];
end
if any(whole)
    g = k(whole);
    F = [F; qc_finding('pulses', 'warning', 'missed_pulses', sprintf('Pulses are missing at %.2f s%s, but the spacing stays in step.', t(g(1)), more(numel(g))), ...
        'If the log agrees, only the trigger signal dropped out and onsets are fine. If not, whole TRs of recording were lost.')];
end
if ~isempty(short)
    F = [F; qc_finding('pulses', 'warning', 'extra_pulses', sprintf('%d pulse intervals are too short (first at %.2f s).', numel(short), t(short(1))), ...
        'Noise on the trigger channel, or two scans in one file.')];
end

% ---- count and start ----
if missing >= .5 && isempty(brk)
    F = [F; qc_finding('pulses', 'fault', 'too_few_pulses', sprintf('%d pulses for %d volumes: %.3g missing (%.2f s).', info.n_pulses, nv, missing, missing * med), ...
        'If the recording was cut late, every onset is early by this much. If it ended early, onsets are fine. The log comparison tells which.')];
elseif missing <= -.5
    F = [F; qc_finding('pulses', 'warning', 'too_many_pulses', sprintf('%d pulses for %d volumes.', info.n_pulses, nv), ...
        'Often discarded dummy scans. Then onsets must be relative to the first volume that was kept.')];
end
if abs(t(1)) > max(.05, .1 * med)
    F = [F; qc_finding('pulses', 'fault', 'first_pulse', sprintf('The first pulse is at %.3f s instead of 0.', t(1)), ...
        'The recording was not cut at the scan start; onsets measured from the start of the file are off by this much.')];
end
end

function s = more(n)
if n > 1, s = sprintf(' (and %d more places)', n - 1); else, s = ''; end
end
