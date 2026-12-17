function files = canlab_qc_report(QC, outdir, varargin)
% Print the result of canlab_fmri_qc in plain language, and write it as a report with tables and figures
%
% :Usage:
% ::
%
%     files = canlab_qc_report(QC, outdir, [optional inputs])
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
%   **QC:**
%        Output of canlab_fmri_qc.
%
%   **outdir:**
%        Folder to write to, created if needed. '' writes no files.
%
% :Optional Inputs:
%
%   **'doplot', [logical flag]:**
%        Make figures; default = true. 'noplot' to turn off.
%
%   **'verbose', [logical flag]:**
%        Print the summary; default = true. 'noverbose' to turn off.
%
% :Outputs:
%
%   **files:**
%        Cell array of the files written: fmri_qc_report.md; CSV files of the findings, coverage, skipped checks,
%        trials, model runs and runs; and figures as PDF, SVG and PNG.
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'late_cut', 'motion_trial'});
%     QC = canlab_fmri_qc(B.bids_dir, 'models', B.models_dir, 'runs', B.run_files, 'noplot', 'noverbose');
%     canlab_qc_report(QC, fullfile(tempname, 'qc'));
%
% :See also:
%   canlab_fmri_qc, canlab_savefig

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
doplot = true;
w = strcmpi(varargin, 'noplot');
if any(w), doplot = false;  varargin(w) = []; end
verbose = true;
w = strcmpi(varargin, 'noverbose');
if any(w), verbose = false;  varargin(w) = []; end

p = inputParser;
p.addRequired('QC', @isstruct);
p.addRequired('outdir', @(x) ischar(x) || isstring(x));
p.addParameter('doplot', doplot, @(x) islogical(x) || isnumeric(x));
p.addParameter('verbose', verbose, @(x) islogical(x) || isnumeric(x));
p.parse(QC, outdir, varargin{:});
doplot = p.Results.doplot;  verbose = p.Results.verbose;
outdir = char(outdir);  files = {};

H = QC.findings;  T = QC.trials;  s = QC.settings;
nf = sum(H.severity == "fault");  nw = sum(H.severity == "warning");

% -------------------------------------------------------------------------
% Console summary
% -------------------------------------------------------------------------
if verbose
    fprintf('\nFaults: %d   Warnings: %d   Runs: %d\n', nf, nw, height(QC.coverage));
    fprintf('\n%-10s %6s %8s %6s %8s %6s\n', 'check', 'ok', 'warning', 'fault', 'skipped', 'error');
    for c = checks(QC), fprintf('%-10s %6d %8d %6d %8d %6d\n', c, count(QC, c)); end
    for sev = ["fault", "warning"]
        i = find(H.severity == sev);
        if isempty(i), continue, end
        fprintf('\n%sS\n', upper(sev));
        for j = i(1:min(end, 25))', fprintf('  %s  [%s] %s\n', label(H(j, :)), H.check(j), H.message(j)); end
        if numel(i) > 25, fprintf('  ... and %d more in QC.findings\n', numel(i) - 25); end
    end
    if height(T) > 0
        fprintf('\nSINGLE TRIALS: %d of %d to exclude, %d with caution\n', sum(T.status == "exclude"), height(T), sum(T.status == "caution"));
    end
    if height(QC.skipped) > 0
        fprintf('\nNOT CHECKED\n');
        for j = 1:height(QC.skipped), fprintf('  %-9s %4d runs: %s\n', QC.skipped.check(j), QC.skipped.n_runs(j), QC.skipped.reason(j)); end
    end
    fprintf('\n');
end

if ~isempty(outdir)
    if ~isfolder(outdir), mkdir(outdir); end
    for v = {'findings', 'coverage', 'skipped', 'trials', 'model_runs', 'runs'}
        if width(QC.(v{1})) == 0, continue, end
        f = fullfile(outdir, ['fmri_qc_' v{1} '.csv']);  writetable(QC.(v{1}), f);  files{end + 1, 1} = f; %#ok<AGROW>
    end
end

% -------------------------------------------------------------------------
% Figures: every trial or run is a point
% -------------------------------------------------------------------------
figs = {};
if doplot
    if height(T) > 0, figs(end + 1, :) = {trial_figure(T, s), 'fmri_qc_trials', 'Every single trial. Lines are the cutoffs; VIFs above 1,000 are drawn at 1,000.'}; end
    r = QC.runs;
    if any(~isnan(r.n_pulses - r.n_pulses_expected)) || any(~isnan(r.log_offset))
        figs(end + 1, :) = {run_figure(QC), 'fmri_qc_runs', 'Every run. Pulses should equal volumes, and onsets should agree with the stimulus log.'};
    end
    if ~isempty(outdir)
        for j = 1:size(figs, 1)
            x = canlab_savefig(figs{j, 1}, fullfile(outdir, figs{j, 2}), 'noverbose');  files = [files; x(:)]; %#ok<AGROW>
            close(figs{j, 1});
        end
    end
end

% -------------------------------------------------------------------------
% Report
% -------------------------------------------------------------------------
if isempty(outdir), return, end
f = fullfile(outdir, 'fmri_qc_report.md');  files = [{f}; files];
fid = fopen(f, 'w', 'n', 'UTF-8');  c = onCleanup(@() fclose(fid));
pr = @(varargin) fprintf(fid, varargin{:});

pr('# fMRI QC report\n\n%s, `%s`\n\n', s.date, strrep(char(s.bids_dir), '\', '/'));
pr('**Faults: %d. Warnings: %d. Runs: %d.** A fault is something wrong. A warning may be intended; look at it. No file was changed.\n\n', nf, nw, height(QC.coverage));
pr('| Check | ok | warning | fault | skipped | error |\n|---|---|---|---|---|---|\n');
for k = checks(QC), pr('| %s | %d | %d | %d | %d | %d |\n', k, count(QC, k)); end

for sev = ["fault", "warning"]
    i = H.severity == sev;
    if ~any(i), continue, end
    pr('\n## %ss\n', regexprep(char(sev), '^.', '${upper($0)}'));
    for u = reshape(unique(H.issue(i), 'stable'), 1, [])
        j = find(i & H.issue == u);
        pr('\n### %s (%d)\n\n%s\n\n| Run | What was found |\n|---|---|\n', strrep(u, '_', ' '), numel(j), H.suggestion(j(1)));
        for q = j', pr('| %s | %s |\n', strrep(label(H(q, :)), '|', '/'), strrep(H.message(q), '|', '/')); end
    end
end

if height(T) > 0
    ex = T.status == "exclude";  ca = T.status == "caution";
    pr('\n## Single trials\n\n');
    pr(['Of %d trials, **%d should be excluded** (%.1f%%) and %d need caution (%.1f%%). The rule uses only the design, never the brain response.\n\n' ...
        '- Exclude: at least %g%% of the volumes the response covers are censored or missing (the scan ended first), or the whitened VIF is above %g.\n' ...
        '- Caution: the raw VIF is above %g, where many published studies drop trials.\n\n'], ...
        height(T), sum(ex), 100 * mean(ex), sum(ca), 100 * mean(ca), 100 * s.censor_cutoff, s.vif_cutoff, s.vif_caution);
    if any(ex | ca)
        g = T(ex | ca, :);  [u, a, j] = unique(g.status + "|" + g.reason);
        pr('| Status | Likely cause | Trials | Suggestion |\n|---|---|---|---|\n');
        for q = 1:numel(u), pr('| %s | %s | %d | %s |\n', g.status(a(q)), g.reason(a(q)), sum(j == q), g.suggestion(a(q))); end
        pr('\nEvery trial is in `fmri_qc_trials.csv`.\n');
    end
    cuts = [2 2.5 3 5 10 20];
    pr('\nTrials that other VIF cutoffs would drop:\n\n| VIF above | %s |\n|---|%s\n', strjoin(compose('%g', cuts), ' | '), repmat('---|', 1, numel(cuts)));
    pr('| raw | %s |\n', strjoin(compose('%.1f%%', 100 * mean(T.VIF_raw > cuts, 1)), ' | '));
    if any(~isnan(T.VIF_whitened)), pr('| whitened | %s |\n', strjoin(compose('%.1f%%', 100 * mean(T.VIF_whitened > cuts, 1)), ' | ')); end
end

if height(QC.skipped) > 0
    pr('\n## Not checked\n\n| Check | Runs | Why |\n|---|---|---|\n');
    for j = 1:height(QC.skipped), pr('| %s | %d | %s |\n', QC.skipped.check(j), QC.skipped.n_runs(j), strrep(QC.skipped.reason(j), '|', '/')); end
end
for j = 1:size(figs, 1), pr('\n![%s](%s.png)\n\n%s\n', figs{j, 2}, figs{j, 2}, figs{j, 3}); end
end


% -------------------------------------------------------------------------
function c = checks(QC)
c = string(QC.coverage.Properties.VariableNames(5:end));
end

function n = count(QC, c)
n = arrayfun(@(x) sum(QC.coverage.(c) == x), ["ok", "warning", "fault", "skipped", "error"]);
end

function s = label(h)
% sub-01 ses-02 task-x run-1 (model)
s = "";
if h.participant ~= "", s = s + "sub-" + h.participant; end
if h.session ~= "", s = s + " ses-" + h.session; end
if h.task ~= "", s = s + " " + h.task; end
if ~isnan(h.run), s = s + " run-" + h.run; end
if h.model ~= "", s = s + " (" + h.model + ")"; end
s = strtrim(s);
end

function fh = trial_figure(T, s)
fh = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 20 9]);
col = struct('ok', [.55 .55 .55], 'caution', [.90 .60 0], 'exclude', [.80 .15 .15]);
v = {'VIF_raw', 'VIF_whitened'};  nm = {'Raw VIF', 'Whitened VIF'};  cut = [s.vif_caution s.vif_cutoff];  ln = {'caution', 'exclude'};
tl = tiledlayout(fh, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:2
    ax = nexttile(tl);  hold(ax, 'on');
    h = gobjects(0);  lg = {};
    for st = ["ok", "caution", "exclude"]
        i = T.status == st;
        if ~any(i), continue, end
        h(end + 1) = scatter(ax, T.frac_censored(i), min(max(T.(v{k})(i), 1), 1000), 16, col.(st), 'filled', 'MarkerFaceAlpha', .6); %#ok<AGROW>
        lg{end + 1} = sprintf('%s (%d)', st, sum(i)); %#ok<AGROW>
    end
    yline(ax, cut(k), '--', sprintf('%s above %g', ln{k}, cut(k)), 'Color', col.(ln{k}), 'LabelHorizontalAlignment', 'right', 'FontSize', 8);
    xline(ax, s.censor_cutoff, '--', 'Color', col.exclude);
    set(ax, 'YScale', 'log', 'YLim', [.9 1300], 'YTick', [1 3 10 30 100 300 1000], 'XLim', [-.02 1.02], 'TickDir', 'out', 'FontSize', 9);
    xlabel(ax, 'Share of covered volumes that are censored or missing');  ylabel(ax, nm{k});
    if k == 1, legend(ax, h, lg, 'Location', 'northwest', 'Box', 'off'); end
end
title(tl, sprintf('%d single trials', height(T)), 'FontSize', 10);
end

function fh = run_figure(QC)
r = QC.runs;  n = height(r);
fh = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 11]);
tl = tiledlayout(fh, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
y = {r.n_pulses - r.n_pulses_expected, r.log_offset};  lab = {'Pulses - expected', 'Onset - log (s)'};  chk = {'pulses', 'log'};
col = struct('ok', [.55 .55 .55], 'warning', [.90 .60 0], 'fault', [.80 .15 .15]);
for k = 1:2
    ax = nexttile(tl);  hold(ax, 'on');  yline(ax, 0, 'Color', [.8 .8 .8]);
    h = gobjects(0);  lg = {};
    for st = ["ok", "warning", "fault"]
        i = find(QC.coverage.(chk{k}) == st & ~isnan(y{k}));
        if isempty(i), continue, end
        h(end + 1) = scatter(ax, i, y{k}(i), 22, col.(st), 'filled'); %#ok<AGROW>
        lg{end + 1} = sprintf('%s (%d)', st, numel(i)); %#ok<AGROW>
    end
    if isempty(h), text(ax, .5, .5, 'not checked', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    else, legend(ax, h, lg, 'Location', 'eastoutside', 'Box', 'off'); end
    set(ax, 'XLim', [.5 n + .5], 'TickDir', 'out', 'FontSize', 9);  ylabel(ax, lab{k});
    yl = [min([y{k}; 0]), max([y{k}; 0])];  pad = max(.08 * diff(yl), .05);  ylim(ax, [yl(1) - pad, yl(2) + pad]);
    if n <= 12, set(ax, 'XTick', 1:n); end
    if k == 2, xlabel(ax, 'Run (row of QC.runs)'); end
end
end
