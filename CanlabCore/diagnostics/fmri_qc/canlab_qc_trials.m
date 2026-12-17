function [T, F, R] = canlab_qc_trials(SPM, varargin)
% Judge every single-trial regressor of an SPM first-level model by its design: exclude, caution or ok
%
% :Usage:
% ::
%
%     [T, F, R] = canlab_qc_trials(SPM, [optional inputs])
%
% The rule uses the design only. It never looks at a beta, a brain response or a rating.
%
%   - exclude: at least half of the volumes that the trial's response covers are
%     censored or missing (the scan ended first), or its whitened VIF is above 10
%   - caution: the raw VIF is above 2.5, but the trial is not excluded. Most
%     published single-trial studies drop trials at 2 to 5, most often 2.5
%   - ok: neither
%
% Each trial with a high VIF also gets its likely cause and a suggestion.
%
% The two VIFs are not interchangeable. The raw VIF is computed on the design
% matrix, as in the papers and in getvif.m. The whitened VIF is computed on the
% design that SPM estimates with (high-pass filtered, and multiplied by the
% whitening matrix). It is usually larger, so a cutoff of 2.5 does not carry over
% to it. When most trials of a run have a whitened VIF far above their raw VIF,
% the cause is the whitening of that run, not its trials. That is reported for the run.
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
% :Definitions (all within the trial's run):
%
%   - covered volumes: the raw regressor is above 10% of its peak ('cover_frac'), so the undershoot does not count
%   - missing volumes: covered volumes after the last volume of the run, because the scan
%     ended before the response did. They count as censored:
%     frac_censored = (n_censored + n_missing) / (n_covered + n_missing). To count them, each
%     trial's regressor is rebuilt from its onset, duration and the model's basis function
%     (SPM.xBF), as SPM builds it, and continued past the end of the run. If the rebuilt
%     regressor does not match the design (for example, the file has no basis function),
%     n_missing is NaN and only censored volumes count
%   - censored volume: it has its own spike regressor, that is, a nuisance column
%     that differs from its most common value at exactly one volume
%   - VIF = SS(x | run constant) / SS(x | every other column of the run), where SS(x | Z)
%     is what is left of the trial's regressor x after removing Z. "Every other column"
%     includes other trials, all nuisance regressors and all spikes. The standard error
%     of the beta grows with sqrt(VIF).
%
% :Inputs:
%
%   **SPM:**
%        Path of an SPM.mat file, an SPM structure, or the output of canlab_qc_read_spm_design.
%        If the model is not estimated there is no whitened design; the raw VIF is then used for the rule.
%
% :Optional Inputs:
%
%   **'censor_cutoff', [scalar]:**
%        Exclude when the censored share is at least this. Default 0.5.
%
%   **'vif_cutoff', [scalar]:**
%        Exclude when the whitened VIF is above this. Default 10.
%
%   **'vif_caution', [scalar]:**
%        Caution when the raw VIF is above this. Default 2.5.
%
%   **'cover_frac', [scalar]:**
%        Share of the regressor's peak that counts as covered. Default 0.1.
%
%   **'trial_regexp', [char]:**
%        Regular expression of single-trial regressor names. Default '_trial\d+$'. If no
%        name matches, conditions with exactly one onset are used, when there are at least 5 in a run.
%
%   **'trial_conditions', [char]:**
%        Regular expression of the conditions whose trials are judged. Default '' = all. All
%        regressors stay in the design either way.
%
% :Outputs:
%
%   **T:**
%        Table, one row per trial: run_index, regressor, condition, onset, beta_col, n_covered, n_censored,
%        n_missing, frac_censored, VIF_whitened, VIF_raw, VIF_raw_no_spikes, VIF_raw_task (other task columns only),
%        identical_to, status, reason, suggestion, exclude.
%
%   **F:**
%        Table of findings, per run.
%
%   **R:**
%        Table, one row per run: trial counts, median VIFs, spikes, rank deficiency, trials cut short by the end of the scan.
%
% :Examples:
% ::
%
%     B = canlab_qc_sim_dataset(tempname, 'faults', {'censored_trial'});
%     [T, F] = canlab_qc_trials(B.faulty.spm_file);
%     disp(T(T.status ~= "ok", {'run_index', 'regressor', 'frac_censored', 'VIF_raw', 'VIF_whitened', 'status', 'reason'}))
%
% :References:
%   VIF cutoffs used for single trials: Atlas et al. 2014 Pain (2); Woo et al. 2017 Nat Commun, SIIPS1 (2.5);
%   Kohoutova et al. 2020 Nat Protoc (2.5, names getvif.m); Lee et al. 2025 Pain (3); Botvinik-Nezer et al. 2025 PLOS Comput Biol (5).
%
% :See also:
%   canlab_fmri_qc, getvif, VIF, scn_spm_design_check

% -------------------------------------------------------------------------
% Parse inputs
% -------------------------------------------------------------------------
p = inputParser;
num = @(x) isnumeric(x) && isscalar(x) && x > 0;
p.addRequired('SPM', @(x) isstruct(x) || ischar(x) || isstring(x));
p.addParameter('censor_cutoff', .5, num);
p.addParameter('vif_cutoff', 10, num);
p.addParameter('vif_caution', 2.5, num);
p.addParameter('cover_frac', .1, num);
p.addParameter('trial_regexp', '_trial\d+$', @(x) ischar(x) || isstring(x));
p.addParameter('trial_conditions', '', @(x) ischar(x) || isstring(x));
p.parse(SPM, varargin{:});
o = p.Results;

d = canlab_qc_read_spm_design(SPM);
F = qc_finding();  T = table();  R = table();
whitened = ~isempty(d.Xw);
canbuild = isfield(d, 'xBF') && all(isfield(d.xBF, {'UNITS', 'dt', 'T', 'T0', 'bf'})) && ~isempty(d.xBF.bf);
nofit = 0;                                                    % trials whose rebuilt regressor does not match the design

for k = 1:numel(d.Sess)
    s = d.Sess(k);  row = s.row;  col = s.col;  nt = s.ntask;
    if nt < 1, continue, end
    X = d.X(row, col);  nn = nt + 1:numel(col);
    names = regexprep(strtrim(string(d.name(col(1:nt)))), '^Sn\(\d+\)\s*', '');
    names = names(:);
    first = ~contains(names, "*bf(") | endsWith(names, "*bf(1)");                 % first basis function only
    names = strtrim(regexprep(names, '\*bf\(\d+\)$', ''));
    un = string({s.U.name});

    it = find(first & ~cellfun(@isempty, regexp(cellstr(names), char(o.trial_regexp), 'once')));
    if isempty(it)
        one = un(arrayfun(@(u) numel(u.ons) == 1, s.U));
        if numel(one) >= 5, it = find(first & ismember(names, one(:))); end
    end
    if strlength(o.trial_conditions) > 0
        it = it(~cellfun(@isempty, regexp(cellstr(regexprep(names(it), char(o.trial_regexp), '')), char(o.trial_conditions), 'once')));
    end

    % ---- spikes ----
    N = X(:, nn);
    isspike = sum(abs(N - mode(round(N, 10), 1)) > 1e-8, 1) == 1;
    cen = any(abs(N(:, isspike) - mode(round(N(:, isspike), 10), 1)) > 1e-8, 2);

    % ---- rank and identical columns ----
    Z = [X ones(numel(row), 1)];  nz = sqrt(sum(Z .^ 2, 1));  empty = nz == 0;
    Zs = Z(:, ~empty) ./ nz(~empty);
    def = size(Zs, 2) - rank(Zs);
    A = X(:, 1:nt) - mean(X(:, 1:nt), 1);  A = A ./ max(sqrt(sum(A .^ 2, 1)), eps);
    G = triu(A' * A, 1);  [gi, gj] = find(G > 1 - 1e-9);
    twin = strings(nt, 1);
    for q = 1:numel(gi), twin(gi(q)) = names(gj(q));  twin(gj(q)) = names(gi(q)); end
    npair = numel(gi);
    if any(empty(1:nt))
        F = [F; qc_finding('trials', 'fault', 'empty_column', sprintf('Task regressors that are zero throughout: %d (%s).', sum(empty(1:nt)), qc_list(names(empty(1:nt)))), ...
            'Their onsets are outside the scan, or the units are wrong.', k)]; %#ok<AGROW>
    end
    if npair > 0
        F = [F; qc_finding('trials', 'fault', 'identical_columns', sprintf('%d pairs of task regressors are identical (first: %s and %s).', npair, names(gi(1)), names(gj(1))), ...
            'SPM splits the response between the twins, so each beta is half size and every trial appears twice. Remove the repeated events and refit.', k)]; %#ok<AGROW>
    elseif def > 0
        F = [F; qc_finding('trials', 'warning', 'rank_deficient', sprintf('The run''s design has %d more columns than its rank.', def), ...
            'Some nuisance regressors are redundant, or the basis set is too rich. Trials that are affected have an infinite VIF.', k)]; %#ok<AGROW>
    end

    % ---- VIFs ----
    cst = ones(numel(row), 1);
    vr = vifs(X(:, 1:nt), cst, N);
    vns = vifs(X(:, 1:nt), cst, N(:, ~isspike));
    vt = vifs(X(:, 1:nt), cst, zeros(numel(row), 0));
    vw = nan(nt, 1);
    if whitened
        W = d.Xw(row, :);
        vw = vifs(W(:, col(1:nt)), W(:, d.iB(min(k, end))), W(:, col(nn)));
    end

    n = numel(it);
    medr = median(vr(it));  medw = median(vw(it));
    ill = whitened && n >= 5 && medw > o.vif_caution && medw > 2 * medr;          % the run's whitening, not its trials
    [on, nc, nx, nm] = deal(nan(n, 1));  [st, why, sug] = deal(strings(n, 1));
    nv = numel(row);
    for i = 1:n
        c = it(i);  x = X(:, c);
        u = find(un == names(c), 1);
        if ~isempty(u), on(i) = s.U(u).ons(1);  if strcmpi(strtrim(d.UNITS), 'scans'), on(i) = on(i) * d.RT; end, end
        xf = [];
        if canbuild && ~isempty(u)
            xf = qc_full_response(s.U(u), d.xBF, d.RT, nv);
            if max(abs(xf(1:nv) - x)) > 1e-6 * max(abs(xf)), xf = [];  nofit = nofit + 1; end
        end
        if isempty(xf)
            cov = x > o.cover_frac * max(x);
        else
            cf = xf > o.cover_frac * max(xf);  cov = cf(1:nv);  nm(i) = sum(cf(nv + 1:end));
        end
        nc(i) = sum(cov);  nx(i) = sum(cov & cen);
        m0 = nm(i);  if isnan(m0), m0 = 0; end
        rule = vw(c);  if ~whitened, rule = vr(c); end
        ec = (nx(i) + m0) / (nc(i) + m0) >= o.censor_cutoff;  ev = rule > o.vif_cutoff;
        st(i) = "ok";
        if vr(c) > o.vif_caution, st(i) = "caution"; end
        if ec || ev, st(i) = "exclude"; end
        if st(i) == "ok", continue, end

        if empty(c)
            why(i) = "outside the scan";  sug(i) = "The event starts after the last volume, or its onset is wrong.";
        elseif ec && m0 > 0 && m0 >= nx(i)
            why(i) = "scan ended";
            sug(i) = sprintf('The scan stopped before the response ended: %d of %d covered volumes were never acquired. No model choice recovers it.', m0, nc(i) + m0);
        elseif twin(c) ~= ""
            why(i) = "identical regressor";  sug(i) = "Remove the repeated event and refit.";
        elseif ec
            why(i) = "censored volumes";  sug(i) = "Too little of the response was measured. No model choice recovers it.";
        elseif vr(c) <= o.vif_caution
            why(i) = "whitening";
            sug(i) = "The design itself is fine. Refit with AR(1) instead of FAST, or fewer whitening components, before dropping the trial.";
        elseif vt(c) > o.vif_caution
            why(i) = "overlap with other events";
            sug(i) = "Check for events that are too close together or listed twice. Otherwise fit one model per trial (LSS), or pool neighbouring events.";
        elseif vns(c) <= o.vif_caution
            why(i) = "spike regressors";  sug(i) = "Part of the response is censored. Keep the trial only if results hold without it.";
        else
            why(i) = "motion or other nuisance regressors";
            sug(i) = "Look for movement locked to the stimulus, and consider fewer nuisance regressors. Keep the trial only if results hold without it.";
        end
    end
    if n > 0
        m0 = nm;  m0(isnan(m0)) = 0;
        T = [T; table(repmat(k, n, 1), names(it), regexprep(names(it), char(o.trial_regexp), ''), on, col(it)', nc, nx, nm, (nx + m0) ./ (nc + m0), vw(it), vr(it), vns(it), vt(it), ...
            twin(it), st, why, sug, st == "exclude", 'VariableNames', {'run_index', 'regressor', 'condition', 'onset', 'beta_col', 'n_covered', 'n_censored', 'n_missing', ...
            'frac_censored', 'VIF_whitened', 'VIF_raw', 'VIF_raw_no_spikes', 'VIF_raw_task', 'identical_to', 'status', 'reason', 'suggestion', 'exclude'})]; %#ok<AGROW>
    end
    nex = sum(st == "exclude");  nca = sum(st == "caution");  ncut = sum(nm > 0);
    R = [R; table(k, n, nex, nca, medr, medw, ill, sum(isspike), mean(cen), def, npair, ncut, 'VariableNames', {'run_index', 'n_trials', 'n_exclude', 'n_caution', ...
        'median_VIF_raw', 'median_VIF_whitened', 'whitening_problem', 'n_spikes', 'share_volumes_censored', 'rank_deficiency', 'n_identical_pairs', 'n_cut_short'})]; %#ok<AGROW>

    % ---- findings for the run ----
    if ncut > 0
        F = [F; qc_finding('trials', 'warning', 'scan_ended', sprintf('Trials whose response the scan cut short: %d (%d volumes missing in all; the scan is %.1f s long).', ncut, sum(nm(nm > 0)), nv * d.RT), ...
            'The missing volumes count as censored. Check whether the run was stopped early.', k)]; %#ok<AGROW>
    end
    if ill
        sev = 'warning';  if medw > o.vif_cutoff, sev = 'fault'; end
        F = [F; qc_finding('trials', sev, 'whitening', sprintf('Whitened VIFs are high for the whole run (median %.3g), but raw VIFs are not (median %.3g).', medw, medr), ...
            'SPM''s noise model for this run inflates them, not the trials. Refit with AR(1) instead of FAST and compare, rather than dropping the run''s trials.', k)]; %#ok<AGROW>
    end
    if nex > 0
        F = [F; qc_finding('trials', 'warning', 'exclude_trials', sprintf('%d of %d trials should be excluded (%s).', nex, n, counts(why(st == "exclude"))), ...
            'See QC.trials for each trial, its reason and a suggestion.', k)]; %#ok<AGROW>
    end
    if nca > 0
        F = [F; qc_finding('trials', 'warning', 'caution_trials', sprintf('%d of %d trials have a raw VIF above %g, where many papers drop trials (%s).', nca, n, o.vif_caution, counts(why(st == "caution"))), ...
            'Run the analysis with and without them. See QC.trials for each trial and its suggestion.', k)]; %#ok<AGROW>
    end
end
if ~canbuild && height(T) > 0
    F = [F; qc_finding('trials', 'warning', 'no_rebuild', 'The model has no basis function (SPM.xBF.bf), so volumes missing after the end of the scan were not counted (n_missing is NaN).', ...
        'Censored volumes are still counted. Check the trials near the end of each run by hand.')];
elseif nofit > 0
    F = [F; qc_finding('trials', 'warning', 'no_rebuild', sprintf('For %d trials the regressor rebuilt from the onsets and SPM.xBF did not match the design, so volumes missing after the scan were not counted (n_missing is NaN).', nofit), ...
        'Parametric modulators, a Volterra model or a changed basis set can cause this. Censored volumes are still counted.')];
end
if ~whitened && height(T) > 0
    F = [F; qc_finding('trials', 'warning', 'not_estimated', 'The model is not estimated, so the rule used the raw VIF instead of the whitened one.', 'Run again after estimation.')];
end
end


% -------------------------------------------------------------------------
function s = counts(x)
[u, ~, j] = unique(x);  n = accumarray(j, 1);
s = qc_list(u + ": " + n, 6);
end

function v = vifs(T, cst, N)
% SS(x | constant) / SS(x | constant, N and the other columns of T), for each column x of T
v = sum(resid(T, cst) .^ 2, 1)' .* inv_ss(resid(T, [cst N]));
v(isnan(v)) = Inf;
end

function R = resid(X, Z)
% Residuals of X after removing the column space of Z. Columns of Z are scaled to unit norm
% first, so that small-valued regressors are not lost to the rank tolerance.
nz = sqrt(sum(Z .^ 2, 1));  Z = Z(:, nz > 0) ./ nz(nz > 0);
[U, S, ~] = svd(Z, 'econ');  s = diag(S);
U = U(:, s > max(size(Z)) * eps(max(s)));
R = X - U * (U' * X);  R = R - U * (U' * R);     % the second pass removes rounding error
end

function d = inv_ss(R)
% diag(inv(R'*R)): 1 / SS of each column given all others. Inf for columns that are
% linear combinations of the others.
nr = sqrt(sum(R .^ 2, 1))';  d = inf(numel(nr), 1);
ok = nr > 1e-10 * max(nr);
if ~any(ok), return, end
[~, Q] = qr(R(:, ok) ./ nr(ok)', 0);
w = warning('off', 'MATLAB:singularMatrix');  w2 = warning('off', 'MATLAB:nearlySingularMatrix');
c = onCleanup(@() warning([w w2]));
iQ = Q \ eye(size(Q));
v = sum(iQ .^ 2, 2);  v(~isfinite(v) | v > 1e12) = Inf;
d(ok) = v ./ nr(ok) .^ 2;
end
