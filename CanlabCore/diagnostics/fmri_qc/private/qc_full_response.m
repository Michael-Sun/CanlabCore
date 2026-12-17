function x = qc_full_response(U, xBF, RT, nv)
% Regressor of one condition as SPM builds it, continued past the last volume until the response has ended
%
% x = qc_full_response(U, xBF, RT, nv)
%
% Follows spm_get_ons and spm_fMRI_design: onsets and durations on the microtime grid
% (xBF.dt), convolved with the first basis function, sampled at volume (0:m-1) * xBF.T + xBF.T0.
% U has fields ons and dur, in xBF.UNITS. x has at least nv rows; rows after nv are the
% volumes the scan would have needed for the whole response. Parametric modulators are
% ignored: x is the unmodulated column.

dt = xBF.dt;  f = 1;
if strcmpi(strtrim(xBF.UNITS), 'scans'), f = RT; end
bf = full(xBF.bf(:, 1));
a = round(U.ons(:) * f / dt);  d = round(U.dur(:) .* ones(numel(a), 1) * f / dt);
keep = a + 33 >= 1;  a = a(keep);  d = d(keep);
if isempty(a), x = zeros(nv, 1); return, end
m = max(nv, ceil((max(a + d) + numel(bf)) / xBF.T) + 1);          % volumes to build
L = m * xBF.T + 64 + max(d);
s = cumsum(accumarray(a + 33, 1, [L, 1]) - accumarray(min(a + d + 34, L), 1, [L, 1]));
if ~any(U.dur), s = s / dt; end
y = conv(s, bf);
x = y((0:m - 1)' * xBF.T + xBF.T0 + 32);
end
