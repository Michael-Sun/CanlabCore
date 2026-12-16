function e = qc_entities(f)
% BIDS entities (sub, ses, task, acq, run) of a file name or path; '' where absent. run is a number (NaN if absent).
f = strrep(char(f), '\', '/');
[~, nm] = fileparts(f);
e = struct('sub', '', 'ses', '', 'task', '', 'acq', '', 'run', NaN);
for k = {'sub', 'ses', 'task', 'acq', 'run'}
    t = regexp(nm, ['(?:^|_)' k{1} '-([A-Za-z0-9+]+)'], 'tokens', 'once');
    if isempty(t), t = regexp(f, ['(?:^|[/_])' k{1} '-([A-Za-z0-9+]+)'], 'tokens', 'once'); end
    if isempty(t), continue, end
    if strcmp(k{1}, 'run'), e.run = str2double(t{1}); else, e.(k{1}) = t{1}; end
end
end
