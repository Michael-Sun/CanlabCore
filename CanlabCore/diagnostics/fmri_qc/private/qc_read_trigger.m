function [x, fs, t0, msg] = qc_read_trigger(f, trigger_column, fs)
% Scanner trigger channel of a physio text file (.tsv, .tsv.gz, .csv).
%
% BIDS physio files have no header line; their .json file gives Columns, SamplingFrequency and StartTime.
% Files with a header line also work; then fs must be given. msg is non-empty when the channel cannot be read.

x = [];  t0 = 0;  msg = '';
f = char(f);
cols = {};
j = regexprep(f, '\.(tsv|csv)(\.gz)?$', '.json');
if isfile(j)
    J = jsondecode(fileread(j));
    if isfield(J, 'Columns'), cols = cellstr(J.Columns); end
    if isfield(J, 'SamplingFrequency') && ~(fs > 0), fs = double(J.SamplingFrequency); end
    if isfield(J, 'StartTime'), t0 = double(J.StartTime); end
end

g = f;  d = '';
if endsWith(f, '.gz')
    d = tempname;  mkdir(d);
    g = gunzip(f, d);  g = g{1};
end
dl = sprintf('\t');
if endsWith(g, '.csv'), dl = ','; end

fid = fopen(g, 'r');
c = onCleanup(@() tidy(fid, d));
if fid < 0, msg = 'physio file cannot be opened'; return, end
first = fgetl(fid);
if ~ischar(first), msg = 'physio file is empty'; return, end
parts = strtrim(strsplit(first, dl, 'CollapseDelimiters', false));
hasheader = any(isnan(str2double(parts)) & ~ismember(lower(parts), {'', 'n/a', 'nan'}));
if hasheader, cols = parts; else, frewind(fid); end
if isempty(cols), msg = 'physio file has no column names (no header line and no .json file)'; return, end

k = find(strcmpi(cols, trigger_column), 1);
if isempty(k), k = find(~cellfun(@isempty, regexpi(cols, trigger_column, 'once')), 1); end
if isempty(k), msg = sprintf('no physio column matches "%s" (columns: %s)', trigger_column, qc_list(cols, 12)); return, end
if ~(fs > 0), msg = 'sampling rate of the physio file is unknown (no SamplingFrequency in a .json file, no physio_fs)'; return, end

fmt = repmat({'%*s'}, 1, numel(cols));  fmt{k} = '%f';
C = textscan(fid, strjoin(fmt, ''), 'Delimiter', dl, 'TreatAsEmpty', {'n/a', 'NaN'}, 'EmptyValue', NaN);
x = C{1};
end

function tidy(fid, d)
% close first: an open file cannot be deleted on Windows
if fid > 0, fclose(fid); end
if ~isempty(d), rmdir(d, 's'); end
end
