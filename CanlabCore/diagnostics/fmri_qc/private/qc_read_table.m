function T = qc_read_table(f)
% Read a .tsv or .csv file as a table of strings, keeping its column names.
%
% Every cell is read as text, so an unexpected value cannot turn a column into NaN without notice.
% Rows shorter than the header (trailing tabs dropped) are padded with "".

f = char(f);
[~, ~, ext] = fileparts(f);

if strcmpi(ext, '.csv')
    o = detectImportOptions(f, 'FileType', 'text', 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    o.VariableNamesLine = 1;  o.DataLines = [2 Inf];
    o = setvartype(o, 'string');
    T = readtable(f, o);
    for v = T.Properties.VariableNames, x = strtrim(T.(v{1}));  x(ismissing(x)) = "";  T.(v{1}) = x; end
    return
end

L = splitlines(string(fileread(f)));
L = L(strlength(strtrim(L)) > 0);
if isempty(L), T = table(); return, end

vn = strip(split(L(1), sprintf('\t')));
vn = erase(vn(:)', char(65279));
bad = strlength(vn) == 0;
vn(bad) = "Var" + find(bad);
vn = matlab.lang.makeUniqueStrings(vn);

C = strings(numel(L) - 1, numel(vn));
for i = 2:numel(L)
    x = split(L(i), sprintf('\t'));
    n = min(numel(x), numel(vn));
    C(i - 1, 1:n) = strtrim(x(1:n));
end
T = array2table(C, 'VariableNames', cellstr(vn));
end
