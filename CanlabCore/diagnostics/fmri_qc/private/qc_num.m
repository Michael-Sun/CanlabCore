function x = qc_num(T, names)
% Numeric values of the first of the named columns that exists in T ([] if none does).
x = [];
names = string(names);
for k = 1:numel(names)
    j = find(strcmpi(T.Properties.VariableNames, names(k)), 1);
    if isempty(j), continue, end
    v = T.(T.Properties.VariableNames{j});
    if isnumeric(v), x = double(v(:)); else, x = str2double(string(v(:))); end
    return
end
end
