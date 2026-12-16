function x = qc_str(T, names)
% Text of the first of the named columns that exists in T ([] if none does). Missing markers become "".
x = [];
names = string(names);
for k = 1:numel(names)
    j = find(strcmpi(T.Properties.VariableNames, names(k)), 1);
    if isempty(j), continue, end
    x = strtrim(string(T.(T.Properties.VariableNames{j})));
    x = x(:);
    x(ismissing(x) | ismember(lower(x), ["n/a", "nan", "na"])) = "";
    return
end
end
