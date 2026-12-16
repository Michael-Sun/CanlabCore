function F = qc_finding(check, severity, issue, message, suggestion, run_index)
% One-row table describing a QC finding. With no inputs, an empty table with the same columns.
%
% severity is 'fault' (something is wrong) or 'warning' (look at it, may be intended).
% issue is a short fixed code that can be searched and tested; message is for people.

if nargin == 0
    F = table('Size', [0 6], 'VariableTypes', {'string', 'string', 'string', 'string', 'string', 'double'}, ...
        'VariableNames', {'check', 'severity', 'issue', 'message', 'suggestion', 'run_index'});
    return
end
if nargin < 6, run_index = NaN; end

F = table(string(check), string(severity), string(issue), string(message), string(suggestion), run_index, ...
    'VariableNames', {'check', 'severity', 'issue', 'message', 'suggestion', 'run_index'});
end
