function s = qc_list(x, maxn)
% 'a, b, c and 4 more'
if nargin < 2, maxn = 4; end
x = string(x);  x = x(:)';
s = strjoin(x(1:min(end, maxn)), ', ');
if numel(x) > maxn, s = s + sprintf(' and %d more', numel(x) - maxn); end
s = char(s);
end
