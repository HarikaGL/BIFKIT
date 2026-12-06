function out = bk_windows(res, physical_only, min_count)
%BK_WINDOWS  Parameter intervals where >= min_count stable steady states coexist: rows [lo hi k].
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, physical_only = true; end
if nargin < 3, min_count = 2; end
lo = res.lam_range(1); hi = res.lam_range(2);
marks = zeros(0, 2);
for b = res.branches
    ok = b.stable; if physical_only, ok = ok & b.physical; end
    for i = 1:numel(b.lam) - 1
        if ok(i) && ok(i+1)
            a = min(b.lam(i), b.lam(i+1)); c = max(b.lam(i), b.lam(i+1));
            if c > a, marks = [marks; a, 1; c, -1]; end %#ok<AGROW>
        end
    end
end
out = zeros(0, 3);
if isempty(marks), return; end
[~, ord] = sort(marks(:, 1)); marks = marks(ord, :);
tol = 1e-6 * (hi - lo);
cnt = 0; pieces = zeros(0, 3);
for k = 1:size(marks, 1)
    cnt = cnt + marks(k, 2);
    if k < size(marks, 1), v2 = marks(k+1, 1); else, v2 = inf; end
    a = max(marks(k, 1), lo); c = min(v2, hi);
    if c - a > tol, pieces(end+1, :) = [a, c, cnt]; end %#ok<AGROW>
end
for r = 1:size(pieces, 1)
    a = pieces(r, 1); c = pieces(r, 2); k = pieces(r, 3);
    if k < min_count, continue; end
    if a - lo <= tol, a = lo; end
    if hi - c <= tol, c = hi; end
    if ~isempty(out) && abs(out(end, 2) - a) <= tol
        out(end, :) = [out(end, 1), c, max(out(end, 3), k)];
    else
        out(end+1, :) = [a, c, k]; %#ok<AGROW>
    end
end
end
