function v = bkx_interp_branch(lam, y, q)
%BKX_INTERP_BRANCH  Linear interpolation of y along a continuation branch at parameter values q.
%   Unlike interp1, lam may be non-monotone (folds of cycles) or contain repeated values; the first
%   branch segment that brackets each q is used. NaN where no segment brackets q or the branch
%   has fewer than two points (MATLAB's interp1 errors in those cases).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
lam = lam(:); y = y(:); v = NaN(size(q));
if numel(lam) < 2, return; end
for i = 1:numel(q)
    k = find((lam(1:end-1) - q(i)) .* (lam(2:end) - q(i)) <= 0 & lam(1:end-1) ~= lam(2:end), 1);
    if isempty(k), continue; end
    w = (q(i) - lam(k)) / (lam(k+1) - lam(k));
    v(i) = (1 - w) * y(k) + w * y(k+1);
end
end
