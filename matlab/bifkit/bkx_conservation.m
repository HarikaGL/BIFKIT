function C = bkx_conservation(num, typ, lam_range, tries)
%BKX_CONSERVATION  Linear conservation laws: rows c with c . f(x, lam) = 0 for all x, lam
%   (left null space of [J f] sampled at random states).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, tries = 8; end
n = num.n; cols = [];
for t = 1:tries
    x = abs(typ(:)) .* exp(-1.5 + 3 * rand(n, 1));
    if isempty(lam_range), lam = 0.1 + 1.9 * rand; else, lam = lam_range(1) + diff(lam_range) * rand; end
    Jv = bk_J(num, x, lam); fv = bk_f(num, x, lam);
    if all(isfinite(Jv(:))) && all(isfinite(fv))
        cols = [cols, Jv, fv]; %#ok<AGROW>
    end
end
if isempty(cols), C = zeros(0, n); return; end
sc = max(max(abs(cols), [], 2), 1e-300);
[U, S, ~] = svd(cols ./ repmat(sc, 1, size(cols, 2)));
s = diag(S(:, 1:min(size(S))));       % (for a one-variable model S is 1 x m: diag(S) would be m x m)
tol = 1e-9 * max([s; 1]);
rank = sum(s > tol);
C = (U(:, rank+1:end) ./ repmat(sc, 1, n - rank))';
if ~isempty(C), C = bkx_rref(C); end
end
