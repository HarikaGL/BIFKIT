function [X, U, info] = bk_lhs(n, ranges, varargin)
%BK_LHS  Latin hypercube sample of n points in d dimensions (no toolbox needed).
%   [X, U, info] = bk_lhs(n, ranges, 'log', logmask, 'integer', intmask, 'seed', 0, ...
%                         'criterion', 'maximin', 'iterations', 20)
%   ranges     d x 2 [lo hi] per parameter (physical units)
%   log        1 x d logical: sample uniformly in log10 (needs lo, hi > 0)
%   integer    1 x d logical: integer parameter (e.g. a Hill coefficient); the stratified value is
%              mapped to the integers lo..hi, each integer receiving n/(hi-lo+1) points (+-1)
%   seed       integer; the design depends only on (n, ranges, masks, seed, criterion,
%              iterations) and is the same in MATLAB and Python (bkx_detrand)
%   criterion  'maximin': out of 'iterations' candidate designs keep the one with the largest
%              minimum distance between points on the unit cube (better space filling);
%              'none': the first candidate
%   Algorithm (McKay et al. 1979): for column j, U(:,j) = (pi_j - v_j)/n, with pi_j a random
%   permutation of 1..n and v_j ~ U(0,1), so every column has exactly one point in each of the n
%   equal-probability strata [(k-1)/n, k/n). U is mapped to [lo, hi] linearly or in log10.
%   info: struct with fields min_distance (maximin score of the chosen design), iteration (which
%   candidate was chosen), seed.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
d = size(ranges, 1);
o = bkx_opts(struct('log', false(1, d), 'integer', false(1, d), 'seed', 0, 'criterion', 'maximin', ...
                    'iterations', 20), varargin{:});
lg = logical(o.log(:)'); if isscalar(lg), lg = repmat(lg, 1, d); end
ig = logical(o.integer(:)'); if isscalar(ig), ig = repmat(ig, 1, d); end
if numel(lg) ~= d || numel(ig) ~= d, error('bifkit:lhs', 'log and integer masks need %d entries', d); end
if any(ranges(:, 2) < ranges(:, 1)), error('bifkit:lhs', 'every range needs lo <= hi'); end
iters = 1; if strcmpi(o.criterion, 'maximin') && n > 1, iters = max(1, round(o.iterations)); end
best = -inf; U = []; ibest = 1;
for it = 1:iters
    R = bkx_detrand(o.seed, n, (it - 1) * 2 * d + (1:2 * d));   % 2 streams per column
    Uc = zeros(n, d);
    for j = 1:d
        [~, perm] = sort(R(:, j));                   % random permutation of 1..n
        Uc(:, j) = (perm - R(:, d + j)) / n;         % one point in each stratum
    end
    score = 0;
    if iters > 1
        if n <= 2000
            sq = sum(Uc.^2, 2);
            D = sqrt(max(bsxfun(@plus, sq, sq') - 2 * (Uc * Uc'), 0));
            D(1:n+1:end) = inf; score = min(D(:));
        end                                          % larger designs: plain LHS (already stratified)
    end
    if isempty(U) || score > best, best = score; U = Uc; ibest = it; end
end
X = zeros(n, d);
for j = 1:d
    lo = ranges(j, 1); hi = ranges(j, 2);
    if ig(j)
        X(:, j) = min(hi, max(lo, floor(round(lo) + U(:, j) * (round(hi) - round(lo) + 1))));
    elseif lg(j)
        if lo <= 0 || hi <= 0, error('bifkit:lhs', 'log sampling needs positive bounds (parameter %d)', j); end
        X(:, j) = 10 .^ (log10(lo) + U(:, j) * (log10(hi) - log10(lo)));
    else
        X(:, j) = lo + U(:, j) * (hi - lo);
    end
end
info = struct('min_distance', best, 'iteration', ibest, 'seed', o.seed);
end
