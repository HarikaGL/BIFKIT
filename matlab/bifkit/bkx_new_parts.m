function parts = bkx_new_parts(U, kept)
%BKX_NEW_PARTS  Index ranges of the parts of a traced curve that do not run along a branch traced
%   before (used by bk_bifurcation; as _new_parts in bifkit.py).
%   parts = bkx_new_parts(U, kept)
%   U: points x coordinates of the trace, in the continuation coordinates; kept: cell array of the
%   point arrays of the branches kept so far; parts: r x 2, first and last index of each part.
%   A trace that starts on a new curve can run onto a curve that is already traced (the two meet at a
%   branch point) and follow it; that part would be a second copy of the same steady states. A point
%   lies on an earlier branch when its distance to one of the segments of that branch is below a tenth
%   of the length of the segment. Only three or more such points in a row count (two curves that merely
%   cross share at most a point or two), and fewer than three new points between two such parts are
%   not kept. At each end of a removed part its first point is kept, so that the new part stays joined
%   to the earlier branch. parts = [1 n] when nothing runs along an earlier branch.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
n = size(U, 1);
parts = [1 n];
if isempty(kept) || n < 3, return; end
dup = false(n, 1);
for q = 1:numel(kept)
    Q = kept{q};
    if size(Q, 1) < 2, continue; end
    A = Q(1:end-1, :); D = Q(2:end, :) - A; len2 = sum(D .* D, 2);
    for i = 1:n
        if dup(i), continue; end
        W = U(i, :) - A;                                   % segments x coordinates
        t = min(max(sum(W .* D, 2) ./ max(len2, 1e-300), 0), 1);
        d2 = sum((W - t .* D) .^ 2, 2);
        if any(d2 <= 0.01 * len2 + 1e-16), dup(i) = true; end
    end
end
if ~any(dup), return; end
r = runs_of(~dup);                                         % fewer than three new points between two doubled parts
for q = 1:size(r, 1)
    if r(q, 2) - r(q, 1) + 1 < 3 && r(q, 1) > 1 && r(q, 2) < n, dup(r(q, 1):r(q, 2)) = true; end
end
r = runs_of(dup);                                          % fewer than three doubled points: the curves only cross
for q = 1:size(r, 1)
    if r(q, 2) - r(q, 1) + 1 < 3, dup(r(q, 1):r(q, 2)) = false; end
end
if ~any(dup), return; end
r = runs_of(~dup); parts = zeros(0, 2);
for q = 1:size(r, 1)
    if r(q, 2) - r(q, 1) + 1 < 3, continue; end
    parts(end+1, :) = [max(r(q, 1) - 1, 1), min(r(q, 2) + 1, n)]; %#ok<AGROW>   % with the first point of each neighbouring doubled part
end
end

function r = runs_of(mask)
% first and last index of every run of true values
mask = mask(:)'; d = diff([false, mask, false]);
r = [find(d == 1)', find(d == -1)' - 1];
end
