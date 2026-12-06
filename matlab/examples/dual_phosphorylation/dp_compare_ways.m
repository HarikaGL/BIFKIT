function v = dp_compare_ways(key, r1, r2, hi, seconds)
%DP_COMPARE_WAYS  Compare a diagram computed in two ways (used by dual_phosphorylation.m with verify = true).
%   r1: result of bk_bifurcation with 'exhaustive', false (way 1: the steady-state curves are followed
%       from many starting points);
%   r2: result with 'exhaustive', true (way 2: in addition all steady states are found by homotopy at 12
%       values of the parameter and each is looked for on the traced curves).
%   The two are the same when they have the same number of branches with physical states in the range
%   and the same physical bifurcation points (kind, and value to 1e-4 relative).
%   v: struct with key, same, n1, n2, e1, e2 (text), values, found, on (homotopy search), seconds.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
[n1, k1, l1] = physical_part(r1, hi);
[n2, k2, l2] = physical_part(r2, hi);
same = n1 == n2 && numel(l1) == numel(l2) && isequal(k1, k2) && all(abs(l1 - l2) <= 1e-4 * max(1, abs(l1)));
rc = r2.root_check;                         % per value of the parameter: [value, steady states found, of these on the traced curves]
v = struct('key', key, 'same', same, 'n1', n1, 'n2', n2, 'e1', event_text(k1, l1), 'e2', event_text(k2, l2), ...
           'values', size(rc, 1), 'found', sum(rc(:, 2)), 'on', sum(rc(:, 3)), 'seconds', seconds);
end

function [nb, kinds, lams] = physical_part(r, hi)
% number of branches with physical states in the range, and the physical bifurcation points in it
nb = 0;
for b = r.branches
    if any(b.physical(:) & b.lam(:) <= hi), nb = nb + 1; end
end
kinds = {}; lams = [];
for e = r.events
    if e.lam <= hi && bkx_physical(r.sys, e.x', e.lam), kinds{end+1} = e.kind; lams(end+1) = e.lam; end %#ok<AGROW>   [BIFKIT]
end
[~, ord] = sortrows([kinds(:), num2cell(lams(:))]);       % by kind, then by value
kinds = kinds(ord); lams = lams(ord);
end

function s = event_text(kinds, lams)
if isempty(lams), s = 'none'; return, end
c = cell(1, numel(lams));
for i = 1:numel(lams), c{i} = sprintf('%s %.6g', kinds{i}, lams(i)); end
s = strjoin(c, ', ');
end
