function L = classify_branches(LP, BP, S_exact, cfg)
%CLASSIFY_BRANCHES  Bifurcation class from fold (LP) and branch-point (BP) lists.
%   Used twice with the same rules, so the two labellings are directly comparable:
%     - with folds/BPs from the exact steady-state structure (ss_structure)
%     - with LP/BP points found by MATCONT on the seeded branches
%
%   LP, BP : struct arrays with fields ATOT, x2 (free doubly-phosphorylated substrate,
%            state 2, as in the original script) and branch type
%            ('main','detached','sym','offsym'). Only points inside the ATOT window.
%   S_exact: output of ss_structure (used for the biphasic test on the main branch).
%
%   Classes (the original 7 keep their numbers; 7 is split into 7-9):
%     1 LP_ONLY_S-shaped       two folds on the main branch, S orientation (original rule)
%     2 LP_ONLY_Z-shaped       two folds on the main branch, Z orientation
%     3 BP_ONLY                branch point, no fold
%     4 LP_BP_LPgreaterBP      branch point and folds, mean x2(LP) > mean x2(BP)
%     5 LP_BP_LPlessBP         branch point and folds, mean x2(LP) < mean x2(BP)
%     6 NO_SING_biphasic       no singular point, x2 along the main branch has one maximum
%     7 LP_DETACHED            NEW: single fold on a detached branch; bistable for all
%                              ATOT above that fold (window permitting); main branch monotone
%     8 NO_SING_monotone       no singular point, not biphasic
%     9 OTHER                  anything else (e.g. a fold pair split by the window edge)
%   L.class_old7 maps 7, 8 and 9 back to the original class 7 for backward comparison.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

names = {'LP_ONLY_S-shaped','LP_ONLY_Z-shaped','BP_ONLY','LP_BP_LPgreaterBP', ...
         'LP_BP_LPlessBP','NO_SING_biphasic','LP_DETACHED','NO_SING_monotone','OTHER'};
if nargin < 4, cfg = struct(); end

isMain = @(t) any(strcmp(t, {'main','sym'}));
nLP = numel(LP); nBP = numel(BP);
lpMain = LP(arrayfun(@(p) isMain(p.type), LP));
lpDet  = LP(arrayfun(@(p) strcmp(p.type,'detached'), LP));

L = struct();
L.n_LP = nLP; L.n_BP = nBP; L.n_LP_main = numel(lpMain); L.n_LP_detached = numel(lpDet);

if nBP > 0 && nLP > 0
    if mean([LP.x2]) > mean([BP.x2]), c = 4; else, c = 5; end
elseif nBP > 0
    c = 3;
elseif numel(lpMain) >= 2
    [~, o] = sort([lpMain.ATOT]);
    x2s = [lpMain(o).x2];
    if x2s(1) > x2s(2), c = 1; else, c = 2; end
elseif numel(lpDet) >= 1 && isempty(lpMain)
    c = 7;
elseif nLP > 0
    c = 9;
else
    if is_biphasic(S_exact), c = 6; else, c = 8; end
end
L.class = c;
L.label = names{c};
L.class_old7 = min(c, 7);
L.names = names;
end

function tf = is_biphasic(S)
% one interior maximum of x2 along the main branch, ordered by ATOT, inside the window
tf = false;
if isempty(S) || ~isfield(S,'branch'), return; end
for i = 1:numel(S.branch)
    b = S.branch(i);
    if ~any(strcmp(b.type, {'main','sym'})), continue; end
    in = b.ATOT >= S.opts.ATOT_min & b.ATOT <= S.opts.ATOT_max;
    a = b.ATOT(in); x2 = b.X(2,in);
    if numel(a) < 5, return; end
    [~, o] = sort(a); x2 = x2(o);
    d = diff(x2);
    tol = 1e-9*max(abs(x2));
    d(abs(d) <= tol) = 0;
    d = d(d ~= 0);
    nmax = sum(d(1:end-1) > 0 & d(2:end) < 0);
    tf = (nmax == 1);
    return
end
end
