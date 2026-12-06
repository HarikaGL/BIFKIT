function out = run_bifkit(sets)
%RUN_BIFKIT  MAPK benchmark, step 2: BIFKIT on the 300 parameter sets of gen_exact.m.
%   run_bifkit              all sets (after gen_exact)
%   run_bifkit([242 280])   only these sets
%   Reads matlab/data/benchmarks/mapk/P.txt and writes mapk_bifkit_results.json there (with set numbers:
%   mapk_bifkit_sub.json). The file has the same fields as the one written by run_bifkit.py: idx, cls
%   (class 1 to 9, -1 for an error), LP (fold positions in ATOT), LPt (main or detached for every fold),
%   BP (branch points), t (seconds), nb (number of branches), ex (exhaustive check done), roots and onbr
%   (steady states found by homotopy, and how many of them lie on a traced branch).
%   The Command Window output is saved in matlab/logs/benchmarks/mapk/. Next step: compare.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('benchmarks', 'mapk', 'log', 'run_bifkit');
names = {'ATOT','KTOT','PTOT','k1','k11','k2','k3','k33','k4','k5','k55','k6','k7','k77','k8'};
% model [BIFKIT]
model = bk_model_from_text({
    'A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)'
    'K = KTOT - (x3 + x4)'
    'P = PTOT - (x5 + x6)'
    'v1 = k1*A*K - k11*x3'
    'v2 = k2*x3'
    'v3 = k3*x1*K - k33*x4'
    'v4 = k4*x4'
    'v5 = k5*x2*P - k55*x5'
    'v6 = k6*x5'
    'v7 = k7*x1*P - k77*x6'
    'v8 = k8*x6'
    'x1'' = v2 - v3 + v6 - v7'
    'x2'' = v4 - v5'
    'x3'' = v1 - v2'
    'x4'' = v3 - v4'
    'x5'' = v5 - v6'
    'x6'' = v7 - v8'
    'par ATOT=0.1, KTOT=100, PTOT=100, k1=0.02, k11=1, k2=0.01, k3=0.0024, k33=1, k4=0.21, k5=0.198, k55=1, k6=0.01, k7=0.0024, k77=1, k8=0.2'
    'init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0'}, 'name', 'MAPK');
LO = 1e-2; HI = 1e4;
P = dlmread(bk_file(EX, 'data', 'P.txt'));
if nargin < 1 || isempty(sets), sets = 1:size(P, 1); sub = false; else, sub = true; end
n = numel(sets);
R = cell(1, n);
t1 = tic;
parfor q = 1:n                                             % one diagram per parameter set
    R{q} = one_set(model, names, P(sets(q), :), sets(q), LO, HI);
end
out = [R{:}];
tt = [out.t];
nw = 0;
try, if exist('gcp', 'file'), pp = gcp('nocreate'); if ~isempty(pp), nw = pp.NumWorkers; end, end, catch, end
bkx_runlog('add', toc(t1), sum(tt), nw);
if sub, f = 'mapk_bifkit_sub.json'; else, f = 'mapk_bifkit_results.json'; end
fid = fopen(bk_file(EX, 'data', f), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
fprintf('done %.2f s/sample, %d errors; results in %s\n', mean(tt), sum([out.cls] == -1), bk_file(EX, 'data', f));
bk_runreport(EX.run);
end

function o = one_set(model, names, p, idx, LO, HI)
% diagram and class of one parameter set (the same rules as classify() in run_bifkit.py)
o = struct('idx', idx, 'cls', -1, 'LP', {{}}, 'LPt', {{}}, 'BP', {{}}, 't', 0, 'nb', 0, 'ex', false, 'roots', 0, 'onbr', 0, 'err', '');
o.LP = []; o.LPt = {}; o.BP = [];
t = tic;
try
    pars = struct();
    for k = 2:numel(names), pars.(names{k}) = p(k); end
    % bifurcation diagram [BIFKIT]
    r = bk_bifurcation(model, 'ATOT', [LO HI], 'parameters', pars, 'constraints', {'A', 'K', 'P'}, 'verbose', false);
    [o.cls, o.LP, o.LPt, o.BP] = classify_diagram(r, LO, HI);
    o.nb = numel(r.branches); o.ex = logical(r.exhaustive);
    if ~isempty(r.root_check), o.roots = sum(r.root_check(:, 2)); o.onbr = sum(r.root_check(:, 3)); end
catch err
    o.err = err.message;
end
o.t = toc(t);
end

function [c, lp, lpt, bp] = classify_diagram(r, LO, HI)
% class 1 to 9 of the benchmark from the folds and branch points of the diagram; x2 is the output
nb = numel(r.branches); lo_reach = false(1, nb);
for k = 1:nb
    b = r.branches(k); ph = logical(b.physical(:));
    lo_reach(k) = any(ph) && min(b.lam(ph)) <= 2 * LO;      % the branch reaches the low end of the range
end
LP = zeros(0, 2); LPmain = false(0, 1); BP = zeros(0, 2);
for e = r.events
    if e.lam < LO || e.lam > HI || ~bkx_physical(r.sys, e.x', e.lam), continue; end
    if strcmp(e.kind, 'LP')
        vert = false;                                       % the tip of a pitchfork is not a separate fold
        for b = r.events
            if strcmp(b.kind, 'BP') && abs(b.lam - e.lam) < 1e-4 * e.lam && bkx_same_state(b.x, e.x), vert = true; end
        end
        if vert, continue; end
        LP(end+1, :) = [e.lam, e.x(2)]; LPmain(end+1, 1) = lo_reach(e.branch); %#ok<AGROW>
    elseif strcmp(e.kind, 'BP')
        BP(end+1, :) = [e.lam, e.x(2)]; %#ok<AGROW>
    end
end
[~, ord] = sortrows(LP); LP = LP(ord, :); LPmain = LPmain(ord);
lpm = LP(LPmain, :); nd = sum(~LPmain);
if ~isempty(BP) && ~isempty(LP)
    if mean(LP(:, 2)) > mean(BP(:, 2)), c = 4; else, c = 5; end
elseif ~isempty(BP)
    c = 3;
elseif size(lpm, 1) >= 2
    if lpm(1, 2) > lpm(2, 2), c = 1; else, c = 2; end
elseif nd > 0 && isempty(lpm)
    c = 7;
elseif ~isempty(LP)
    c = 9;
else
    c = 8;
    for k = 1:nb
        if ~lo_reach(k), continue; end
        b = r.branches(k);
        sel = logical(b.physical(:)) & b.lam(:) >= LO & b.lam(:) <= HI;
        a = b.lam(sel); x2 = b.x(sel, 2);
        [~, oo] = sort(a); x2 = x2(oo); d = diff(x2); d = d(abs(d) > 1e-9 * max(abs(x2)));
        nmax = sum(d(1:end-1) > 0 & d(2:end) < 0);          % one interior maximum: biphasic response
        if nmax == 1, c = 6; else, c = 8; end
        break
    end
end
lp = LP(:, 1)'; bp = sort(BP(:, 1))';
lpt = cell(1, numel(LPmain));
for k = 1:numel(LPmain), if LPmain(k), lpt{k} = 'main'; else, lpt{k} = 'detached'; end, end
end
