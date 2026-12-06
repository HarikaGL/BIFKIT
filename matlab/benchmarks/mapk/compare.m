function S = compare(file)
%COMPARE  MAPK benchmark, step 3: BIFKIT (run_bifkit) against the exact labels (gen_exact).
%   compare                 uses mapk_bifkit_results.json
%   compare('file.json')    another result file of run_bifkit (in matlab/data/benchmarks/mapk/, or a full path)
%   Prints the class agreement per group of sets, how many sets have the same folds (same number, ATOT
%   equal to 1e-4), how many detached branches were found, the table exact class -> BIFKIT class and the
%   sets that differ. Returns these numbers in a struct. The same comparison as compare.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('benchmarks', 'mapk', 'log', 'compare');
if nargin < 1 || isempty(file), file = 'mapk_bifkit_results.json'; end
if isempty(fileparts(file)), file = bk_file(EX, 'data', file); end
cname = {'LP_ONLY_S-shaped', 'LP_ONLY_Z-shaped', 'BP_ONLY', 'LP_BP_LPgreaterBP', 'LP_BP_LPlessBP', 'NO_SING_biphasic', ...
         'LP_DETACHED', 'NO_SING_monotone', 'OTHER', 'ERROR'};       % classes 1 to 9; ERROR for class -1
% exact labels, written by gen_exact.m: idx,set,class,label,n_LP,LP_ATOT,LP_type,n_BP,BP_ATOT,has_detached,max_ss,bistable [BIFKIT]
fid = fopen(bk_file(EX, 'data', 'exact.csv'), 'r'); fgetl(fid);
ex = struct('idx', {}, 'set', {}, 'cls', {}, 'LP', {}, 'det', {});
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    c = strsplit(ln, ',', 'CollapseDelimiters', false);
    if numel(c) < 12, continue; end
    lp = sort(str2double(strsplit(c{6}, ';'))); lp = lp(isfinite(lp));
    ex(end+1) = struct('idx', str2double(c{1}), 'set', c{2}, 'cls', str2double(c{3}), 'LP', lp, 'det', strcmp(c{10}, '1')); %#ok<AGROW>
end
fclose(fid);
B = jsondecode(fileread(file));                              % results of run_bifkit
if ~iscell(B), B = num2cell(B); end
bidx = cellfun(@(b) b.idx, B);
groups = unique({ex.set}, 'stable');
agree = zeros(1, numel(groups)); tot = agree;
conf = zeros(10, 10); lp_ok = 0; det_ok = 0; det_n = 0; bad = {}; tsum = 0;
for i = 1:numel(ex)
    e = ex(i); b = B{find(bidx == e.idx, 1)};
    g = find(strcmp(groups, e.set));
    cb = b.cls; if cb < 1, cb = 10; end
    tot(g) = tot(g) + 1; agree(g) = agree(g) + (e.cls == cb);
    conf(e.cls, cb) = conf(e.cls, cb) + 1;
    le = e.LP(e.LP >= 1e-2 & e.LP <= 1e4);
    lb = sort(double(b.LP(:)'));
    same = numel(le) == numel(lb) && all(abs(le - lb) <= 1e-4 * max(le, 1));
    if same, lp_ok = lp_ok + 1; else, bad{end+1} = sprintf('  set %d (%s): exact %s [%s], BIFKIT %s [%s]', e.idx, e.set, cname{e.cls}, num2str(le, '%.8g '), cname{cb}, num2str(lb, '%.8g ')); end %#ok<AGROW>
    if e.det
        det_n = det_n + 1;
        t = b.LPt; if ischar(t), t = {t}; end
        det_ok = det_ok + any(strcmp(t, 'detached'));
    end
    tsum = tsum + b.t;
end
fprintf('class agreement:');
for g = 1:numel(groups), fprintf('  %s %d/%d', groups{g}, agree(g), tot(g)); end
fprintf('   total %d / %d\n', sum(agree), sum(tot));
fprintf('fold positions identical (count and ATOT to 1e-4): %d / %d\n', lp_ok, numel(ex));
fprintf('detached branches found: %d / %d\n', det_ok, det_n);
fprintf('table (exact -> BIFKIT):\n');
for a = 1:10
    for c = 1:10
        if conf(a, c), fprintf('  %-20s -> %-20s %d\n', cname{a}, cname{c}, conf(a, c)); end
    end
end
fprintf('sets with different folds:\n');
for k = 1:min(30, numel(bad)), fprintf('%s\n', bad{k}); end
fprintf('mean time %.2f s per set\n', tsum / max(numel(ex), 1));
S = struct('class_agree', sum(agree), 'n', sum(tot), 'folds_same', lp_ok, 'detached_found', det_ok, 'detached', det_n);
bk_runreport(EX.run);
end
