%RESULTS_TABLE  Results table for the comparison of MATLAB and Python: the same 19 examples are run in
%   both languages (Python: python/tests/results_table.py) and each prints and saves the same table.
%   Run:  results_table      (writes matlab/data/tests/results_table/results_table.csv)
%   Compare (in python/):  python tests/compare_results_tables.py
%   Columns: example, number of branches, classification label (bk_classify), counted events
%   (type@parameter value, sorted by value) and shape label (bk_shapes).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', 'bifkit'));                    % the BIFKIT functions (matlab/bifkit)
EX = bk_example('tests', 'results_table');
addpath(fullfile(here, '..', 'examples', 'detached'));      % detached_examples (D01-D16, same text as Python)

% tutorial examples B1, B2 and C1 (same model text as tutorial/step01, step02 and step03)
C = struct('id', {}, 'text', {}, 'par', {}, 'range', {}, 'var', {}, 'positive', {}, 'opts', {});
C(end+1) = struct('id', 'B1_switch', 'text', {{'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4)', 'y'' = x - y', ...
    'par a0=0.05, d1=1, b1=1.5, s=0.2', 'init x=0.1, y=0.1'}}, 'par', 's', 'range', [0 1], 'var', 'x', 'positive', true, 'opts', {{}});
C(end+1) = struct('id', 'B2_pitchfork', 'text', {{'x'' = mu*x - x^3', 'y'' = -y + x^2', 'par mu=0.5', 'init x=0, y=0'}}, ...
    'par', 'mu', 'range', [-1 1], 'var', 'y', 'positive', false, 'opts', {{}});
C(end+1) = struct('id', 'C1_brusselator', 'text', {{'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}}, ...
    'par', 'b', 'range', [0.5 3.5], 'var', 'y', 'positive', true, 'opts', {{}});
E = detached_examples();
for k = 1:numel(E)
    C(end+1) = struct('id', E(k).id, 'text', {E(k).text}, 'par', E(k).par, 'range', E(k).range, ...
        'var', E(k).var, 'positive', E(k).positive, 'opts', {E(k).opts}); %#ok<SAGROW>
end

out = bk_file(EX, 'data', 'results_table.csv');
fid = fopen(out, 'w');
fprintf(fid, 'example,branches,label,events,shape_label\n');
for k = 1:numel(C)
    c = C(k);
    model = bk_model_from_text(c.text, 'name', c.id);
    res = bk_bifurcation(model, c.par, c.range, 'positive', c.positive, c.opts{:});
    cl = bk_classify(res, {}, c.var);
    lam = [cl.events.lam]; typ = {cl.events.type};
    [~, order] = sort_events(lam, typ);                       % by value, then type (as Python)
    parts = cell(1, numel(lam));
    for j = 1:numel(lam), parts{j} = sprintf('%s@%.6g', typ{order(j)}, lam(order(j))); end
    evs = strjoin(parts, '; ');
    fprintf('%-16s branches %2d | %-24s | %s\n', c.id, numel(res.branches), cl.label, evs);
    fprintf('%-16s shape: %s\n', '', cl.shape_label);
    fprintf(fid, '%s,%d,%s,"%s","%s"\n', c.id, numel(res.branches), cl.label, evs, cl.shape_label);
end
fclose(fid);
fprintf('\nsaved %s\n', out);
bk_runreport('results_table');

function [s, order] = sort_events(lam, typ)
% order by value, then by type name (as Python's sorted((lam, type)))
n = numel(lam); order = 1:n;
for a = 2:n
    b = a;
    while b > 1 && (lam(order(b)) < lam(order(b-1)) || (lam(order(b)) == lam(order(b-1)) && ...
            issorted_pair(typ{order(b)}, typ{order(b-1)})))
        order([b-1 b]) = order([b b-1]); b = b - 1;
    end
end
s = lam(order);
end

function tf = issorted_pair(t1, t2)
% true if t1 comes before t2 in character order
tf = ~strcmp(t1, t2) && isequal(sort({t1, t2}), {t1, t2});
end
