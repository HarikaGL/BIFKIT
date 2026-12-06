%% The ten bifurcation diagrams of the autophagy models (Tutorials, Section G2), in parallel
% MATLAB counterpart of python/examples/autophagy/run_autophagy_diagrams.py: same models, ranges and
% options. Each diagram is computed in a parfor loop; figures run_autophagy_diagrams_<case>.png and the gallery
% run_autophagy_diagrams_gallery.png are written to matlab/figures/autophagy/run_autophagy_diagrams/.
% Expected values: see the Python script header.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('autophagy', 'run_autophagy_diagrams');
% name, model key, parameter, range, plotted variable, n_grid, extra parameter values [BIFKIT]
C = {'A', 'A', 'stress', [0.01 10], 'DEATH', 12, struct();
     'B', 'B', 'stress', [0.01 20], 'AUEX', 12, struct();
     'C', 'C', 'stress', [-0.4 30], 'AUTA', 30, struct();
     'C_TG025', 'C', 'stress', [-0.4 30], 'AUTA', 30, struct('TG', 0.25);
     'D', 'D', 'stress', [-0.5 3], 'Casp', 12, struct();
     'E', 'E', 'stress', [0.01 1000], 'BH3', 12, struct();
     'F', 'F', 'stress', [0.001 100], 'ULK1', 12, struct();
     'H1', 'H1', 'stress', [0.001 100], 'ULK1', 12, struct();
     'H2_mTORT', 'H2', 'mTORT', [0.01 1], 'ULK1', 30, struct('stress', 0);
     'H3_mTORT', 'H3', 'mTORT', [0.01 1], 'ATG', 30, struct('stress', 0)};
n = size(C, 1); RES = cell(n, 1); TT = zeros(n, 1); t0 = tic;
parfor k = 1:n
    t = tic;
    ck = C(k, :);                                   % one row of the case table (a sliced variable)
    [model, cons] = bk_autophagy_model(ck{2});
    lo = ck{4}(1); hi = ck{4}(2);
    RES{k} = bk_bifurcation(model, ck{3}, ck{4}, 'constraints', cons, 'parameters', ck{7}, ...
                            'log_parameter', lo > 0 && hi / lo > 100, 'n_grid', ck{6});
    TT(k) = toc(t);
end
nw = 0; try, p = gcp('nocreate'); if ~isempty(p), nw = p.NumWorkers; end, catch, end
bkx_runlog('add', toc(t0), sum(TT), nw);
files = cell(n, 1);
for k = 1:n
    res = RES{k}; lo = C{k, 4}(1); hi = C{k, 4}(2);
    ev = res.events(ismember({res.events.kind}, {'LP', 'HB'}));
    ev = ev([ev.lam] >= lo & [ev.lam] <= hi);
    ev = ev(logical(arrayfun(@(e) bkx_physical(res.sys, e.x(:), e.lam), ev)));
    [~, order] = sortrows([double(strcmp({ev.kind}, 'LP'))', round([ev.lam]', 4)]); ev = ev(order);
    [~, lab] = bk_shapes(res, C{k, 5});
    fprintf('%-9s %6.1f s  %s  |  %s\n', C{k, 1}, TT(k), strjoin(arrayfun(@(e) sprintf('%s %.4f', e.kind, e.lam), ev, 'UniformOutput', false), ', '), lab);
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.6], 'Visible', 'off');
    ax = axes(fig); bk_plot(res, C{k, 5}, 'ax', ax, 'logx', lo > 0 && hi / lo > 100);
    bkx_pub_axes(ax);
    files{k} = bk_savefig(fig, EX, C{k, 1}); close(fig);   % save the figure
end
G = [];                                             % gallery: two panels per row
for k = 1:2:n
    a = imread(files{k}); b = imread(files{min(k + 1, n)});
    if k + 1 > n, b = 255 * ones(size(a), 'uint8'); end
    h = max(size(a, 1), size(b, 1)); a(end + 1:h, :, :) = 255; b(end + 1:h, :, :) = 255;
    row = [a, b];
    if ~isempty(G) && size(row, 2) ~= size(G, 2), row(:, end + 1:size(G, 2), :) = 255; row = row(:, 1:size(G, 2), :); end
    G = [G; row]; %#ok<AGROW>
end
imwrite(G, bk_file(EX, 'figures', 'run_autophagy_diagrams_gallery.png'));
bk_runreport('run_autophagy_diagrams');
