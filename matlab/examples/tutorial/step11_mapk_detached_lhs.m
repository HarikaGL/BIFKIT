%% Tutorial step 11 - Detached bistability in the MAPK dual futile cycle over many parameter sets,
%  with the exhaustive (homotopy) steady-state census.
%
%  In the distributive dual phosphorylation cycle a second, U-shaped branch can exist that begins
%  at a fold at some ATOT and is NOT connected to the branch that starts at ATOT = 0 (Wang &
%  Sontag 2008). Continuation from a simulated steady state cannot reach it. The model is
%  polynomial (mass action), so bk_bifurcation solves the steady-state equations at every grid
%  value of ATOT by total-degree homotopy, which finds every isolated steady state, and checks
%  that each of them lies on a traced branch (res.root_check; samples(i).roots_found and
%  roots_on_branches in an LHS run).
%
%  In the benchmark of the manual (300 Latin-hypercube sets compared with the exact Wang-Sontag
%  parametrisation) this census found every one of the 123 detached branches; seeding by
%  simulation and deflated Newton alone found 79 of them.
%  Run time: up to about a minute per parameter set (homotopy at every grid value); use a
%  pool, or blocks of 'indices' in several sessions (see step 10), for large designs.
%  Model reference: dual futile cycle, Wang and Sontag, J. Math. Biol. 57:29 (2008)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step11_mapk_detached_lhs');
txt = {'A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)', 'K = KTOT - (x3 + x4)', 'P = PTOT - (x5 + x6)', ...
       'v1 = k1*A*K - k11*x3', 'v2 = k2*x3', 'v3 = k3*x1*K - k33*x4', 'v4 = k4*x4', 'v5 = k5*x2*P - k55*x5', ...
       'v6 = k6*x5', 'v7 = k7*x1*P - k77*x6', 'v8 = k8*x6', ...
       'x1'' = v2 - v3 + v6 - v7', 'x2'' = v4 - v5', 'x3'' = v1 - v2', 'x4'' = v3 - v4', 'x5'' = v5 - v6', 'x6'' = v7 - v8', ...
       'par ATOT=100, KTOT=100, PTOT=100, k1=0.02, k11=1, k2=0.01, k3=0.0024, k33=1, k4=0.21, k5=0.198, k55=1', ...
       'par k6=0.01, k7=0.0024, k77=1, k8=0.2', 'init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0'};
% model [BIFKIT]
model = bk_model_from_text(txt, 'name', 'MAPK dual futile cycle');
rates = {'k1', 'k11', 'k2', 'k3', 'k33', 'k4', 'k5', 'k55', 'k6', 'k7', 'k77', 'k8'}';
spec = [{'KTOT', [10 500], 'log'; 'PTOT', [10 500], 'log'}; ...
        [rates, repmat({[1e-3 10]}, 12, 1), repmat({'log'}, 12, 1)]];
n = 24;                                           % raise for a production run
out = bk_lhs_classify(model, 'ATOT', [1e-2 1e4], spec, 'n_samples', n, 'seed', 11, 'n_jobs', -1, 'cycles', false, ...
                      'bif_options', {'constraints', {'A', 'K', 'P'}}, 'amplitude_var', 'x2', ...
                      'store_branches', true, 'save_file', bk_file(EX, 'data', 'step11_mapk_detached_lhs.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'step11_mapk_detached_lhs.csv'));
lab = {out.samples.shape_label};
det = ~cellfun(@isempty, strfind(lab, 'detached'));
fprintf('\n%d of %d parameter sets have a detached branch with a fold in range\n', sum(det), n);
ok = [out.samples.roots_found] == [out.samples.roots_on_branches];
fprintf('homotopy census: %d steady states in total, all on traced branches in %d of %d sets\n', ...
        sum([out.samples.roots_found]), sum(ok & [out.samples.exhaustive]), n);
for i = find(det)
    s = out.samples(i); lp = s.events(strcmp({s.events.type}, 'LP'));
    fprintf('  sample %2d: %-70s folds at ATOT = %s\n', s.index, s.shape_label, mat2str([lp.lam], 6));
end
% gallery of the detached cases from the stored branches (no recomputation)
sel = find(det); sel = sel(1:min(6, numel(sel)));
if ~isempty(sel)
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 8]);
    ix2 = find(strcmp(model.var_names, 'x2'));
    for q = 1:numel(sel)
        subplot(2, 3, q); hold on
        for b = out.samples(sel(q)).branches(:)'
            y = b.x(:, ix2); stb = b.stable & b.physical; ys = y; ys(~stb) = NaN; yu = y; yu(stb | ~b.physical) = NaN;
            plot(b.lam, ys, '-', 'Color', [0 0.447 0.741], 'LineWidth', 3, 'Tag', 'bk:stable'); plot(b.lam, yu, '--', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.25, 'Tag', 'bk:unstable');   % Tag: listed in the legend of the figure
        end
        set(gca, 'XScale', 'log', 'YScale', 'log', 'XTick', 10.^(-2:2:4)); xlim([1e-2 1e4]); box on   % main branch and detached branch both visible
        xlabel('ATOT'); ylabel('x2 (doubly phosphorylated)');
        title(sprintf('sample %d', out.samples(sel(q)).index));
    end
    bk_savefig(gcf, EX);   % save the figure
end
bk_runreport('step11_mapk_detached_lhs');
