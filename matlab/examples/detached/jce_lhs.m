%% Latin-hypercube study of the examples of Sriram (2026, J. Chem. Educ.), published and modified
% The MATLAB version of python/examples/detached/jce_lhs.py (same models, ranges and seed). Each model is
% written with the rate constants the article scales to 1 (threshold K, degradation d, Hill exponent n);
% with K = d = 1 the published equations are recovered. For every sample bifkit classifies the diagram in
% alpha: codimension-1 label (LP, BP_transcritical, BP_pitchfork, ...) and shape label (detached branch,
% branch through a branch point, ...). Published forms: branches connected at transcritical or pitchfork
% points; modified forms (beta ~= 1, h < 0): detached branches. Press Run.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('detached', 'jce_lhs');
n = 30;                                              % samples per study (as the Python version: n = 30, seed 1)
HILL = {'p'' = alpha*p^n/(K^n + p^n) - d*p', 'par alpha=1, n=2, K=1, d=1', 'init p=2'};
TOGGLE = {'p1'' = alpha/(1 + (p2/K)^n) - d*p1', 'p2'' = beta*alpha/(1 + (p1/K)^n) - d*p2', ...
          'par alpha=1, beta=1, n=4, K=1, d=1', 'init p1=0.5, p2=0.5'};
TRANSC = {'p'' = alpha*p/(K + p) - d*p + h', 'par alpha=1, K=1, d=1, h=0', 'init p=0.5'};
S = {  % name, model, alpha range, spec, fixed, positive
 'D11 Hill autocatalysis, published form', HILL, [0.01 6], {'n', [2 4], 'int'; 'K', [0.5 2], 'lin'; 'd', [0.5 2], 'lin'}, struct(), true;
 'D12 mutual inhibition, published form (beta = 1)', TOGGLE, [0.01 4], {'n', [2 6], 'lin'; 'K', [0.5 2], 'lin'; 'd', [0.5 2], 'lin'}, struct('beta', 1), true;
 'D12 mutual inhibition, modified (beta sampled)', TOGGLE, [0.01 4], {'n', [2 6], 'lin'; 'K', [0.5 2], 'lin'; 'd', [0.5 2], 'lin'; 'beta', [1.02 1.3], 'lin'}, struct(), true;
 'D13 transcritical, published form (h = 0)', TRANSC, [0.01 4], {'K', [0.5 2], 'lin'; 'd', [0.5 2], 'lin'}, struct('h', 0), false;
 'D13 transcritical, modified (h sampled < 0)', TRANSC, [0.01 4], {'K', [0.5 2], 'lin'; 'd', [0.5 2], 'lin'; 'h', [-0.1 -0.005], 'lin'}, struct(), false};
cats = {'detached branch', 'connected at a branch point', 'no fold, no branch point'};
C = zeros(size(S, 1), 3);
for k = 1:size(S, 1)
    % model [BIFKIT]
    model = bk_model_from_text(S{k, 2}, 'name', sprintf('jce%d', k));
    out = bk_lhs_classify(model, 'alpha', S{k, 3}, S{k, 4}, 'n_samples', n, 'seed', 1, 'n_jobs', -1, 'fixed', S{k, 5}, ...
                          'cycles', false, 'bif_options', {'positive', S{k, 6}}, 'verbose', false, ...
                          'csv_file', bk_file(EX, 'data', sprintf('jce_lhs_study%d.csv', k)));
    fprintf('\n%s: %d samples\n', S{k, 1}, n);
    [u, ~, j] = unique(out.label); cnt = accumarray(j(:), 1);
    for q = 1:numel(u), fprintf('   %-32s %d\n', u{q}, cnt(q)); end
    for i = 1:n
        sl = out.samples(i).shape_label;
        if contains(sl, 'detached:') || contains(sl, 'isola'), c = 1;   % a detached branch with a fold (not an unstable piece)
        elseif contains(sl, 'branch point') || contains(sl, 'pitchfork pair'), c = 2;
        else, c = 3; end
        C(k, c) = C(k, c) + 1;
    end
    fprintf('   shapes: detached %d, connected at a branch point %d, neither %d\n', C(k, 1), C(k, 2), C(k, 3));
end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.8]); ax = axes(fig);
b = barh(ax, C, 'stacked'); set(ax, 'YTick', 1:size(S, 1), 'YTickLabel', S(:, 1), 'YDir', 'reverse');
b(1).FaceColor = [0.16 0.48 0.69]; b(2).FaceColor = [0.75 0.22 0.17]; b(3).FaceColor = [0.6 0.6 0.6];
legend(ax, cats, 'Location', 'southeast', 'Box', 'off'); xlabel(ax, sprintf('number of samples (of %d per study)', n));
bkx_pub_axes(ax);
bk_savefig(fig, EX, 'summary');
bk_runreport('jce_lhs');
