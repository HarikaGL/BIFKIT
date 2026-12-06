function [res, lp] = run_detached_example(id)
%RUN_DETACHED_EXAMPLE  Diagram of one detached-branch example (id 'D01' ... 'D10'): prints the folds
%   found next to the expected values, checks them against the independent values, and saves
%   matlab/figures/detached/<file>/<file>.png (<file> as in detached_examples.m, e.g. d01_isola_normal_form).
%   The examples with two variables (D04-D10, D12) also save a phase portrait, <file>_phase_portrait.png.
%   Same models and options as the Python version.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'bifkit'));            % the BIFKIT functions (matlab/bifkit)
E = detached_examples(); e = E(strcmp({E.id}, id));
if isempty(e), error('unknown example %s', id); end
EX = bk_example('detached', e.file);
bk_run_cleanup = onCleanup(@() bk_runreport(e.file));
t0 = tic;
% model [BIFKIT]
model = bk_model_from_text(e.text, 'name', e.id);
opts = e.opts;
res = bk_bifurcation(model, e.par, e.range, 'positive', e.positive, opts{:});
lo = e.range(1); hi = e.range(2);
lp = []; hb = [];
for v = res.events
    if v.lam < lo || v.lam > hi, continue; end
    if strcmp(v.kind, 'LP'), lp(end+1) = v.lam; end %#ok<AGROW>
    if strcmp(v.kind, 'HB') && bkx_physical(res.sys, v.x', v.lam), hb(end+1) = v.lam; end %#ok<AGROW>   [BIFKIT]
end
lp = sort(lp); hb = sort(hb);
[~, label] = bk_shapes(res, e.var);
fprintf('%s  %s\n', e.id, e.name);
fprintf('    folds found : %s\n', num2str(lp, '%.5g  '));
if ~isempty(hb), fprintf('    Hopf points : %s\n', num2str(hb, '%.5g  ')); end
fprintf('    expected    : %s\n', e.expect);
if ~isempty(e.folds_ref)
    ref = sort(e.folds_ref);
    ok = numel(lp) == numel(ref) && all(abs(lp - ref) <= 1e-3 * abs(ref) + 1e-6);
    if ok, s = 'PASS'; else, s = 'FAIL'; end
    fprintf('    check       : %s (folds against the independent values, rel. tol. 1e-3)\n', s);
end
fprintf('    shape label : %s\n', label);
fprintf('    time        : %.1f s\n', toc(t0));
logx = any(strcmp(e.par, {'tau', 'Da', 'S'})) && hi / max(lo, realmin) >= 100;
if ~isempty(e.orig)                                    % modified example: published equation | modified equation
    model0 = bk_model_from_text(e.orig, 'name', [e.id, ' published']);
    res0 = bk_bifurcation(model0, e.par, e.range, 'positive', e.positive, opts{:});
    [~, label0] = bk_shapes(res0, e.var);
    fprintf('    published   : %s\n', label0);
    fprintf('    change      : %s\n', e.change);
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 4.6]);
    ax0 = subplot(1, 2, 1, 'Parent', fig); bk_plot(res0, e.var, 'ax', ax0, 'logx', logx);
    bkx_style_axes(ax0, [e.par, '   (published equation)'], e.var);
    ax = subplot(1, 2, 2, 'Parent', fig); bk_plot(res, e.var, 'ax', ax, 'logx', logx);
    bkx_style_axes(ax, [e.par, '   (modified equation)'], e.var);
else
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.6]);
    ax = axes(fig);
    bk_plot(res, e.var, 'ax', ax, 'logx', logx);
    bkx_style_axes(ax, e.par, e.var);
end
bk_savefig(fig, EX);
% Parameter value of the phase portrait of every example with two variables: a value at which the
% detached branch exists, so that the portrait shows the steady states of both branches.
pp_id = {'D04', 'D05', 'D06', 'D07', 'D08', 'D09', 'D10', 'D12'};
pp_val = [20, 20, 20, 0.03, 50, 80, 3, 2];
k = find(strcmp(pp_id, e.id), 1);
if ~isempty(k)                                         % models with two variables: the phase plane
    lam_pp = pp_val(k);
    v = res.model.var_names;
    fig2 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.6 4.8]);
    ax2 = axes(fig2);
    bk_phase_portrait(res, v{1}, v{2}, lam_pp, 'ax', ax2);
    fprintf('    phase portrait : plane (%s, %s) at %s = %g\n', v{1}, v{2}, e.par, lam_pp);
    bk_savefig(fig2, EX, 'phase_portrait');
end
end
