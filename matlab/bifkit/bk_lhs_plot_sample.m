function [res, cycles] = bk_lhs_plot_sample(model, out, i, var, varargin)
%BK_LHS_PLOT_SAMPLE  Recompute LHS sample i (same parameters and options) and plot its bifurcation
%   diagram with the min/max envelopes of the limit cycles from every Hopf point and of the cycles
%   that simulations found away from a Hopf point (bkx_more_cycles: the same cycles as the classification uses).
%   [res, cycles] = bk_lhs_plot_sample(model, out, i, 'B')
%   [res, cycles] = bk_lhs_plot_sample(model, out, i, 'B', 'fixed', struct(), 'bif_options', {}, 'cycle_options', {})
%   i is the design index of the sample (out.samples(r).index; equal to the row r for a full run).
%   By default the fixed parameters and the options stored in out are used; options given here
%   are appended to them. The parameter axis is the range of the study, logarithmic when the study
%   continued in log(parameter); the figure has no title (the label is printed) and a legend of the
%   styles that appear (as lhs_plot_sample in bifkit.py).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('fixed', [], 'bif_options', {{}}, 'cycle_options', {{}}), varargin{:});
if isfield(out, 'index'), rows = out.index(:)'; else, rows = 1:size(out.X, 1); end
r = find(rows == i, 1);
if isempty(i) || ~isscalar(i) || isempty(r)
    error('bk_lhs_plot_sample: i must be one of the sample indices in out (%d..%d)', min(rows), max(rows));
end
p = o.fixed;
if isempty(p), if isfield(out, 'fixed'), p = out.fixed; else, p = struct(); end, end
for k = 1:numel(out.names), p.(out.names{k}) = out.X(r, k); end
bifo = {'n_grid', 8, 'n_starts', 10, 'n_roots', 4, 'max_steps', 3000};   % as bk_lhs_classify
cyco = {'max_steps', 150, 't_max_factor', 30, 'wall', Inf, 'flow_wall', Inf, 'max_evals', 5e5};   % as bk_lhs_classify
if isfield(out, 'bif_options'), bifo = out.bif_options; end
if isfield(out, 'cycle_options'), cyco = out.cycle_options; end
bifo = [bifo, o.bif_options]; cyco = [cyco, o.cycle_options];
res = bk_bifurcation(model, out.parameter, out.prange, 'parameters', p, bifo{:});
cycles = {};
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.8333 4.375]); ax = gca;
lo = out.prange(1); hi = out.prange(2);
logx = lo > 0 && hi / max(lo, realmin) > 100;       % the default rule of bk_bifurcation
q = find(strcmp(bifo(1:2:end), 'log_parameter'), 1, 'last');
if ~isempty(q) && ~isempty(bifo{2 * q}), logx = logical(bifo{2 * q}); end
fprintf('sample %d: %s\n', i, out.label{r});
bk_plot(res, var, 'ax', ax, 'logx', logx, 'xlim', [lo hi]);
for e = res.events
    if strcmp(e.kind, 'HB') && bkx_physical(res.sys, e.x', e.lam) && e.lam >= out.prange(1) && e.lam <= out.prange(2)
        cy = bk_limit_cycles(res, e, 'message', false, cyco{:});
        cycles{end+1} = cy; %#ok<AGROW>
        bk_plot_cycles(res, cy, var, 'ax', ax);
    end
end
more = bkx_more_cycles(res, cycles, cyco);          % cycles seen in simulations, not born at a Hopf point in range
for k = 1:numel(more)
    cycles{end+1} = more{k}; %#ok<AGROW>
    if ~isempty(more{k}.lam), bk_plot_cycles(res, more{k}, var, 'ax', ax); end
end
xlim(ax, [lo hi]);
bk_style_legend(ax);
try, bkx_pub_axes(ax); catch, end           % publication style
end
