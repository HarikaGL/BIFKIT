function axs = bk_plot_cycle_scaling(cy, varargin)
%BK_PLOT_CYCLE_SCALING  Period scaling at the end of a branch of limit cycles: the evidence for
%   SNIPER versus homoclinic (saddle-loop, SLC).
%     SNIPER      T ~ a (lam_end - lam)^(-1/2)   -> straight line of slope -1/2 on log-log axes
%     homoclinic  T ~ -(1/lambda_u) ln(lam_end - lam) -> straight line on a log-x axis
%   Both laws are fitted (with their own lam_end, as in bkx_cycle_end) and drawn over the data,
%   with R^2 (on the plotted points), the fitted log-log slope and the classification. Works for
%   the forward end (cy.end_type) and, for cycles started from a simulation, the backward end (cy.end_type2).
%
%   bk_plot_cycle_scaling(cy)                     forward end (or the backward one if only it diverges)
%   bk_plot_cycle_scaling(cy, 'end', 2)           backward end
%   bk_plot_cycle_scaling(cy, 'axes', [ax1 ax2], 'name', 'lam', 'npts', 40)
%   axs = [log-log axis, semilog-x axis]
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('end', [], 'axes', [], 'name', 'lam', 'npts', 40), varargin{:});
which = o.end;
if isempty(which)
    which = 1;
    if isempty(cy.end_type) && isfield(cy, 'end_type2') && ~isempty(cy.end_type2), which = 2; end
end
if which == 1, typ = cy.end_type; info = cy.end_info; else, typ = cy.end_type2; info = cy.end_info2; end
if isempty(o.axes)
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11.5 4.8]);
    axs = [axes('Position', [0.07 0.13 0.39 0.68]), axes('Position', [0.57 0.13 0.39 0.68])];   % room for the verdict
else
    axs = o.axes;
end
m = numel(cy.lam);
if m < 6 || ~isfinite(info.lam_end_sniper)
    fprintf('bk_plot_cycle_scaling: no infinite-period end on this branch\n');   % printed, no text in the figure
    return
end
% points on the side of the branch that runs into the end value
k = min(o.npts, m);
if which == 1, idx = (m - k + 1):m; else, idx = 1:k; end
L = cy.lam(idx); L = L(:); T = cy.period(idx); T = T(:);
Ls = info.lam_end_sniper; Lh = info.lam_end_homoclinic;
Ds = abs(Ls - L); Dh = abs(Lh - L);
ok_s = Ds > 0; ok_h = Dh > 0;
% fits: T = a D^(-1/2) + c   and   T = -b ln D + c
cs = [Ds(ok_s).^(-0.5), ones(nnz(ok_s), 1)] \ T(ok_s);
ch = [-log(Dh(ok_h)), ones(nnz(ok_h), 1)] \ T(ok_h);
pp = polyfit(log(Ds(ok_s)), log(T(ok_s)), 1);
r2 = @(y, f) 1 - sum((y - f).^2) / max(sum((y - mean(y)).^2), 1e-300);   % R^2 on the plotted points
r2s = r2(T(ok_s), [Ds(ok_s).^(-0.5), ones(nnz(ok_s), 1)] * cs);
r2h = r2(T(ok_h), [-log(Dh(ok_h)), ones(nnz(ok_h), 1)] * ch);
verdict = typ; if isempty(verdict), verdict = 'not an infinite-period end'; end
% ---- left: log-log (SNIPER law is a line of slope -1/2)
ax = axs(1); cla(ax); hold(ax, 'on');
loglog(ax, Ds(ok_s), T(ok_s), 'o', 'Color', [0 0.447 0.741], 'MarkerSize', 8);
d = logspace(log10(min(Ds(ok_s))), log10(max(Ds(ok_s))), 100);
loglog(ax, d, cs(1) * d.^(-0.5) + cs(2), '-', 'Color', [0.85 0.33 0.1], 'LineWidth', 3);
set(ax, 'XScale', 'log', 'YScale', 'log'); grid(ax, 'on'); box(ax, 'on');
xlabel(ax, {sprintf('|%s_{end} - %s|', o.name, o.name), sprintf('(%s_{end} = %.6g)', o.name, Ls)});   % two short lines: clear of the axis exponent
ylabel(ax, 'period T');
title(ax, {sprintf('SNIPER law T ~ a|%s_{end}-%s|^{-1/2}', o.name, o.name), sprintf('R^2 = %.5f, slope %.3f', r2s, pp(1))});   % two lines (no overlap)
legend(ax, {'continuation', 'fit a D^{-1/2} + c'}, 'Location', 'northeast');
% ---- right: semilog-x (homoclinic law is a straight line)
ax = axs(2); cla(ax); hold(ax, 'on');
semilogx(ax, Dh(ok_h), T(ok_h), 'o', 'Color', [0 0.447 0.741], 'MarkerSize', 8);
d = logspace(log10(min(Dh(ok_h))), log10(max(Dh(ok_h))), 100);
semilogx(ax, d, -ch(1) * log(d) + ch(2), '-', 'Color', [0.47 0.67 0.19], 'LineWidth', 3);
set(ax, 'XScale', 'log'); grid(ax, 'on'); box(ax, 'on');
xlabel(ax, {sprintf('|%s_{end} - %s|', o.name, o.name), sprintf('(%s_{end} = %.6g)', o.name, Lh)});   % two short lines: clear of the axis exponent
ylabel(ax, 'period T');
lu = NaN; if ch(1) ~= 0, lu = 1 / ch(1); end
title(ax, {sprintf('homoclinic law T ~ -(1/\\lambda_u) ln|%s_{end}-%s|', o.name, o.name), sprintf('R^2 = %.5f, \\lambda_u = %.3g', r2h, lu)});   % two lines
legend(ax, {'continuation', 'fit -b ln D + c'}, 'Location', 'northeast');
% (no text box on the figure: the classification is cy.end_type / cy.end_type2)
end
