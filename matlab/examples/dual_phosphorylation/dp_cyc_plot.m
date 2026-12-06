function dp_cyc_plot(ax, cy, model, var, color)
%DP_CYC_PLOT  Min and max of one variable over the periodic orbits, in the colour of that variable:
%   solid where the cycle is stable, dotted where it is unstable, the stable band shaded.
%   cy: the saved cycles of dual_phosphorylation.m (fields lam, xmin, xmax, stable).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
k = find(strcmp(model.var_names, var), 1);
lam = cy.lam(:); st = logical(cy.stable(:)); lo = cy.xmin(:, k); hi = cy.xmax(:, k);
segs = bkx_runs(st);
for s = 1:size(segs, 1)
    i = (segs(s, 1):segs(s, 2))';
    fill(ax, [lam(i); flipud(lam(i))], [lo(i); flipud(hi(i))], color, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
for arr = {lo, hi}
    y = arr{1}; y(~st) = NaN; plot(ax, lam, y, '-', 'Color', color, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    y = arr{1}; y(st) = NaN;  plot(ax, lam, y, ':', 'Color', color, 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
end
