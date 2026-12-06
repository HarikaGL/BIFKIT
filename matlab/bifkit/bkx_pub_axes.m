function bkx_pub_axes(ax)
%BKX_PUB_AXES  Publication style on one axes (the same as bk_figure_style): full box, axes and
%   ticks 1.5 pt, ticks outside, light grid, Arial 13 pt, labels and title in normal weight.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1 || isempty(ax), ax = gca; end
try
    set(ax, 'Box', 'on', 'LineWidth', 1.5, 'TickDir', 'out', 'Layer', 'bottom', 'FontSize', 13, ...
            'FontWeight', 'normal', 'FontName', get(groot, 'defaultAxesFontName'), 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.15);
    for h = [ax.XLabel, ax.YLabel, ax.Title], set(h, 'FontWeight', 'normal'); end
    try, set(ax, 'GridLineWidth', 0.75, 'MinorGridLineWidth', 0.5); catch, end
catch
end
end
