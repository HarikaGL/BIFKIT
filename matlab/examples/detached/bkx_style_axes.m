function bkx_style_axes(ax, xl, yl, ttl)
%BKX_STYLE_AXES  Axis labels and title of the detached examples; frame, ticks and grid from bkx_pub_axes.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
for h = findobj(ax, 'Type', 'Line')'
    set(h, 'LineWidth', max(get(h, 'LineWidth'), 3));
    if ~strcmp(get(h, 'Marker'), 'none'), set(h, 'MarkerSize', 9); end
end
set(ax, 'FontSize', 13, 'FontWeight', 'normal', 'LineWidth', 3, 'TickLength', [0.015 0.015], 'Box', 'on');
xlabel(ax, xl, 'FontSize', 15, 'FontWeight', 'normal');
ylabel(ax, yl, 'FontSize', 15, 'FontWeight', 'normal');
if nargin > 3 && ~isempty(ttl), title(ax, ttl, 'FontSize', 14, 'FontWeight', 'normal'); end
try, bkx_pub_axes(ax); catch, end
end
