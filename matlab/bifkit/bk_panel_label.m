function h = bk_panel_label(ax, txt)
%BK_PANEL_LABEL  Short label of one panel of a figure with several panels, e.g. '(a)' or 'Fig 2A', written
%   in bold above and just left of the top-left corner of the axes (outside the plot area, so that it
%   covers no curve and no axis exponent).
%   It replaces panel titles: what each panel shows is given in the caption or in the Command Window
%   output. As panel_label in bifkit.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, txt = ax; ax = gca; end
% 4 points left of the corner and 9 points above it, so that it stays clear of the top tick label
u = get(ax, 'Units'); set(ax, 'Units', 'points'); p = get(ax, 'Position'); set(ax, 'Units', u);
h = text(ax, -4 / max(p(3), 1), 1 + 9 / max(p(4), 1), txt, 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold', ...
         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'Interpreter', 'none', 'Tag', 'bk:panel');
end
