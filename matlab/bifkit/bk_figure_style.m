function bk_figure_style(on)
%BK_FIGURE_STYLE  Publication style for all figures of this MATLAB session (default on): full box,
%   axes and ticks 1.5 pt, ticks outside, light grid, lines 2.5 pt, Arial 13 pt (labels normal
%   weight), legends with a box. Called by bk_runstart, so every tutorial, example and test script
%   draws its figures in this style; bk_savefig saves them at 500 dpi. bk_figure_style(false)
%   restores MATLAB's defaults.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1, on = true; end
% Arial; where it is not installed, Liberation Sans (same letter widths), so that both languages use the same font
fn = 'Arial';
try
    fl = listfonts;
    if ~any(strcmpi(fl, 'Arial')) && any(strcmpi(fl, 'Liberation Sans')), fn = 'Liberation Sans'; end
catch
end
props = {'defaultAxesBox', 'on'; 'defaultAxesLineWidth', 1.5; 'defaultAxesTickDir', 'out';
         'defaultAxesLayer', 'bottom'; 'defaultAxesFontSize', 13; 'defaultAxesFontWeight', 'normal';
         'defaultAxesFontName', fn; 'defaultTextFontWeight', 'normal';
         'defaultTextFontName', fn; 'defaultLineLineWidth', 2.5; 'defaultLineMarkerSize', 7;
         'defaultAxesXGrid', 'on'; 'defaultAxesYGrid', 'on'; 'defaultAxesGridAlpha', 0.15;
         'defaultAxesTitleFontWeight', 'normal'; 'defaultAxesGridLineWidth', 0.75;
         'defaultAxesMinorGridLineWidth', 0.5; 'defaultLegendBox', 'on'; 'defaultLegendFontSize', 12};
for k = 1:size(props, 1)
    try
        if on, set(groot, props{k, 1}, props{k, 2}); else, set(groot, props{k, 1}, 'remove'); end
    catch
    end
end
end
