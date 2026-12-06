function ax = bk_plot_two_parameter(pts, parameter, second, ax)
%BK_PLOT_TWO_PARAMETER  Plot the LP and HB points of bk_two_parameter_scan in the plane of the two
%   parameters: LP black circles, HB magenta squares (physical points only).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4 || isempty(ax), figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.5 4.2]); ax = gca; end
hold(ax, 'on');
ph = pts(:, 4) == 1;
s = pts(:, 2) == 1 & ph; plot(ax, pts(s, 3), pts(s, 1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'LP');
s = pts(:, 2) == 2 & ph; plot(ax, pts(s, 3), pts(s, 1), 'ms', 'MarkerFaceColor', 'm', 'MarkerSize', 8, 'DisplayName', 'HB');
xlabel(ax, parameter, 'Interpreter', 'none'); ylabel(ax, second, 'Interpreter', 'none'); legend(ax, 'show'); box(ax, 'on');
try, bkx_pub_axes(gca); catch, end          % publication style
end
