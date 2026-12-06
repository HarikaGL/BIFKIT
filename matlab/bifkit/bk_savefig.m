function file = bk_savefig(fig, where, varargin)
%BK_SAVEFIG  Save a figure as a PNG file by the rules of the package (as savefig in bifkit.py):
%   500 dpi, no title (the file name and its folder identify the figure), and ONE legend for the whole
%   figure, outside the axes and below them, so that it never covers a curve (bkx_shared_legend): the line
%   styles and markers of bk_plot / bk_plot_cycles that appear, and the entries of the legends the panels had.
%   bk_savefig(fig, EX)             <EX.figures>/<EX.name>.png          (EX from bk_example)
%   bk_savefig(fig, EX, 'suffix')   <EX.figures>/<EX.name>_suffix.png
%   bk_savefig(fig, file)           the given file (its folder is created when missing)
%   bk_savefig(..., res)            res dpi instead of 500
%   A figure wider than 6.8 inch (a journal page) is saved 3400 pixels wide, which is 500 dpi when it
%   is printed at full page width.
%   bk_savefig(..., 'legend', false)   leave the legends as they are (no shared legend)
%   Logarithmic axes get a tick label at the decades (every second one over more than four decades in a
%   narrow panel; at 1, 2, 5 times a power of ten when the axis holds less than two labelled ticks) and
%   no grid lines between the decades, as in the Python figures; ticks set by the caller are kept.
%   Titles: a title is removed before saving and printed in the Command Window (so it is kept in the
%   log). In a figure with several panels every panel gets a letter, (a), (b), ..., above its top-left
%   corner (bk_panel_label; not when it has a panel label already), and the letters are printed with the
%   titles they replace.
%   Returns the path of the file. Uses exportgraphics (MATLAB R2020a or newer), else print.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1 || isempty(fig), fig = gcf; end
res = 500; suffix = ''; leg = true;
k = 1;
while k <= numel(varargin)
    a = varargin{k};
    if isnumeric(a) && isscalar(a)
        res = a; k = k + 1;
    elseif ischar(a) && strcmpi(a, 'legend') && k < numel(varargin)
        leg = logical(varargin{k+1}); k = k + 2;
    elseif ischar(a)
        suffix = a; k = k + 1;
    else
        k = k + 1;
    end
end
if isstruct(where)
    if ~exist(where.figures, 'dir'), mkdir(where.figures); end
    if isempty(suffix), file = fullfile(where.figures, [where.name, '.png']);
    else, file = fullfile(where.figures, [where.name, '_', suffix, '.png']); end
else
    file = where; d = fileparts(file);
    if ~isempty(d) && ~exist(d, 'dir'), mkdir(d); end
end
[~, base] = fileparts(file);
try
    axs = flipud(findall(fig, 'Type', 'axes', '-not', 'Tag', 'bk:legendhost'));   % in the order the panels were made
    tt = cell(1, numel(axs));
    for i = 1:numel(axs)
        s = get(get(axs(i), 'Title'), 'String');
        if iscell(s), s = strjoin(s(:)', ' | '); elseif size(s, 1) > 1, s = strjoin(cellstr(s)', ' | '); end
        tt{i} = plain_text(strtrim(char(s)));
    end
    for i = 1:numel(axs)
        if ~isempty(tt{i}), title(axs(i), ''); end
        if numel(axs) > 1
            lab = sprintf('(%s)', char('a' + mod(i - 1, 26)));
            if isempty(findall(axs(i), 'Tag', 'bk:panel')), bk_panel_label(axs(i), lab); else, lab = ''; end
            if ~isempty(tt{i}) && ~isempty(lab), fprintf('figure %s, panel %s: %s\n', base, lab, tt{i});
            elseif ~isempty(tt{i}), fprintf('figure %s: %s\n', base, tt{i}); end
        elseif ~isempty(tt{i})
            fprintf('figure %s: %s\n', base, tt{i});
        end
    end
    st = findall(fig, 'Type', 'subplottext');                    % sgtitle
    for i = 1:numel(st)
        s = get(st(i), 'String'); if iscell(s), s = strjoin(s(:)', ' | '); end
        fprintf('figure %s: %s\n', base, plain_text(char(s)));
    end
    delete(st);
    for i = 1:numel(axs)                                         % logarithmic axes as in the Python figures:
        for c = 'XY'                                             % no grid lines between the decades, a label at the decades
            try
                if ~strcmp(get(axs(i), [c 'Scale']), 'log'), continue; end
                set(axs(i), [c 'MinorGrid'], 'off');
                if ~strcmp(get(axs(i), [c 'TickMode']), 'auto'), continue; end
                lim = get(axs(i), [c 'Lim']);
                e = ceil(log10(lim(1)) - 1e-9):floor(log10(lim(2)) + 1e-9);
                if numel(e) > 4                                  % many decades: every second one when the panel is narrow
                    u0 = get(axs(i), 'Units'); set(axs(i), 'Units', 'inches'); pin = get(axs(i), 'Position'); set(axs(i), 'Units', u0);
                    if pin(3 + (c == 'Y')) / numel(e) < 0.3 || numel(e) > 8, e = e(1:2:end); end
                end
                if numel(e) >= 2
                    set(axs(i), [c 'Tick'], 10 .^ e);
                else                                             % less than two decades: 1, 2, 5 times a power of ten
                    tk = get(axs(i), [c 'Tick']);
                    if sum(tk >= lim(1) & tk <= lim(2)) < 2
                        k10 = floor(log10(lim(1))) - 1:ceil(log10(lim(2))) + 1;
                        v = sort(reshape([1; 2; 5] * 10 .^ k10, 1, []));
                        v = v(v >= lim(1) * (1 - 1e-9) & v <= lim(2) * (1 + 1e-9));
                        if numel(v) >= 2
                            set(axs(i), [c 'Tick'], v, [c 'TickLabel'], arrayfun(@(x) sprintf('%g', x), v, 'UniformOutput', false));
                        end
                    end
                end
            catch
            end
        end
    end
    if leg, bkx_shared_legend(fig, axs); end                     % one legend, outside and below the panels
    drawnow;
    lb = findall(fig, 'Tag', 'bk:panel');                        % panel letters: 9 points above the panel as it is now,
    fu = get(fig, 'Units'); set(fig, 'Units', 'points'); fpt = get(fig, 'Position'); set(fig, 'Units', fu);
    for i = 1:numel(lb)                                          % and inside the figure (not cut off at its top edge)
        try
            a = ancestor(lb(i), 'axes'); u0 = get(a, 'Units'); set(a, 'Units', 'points'); p = get(a, 'Position'); set(a, 'Units', u0);
            up = min(9, max(1, fpt(4) - (p(2) + p(4)) - 15));
            set(lb(i), 'Units', 'normalized', 'Position', [-4 / max(p(3), 1), 1 + up / max(p(4), 1), 0]);
        catch
        end
    end
catch err
    warning('bifkit:savefig', 'titles or legends not adjusted (%s)', err.message);
end
try
    bkx_fix_reversals(fig);      % no line from a turning point of a curve to the edge of the figure (a fault of some renderers)
catch err
    warning('bifkit:savefig', 'turning points of the lines not checked (%s)', err.message);
end
try
    % a figure wider than a journal page (6.8 inch) is saved 3400 pixels wide, which is 500 dpi when
    % it is printed at full page width; narrower figures are saved at res (the same rule as bifkit.py)
    u = get(fig, 'Units'); set(fig, 'Units', 'inches'); p = get(fig, 'Position'); set(fig, 'Units', u);
    res0 = res; res = min(res, floor(3400 / max(p(3), 1e-6)));
    raised = false;
    for pass = 1:4
        try
            exportgraphics(fig, file, 'Resolution', res, 'Padding', 8);   % a small white margin, so that no label touches the edge
        catch
            exportgraphics(fig, file, 'Resolution', res);                % MATLAB versions without the Padding option
        end
        % the file is cropped to the drawing, so its width is not the width of the figure window: the
        % width rule is applied to the width of the saved file. A file wider than 3400 pixels is written
        % again at a lower resolution; a narrower file is written once more when that allows a higher
        % resolution, and its width is then checked again
        info = imfinfo(file);
        if info.Width > 3400 && pass < 4
            res = max(1, min(res - 1, floor(3400 * res / info.Width)));
            continue
        end
        if raised || res >= res0, break; end
        res2 = min(res0, floor(3400 * res / max(info.Width, 1)));
        if res2 <= res, break; end
        res = res2; raised = true;
    end
catch
    print(fig, file, '-dpng', sprintf('-r%d', res));
end
try, setappdata(fig, 'bk_saved', file); catch, end       % bk_savefigs does not save it again
end

function s = plain_text(s)
% a figure text as plain text for the Command Window: the marks of the text interpreter (_{..}, ^{..},
% backslash names) are taken out, so 'lam_{end}' is printed as 'lam_end' (the same text as Python prints)
s = regexprep(s, '([_^])\{([^{}]*)\}', '$1$2');
s = strrep(s, '\_', '_');
s = regexprep(s, '\\([A-Za-z]+)', '$1');
end
