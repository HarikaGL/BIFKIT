function files = bk_savefigs(EX, suffix, varargin)
%BK_SAVEFIGS  Save every open figure that was not saved yet, in the figures folder of an example
%   (EX from bk_example), by the rules of bk_savefig (500 dpi, no title, legend of the styles shown).
%   For figures that are made inside functions (bk_lhs_report, bk_autophagy_analyse, ...).
%   bk_savefigs(EX)             <EX.name>_fig1.png, <EX.name>_fig2.png, ... in the order the figures were made
%   bk_savefigs(EX, 'report')   one new figure: <EX.name>_report.png; several: <EX.name>_report_1.png, _2, ...
%   Extra arguments are passed to bk_savefig. Returns the paths of the files.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, suffix = ''; end
files = {};
figs = findall(0, 'Type', 'figure');
if isempty(figs), return; end
num = zeros(1, numel(figs)); new = false(1, numel(figs));
for i = 1:numel(figs)
    n = get(figs(i), 'Number'); if isempty(n), n = 0; end
    num(i) = n; new(i) = ~isappdata(figs(i), 'bk_saved');
end
figs = figs(new); num = num(new);
[~, ord] = sort(num); figs = figs(ord);
for i = 1:numel(figs)
    if isempty(suffix), s = sprintf('fig%d', i);
    elseif numel(figs) == 1, s = suffix;
    else, s = sprintf('%s_%d', suffix, i); end
    files{end+1} = bk_savefig(figs(i), EX, s, varargin{:}); %#ok<AGROW>
end
end
