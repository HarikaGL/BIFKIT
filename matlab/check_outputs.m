function nbad = check_outputs(varargin)
%CHECK_OUTPUTS  Check that the runs produced every expected output file.
%   The package ships no figures and no results: every file in matlab/data, matlab/figures and matlab/logs
%   is made by running the scripts (run_all). Afterwards:
%       check_outputs                every block
%       check_outputs('tutorial')    only the files of one group (the first folder below data/figures/logs)
%   expected_outputs.txt (next to this file) lists the files of a complete run, one path per line, relative
%   to the matlab/ folder. For each group this function prints how many of them were found and names the
%   missing and the empty ones. A Command Window log whose name ends in _incomplete.txt belongs to a run
%   that stopped with an error; these are listed too. Returns the number of missing or empty files plus
%   the number of stopped runs (0: everything is there).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
root = fileparts(mfilename('fullpath')); if isempty(root), root = pwd; end
listfile = fullfile(root, 'expected_outputs.txt');
if ~exist(listfile, 'file')
    fprintf('expected_outputs.txt not found next to check_outputs.m\n'); nbad = NaN; return
end
lines = strtrim(strsplit(fileread(listfile), newline));
lines = lines(~cellfun(@isempty, lines) & ~strncmp(lines, '#', 1));
groups = cell(size(lines));
for i = 1:numel(lines)
    parts = strsplit(lines{i}, '/');                     % data|figures|logs / <group> / ...
    if numel(parts) > 2, groups{i} = parts{2}; else, groups{i} = '(top)'; end
end
nbad = 0;
names = unique(groups);
for g = 1:numel(names)
    if nargin > 0 && ~any(strcmp(varargin, names{g})), continue; end
    list = lines(strcmp(groups, names{g}));
    missing = {}; empty = {};
    for i = 1:numel(list)
        d = dir(fullfile(root, strrep(list{i}, '/', filesep)));
        if isempty(d), missing{end+1} = list{i}; %#ok<AGROW>
        elseif d(1).bytes == 0, empty{end+1} = list{i}; end %#ok<AGROW>
    end
    fprintf('%-22s %4d of %4d files found\n', names{g}, numel(list) - numel(missing), numel(list));
    for i = 1:numel(missing), fprintf('    missing: %s\n', missing{i}); end
    for i = 1:numel(empty), fprintf('    empty:   %s\n', empty{i}); end
    nbad = nbad + numel(missing) + numel(empty);
end
stopped = dir(fullfile(root, 'logs', '**', '*_incomplete.txt'));
for i = 1:numel(stopped)
    fprintf('run stopped with an error: %s\n', strrep(strrep(fullfile(stopped(i).folder, stopped(i).name), [root, filesep], ''), filesep, '/'));
end
if nbad == 0 && isempty(stopped)
    fprintf('all expected files are there\n');
else
    fprintf('%d file(s) missing or empty, %d run(s) stopped\n', nbad, numel(stopped));
end
nbad = nbad + numel(stopped);
end
