function T = bk_runtime_summary(file)
%BK_RUNTIME_SUMMARY  Table of the runs in <root>/logs/runtime_report.csv (<root> = bk_root) (the latest top-level run
%   of each script) with wall-clock time, workers and core-hours, the hardware, and a paragraph for
%   the methods section ("Software, hardware and computational cost"). Also written to
%   runtime_logs/runtime_summary.txt.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 1 || isempty(file)
    file = fullfile(bk_root(), 'logs', 'runtime_report.csv');
end
A = readtable(file, 'Delimiter', ',', 'TextType', 'char');
A = A(A.level == 1, :);
[~, last] = unique(A.run, 'last');                    % latest run of each script
T = A(sort(last), {'run', 'wall_s', 'workers', 'core_hours', 'cpu', 'cores', 'ram_gb', 'matlab', 'host'});
lines = {};
lines{end+1} = sprintf('%-36s %12s %8s %12s', 'run', 'wall clock', 'workers', 'core-hours');
for i = 1:height(T)
    lines{end+1} = sprintf('%-36s %12s %8d %12.4g', T.run{i}, hms(T.wall_s(i)), T.workers(i), T.core_hours(i)); %#ok<AGROW>
end
lines{end+1} = sprintf('%-36s %12s %8s %12.4g', 'total', hms(sum(T.wall_s)), '', sum(T.core_hours));
hw = unique(strcat(T.cpu, ' |', cellfun(@(c, r, m) sprintf(' %d cores, %.0f GB RAM, MATLAB %s', c, r, m), ...
            num2cell(T.cores), num2cell(T.ram_gb), T.matlab, 'UniformOutput', false)));
lines{end+1} = '';
lines{end+1} = 'Hardware:';
for i = 1:numel(hw), lines{end+1} = ['  ', hw{i}]; end %#ok<AGROW>
[~, big] = max(T.core_hours);
W = max(T.workers);
R = A(sort(last), :); r = R(big, :);
p = sprintf(['All computations were run on a computer with %s (%d cores, %d logical processors) and %.0f GB RAM ' ...
    '(%s), with MATLAB R%s. The loops over parameter sets are embarrassingly parallel and were run with ' ...
    'parfor on %d workers. In total the %d scripts used %.3g core-hours (%s wall clock); the largest, %s, ' ...
    'used %.3g core-hours (%s wall clock on %d workers).'], r.cpu{1}, r.cores, r.threads, r.ram_gb, r.os{1}, ...
    r.matlab{1}, W, height(T), sum(T.core_hours), hms(sum(T.wall_s)), T.run{big}, T.core_hours(big), ...
    hms(T.wall_s(big)), T.workers(big));
if W == 0
    p = strrep(p, sprintf('The loops over parameter sets are embarrassingly parallel and were run with parfor on %d workers. ', W), 'All runs used one core. ');
end
if T.workers(big) == 0, p = strrep(p, sprintf(' wall clock on %d workers).', 0), ' wall clock).'); end
if numel(hw) > 1, p = [p, ' (The runs used more than one computer; see the hardware list.)']; end
lines{end+1} = '';
lines{end+1} = 'Methods paragraph (edit as needed):';
lines{end+1} = p;
txt = strjoin(lines, newline);
fprintf('%s\n', txt);
fid = fopen(fullfile(fileparts(file), 'runtime_summary.txt'), 'w'); fprintf(fid, '%s\n', txt); fclose(fid);
end

function s = hms(t)
h = floor(t / 3600); m = floor(mod(t, 3600) / 60); sec = mod(t, 60);
if h > 0, s = sprintf('%dh %02dmin', h, m); elseif m > 0, s = sprintf('%dmin %02.0fs', m, sec); else, s = sprintf('%.1fs', sec); end
end
