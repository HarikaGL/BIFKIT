function [p1, p2] = bk_to_csv(res, path, outputs)
%BK_TO_CSV  All branch points (branch, parameter, stability, physical, variables, outputs) and the
%   events (path_events.csv).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, outputs = {}; end
fid = fopen(path, 'w');
fprintf(fid, '%s\n', strjoin([{'branch', res.lam_name, 'n_unstable', 'stable', 'physical'}, res.model.var_names, outputs], ','));
for k = 1:numel(res.branches)
    b = res.branches(k);
    ex = zeros(numel(b.lam), numel(outputs));
    for j = 1:numel(outputs), ex(:, j) = bk_output(res.num, outputs{j}, b.x, b.lam); end
    for i = 1:numel(b.lam)
        fprintf(fid, '%d,%.15g,%d,%d,%d', k, b.lam(i), b.n_unstable(i), b.stable(i), b.physical(i));
        fprintf(fid, ',%.15g', [b.x(i, :), ex(i, :)]);
        fprintf(fid, '\n');
    end
end
fclose(fid);
[d, nm] = fileparts(path); p2 = fullfile(d, [nm, '_events.csv']);
fid = fopen(p2, 'w');
fprintf(fid, '%s\n', strjoin([{'type', res.lam_name, 'branch', 'physical', 'period', 'l1'}, res.model.var_names], ','));
if ~isempty(res.events)
    [~, ord] = sort([res.events.lam]);
    for e = res.events(ord)
        fprintf(fid, '%s,%.15g,%d,%d,%.15g,%.15g', e.kind, e.lam, e.branch, bkx_physical(res.sys, e.x', e.lam), e.info.period, e.info.l1);
        fprintf(fid, ',%.15g', e.x); fprintf(fid, '\n');
    end
end
fclose(fid); p1 = path;
end
