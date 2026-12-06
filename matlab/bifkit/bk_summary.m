function bk_summary(res)
%BK_SUMMARY  Printed report: conservation laws, branches, events, multistability windows, shape.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
lo = res.lam_range(1); hi = res.lam_range(2);
fprintf('%s: bifurcation parameter %s in [%g, %g]\n', res.model.name, res.lam_name, lo, hi);
C = res.conservation;
if size(C, 1)
    fprintf('  conservation laws found and used: %d\n', size(C, 1));
    for r = 1:size(C, 1)
        t = {};
        for j = find(C(r, :) ~= 0), t{end+1} = sprintf('%g*%s', C(r, j), res.model.var_names{j}); end %#ok<AGROW>
        fprintf('     %s = const\n', strjoin(t, ' + '));
    end
end
fprintf('  branches: %d  (closed curves / isolas: %d)\n', numel(res.branches), sum([res.branches.closed]));
for k = 1:numel(res.branches)
    b = res.branches(k);
    iso = ''; if b.closed, iso = ', CLOSED (isola)'; end
    fprintf('   [%d] %-16s %5d points, %s %.6g .. %.6g, ends: %s%s\n', k, b.source, numel(b.lam), ...
            res.lam_name, min(b.lam), max(b.lam), strjoin(b.ends, ', '), iso);
end
T = bk_events_table(res);
if ~isempty(T)
    fprintf('  events (refined):\n');
    lines = {}; cnt = [];                        % the same line is printed once, with the number of points
    for r = T
        extra = '';
        if strcmp(r.type, 'HB')
            extra = sprintf('  period = %.4g, l1 = %.3g (%s)', r.period, r.l1, r.criticality);
        end
        np = ''; if ~r.physical, np = '  (non-physical)'; end
        line = sprintf('   %s  %s = %.6g  branch %d%s%s', r.type, res.lam_name, r.value, r.branch, np, extra);
        q = find(strcmp(lines, line), 1);
        if isempty(q), lines{end+1} = line; cnt(end+1) = 1; else, cnt(q) = cnt(q) + 1; end %#ok<AGROW>
    end
    for q = 1:numel(lines)
        if cnt(q) > 1
            fprintf('%s  (%d points of the branch at this value)\n', lines{q}, cnt(q));
        else
            fprintf('%s\n', lines{q});
        end
    end
end
w = bk_windows(res);
if ~isempty(w)
    fprintf('  multistability windows (physical, stable states >= 2):\n');
    for r = 1:size(w, 1), fprintf('     %.6g .. %.6g   (%d stable states)\n', w(r, 1), w(r, 2), w(r, 3)); end
end
fprintf('  shape: %s\n', bk_describe(res));
if isfield(res, 'root_check') && ~isempty(res.root_check)
    rc = res.root_check; miss = rc(rc(:, 3) < rc(:, 2), 1);
    if isempty(miss), tail = 'all lie on the traced branches';
    else, tail = ['NOT on traced branches at ', num2str(miss', '%.6g ')]; end
    fprintf('  exhaustive check (homotopy): %d physical steady states at %d parameter values; %s\n', sum(rc(:, 2)), size(rc, 1), tail);
end
end
