function txt = bk_describe(res)
%BK_DESCRIBE  Plain-language description of the diagram (physical part, inside the range).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
w = bk_windows(res); w_all = w;
lo = res.lam_range(1); hi = res.lam_range(2); tol = 1e-3 * (hi - lo);
ev = res.events;
lpb = zeros(1, numel(res.branches));
for e = ev
    if strcmp(e.kind, 'LP') && bkx_physical(res.sys, e.x', e.lam) && e.lam >= lo && e.lam <= hi
        lpb(e.branch) = lpb(e.branch) + 1;
    end
end
iso = find(arrayfun(@(b) b.closed && any(b.physical), res.branches));
parts = {};
if ~isempty(iso), parts{end+1} = sprintf('isola: %d closed branch(es) detached from the main curve', numel(iso)); end
if isempty(w)
    parts{end+1} = 'no multistability in range';
else
    bpl = [];
    % branch points of the physical part only (a branch point on a non-physical branch creates no window)
    for e = ev, if strcmp(e.kind, 'BP') && e.lam >= lo && e.lam <= hi && bkx_physical(res.sys, e.x', e.lam), bpl(end+1) = e.lam; end, end %#ok<AGROW>
    pf = false(size(w, 1), 1);
    for r = 1:size(w, 1)
        pf(r) = any(abs(w(r, 1) - bpl) < tol | abs(w(r, 2) - bpl) < tol);
    end
    if any(pf)
        parts{end+1} = ['multistability created at a branch point (pitchfork: mirror-image asymmetric states) [', ...
                        wtxt(w(pf, :)), ']'];
        w = w(~pf, :);
    end
    if isempty(w)
    elseif any(w(:, 1) <= lo + tol) || any(w(:, 2) >= hi - tol)
        parts{end+1} = ['multistability extending to the end of the scanned range (irreversible within the range) [', wtxt(w), ']'];
    elseif size(w, 1) == 1
        parts{end+1} = ['one bistable window (S-shaped/hysteresis) [', wtxt(w), ']'];
    else
        main = find(lpb >= 4); main = setdiff(main, iso);
        if ~isempty(main), shape = 'mushroom (two bistable windows on one connected curve)';
        else, shape = 'two or more bistable windows'; end
        parts{end+1} = [shape, ' [', wtxt(w), ']'];
    end
end
if ~isempty(w_all) && max(w_all(:, 3)) >= 3, parts{end+1} = 'tristability present'; end
nhb = 0; bps = struct('lam', {}, 'x', {});      % physical branch points; one found on both crossing branches counts once
for e = ev
    if strcmp(e.kind, 'HB') && bkx_physical(res.sys, e.x', e.lam) && e.lam >= lo && e.lam <= hi, nhb = nhb + 1; end
    if strcmp(e.kind, 'BP') && e.lam >= lo && e.lam <= hi && bkx_physical(res.sys, e.x', e.lam)
        dup = false;
        for f = bps, if abs(f.lam - e.lam) < 1e-4 * (hi - lo) && bkx_same_state(f.x, e.x), dup = true; end, end
        if ~dup, bps(end+1) = struct('lam', e.lam, 'x', e.x); end %#ok<AGROW>
    end
end
nbp = numel(bps);
if nhb, parts{end+1} = sprintf('%d Hopf point(s): oscillations possible (check by following the limit cycles)', nhb); end
if nbp, parts{end+1} = sprintf('%d branch point(s) (pitchfork/transcritical)', nbp); end
txt = strjoin(parts, '; ');
end

function s = wtxt(w)
c = arrayfun(@(r) sprintf('%.4g-%.4g', w(r, 1), w(r, 2)), 1:size(w, 1), 'UniformOutput', false);
s = strjoin(c, ', ');
end
