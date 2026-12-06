function [out, label] = bk_shapes(res, var)
%BK_SHAPES  Named response shapes in var (default: last variable), physical part in the range.
%   Every branch is 'main' (reaches the low end of the range), 'isola' (closed) or 'detached'
%   (neither: it starts at a fold and is not connected to the main curve). Each pair of
%   consecutive folds on a branch is 'S' (the fold at the lower parameter value has the higher
%   var: jump up on increase, down on decrease) or 'Z' (the reverse). A fold-free main branch is
%   'monotone' or 'biphasic' (one interior maximum). label e.g. 'main: S+Z (mushroom); detached: 1 fold'.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2 || isempty(var), var = res.model.var_names{end}; end
lo = res.lam_range(1); hi = res.lam_range(2);
eps_ = 1e-6 * (hi - lo) + 1e-6 * lo * res.sys.loglam;
if res.sys.loglam, near_lo = 1e-3 * lo; else, near_lo = 1e-3 * (hi - lo); end
out = struct('branch', {}, 'kind', {}, 'folds', {}, 'pairs', {}, 'trend', {}, 'from_bp', {}, 'has_stable', {}, 'bistable', {});
W = bk_windows(res);                  % a fold pair is named S/Z only where it bounds a bistable window
for k = 1:numel(res.branches)
    b = res.branches(k);
    ph = b.physical & b.lam >= lo - eps_ & b.lam <= hi + eps_;
    if ~any(ph), continue; end
    if b.closed, kind = 'isola';
    elseif min(b.lam(ph)) <= lo + max(eps_, near_lo) || any(b.lam(b.physical) < lo), kind = 'main';   % reaches / crosses the low end
    else, kind = 'detached'; end
    if strcmp(kind, 'detached') && bkx_through_bp(res, b, lo, hi), kind = 'via_bp'; end   % connected at a branch point
    y = bk_output(res.num, var, b.x, b.lam);
    F = zeros(0, 3);
    % the pair of states born at a pitchfork: this branch turns round at a branch point
    from_bp = false;
    for f = res.events
        if strcmp(f.kind, 'BP') && any(f.info.tips == k) && f.lam >= lo && f.lam <= hi && bkx_physical(res.sys, f.x', f.lam), from_bp = true; end
    end
    for e = res.events
        if ~strcmp(e.kind, 'LP') || e.branch ~= k || e.lam < lo || e.lam > hi || ~bkx_physical(res.sys, e.x', e.lam), continue; end
        tip = false;
        for f = res.events
            if strcmp(f.kind, 'BP') && abs(f.lam - e.lam) < 1e-4 * (hi - lo) && bkx_same_state(f.x, e.x), tip = true; end
        end
        if tip, from_bp = true; continue; end
        [~, i] = min(sum((b.x - e.x).^2, 2));
        F(end+1, :) = [i, e.lam, bk_output(res.num, var, e.x, e.lam)]; %#ok<AGROW>
    end
    F = sortrows(F, 1);
    % folds bound windows in pairs along the branch: (1,2), (3,4), ... (the stretch between
    % folds 2 and 3 is the hump between two windows, not a window); pairs are then named in order
    % of increasing parameter so that a mushroom reads S+Z whatever the tracing direction
    pairs = {}; pl = [];
    for q = 1:2:size(F, 1) - 1
        l1 = F(q, 2); y1 = F(q, 3); l2 = F(q+1, 2); y2 = F(q+1, 3);
        if l1 < l2, ylow = y1; yhigh = y2; else, ylow = y2; yhigh = y1; end
        if ylow > yhigh, pn = 'S'; else, pn = 'Z'; end
        a = min(l1, l2); c = max(l1, l2); bist = false;
        for r = 1:size(W, 1)
            if min(c, W(r, 2)) - max(a, W(r, 1)) > 1e-3 * max(c - a, eps), bist = true; end
        end
        if ~bist, pn = [pn, ' (no bistability)']; end   % two folds, but no two stable states between them
        pairs{end+1} = pn; %#ok<AGROW>
        pl(end+1) = 0.5 * (l1 + l2); %#ok<AGROW>
    end
    [~, so] = sort(pl); pairs = pairs(so);
    trend = '';
    if strcmp(kind, 'main') && isempty(F)
        [~, o] = sort(b.lam(ph)); yy = y(ph); yy = yy(o);
        dd = diff(yy); dd = dd(abs(dd) > 1e-9 * (max(abs(yy)) + 1e-300));
        nmax = sum(dd(1:end-1) > 0 & dd(2:end) < 0);
        if nmax == 1, trend = 'biphasic'; elseif nmax == 0, trend = 'monotone'; else, trend = sprintf('%d maxima', nmax); end
    end
    ok = ph & b.stable; bistable = false;  % a stable physical stretch inside a window of >= 2 stable states
    for i = 1:numel(b.lam) - 1
        if ok(i) && ok(i+1)
            for r = 1:size(W, 1)
                if min(max(b.lam(i), b.lam(i+1)), W(r, 2)) - max(min(b.lam(i), b.lam(i+1)), W(r, 1)) > 1e-6 * (hi - lo), bistable = true; end
            end
        end
    end
    out(end+1) = struct('branch', k, 'kind', kind, 'folds', F(:, 2:3), 'pairs', {pairs}, 'trend', trend, 'from_bp', from_bp, 'has_stable', any(ok), 'bistable', bistable); %#ok<AGROW>
end
parts = {};
for d = out
    switch d.kind
        case 'main'
            if ~isempty(d.pairs)
                seq = strjoin(d.pairs, '+');
                switch seq
                    case 'S', nm = 'S-shaped'; case 'Z', nm = 'Z-shaped';
                    case 'S+Z', nm = 'S+Z (mushroom)'; case 'Z+S', nm = 'Z+S (inverted mushroom)';
                    otherwise, nm = seq;
                end
                parts{end+1} = ['main: ', nm]; %#ok<AGROW>
            elseif ~isempty(d.folds)
                if d.bistable, t = '(window reaches the range end)'; else, t = '(no bistability)'; end
                parts{end+1} = sprintf('main: %d fold %s', size(d.folds, 1), t); %#ok<AGROW>
            else
                parts{end+1} = ['main: no fold (', d.trend, ')']; %#ok<AGROW>
            end
        case 'via_bp'
            nf = size(d.folds, 1);
            if d.from_bp && nf == 0, parts{end+1} = 'pitchfork pair (born at a branch point)'; continue; end %#ok<AGROW>
            parts{end+1} = sprintf('through a branch point: %d fold%s (connected, not detached)', nf, repmat('s', 1, double(nf ~= 1))); %#ok<AGROW>
        case 'detached'
            nf = size(d.folds, 1);
            if d.from_bp && nf == 0, parts{end+1} = 'pitchfork pair (born at a branch point)'; continue; end %#ok<AGROW>
            if ~d.has_stable                       % adds no stable state: not bistability
                parts{end+1} = sprintf('detached unstable branch (%d fold%s, no stable part)', nf, repmat('s', 1, double(nf ~= 1))); continue %#ok<AGROW>
            end
            if nf == 1 && d.bistable, t = '1 fold (detached bistability)'; elseif nf == 1, t = '1 fold (no bistability)'; elseif ~isempty(d.pairs), t = strjoin(d.pairs, '+'); else, t = 'no fold in range'; end
            parts{end+1} = ['detached: ', t]; %#ok<AGROW>
        otherwise
            if d.has_stable, parts{end+1} = sprintf('isola (%d folds)', size(d.folds, 1)); %#ok<AGROW>
            else, parts{end+1} = sprintf('isola (%d folds), unstable throughout', size(d.folds, 1)); end %#ok<AGROW>
    end
end
nbp = 0; seen = [];
for e = res.events                 % a branch point found on both crossing branches counts once
    if strcmp(e.kind, 'BP') && e.lam >= lo && e.lam <= hi && bkx_physical(res.sys, e.x', e.lam)
        dup = false;
        for f = seen
            if abs(f.lam - e.lam) < 1e-4 * (hi - lo) && bkx_same_state(f.x, e.x), dup = true; end
        end
        if ~dup, nbp = nbp + 1; seen = [seen, e]; end %#ok<AGROW>
    end
end
if nbp, parts{end+1} = sprintf('%d branch point(s)', nbp); end
label = strjoin(parts, '; ');
end
