function A = bk_autophagy_lhs_analyse(key, out, varargin)
%BK_AUTOPHAGY_LHS_ANALYSE  Cleaned bifurcation labels, biological regimes and parameter influence
%   for an LHS result of bk_autophagy_lhs (MATLAB port of analyse_lhs.py used in the report).
%   A = bk_autophagy_lhs_analyse(key, out)            out from bk_autophagy_lhs (store_branches on)
%   A = bk_autophagy_lhs_analyse(key, out, 'plot', true, 'top', 6)
%   A = bk_autophagy_lhs_analyse(key, out, 'csv_file', file)   also writes the per-sample table below as a CSV
%       file (one row per sample; the same columns as lhs_<KEY>_features.csv of write_csv.py)
%
%   Per sample (A.F, struct array):
%     label        codimension-1 label after removing duplicates: folds found twice, period
%                  doubling / torus points at a fold of cycles
%     regime       'survival only (no death state)' | 'graded / monostable death threshold' |
%                  'reversible switch (hysteresis)' | 'irreversible switch' |
%                  'dead or oscillating at baseline'   (death = death variable > 0.5; Model E: BH3 > 0.12,
%                  i.e. apoptosis committed; Model F, which has no death module: ULK1 > 0.5, autophagy ON)
%     multistable, tristable, two_survival_states, two_death_states, coexist, death0,
%     stable_cycles, death_swing (a stable cycle crossing death = 0.5), osc_with_death,
%     no_state (a stress range with no stable steady state),
%     isola, detached, mushroom (from bifkit's shape label), lam_surv_lost
%   Parameter influence (A.influence): for every feature, the Mann-Whitney AUC of log10(p/p0)
%   between samples with and without it (AUC > 0.5: larger parameter favours the feature), the
%   two-sided p-value (normal approximation) and the Benjamini-Hochberg q-value across parameters
%   (features printed and drawn where q < 0.05, as in the report). No toolbox is needed.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

o = struct('plot', true, 'top', 6, 'csv_file', '');
for k = 1:2:numel(varargin), o.(varargin{k}) = varargin{k+1}; end
% model [BIFKIT]
[model, ~] = bk_autophagy_model(key);
dvar = struct('A', 'DEATH', 'B', 'DEATH', 'C', 'APOA', 'D', 'Casp', 'E', 'BH3', 'F', 'ULK1', 'H1', 'ATG', 'H2', 'ATG', 'H3', 'ATG', 'H2M', 'ATG', 'H3M', 'ATG');
% threshold: death for A-D; apoptosis commitment BH3 >= BCL2mit = 0.12 for E; autophagy ON for F
thr = struct('A', 0.5, 'B', 0.5, 'C', 0.5, 'D', 0.5, 'E', 0.12, 'F', 0.5, 'H1', 0.5, 'H2', 0.5, 'H3', 0.5, 'H2M', 0.5, 'H3M', 0.5); th = thr.(upper(key));
j = find(strcmp(model.var_names, dvar.(upper(key))));
lo = out.prange(1); hi = out.prange(2); logp = lo > 0;
if logp, grid = logspace(log10(lo), log10(hi), 400); else, grid = linspace(lo, hi, 600); end
if logp, dist = @(a, b) abs(log(a ./ b)) / log(hi / lo); else, dist = @(a, b) abs(a - b) / (hi - lo); end
i0 = find(abs(grid - (~logp) * 0 - logp * lo) == min(abs(grid - (~logp) * 0 - logp * lo)), 1);
pos = grid >= (logp * lo);

F = struct([]);
for s = out.samples(:)'
    f = struct('index', s.index, 'error', ~isempty(s.error), 'label', 'error', 'regime', '', ...
        'multistable', false, 'tristable', false, 'two_survival_states', false, 'two_death_states', false, ...
        'coexist', false, 'death0', false, 'surv0', false, 'stable_cycles', false, 'death_swing', false, ...
        'osc_with_death', false, 'no_state', false, 'isola', false, 'detached', false, 'mushroom', false, 'lam_surv_lost', NaN, ...
        'nLP', 0, 'HB_super', 0, 'HB_sub', 0, 'LPC', 0, 'PD', 0, 'NS', 0, 'SNIPER', 0, 'HOM', 0, 'shape', s.shape_label);
    if ~f.error
        ev = s.events; ty = {ev.type}; la = [ev.lam];
        hb = la(strcmp(ty, 'HB_super') | strcmp(ty, 'HB_sub'));
        lpcAll = la(strcmp(ty, 'LPC'));
        f.nLP = numel(unique(round(la(strcmp(ty, 'LP')), 5)));
        f.HB_super = numel(unique(round(la(strcmp(ty, 'HB_super')), 4)));
        f.HB_sub = numel(unique(round(la(strcmp(ty, 'HB_sub')), 4)));
        f.LPC = numel(unique(round(lpcAll, 4)));     % every fold of cycles found by bifkit is kept
        for t = {'PD', 'NS'}
            v = la(strcmp(ty, t{1}));
            f.(t{1}) = numel(unique(round(v(arrayfun(@(x) all(dist(x, lpcAll) > 1e-3), v)), 4)));
        end
        f.SNIPER = numel(unique(round(la(strcmp(ty, 'SNIPER')), 4))); f.HOM = numel(unique(round(la(strcmp(ty, 'HOM')), 4)));
        types = {'LP', 'HB_super', 'HB_sub', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM'};
        cnt = [f.nLP, f.HB_super, f.HB_sub, f.LPC, f.PD, f.NS, f.SNIPER, f.HOM];
        if any(cnt), f.label = strjoin(types(cnt > 0), '+'); else, f.label = 'non-singular'; end
        sl = s.shape_label;
        f.isola = ~isempty(strfind(sl, 'isola')) || (s.n_isolas > 0);
        f.detached = ~isempty(regexp(sl, 'detached: (?!no fold)', 'once'));
        f.mushroom = ~isempty(strfind(sl, 'mushroom'));
        % stable physical states on the grid, deduplicated
        nst = zeros(size(grid)); nd = nst; states = cell(size(grid));
        for b = s.branches(:)'
            ok = b.stable & b.physical;
            for i = 1:numel(b.lam) - 1
                if ~(ok(i) && ok(i+1)), continue; end
                a = min(b.lam(i), b.lam(i+1)); c = max(b.lam(i), b.lam(i+1));
                for g = find(grid >= a & grid <= c)
                    w = 0; if b.lam(i+1) ~= b.lam(i), w = (grid(g) - b.lam(i)) / (b.lam(i+1) - b.lam(i)); end
                    xs = b.x(i, :) + w * (b.x(i+1, :) - b.x(i, :));
                    dup = false;
                    for q = 1:numel(states{g}), if norm(xs - states{g}{q}) < 1e-3 * (1 + norm(states{g}{q})), dup = true; break; end, end
                    if ~dup, states{g}{end+1} = xs; nst(g) = nst(g) + 1; nd(g) = nd(g) + (xs(j) > th); end
                end
            end
        end
        nsv = nst - nd;
        f.multistable = any(nst(pos) >= 2); f.tristable = any(nst(pos) >= 3);
        f.two_survival_states = any(nsv(pos) >= 2); f.two_death_states = any(nd(pos) >= 2);
        f.no_state = any(nst(pos) == 0);     % stress range with no stable steady state
        f.surv0 = nsv(i0) > 0; f.death0 = nd(i0) > 0; f.coexist = any(pos & nsv > 0 & nd > 0);
        sl_ = grid(pos & nsv > 0);
        if ~isempty(sl_), f.lam_surv_lost = max(sl_); if max(sl_) >= 0.999 * grid(end), f.lam_surv_lost = Inf; end, end
        for a = s.amplitude(:)'
            st = logical(a.stable);
            if any(st)
                f.stable_cycles = true;
                if any(a.xmax(st) > th) && any(a.xmin(st) < th), f.death_swing = true; end
                for lc = reshape(a.lam(st), 1, [])
                    [~, g] = min(abs(grid - lc)); if nd(g) > 0, f.osc_with_death = true; end
                end
            end
        end
        if ~f.death0 && ~any(nd(pos) > 0) && f.surv0, f.regime = 'survival only (no death state)';
        elseif ~f.surv0, f.regime = 'dead or oscillating at baseline';
        elseif f.death0, f.regime = 'irreversible switch';
        elseif f.coexist, f.regime = 'reversible switch (hysteresis)';
        else, f.regime = 'graded / monostable death threshold'; end
    end
    if isempty(F), F = f; else, F(end+1) = f; end %#ok<AGROW>
end
A.F = F; ok = ~[F.error];
if ~isempty(o.csv_file)
    % per-sample table of the analysis: label, regime, shape, counts of the bifurcation points, features
    cols = {'nLP', 'HB_super', 'HB_sub', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM', 'multistable', 'tristable', 'two_survival_states', ...
            'two_death_states', 'coexist', 'death0', 'stable_cycles', 'death_swing', 'osc_with_death', 'no_state', 'isola', ...
            'detached', 'mushroom', 'lam_surv_lost'};
    fid = fopen(o.csv_file, 'w');
    fprintf(fid, 'index,label,regime,shape%s\n', sprintf(',%s', cols{:}));
    for f = F
        fprintf(fid, '%d,"%s","%s","%s"', f.index, f.label, f.regime, strrep(f.shape, '"', '""'));
        for c = cols
            if f.error, fprintf(fid, ','); else, fprintf(fid, ',%.10g', double(f.(c{1}))); end
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    fprintf('wrote %s\n', o.csv_file);
end
fprintf('\nModel %s: %d samples (%d failed)\n', key, numel(F), sum(~ok));
[u, ~, ic] = unique({F(ok).label}); n = accumarray(ic(:), 1); [n, q] = sort(n, 'descend');
fprintf('Cleaned classes:\n'); for k = 1:numel(q), fprintf('  %4d  %s\n', n(k), u{q(k)}); end
[u, ~, ic] = unique({F(ok).regime}); n = accumarray(ic(:), 1); [n, q] = sort(n, 'descend');
fprintf('Biological regimes:\n'); for k = 1:numel(q), fprintf('  %4d  %s\n', n(k), u{q(k)}); end

% --- parameter influence (Mann-Whitney AUC)
L = log10(out.X ./ sqrt(min(out.X, [], 1) .* max(out.X, [], 1))); L = L(ok, :); Fo = F(ok);
feats = {'multistable', 'tristable', 'two_survival_states', 'two_death_states', 'coexist', 'death0', ...
         'stable_cycles', 'death_swing', 'osc_with_death', 'no_state', 'isola', 'detached', 'mushroom'};
for t = {'HB_super', 'HB_sub', 'LPC', 'PD', 'SNIPER', 'HOM'}, feats{end+1} = t{1}; end %#ok<AGROW>
A.influence = struct();
for ft = feats
    y = arrayfun(@(f) logical(f.(ft{1}) > 0), Fo);
    if sum(y) < 4 || sum(~y) < 4, continue; end
    auc = zeros(1, numel(out.names)); pv = auc;
    for k = 1:numel(out.names)
        r = tiedrank_local(L(:, k)); n1 = sum(y); n0 = sum(~y);
        U = sum(r(y)) - n1 * (n1 + 1) / 2; auc(k) = U / (n1 * n0);
        z = (U - n1 * n0 / 2) / sqrt(n1 * n0 * (n1 + n0 + 1) / 12); pv(k) = erfc(abs(z) / sqrt(2));
    end
    m = numel(pv); [ps, oi] = sort(pv); qv = zeros(size(pv));
    qq = ps .* m ./ (1:m); for i = m-1:-1:1, qq(i) = min(qq(i), qq(i+1)); end; qv(oi) = min(qq, 1);
    A.influence.(ft{1}) = struct('n', sum(y), 'auc', auc, 'p', pv, 'q', qv);
    [~, srt] = sort(abs(auc - 0.5), 'descend'); srt = srt(qv(srt) < 0.05);
    if ~isempty(srt)
        fprintf('%-22s n=%3d: ', ft{1}, sum(y));
        top = srt(1:min(o.top, numel(srt)));
        args = [reshape(out.names(top), 1, []); num2cell(reshape(auc(top), 1, []))];   % name, AUC pairs
        fprintf('%s %.2f  ', args{:});
        fprintf('\n');
    end
end
if o.plot && ~isempty(fieldnames(A.influence))
    fn = fieldnames(A.influence); M = zeros(numel(fn), numel(out.names));
    for k = 1:numel(fn), M(k, :) = (A.influence.(fn{k}).auc - 0.5) .* (A.influence.(fn{k}).q < 0.05); end
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 13 4.2]);
    imagesc(M, [-0.5 0.5]); colormap(redblue_local()); cb = colorbar;
    ylabel(cb, {'influence: AUC - 0.5', '(0 where q >= 0.05)'});
    set(gca, 'XTick', 1:numel(out.names), 'XTickLabel', out.names, 'XTickLabelRotation', 60, ...
             'YTick', 1:numel(fn), 'YTickLabel', strrep(fn, '_', ' '));
    title(sprintf('Model %s: AUC - 0.5 where BH q < 0.05 (red: larger parameter favours the feature)', key));
end
end

function r = tiedrank_local(x)
[xs, i] = sort(x(:)); r = zeros(size(xs)); k = 1; n = numel(xs);
while k <= n
    m = k; while m < n && xs(m+1) == xs(k), m = m + 1; end
    r(k:m) = (k + m) / 2; k = m + 1;
end
r(i) = r;
end

function c = redblue_local()
t = linspace(0, 1, 128)';
c = [[t; ones(128, 1)], [t; flipud(t)], [ones(128, 1); flipud(t)]];
end
