function picked = bk_autophagy_lhs_gallery(key, out, A)
%BK_AUTOPHAGY_LHS_GALLERY  One representative bifurcation diagram for every class found by LHS
%   (MATLAB port of gallery.py; report Figs 25-28).
%   picked = bk_autophagy_lhs_gallery(key, out, A)
%     out : result of bk_autophagy_lhs (store_branches on)     A : result of bk_autophagy_lhs_analyse
%   Each panel is drawn from the stored branches: solid = stable, dashed = unstable steady state,
%   green lines = limit-cycle maximum and minimum (solid: stable, dotted: unstable), thin black lines = folds, magenta dotted lines = Hopf points. The death
%   variable is plotted, except for the panels about extra states (detached branch, tristability,
%   two survival states), which plot the variable that best separates the stable states.
%   picked : struct array (class, index, n = number of samples in the class, label).
%   The sample drawn for a class is the first sample of that class (lowest sample number) that was not
%   drawn for an earlier class, the same rule as gallery.py. Every kind of line is named once, so that
%   the legend made when the figure is saved (bk_savefig) lists the kinds of line that appear.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

% model [BIFKIT]
[model, ~] = bk_autophagy_model(key);
dvar = struct('A', 'DEATH', 'B', 'DEATH', 'C', 'APOA', 'D', 'Casp', 'E', 'BH3', 'F', 'ULK1', 'H1', 'ATG', 'H2', 'ATG', 'H3', 'ATG', 'H2M', 'ATG', 'H3M', 'ATG');
jd = find(strcmp(model.var_names, dvar.(upper(key))));
avar = struct('A', 'AUTA', 'B', 'AUEX', 'C', 'AUTA', 'D', 'Beca', 'E', 'ATPHG', 'F', 'AMPK', 'H1', 'ULK1', 'H2', 'ULK1', 'H3', 'AMPK', 'H2M', 'ULK1', 'H3M', 'AMPK');
ja = find(strcmp(model.var_names, avar.(upper(key))), 1); if isempty(ja), ja = 1; end
F = A.F; ok = ~[F.error]; F = F(ok); S = out.samples(ok);
lo = out.prange(1); hi = out.prange(2);
C = { 'Published-like: reversible S-switch', @(f) strncmp(f.regime, 'reversible', 10) && f.nLP == 2 && ~f.detached && ~f.isola && ~f.stable_cycles, 'death'
      'Irreversible switch (death at baseline coexists)', @(f) strcmp(f.regime, 'irreversible switch') && ~f.stable_cycles, 'death'
      'Graded, monostable death threshold',  @(f) strncmp(f.regime, 'graded', 6) && f.nLP == 0, 'death'
      'Survival only: death never reached',  @(f) strncmp(f.regime, 'survival only', 13), 'death'
      'Detached bistable branch',            @(f) f.detached && ~f.isola, 'best'
      'Isola (closed branch)',               @(f) f.isola, 'death'
      'Mushroom',                            @(f) f.mushroom, 'death'
      'Tristability',                        @(f) f.tristable, 'best'
      'Two survival states (autophagy-low / -high)', @(f) f.two_survival_states && ~f.tristable, 'best'
      'Supercritical Hopf: stable oscillation', @(f) f.HB_super > 0 && f.stable_cycles && ~f.HOM && ~f.SNIPER, 'death'
      'Subcritical Hopf with fold of cycles', @(f) f.HB_sub > 0 && f.LPC > 0, 'death'
      'Subcritical Hopf (hard onset)',       @(f) f.HB_sub > 0 && f.LPC == 0, 'death'
      'Homoclinic end of cycles',            @(f) f.HOM > 0, 'death'
      'SNIPER (infinite-period onset)',      @(f) f.SNIPER > 0, 'death'
      'Period doubling',                     @(f) f.PD > 0, 'death'
      'No stable steady state (oscillation only)', @(f) no_state(f), 'death' };
picked = struct('class', {}, 'index', {}, 'n', {}, 'label', {}, 'var', {});
used = [];
for c = 1:size(C, 1)
    hit = find(arrayfun(C{c, 2}, F));
    if isempty(hit), continue; end
    has = arrayfun(@(i) ~isempty(S(i).branches), hit);            % samples with stored branches, if there are any
    cand = hit; if any(has), cand = hit(has); end
    fresh = setdiff(cand, used, 'stable'); if isempty(fresh), fresh = cand; end
    i = fresh(1); used(end+1) = i; %#ok<AGROW>                    % the first sample of the class not yet drawn
    picked(end+1) = struct('class', C{c, 1}, 'index', F(i).index, 'n', numel(hit), 'label', F(i).label, 'var', C{c, 3}); %#ok<AGROW>
    sel{numel(picked)} = i; %#ok<AGROW>
end
n = numel(picked); nc = 4; nr = ceil(n / nc);
figure('Color', 'w', 'Units', 'inches', 'Position', [0.4 0.4 13, 3.4 * nr], 'Name', sprintf('LHS gallery, Model %s', key));
seen = {};                                                % kinds of line that have their legend name already
for p = 1:n
    i = sel{p}; s = S(i); ax = subplot(nr, nc, p); hold(ax, 'on');
    j = jd; if strcmp(picked(p).var, 'best'), j = best_var(s, lo, hi, model.var_names, key, ja); end
    % the same line styles, markers and font sizes as gallery.py (Python)
    for e = s.events(:)'                                 % folds: thin black lines; Hopf points: magenta dotted lines
        if strcmp(e.type, 'LP')
            xline(ax, e.lam, 'Color', 'k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
            [h, seen] = named(plot(ax, NaN, NaN, '-', 'Color', 'k', 'LineWidth', 0.8), 'LP (fold): parameter value', true, seen); %#ok<ASGLU>
        end
        if any(strcmp(e.type, {'HB_super', 'HB_sub'}))
            xline(ax, e.lam, ':', 'Color', [1 0 1], 'LineWidth', 1.5, 'HandleVisibility', 'off');
            [h, seen] = named(plot(ax, NaN, NaN, ':', 'Color', [1 0 1], 'LineWidth', 1.5), 'HB (Hopf): parameter value', true, seen); %#ok<ASGLU>
        end
    end
    for b = s.branches(:)'
        st = logical(b.stable) & logical(b.physical); un = ~logical(b.stable) & logical(b.physical);
        y = b.x(:, j); ys = y; ys(~st) = NaN; yu = y; yu(~un) = NaN;
        [h, seen] = named(plot(ax, b.lam, ys, '-', 'Color', [0 0.447 0.741], 'LineWidth', 3), 'stable steady state', any(st), seen); %#ok<ASGLU>
        [h, seen] = named(plot(ax, b.lam, yu, '--', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.5), 'unstable steady state', any(un), seen); %#ok<ASGLU>
    end
    if strcmp(picked(p).var, 'death')
        for a = s.amplitude(:)'
            if isempty(a.lam), continue; end
            st = logical(a.stable);
            % maximum and minimum of the limit cycles as lines along the cycle branch, as in the other figures:
            % stable solid, unstable dotted, both green; a small dot marks each computed cycle
            for cc = {{st, [0.13 0.55 0.13], '-', 2.0, 'stable limit cycle (min, max)'}, {~st, [0.13 0.55 0.13], ':', 1.5, 'unstable limit cycle (min, max)'}}
                m = cc{1}{1}; col = cc{1}{2};
                for yv = {a.xmax, a.xmin}
                    y = double(yv{1}(:)); y(~m(:)) = NaN;
                    [h, seen] = named(plot(ax, a.lam(:), y, 'LineStyle', cc{1}{3}, 'LineWidth', cc{1}{4}, 'Color', col, 'Marker', 'o', 'MarkerSize', 2, 'MarkerFaceColor', col), cc{1}{5}, any(m), seen); %#ok<ASGLU>
                end
            end
        end
    end
    set(ax, 'XScale', 'log', 'FontSize', 8); xlim(ax, [lo hi]); box(ax, 'on');
    vn = model.var_names{j};
    if ~any(strcmpi(key, {'E', 'F', 'H1', 'H2', 'H3', 'H2m', 'H3m'}))   % fixed y range as in gallery.py
        top = 1; if strcmpi(key, 'C') && strncmp(vn, 'AUT', 3), top = 2; elseif strcmp(vn, 'Bcl2t'), top = 5.2; end
        ylim(ax, [-0.03, 1.03 * top]);
    end
    ycol = 'k'; if strcmp(picked(p).var, 'best'), ycol = [0.72 0.53 0.04]; end
    ylabel(ax, vn, 'FontSize', 11, 'Color', ycol); if p > n - nc, if strcmpi(key, 'E'), xlabel(ax, 'cisplatin C', 'FontSize', 11); elseif any(strcmpi(key, {'H2m', 'H3m'})), xlabel(ax, 'total mTORC1 (mTORT)', 'FontSize', 11); else, xlabel(ax, 'stress', 'FontSize', 11); end, end
    t = picked(p).class;                                                  % class names as in gallery.py
    if any(strcmpi(key, {'H1', 'H2', 'H3', 'H2m', 'H3m'}))
        t = strrep(strrep(strrep(strrep(t, 'death never reached', 'autophagy never induced'), 'death at baseline', 'autophagy on at baseline'), 'death threshold', 'ATG induction'), 'Two survival states (autophagy-low / -high)', 'Two ATG-low states');
    elseif strcmpi(key, 'F')
        t = strrep(strrep(strrep(strrep(t, 'death never reached', 'ULK1 never induced'), 'death at baseline', 'ULK1 on at baseline'), 'death threshold', 'ULK1 induction'), 'Two survival states (autophagy-low / -high)', 'Two ULK1-low states (rest / primed)');
    elseif strcmpi(key, 'E')
        t = strrep(t, 'Two survival states (autophagy-low / -high)', 'Two survival states');
    end
    t = sprintf('%s  (%d/%d)', t, picked(p).n, numel(F));               % long class names on two lines,
    k = find(t(1:min(end, 34)) == ' ', 1, 'last');                       % so they do not run into the next panel
    if numel(t) > 34 && ~isempty(k), t = {t(1:k-1), t(k+1:end)}; else, t = {t}; end
    title(ax, [t, {sprintf('#%d  %s', picked(p).index, strrep(picked(p).label, '_', '\_'))}], 'FontSize', 10);
end
sgtitle(sprintf('Model %s: classes of bifurcation diagram across %d LHS samples (rate constants 0.1-10x)', key, numel(F)), 'FontSize', 12);
end

function tf = no_state(f)
tf = isfield(f, 'no_state') && f.no_state;
end

function [h, seen] = named(h, text, shown, seen)
% legend name of a kind of line: given once, to the first line of that kind that has points
if shown && ~any(strcmp(seen, text))
    set(h, 'DisplayName', text); seen{end+1} = text;
else
    set(h, 'HandleVisibility', 'off');
end
end

function bj = best_var(s, lo, hi, names, key, ja)
% variable with the largest spread between coexisting stable states (as best_var of gallery.py: the
% search starts from the autophagy variable ja; model E leaves out the input S; model C halves the
% spread of the autophagy variables, whose total is 2)
grid = logspace(log10(lo), log10(hi), 200); best = -1; bj = ja;
for v = 1:numel(names)
    if strcmpi(key, 'E') && strcmp(names{v}, 'S'), continue; end
    spread = 0;
    for g = grid
        vals = [];
        for b = s.branches(:)'
            ok = logical(b.stable) & logical(b.physical);
            for i = 1:numel(b.lam) - 1
                if ok(i) && ok(i+1) && min(b.lam(i:i+1)) <= g && g <= max(b.lam(i:i+1)), vals(end+1) = b.x(i, v); end %#ok<AGROW>
            end
        end
        if numel(vals) > 1
            sc = 1; if strcmpi(key, 'C') && strncmp(names{v}, 'AUT', 3), sc = 2; end
            spread = max(spread, (max(vals) - min(vals)) / sc);
        end
    end
    if spread > best, best = spread; bj = v; end
end
end
