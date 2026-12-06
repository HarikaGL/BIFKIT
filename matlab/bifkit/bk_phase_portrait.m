function ax = bk_phase_portrait(res, xvar, yvar, lam, varargin)
%BK_PHASE_PORTRAIT  Phase portrait at one value of the bifurcation parameter: the plane of two state
%   variables with trajectories, steady states, nullclines and the limit cycle (as phase_portrait in
%   bifkit.py).
%   ax = bk_phase_portrait(res, 'x', 'y', lam)
%   ax = bk_phase_portrait(res, 'x', 'y', lam, 'cycles', cy, 'n_starts', 5, 'xlim', [], 'ylim', [], ...
%            't_end', [], 'x0', [], 'nullclines', true, 'show_nonphysical', false, 'ax', [], ...
%            'arrows', true, 'separatrix', true, 'max_evals', 1e5, 'logx', false, 'logy', false)
%     res         result of bk_bifurcation; its branches give the steady states at lam and their stability
%     xvar, yvar  the two state variables on the axes
%     lam         value of the bifurcation parameter
%     cycles      optional: result of bk_limit_cycles (or a cell array of them); the limit cycle at lam is drawn
%     n_starts    trajectories start on an n_starts x n_starts grid of the plotted window
%     xlim, ylim  window (default: around the steady states and the cycle)
%     t_end       integration time of every trajectory (default: from the slowest eigenvalue at the
%                 steady states and the period of the cycle)
%     x0          values of the other variables at the starting points, for models with more than two
%                 variables (default: the first steady state at lam); the portrait is then a projection.
%                 With conservation laws every start is moved onto the conservation manifold.
%     nullclines  drawn for models with exactly two variables (dx/dt = 0 and dy/dt = 0)
%     arrows      an arrowhead on every trajectory, at half of its length, shows the direction of time
%     separatrix  for models with exactly two variables: the stable manifold of every saddle (the
%                 curve that separates the starting states going to different attractors), found by
%                 integration backward in time from the saddle along its stable eigenvector
%     max_evals   limit of the work for one curve: largest number of evaluations of the right-hand
%                 side (does not depend on the machine). A trajectory that reaches it is drawn up to
%                 there, and a note is printed; raise max_evals (or give t_end) to follow it longer.
%     logx, logy  logarithmic axis for xvar, yvar (positive states spread over several decades): the
%                 window, the starting grid, the arrowheads and the nullcline grid are then laid out
%                 in the logarithm of the variable
%   Drawn: trajectories thin grey with a dot at the start; stable steady states filled circles,
%   unstable ones open circles; the limit cycle green (solid stable, dotted unstable). All items have
%   names, so legend(ax, 'show') or bk_savefig lists them.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('cycles', [], 'n_starts', 5, 'xlim', [], 'ylim', [], 't_end', [], 'x0', [], ...
    'nullclines', true, 'show_nonphysical', false, 'ax', [], 'arrows', true, 'separatrix', true, 'max_evals', 1e5, ...
    'logx', false, 'logy', false), varargin{:});
model = res.model; num = res.num; sys = res.sys; names = model.var_names; n = numel(names);
ix = find(strcmp(names, bkx_key(model, xvar)), 1); iy = find(strcmp(names, bkx_key(model, yvar)), 1);
if isempty(ix) || isempty(iy), error('bifkit:phase', 'xvar and yvar must be state variables of the model'); end
if isempty(o.ax), figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.6 4.8]); ax = gca; else, ax = o.ax; end
hold(ax, 'on');
% steady states at lam: every crossing of a branch with the parameter value
EQ = zeros(0, n); ST = false(0, 1);
for b = res.branches
    for i = 1:numel(b.lam) - 1
        a = b.lam(i); c = b.lam(i+1);
        if (a - lam) * (c - lam) <= 0 && a ~= c
            t = (lam - a) / (c - a);
            if t < 0.5, j = i; else, j = i + 1; end
            if ~(b.physical(j) || o.show_nonphysical), continue; end
            xe = (1 - t) * b.x(i, :) + t * b.x(i+1, :);
            dup = false;
            for q = 1:size(EQ, 1), if bkx_same_state(EQ(q, :), xe), dup = true; end, end
            if ~dup, EQ(end+1, :) = xe; ST(end+1, 1) = logical(b.stable(j)); end %#ok<AGROW>
        end
    end
end
P = num.P; if num.jlam, P(num.jlam) = lam; end
rhs = @(t, x) real(num.F(x, P));
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-11, 'Jacobian', @(t, x) bk_J(num, x, lam));
% limit cycles at lam: for the stable and for the unstable part of the branches that cover lam, the
% stored orbit nearest to lam (so both cycles are drawn where a stable and an unstable cycle coexist,
% as after a fold of cycles). A stable cycle is then relaxed onto the cycle at lam itself by
% integration over 20 periods; an unstable one is drawn only when a stored orbit lies within 2 % of
% the parameter range of lam
tol_lam = 0.02 * (res.lam_range(2) - res.lam_range(1));
fnd = cell(1, 2); fnd_lam = [NaN NaN]; fnd_T = [0 0];       % 1: stable, 2: unstable
cyc = o.cycles; if isstruct(cyc), cyc = {cyc}; end
for q = 1:numel(cyc)
    cy = cyc{q};
    if isempty(cy) || isempty(cy.lam), continue; end
    for r = 1:size(cy.orbits, 1)
        lo_ = cy.orbits{r, 1};
        [~, k] = min(abs(cy.lam - lo_));
        st = logical(cy.stable(k)); c = 2 - st;
        part = cy.lam(logical(cy.stable) == st);          % the part of the branch with this stability must cover lam
        if lam < min(part) - tol_lam || lam > max(part) + tol_lam, continue; end
        if isempty(fnd{c}) || abs(lo_ - lam) < abs(fnd_lam(c) - lam)
            fnd{c} = cy.orbits{r, 3}; fnd_lam(c) = lo_; fnd_T(c) = cy.period(k);
        end
    end
end
orbs = {}; orbs_st = []; orb_T = 0;                        % the cycles drawn; the longest period sets the integration time
if ~isempty(fnd{1})
    try
        [~, Y0, c1] = bkx_ode_limited(rhs, [0, 20 * fnd_T(1)], fnd{1}(1, :)', opt, o.max_evals);       % 20 periods at lam, from the stored cycle
        [~, Y, c2] = bkx_ode_limited(rhs, linspace(0, 1.2 * fnd_T(1), 800), Y0(end, :)', opt, o.max_evals);
        if size(Y, 1) == 800 && ~c1 && ~c2, orbs{end+1} = Y; orbs_st(end+1) = true; orb_T = max(orb_T, fnd_T(1)); end
    catch
    end
end
if ~isempty(fnd{2}) && abs(fnd_lam(2) - lam) <= tol_lam
    orbs{end+1} = fnd{2}; orbs_st(end+1) = false; orb_T = max(orb_T, fnd_T(2));
end
% window: around the steady states and the cycle
PT = EQ(:, [ix iy]); for q = 1:numel(orbs), PT = [PT; orbs{q}(:, [ix iy])]; end %#ok<AGROW>
if isempty(PT), PT = [model.initial(ix), model.initial(iy)]; end
lim = zeros(2, 2); given = {o.xlim, o.ylim}; iv = [ix iy];
logs = [logical(o.logx), logical(o.logy)];
for k = 1:2
    if ~isempty(given{k}), lim(k, :) = given{k}; continue; end
    a = min(PT(:, k)); c = max(PT(:, k));
    if logs(k)                                      % one decade, or 3/4 of the covered decades, on each side
        if a <= 0, error('bifkit:phase', 'a logarithmic axis needs positive states; give xlim / ylim or use a linear axis'); end
        half = max(0.75 * log10(c / a), 1);
        lim(k, :) = [a / 10 ^ half, c * 10 ^ half]; continue
    end
    half = max([0.75 * (c - a), 0.5 * max(abs(a), abs(c)), 1e-3 * sys.typ(iv(k))]);
    lim(k, :) = [a - half, c + half];
    if min(PT(:, k)) >= 0, lim(k, 1) = max(lim(k, 1), 0); end   % no negative part when the states are non-negative
end
% integration time
t_end = o.t_end;
if isempty(t_end)
    rate = [];
    for q = 1:size(EQ, 1)
        ev = eig(bk_J(num, EQ(q, :)', lam)); r = abs(real(ev)); r = r(r > 1e-12);
        if ~isempty(r), rate(end+1) = min(r); end %#ok<AGROW>
    end
    if isempty(rate), t_end = 50; else, t_end = 10 / min(rate); end
    t_end = min(max(t_end, 3 * orb_T), 1e5);
end
if ~isempty(o.x0), base = o.x0(:); elseif ~isempty(EQ), base = EQ(1, :)'; else, base = model.initial(:); end
if any(logs(:) & lim(:, 1) <= 0), error('bifkit:phase', 'the window of a logarithmic axis must be positive'); end
alim = lim;                                         % window in axis positions: the value, or its logarithm on a log axis
for k = 1:2, alim(k, :) = to_axis(lim(k, :), logs(k)); end
gx = linspace(alim(1, 1), alim(1, 2), o.n_starts + 2); gx = from_axis(gx(2:end-1), logs(1));
gy = linspace(alim(2, 1), alim(2, 2), o.n_starts + 2); gy = from_axis(gy(2:end-1), logs(2));
grey = [0.55 0.55 0.55]; first = true;
n_cut = 0;                                                 % curves stopped at the limit max_evals
w = warning('off', 'all');
for xs = gx
    for ys = gy
        s0 = base; s0(ix) = xs; s0(iy) = ys;
        if sys.m                                           % onto the conservation manifold
            xp = bkx_xpart(sys, lam); s0 = xp + sys.N * (sys.N' * (s0 - xp));
        end
        try
            [tt, Y, cut] = bkx_ode_limited(rhs, time_grid(t_end, logs), s0, opt, o.max_evals);
            if cut                                         % stopped at the limit: the same part again, with 3000 points
                n_cut = n_cut + 1;
                [~, Y] = bkx_ode_limited(rhs, time_grid(tt(end), logs), s0, opt, o.max_evals);
            end
        catch
            continue
        end
        if isempty(Y), continue; end
        h1 = plot(ax, Y(:, ix), Y(:, iy), '-', 'Color', grey, 'LineWidth', 1);
        h2 = plot(ax, Y(1, ix), Y(1, iy), 'o', 'Color', grey, 'MarkerFaceColor', grey, 'MarkerSize', 3.5);
        if first
            set(h1, 'DisplayName', 'trajectory'); set(h2, 'DisplayName', 'start of a trajectory'); first = false;
        else
            set([h1 h2], 'HandleVisibility', 'off');
        end
        if o.arrows                                        % arrowhead at half of the length drawn in the window
            wx = alim(1, 2) - alim(1, 1); wy = alim(2, 2) - alim(2, 1);
            u = to_axis(Y(:, ix), logs(1)) / wx; v = to_axis(Y(:, iy), logs(2)) / wy;   % in units of the window
            arc = [0; cumsum(hypot(diff(u), diff(v)))];
            if arc(end) > 0.05 && numel(arc) >= 3
                k = find(arc >= 0.5 * arc(end), 1);
                k = min(max(k, 2), numel(arc) - 1);
                du = u(k+1) - u(k-1); dv = v(k+1) - v(k-1); nrm = hypot(du, dv);
                if nrm > 0
                    du = du / nrm; dv = dv / nrm;
                    tip = [u(k), v(k)] + 0.015 * [du, dv];
                    bck = [u(k), v(k)] - 0.015 * [du, dv];
                    side = 0.011 * [-dv, du];
                    tri = [tip; bck + side; bck - side];
                    patch(ax, from_axis(tri(:, 1) * wx, logs(1)), from_axis(tri(:, 2) * wy, logs(2)), [0.4 0.4 0.4], 'EdgeColor', 'none', 'HandleVisibility', 'off');
                end
            end
        end
    end
end
if o.separatrix && n == 2
    % stable manifold of every saddle: backward in time from the saddle along the stable eigenvector.
    % The integration ends where the curve leaves 1.5 times the window.
    cx = 0.5 * (alim(1, 1) + alim(1, 2)); cy = 0.5 * (alim(2, 1) + alim(2, 2));
    hx = 0.75 * (alim(1, 2) - alim(1, 1)); hy = 0.75 * (alim(2, 2) - alim(2, 1));
    hs0 = zeros(2, 1); hs0(ix) = hx; hs0(iy) = hy;
    back = @(t, x) -real(num.F(x, P));
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-11, 'Jacobian', @(t, x) -bk_J(num, x, lam), ...
                  'Events', @(t, x) leaves_window(x, ix, iy, cx, cy, hx, hy, logs));
    first_s = true;
    for q = 1:size(EQ, 1)
        xe = EQ(q, :)';
        hs = hs0;                                   % scale of the two variables: the window, on a log axis the state itself
        if logs(1), hs(ix) = abs(xe(ix)); end
        if logs(2), hs(iy) = abs(xe(iy)); end
        % the steady state read from the branch lies between two computed points (straight line); the
        % start of the separatrix needs the steady state itself, so it is corrected here by Newton's
        % method at lam (kept only when it stays the same point of the picture)
        xr = xe;
        for it = 1:20
            dx = -bk_J(num, xr, lam) \ real(num.F(xr, P));
            xr = xr + dx;
            if max(abs(dx) ./ hs) <= 1e-13, break; end
        end
        if all(isfinite(xr)) && max(abs(xr - xe) ./ hs) <= 0.02, xe = xr; end
        [V, D] = eig(bk_J(num, xe, lam)); ev = diag(D);
        if any(imag(ev) ~= 0) || ~(min(real(ev)) < 0 && max(real(ev)) > 0), continue; end   % not a saddle
        [~, ks] = min(real(ev));
        vs = real(V(:, ks)); vs = vs / norm(vs ./ hs);
        for sgn = [1 -1]
            s0 = xe + sgn * 1e-4 * vs;
            t_sep = max(t_end, 40 / abs(real(ev(ks))));
            try                                            % first the time at which the curve ends, then the curve itself
                [ts, ~, cut] = bkx_ode_limited(back, [0, t_sep], s0, opts, o.max_evals);
                n_cut = n_cut + cut;
                [~, Y] = bkx_ode_limited(back, linspace(0, ts(end), 2000), s0, opts, o.max_evals);
            catch
                continue
            end
            if size(Y, 1) < 2, continue; end
            hsep = plot(ax, Y(:, ix), Y(:, iy), '-', 'Color', 'k', 'LineWidth', 1.6);
            if first_s
                set(hsep, 'DisplayName', 'separatrix of the saddle'); first_s = false;
            else
                set(hsep, 'HandleVisibility', 'off');
            end
        end
    end
end
warning(w);
if n_cut
    fprintf(['bk_phase_portrait (%s = %g): %d curve(s) stopped at the limit of max_evals = %g evaluations of the ' ...
             'right-hand side and are drawn up to there. To follow them longer raise the option ''max_evals''; ' ...
             'to make them shorter give ''t_end''.\n'], res.lam_name, lam, n_cut, o.max_evals);
end
if o.nullclines && n == 2
    [X1, X2] = meshgrid(from_axis(linspace(alim(1, 1), alim(1, 2), 201), logs(1)), ...
                        from_axis(linspace(alim(2, 1), alim(2, 2), 201), logs(2)));
    F1 = zeros(size(X1)); F2 = F1;
    for q = 1:numel(X1)
        v = zeros(2, 1); v(ix) = X1(q); v(iy) = X2(q);
        f = real(num.F(v, P)); F1(q) = f(ix); F2(q) = f(iy);
    end
    cols = {[0.93 0.69 0.13], [0.49 0.18 0.56]}; FF = {F1, F2};
    for k = 1:2
        contour(ax, X1, X2, FF{k}, [0 0], '--', 'LineColor', cols{k}, 'LineWidth', 1.8, 'HandleVisibility', 'off');
        plot(ax, NaN, NaN, '--', 'Color', cols{k}, 'LineWidth', 1.8, 'DisplayName', sprintf('nullcline d%s/dt = 0', names{iv(k)}));
    end
end
for q = 1:numel(orbs)
    if orbs_st(q), ls = '-'; nm = 'stable limit cycle'; else, ls = ':'; nm = 'unstable limit cycle'; end
    plot(ax, orbs{q}(:, ix), orbs{q}(:, iy), ls, 'Color', [0.13 0.55 0.13], 'LineWidth', 3, 'DisplayName', nm);
end
cs = [0 0.447 0.741]; cu = [0.85 0.1 0.1];
if any(ST), plot(ax, EQ(ST, ix), EQ(ST, iy), 'o', 'MarkerSize', 9, 'LineWidth', 2, 'MarkerFaceColor', cs, 'MarkerEdgeColor', cs, 'DisplayName', 'stable steady state'); end
if any(~ST), plot(ax, EQ(~ST, ix), EQ(~ST, iy), 'o', 'MarkerSize', 9, 'LineWidth', 2, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cu, 'DisplayName', 'unstable steady state'); end
if logs(1), set(ax, 'XScale', 'log'); end
if logs(2), set(ax, 'YScale', 'log'); end
xlim(ax, lim(1, :)); ylim(ax, lim(2, :));
xlabel(ax, names{ix}, 'Interpreter', 'none'); ylabel(ax, names{iy}, 'Interpreter', 'none');
try, bkx_pub_axes(ax); catch, end          % publication style
end

function [value, isterminal, direction] = leaves_window(x, ix, iy, cx, cy, hx, hy, logs)
% event of the separatrix integration: zero where the curve leaves 1.5 times the plotted window
isterminal = 1; direction = 0;
if (logs(1) && x(ix) <= 0) || (logs(2) && x(iy) <= 0), value = -1; return; end
value = min(hx - abs(to_axis(x(ix), logs(1)) - cx), hy - abs(to_axis(x(iy), logs(2)) - cy));
end

function tt = time_grid(t_stop, logs)
% output times of a trajectory: 3000 equal steps; on a log axis also the fast first part
tt = linspace(0, t_stop, 3000);
if any(logs), tt = unique([tt, t_stop * logspace(-6, 0, 600)]); end
end

function p = to_axis(v, islog)
% position on an axis: the value, or its logarithm on a logarithmic axis
if islog, p = log10(max(v, 1e-300)); else, p = v; end
end

function v = from_axis(p, islog)
if islog, v = 10 .^ p; else, v = p; end
end
