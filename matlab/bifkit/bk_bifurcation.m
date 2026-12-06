function res = bk_bifurcation(model, parameter, prange, varargin)
%BK_BIFURCATION  All steady-state branches of a model for parameter in prange = [pmin, pmax].
%   res = bk_bifurcation(model, 'k0', [0.001 0.5], 'name', value, ...)
%   Options (same as bifkit.py):
%     parameters     struct (or {'name', value, ...}) of parameter values for this run
%     initial        initial state (struct or vector) for simulations, scales and conservation totals
%     positive       states are concentrations (default: all initial values >= 0)
%     constraints    cell of definition names / expressions that must be >= 0; 'definitions' = all
%     log_parameter  continue in log(parameter) (default: pmin > 0 and pmax/pmin > 100)
%     n_grid (12), n_starts (20), n_roots (6)   seeding effort (deterministic: the same result in every session)
%     n_sim_starts (8)   extra simulations per grid value from spread-out initial conditions
%     simulate_seeds (true), extra_seeds ({lam, x; ...}), ds_max (0.1), max_steps (6000)
%     branch_switching (true), seed (0), verbose (false), margin (0.05), sim_budget (Inf: optional time cap in seconds, off by default)
%     exhaustive ('auto' | true | false), max_paths (4096): for polynomial and rational models,
%                    ALL steady states at every grid value are found by homotopy continuation and
%                    used as seeds, so no branch crossing a grid value is missed (detached
%                    branches included); res.root_check = [lam, n_found, n_on_branches] per value
%   res fields: branches (x, lam, n_unstable, physical, stable, closed, ends, source),
%   events (kind, lam, x, branch, info: omega, period, l1, criticality), conservation,
%   oscillations (lam, x, amp: simulations that did not settle; starting points for bk_limit_cycles;
%   amp is the relative peak-to-peak range at the end - small for a slowly damped focus)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('parameters', struct(), 'initial', [], 'positive', [], 'constraints', {{}}, ...
    'log_parameter', [], 'n_grid', 12, 'n_starts', 20, 'n_roots', 6, 'simulate_seeds', true, 'n_sim_starts', 8, ...
    'extra_seeds', {{}}, 'ds_max', 0.1, 'max_steps', 6000, 'branch_switching', true, 'seed', 0, ...
    'verbose', false, 'margin', 0.05, 'sim_budget', Inf, 'exhaustive', 'auto', 'max_paths', 4096), varargin{:});
rng(o.seed);
wst = warning('off', 'all');                 % singular-matrix warnings during Newton
cleanup = onCleanup(@() warning(wst));
tstart = tic;
logm = {};
    function say(varargin)
        msg = sprintf(varargin{:});
        if o.verbose, fprintf('%s\n', msg); end
        logm{end+1} = msg;
    end
pmin = prange(1); pmax = prange(2);
num = bkx_numeric(model, parameter, o.parameters);
lam_name = num.lam_name;
n = model.n;
x0 = model.initial(:);
if ~isempty(o.initial)
    if isstruct(o.initial)
        f = fieldnames(o.initial);
        for k = 1:numel(f), x0(strcmp(model.var_names, bkx_key(model, f{k}))) = o.initial.(f{k}); end
    else
        x0 = o.initial(:);
    end
end
if any(~isfinite(x0))
    x0(~isfinite(x0)) = 0.1; say('initial values missing for some variables: 0.1 used');
end
positive = o.positive; if isempty(positive), positive = all(x0 >= 0); end
loglam = o.log_parameter;
if isempty(loglam), loglam = pmin > 0 && pmax / max(pmin, 1e-300) > 100; end
lscale = max([abs(pmax - pmin), abs(pmax), 1e-12]);
if loglam, lam_mid = sqrt(pmin * pmax); else, lam_mid = 0.5 * (pmin + pmax); end
% conservation laws: declared totals + automatically detected ones
Cu = model.total_rows; tnames = model.total_names;
typ0 = max(abs(x0), 1e-6 * max(max(abs(x0)), 1e-12) + 1e-300);
if pmax > pmin, lr = [pmin, pmax]; else, lr = []; end
Cd = bkx_conservation(num, typ0, lr);
rows = Cu;
for r = 1:size(Cd, 1)
    c = Cd(r, :);
    if ~isempty(rows)
        [Q, ~] = qr(rows', 0); rr = c' - Q * (Q' * c');
    else
        rr = c';
    end
    if norm(rr) > 1e-8 * norm(c), rows = [rows; c]; end %#ok<AGROW>
end
C = reshape(rows, [], n);
tot = zeros(size(C, 1), 1);
for r = 1:numel(tnames), tot(r) = num.P(strcmp(model.par_names, tnames{r})); end
for r = numel(tnames)+1:size(C, 1), tot(r) = C(r, :) * x0; end
trow = find(strcmp(tnames, lam_name), 1);
if size(C, 1)
    say('%d conservation law(s): %d declared, %d detected', size(C, 1), numel(tnames), size(C, 1) - numel(tnames));
end
    function T = T_at(lam)
        T = tot; if ~isempty(trow), T(trow) = lam; end
    end
    function x = project(x, lam)
        if size(C, 1), x = bkx_project(x, C, T_at(lam), positive); end
    end
typ = abs(project(x0, lam_mid));
xm = [];
if o.simulate_seeds, xm = bkx_settle(num, project(x0, lam_mid), lam_mid, 1e6); end
if ~isempty(xm), typ = max(typ, abs(xm)); end
if max(typ) == 0, typ(:) = 1; end    % no size information at all -> size 1
typ = max(typ, 1e-6 * max(max(typ), 1e-12));
% constraints
cons = o.constraints;
if ischar(cons) && strcmp(cons, 'definitions'), cons = model.def_names; end
if ischar(cons), cons = {cons}; end
cons_fns = cell(1, numel(cons));
for k = 1:numel(cons), cons_fns{k} = bk_expr_handle(model, cons{k}); end
sys = bkx_system(num, typ, C, tot, loglam, lscale, positive, cons_fns, trow);
l_lo = bkx_lof(sys, pmin); l_hi = bkx_lof(sys, pmax); span = l_hi - l_lo;
opts = struct('ds', 0.01, 'ds_min', 1e-7, 'ds_max', o.ds_max, 'max_steps', o.max_steps, 'zmax', 35, ...
              'lmin', l_lo - o.margin * span, 'lmax', l_hi + o.margin * span);
% ---------------- seeds
seedsU = {}; seedsS = {};
oscill = struct('lam', {}, 'x', {}, 'amp', {});              % states where a simulation kept oscillating
if loglam, grid = exp(linspace(log(pmin), log(pmax), o.n_grid));
else, grid = linspace(pmin, pmax, o.n_grid); end
if ~loglam, grid = min(max(grid, pmin + 1e-9 * lscale), pmax); end
grid = unique(grid);
if o.simulate_seeds
    starts = {x0};
    for fac = [0.05, 20]
        if positive, starts{end+1} = x0 * fac; else, starts{end+1} = x0 + (fac - 1) * typ; end %#ok<AGROW>
    end
    % spread-out initial conditions (deterministic, the same in every session): stable states far
    % from x0 - e.g. on an isola or a detached branch - are reached by simulation from one of them
    for j = 1:o.n_sim_starts
        zj = bkx_detrandn(7919 * o.seed + 101 * j, n);
        if positive, starts{end+1} = max(abs(x0), typ) .* exp(1.5 * zj); else, starts{end+1} = x0 + 1.5 * typ .* zj; end %#ok<AGROW>
    end
    tsim = tic;
    for lam = grid
        if toc(tsim) > o.sim_budget, say('simulation seeding stopped (time budget)'); break; end
        for s0 = 1:numel(starts)
            [xe, osc, amp] = bkx_settle(num, project(starts{s0}, lam), lam, 1e7);
            if isempty(xe), continue; end
            if osc, oscill(end+1) = struct('lam', lam, 'x', xe, 'amp', amp); end %#ok<AGROW>
            z = bkx_newton_fixed(sys, bkx_zof(sys, xe), bkx_lof(sys, lam));
            if ~isempty(z), seedsU{end+1} = [z; bkx_lof(sys, lam)]; seedsS{end+1} = 'simulation'; end %#ok<AGROW>
        end
    end
end
known = cellfun(@(u) bkx_xof(sys, u(1:end-1)), seedsU, 'UniformOutput', false);
spreads = [0.5, 1, 2, 4];
for g = 1:numel(grid)
    lam = grid(g);
    l = bkx_lof(sys, lam); roots = {};
    for k = 0:o.n_starts-1
        % deterministic starts (bkx_detrandn), so the diagram does not depend on the random stream
        if isempty(known) || mod(k, 2) == 0, centre = typ; else, centre = known{1 + mod(7 * k + g, numel(known))}; end
        sp_ = spreads(mod(k, 4) + 1);
        zr = bkx_detrandn(7919 * o.seed + 1000 * g + k, n);
        if positive, xr = abs(centre) .* exp(sp_ * zr); else, xr = centre + typ .* (sp_ * zr); end
        xr = project(xr, lam);
        z = bkx_newton_fixed(sys, bkx_zof(sys, xr), l, roots);
        if ~isempty(z)
            roots{end+1} = z; seedsU{end+1} = [z; l]; seedsS{end+1} = 'deflated Newton'; %#ok<AGROW>
        end
        if numel(roots) >= o.n_roots, break; end
    end
end
root_counts = {};
if ~(islogical(o.exhaustive) && ~o.exhaustive)
    for lam = grid
        try
            [Xh, hinfo] = bk_steady_states_at(sys, lam, 'max_paths', o.max_paths, 'seed', o.seed);
        catch err
            hinfo = struct('applies', false, 'reason', err.message);
        end
        if ~hinfo.applies
            if islogical(o.exhaustive) && o.exhaustive, say('exhaustive search not possible: %s', hinfo.reason); end
            break
        end
        root_counts(end+1, :) = {lam, Xh}; %#ok<AGROW>
        for q = 1:size(Xh, 1)
            z = bkx_newton_fixed(sys, bkx_zof(sys, Xh(q, :)'), bkx_lof(sys, lam));
            if ~isempty(z), seedsU{end+1} = [z; bkx_lof(sys, lam)]; seedsS{end+1} = 'homotopy'; end %#ok<AGROW>
        end
    end
    if ~isempty(root_counts), say('homotopy: all steady states at %d parameter values', size(root_counts, 1)); end
end
for k = 1:size(o.extra_seeds, 1)
    lam = o.extra_seeds{k, 1}; xs = o.extra_seeds{k, 2};
    z = bkx_newton_fixed(sys, bkx_zof(sys, project(xs(:), lam)), bkx_lof(sys, lam));
    if ~isempty(z), seedsU{end+1} = [z; bkx_lof(sys, lam)]; seedsS{end+1} = 'user seed'; end %#ok<AGROW>
end
say('%d seeds', numel(seedsU));
% ---------------- trace
branches = struct('x', {}, 'lam', {}, 'n_unstable', {}, 'physical', {}, 'closed', {}, ...
                  'ends', {}, 'source', {}, 'stable', {});
events = struct('kind', {}, 'lam', {}, 'x', {}, 'branch', {}, 'info', {});
covered = zeros(0, n + 1); kept = {};
queue = cell(numel(seedsU), 3);
for k = 1:numel(seedsU), queue(k, :) = {seedsU{k}, seedsS{k}, []}; end
while ~isempty(queue)
    u0 = queue{1, 1}; src = queue{1, 2}; t0 = queue{1, 3}; queue(1, :) = [];
    if ~isempty(covered) && min(sqrt(sum((covered - repmat(u0', size(covered, 1), 1)).^2, 2))) < 1.5 * o.ds_max
        continue
    end
    [U, T, closed, ends] = bkx_trace(sys, u0, opts, t0);
    if size(U, 1) < 3, continue; end
    if ~isempty(covered)
        idx = 1:max(1, floor(size(U, 1) / 50)):size(U, 1);
        d = zeros(numel(idx), 1);
        for q = 1:numel(idx)
            d(q) = min(sqrt(sum((covered - repmat(U(idx(q), :), size(covered, 1), 1)).^2, 2)));
        end
        if mean(d < 1.5 * o.ds_max) > 0.8, continue; end
    end
    % a part of the trace that runs along a branch traced before is not kept a second time
    parts = bkx_new_parts(U, kept);
    whole = isequal(parts, [1 size(U, 1)]);
    covered = [covered; U]; %#ok<AGROW>
    for ip = 1:size(parts, 1)
        i0 = parts(ip, 1); i1 = parts(ip, 2);
        Up = U(i0:i1, :); Tp = T(i0:i1, :); endp = ends; closedp = closed;
        if ~whole
            closedp = false;
            if numel(ends) == 2, first = ends{2}; last = ends{1}; else, first = 'start'; last = ends{1}; end
            if i0 > 1, first = 'joins a branch traced before'; end
            if i1 < size(U, 1), last = 'joins a branch traced before'; end
            if numel(ends) == 2, endp = {last, first}; else, endp = {last}; end
            say('points %d..%d of a trace of %d points kept (the rest runs along a branch traced before)', i0, i1, size(U, 1));
        end
        kept{end+1} = Up; %#ok<AGROW>
        k = numel(branches) + 1;
        [b, evs, bps] = bkx_analyse_branch(sys, Up, Tp, closedp, endp, src, k);
        branches(k) = b;
        events = [events, evs]; %#ok<AGROW>
        if o.branch_switching
            for q = 1:numel(bps)
                ub = bps{q}{1}; tb = bps{q}{2};
                queue(end+1, :) = {ub + 0.02 * tb, 'branch point', tb}; %#ok<AGROW>
                queue(end+1, :) = {ub - 0.02 * tb, 'branch point', -tb}; %#ok<AGROW>
            end
        end
        say('branch %d: %d points from %s, ends %s%s', k, size(Up, 1), src, strjoin(endp, ', '), ...
            ifelse(closedp, ' closed', ''));
    end
end
say('done in %.1f s', toc(tstart));
events = bkx_merge_branch_points(events, pmax - pmin, norm(sys.typ));   % one event for one branch point
% verification: every steady state found by homotopy must lie on a traced branch
root_check = zeros(0, 3);
for q = 1:size(root_counts, 1)
    lam = root_counts{q, 1}; Xh = root_counts{q, 2}; on = 0;
    for r = 1:size(Xh, 1)
        x = Xh(r, :); hit = false;
        for b = branches
            for i = 1:numel(b.lam) - 1
                if (b.lam(i) - lam) * (b.lam(i+1) - lam) <= 0 && b.lam(i) ~= b.lam(i+1)
                    tt = (lam - b.lam(i)) / (b.lam(i+1) - b.lam(i));
                    xb = (1 - tt) * b.x(i, :) + tt * b.x(i+1, :);
                    if norm((xb - x) ./ sys.typ') <= 1e-2 * (1 + norm(x ./ sys.typ')), hit = true; break; end
                end
            end
            if hit, break; end
        end
        on = on + hit;
    end
    root_check(end+1, :) = [lam, size(Xh, 1), on]; %#ok<AGROW>
end
res = struct('model', model, 'num', num, 'sys', sys, 'lam_name', lam_name, 'lam_range', [pmin, pmax], ...
             'branches', branches, 'events', events, 'conservation', C, 'log', {logm}, ...
             'oscillations', oscill, 'root_check', root_check, 'exhaustive', ~isempty(root_counts));
res.constraint_exprs = cons;          % kept for the exporters
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
