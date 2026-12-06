function out = bk_lhs_classify(model, parameter, prange, spec, varargin)
%BK_LHS_CLASSIFY  Latin hypercube sampling of parameters; for every sample a bifurcation diagram in
%   'parameter' over prange, limit cycles from every Hopf point, and the codimension-1 class
%   (or 'non-singular'). Runs the samples with parfor (Parallel Computing Toolbox; plain loop otherwise).
%
%   out = bk_lhs_classify(model, 'S', [0.1 2000], spec, 'n_samples', 1000, ...)
%   spec : cell array, one row per sampled parameter: {name, [lo hi], 'log' | 'lin' | 'int'}
%          e.g. {'k1', [0.1 10], 'log'; 'K', [0.5 2], 'lin'; 'n', [1 10], 'int'}
%   Options
%     n_samples (200), seed (0), criterion ('maximin'), fixed (struct of other parameter values)
%     bif_options   cell of bk_bifurcation options (defaults: lighter seeding for speed)
%     cycles (true) continue limit cycles from each Hopf point; cycle_options (cell)
%     amplitude_var  variable whose min/max is stored for every cycle branch (default: last variable)
%     n_jobs (1)    number of workers, the same option and default as the Python version: 1 = one
%           sample after the other, -1 = all workers of the parallel pool (the open pool, or the
%           default pool of MATLAB), N = a pool of N workers when none is open. The results do not
%           depend on n_jobs. The earlier options 'parallel' (true/false) and 'n_workers' still work.
%     indices ([] = all) run only these samples of the n_samples design. The design depends only
%           on (n_samples, spec, seed, criterion), so separate MATLAB sessions or cluster
%           jobs can each run a block of indices; bk_lhs_merge joins the results.
%     save_file ('' | 'lhs_results.mat'), csv_file ('' | 'lhs_results.csv'), verbose (true)
%     store_branches (false) keep every sample's steady-state branches (samples(i).branches:
%           lam, x, stable, physical, closed) and LP/HB/BP events (samples(i).points), so
%           diagrams can be re-plotted or post-processed without recomputing them
%   samples(i).exhaustive, roots_found, roots_on_branches: for polynomial models, whether the
%   homotopy census was used and how many of its steady states lie on traced branches (all of
%   them when nothing was missed).
%   out fields: names, X (sampled values), par_names + P (EVERY parameter of every sample: model
%   defaults, 'fixed' values and sampled values), sampled (which columns of P were sampled), fixed,
%   label (cell), counts (n x 12 matrix), types, samples (struct array with full per-sample
%   information: events with locations, Hopf data, amplitude envelopes), classes.
%   csv_file writes two files: <name>.csv (one row per sample) and <name>_events.csv (one row per
%   bifurcation point, linked by the sample index); see bk_lhs_to_csv.
%   Time of the limit-cycle stage: 'cycle_time', 'long' (default) runs every cycle continuation to its
%   end, as before. 'cycle_time', 'short' gives the cycle stage of each parameter set at most
%   'sample_wall' seconds (default 600): its steady states (folds, Hopf and branch points, shape) are
%   always computed in full, the cycle results found before the limit are kept, and the sample is
%   marked (out.cycles_time_limit, '(cycles: time limit)' in the progress lines). Use it when a few
%   parameter sets with very slow cycles would otherwise hold up a large study.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('n_samples', 200, 'seed', 0, 'criterion', 'maximin', 'fixed', struct(), ...
    'bif_options', {{}}, 'cycles', true, 'cycle_options', {{}}, 'amplitude_var', '', 'parallel', true, ...
    'n_workers', [], 'n_jobs', [], 'save_file', '', 'csv_file', '', 'verbose', true, 'indices', [], 'iterations', 20, 'store_branches', false, ...
    'cycle_time', 'long', 'sample_wall', 600), varargin{:});
% number of workers, as in the Python version: n_jobs decides; without it (and without 'parallel' or
% 'n_workers' in the call) the samples run one after the other
if numel(varargin) == 1 && isstruct(varargin{1}), given = lower(string(fieldnames(varargin{1}))); else, given = lower(string(varargin(1:2:end))); end
if isempty(o.n_jobs) && ~any(given == "parallel" | given == "n_workers"), o.n_jobs = 1; end
if ~isempty(o.n_jobs)
    o.parallel = ~(o.n_jobs == 0 || o.n_jobs == 1);
    if o.n_jobs > 1, o.n_workers = o.n_jobs; end
end
if ~any(strcmpi(o.cycle_time, {'long', 'short'})), error('bifkit:lhs', 'cycle_time must be ''long'' or ''short'''); end
swall = Inf; if strcmpi(o.cycle_time, 'short'), swall = o.sample_wall; end   % long (default): no limit, as before
names = spec(:, 1)'; ranges = cell2mat(spec(:, 2));
sc = lower(spec(:, 3)');
bad = ~ismember(sc, {'log', 'lin', 'int'});
if any(bad), error('bifkit:lhs', 'scale of %s must be ''log'', ''lin'' or ''int''', names{find(bad, 1)}); end
lg = strcmp(sc, 'log'); ig = strcmp(sc, 'int');
[Xall, ~, dinfo] = bk_lhs(o.n_samples, ranges, 'log', lg, 'integer', ig, 'seed', o.seed, ...
                          'criterion', o.criterion, 'iterations', o.iterations);
idx = o.indices; if isempty(idx), idx = 1:o.n_samples; end
idx = unique(round(idx(:)'));
if any(idx < 1 | idx > o.n_samples), error('bifkit:lhs', 'indices must lie in 1..n_samples (%d)', o.n_samples); end
X = Xall(idx, :);
bifo = [{'n_grid', 8, 'n_starts', 10, 'n_roots', 4, 'max_steps', 3000}, o.bif_options];   % sim_budget (seconds) removed: same result on every machine
cyco = [{'max_steps', 150, 't_max_factor', 30, 'wall', Inf, 'flow_wall', Inf, 'max_evals', 5e5}, o.cycle_options];   % step limits only (same result on every machine)
av = o.amplitude_var; if isempty(av), av = model.var_names{end}; end
iv = find(strcmp(model.var_names, bkx_key(model, av)), 1);
fixed = o.fixed;
n = numel(idx);
results = cell(n, 1);
if o.parallel && exist('gcp', 'file') && license_ok()
    p = gcp('nocreate');
    if isempty(p)
        try                                   % a pool that cannot start -> serial run, with a warning
            if isempty(o.n_workers), p = parpool; else, p = parpool(o.n_workers); end
        catch err
            warning('bifkit:parpool', 'parallel pool could not start (%s); running serially', err.message);
            p = [];
        end
    end
    if isempty(p), nw = 0; else, nw = p.NumWorkers; end
else
    nw = 0;
end
if o.verbose
    if n < o.n_samples
        fprintf('LHS: samples %d..%d (%d of a %d-point design) of %d parameters; bifurcation parameter %s in [%g, %g]; workers: %d\n', ...
                idx(1), idx(end), n, o.n_samples, numel(names), parameter, prange(1), prange(2), nw);
    else
        fprintf('LHS: %d samples of %d parameters; bifurcation parameter %s in [%g, %g]; workers: %d\n', ...
                n, numel(names), parameter, prange(1), prange(2), nw);
    end
end
t0 = tic;
% progress: one line per finished sample (from the workers through a DataQueue in MATLAB; directly
% when running serially)
dq = [];
if o.verbose && nw > 0
    try
        dq = parallel.pool.DataQueue;
        afterEach(dq, @(m) fprintf('%s\n', m));
    catch
        dq = [];
    end
end
vb = o.verbose; docyc = o.cycles; keepbr = o.store_branches;
ntot = o.n_samples;
parfor (i = 1:n, nw)
    r = one_sample(model, parameter, prange, names, X(i, :), fixed, bifo, docyc, cyco, iv, idx(i), keepbr, swall);
    results{i} = r;
    msg = sprintf('  sample %d of %d: %-30s %6.1f s', idx(i), ntot, r.label, r.seconds);
    if r.cycles_time_limit, msg = [msg, '  (cycles: time limit)']; end
    if ~isempty(dq), send(dq, msg); elseif vb, fprintf('%s\n', msg); end
end
types = {'LP', 'HB_super', 'HB_sub', 'BP_pitchfork', 'BP_transcritical', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM', 'HB_unknown', 'BP_unknown'};
samples = vertcat(results{:});
out = struct();
out.model_name = model.name; out.parameter = parameter; out.prange = prange;
out.names = names; out.ranges = ranges; out.log = lg; out.integer = ig; out.X = X;
out.index = idx(:);                      % design index of every row (1..n_samples)
out.n_samples = o.n_samples; out.seed = o.seed; out.criterion = o.criterion; out.iterations = o.iterations;
out.design = dinfo;                      % maximin score and chosen candidate of the full design
out.bif_options = bifo; out.cycle_options = cyco; out.cycles = docyc; out.amplitude_var = model.var_names{iv};
% every model parameter as used for each sample: model default < 'fixed' < sampled value
out.fixed = fixed;
pn = model.par_names; pv = model.par_values;
fn = fieldnames(fixed);
for q = 1:numel(fn)
    j = find(strcmp(pn, fn{q}), 1);
    if isempty(j), pn{end+1} = fn{q}; pv(end+1) = fixed.(fn{q}); else, pv(j) = fixed.(fn{q}); end %#ok<AGROW>
end
keep = ~strcmp(pn, parameter);           % the bifurcation parameter is the axis, not a value
out.par_names = pn(keep);
P = repmat(pv(keep), n, 1);
for q = 1:numel(names)
    j = find(strcmp(out.par_names, names{q}), 1);
    if isempty(j), out.par_names{end+1} = names{q}; P(:, end+1) = X(:, q); else, P(:, j) = X(:, q); end %#ok<AGROW>
end
out.P = P;                               % n x numel(par_names): full parameter set of every sample
out.sampled = ismember(out.par_names, names);
out.types = types;
out.label = {samples.label}';
out.counts = vertcat(samples.counts);
out.samples = samples;
out.elapsed = toc(t0);
out.sample_seconds = sum([samples.seconds]);   % summed time of the samples (= elapsed when serial)
out.n_workers = nw;
bkx_runlog('add', out.elapsed, out.sample_seconds, nw);   % for bk_runreport (core-hours)
[u, ~, j] = unique(out.label);
freq = accumarray(j, 1);
[freq, ord] = sort(freq, 'descend');
out.classes = u(ord); out.class_counts = freq;
out.cycles_time_limit = [samples.cycles_time_limit]';   % 'short': samples whose cycle stage hit the limit
out.cycle_time = lower(o.cycle_time);
if o.verbose
    fprintf('done in %.1f s (%.2f s per sample, wall clock; summed sample time %.1f s, speed-up %.2f)\n', ...
            out.elapsed, out.elapsed / n, out.sample_seconds, out.sample_seconds / max(out.elapsed, eps));
    if any(out.cycles_time_limit)
        fprintf('%d of %d samples reached the time limit of the limit-cycle stage (%g s, ''cycle_time'', ''short''): %s\n', ...
                sum(out.cycles_time_limit), n, swall, mat2str(out.index(out.cycles_time_limit)'));
    end
    fprintf('%-45s %8s %8s\n', 'class', 'count', 'percent');
    for k = 1:numel(freq), fprintf('%-45s %8d %7.1f%%\n', out.classes{k}, freq(k), 100 * freq(k) / n); end
    tot = sum(out.counts > 0, 1);
    fprintf('\nsamples showing each codimension-1 bifurcation:\n');
    for k = 1:numel(types), fprintf('  %-18s %6d\n', types{k}, tot(k)); end
end
if ~isempty(o.save_file), bkx_save(o.save_file, 'out'); end
if ~isempty(o.csv_file), bk_lhs_to_csv(out, o.csv_file); end
end

function ok = license_ok()
ok = true;
try
    ok = license('test', 'Distrib_Computing_Toolbox');
catch
end
end

function s = one_sample(model, parameter, prange, names, xrow, fixed, bifo, docycles, cyco, iv, idx, keepbr, swall)
s = struct('index', idx, 'params', xrow, 'label', 'error', 'counts', zeros(1, 12), 'codim1', {{}}, ...
           'shape', '', 'shape_label', '', 'max_stable', NaN, 'n_isolas', NaN, 'n_windows', NaN, 'hopf', struct('lam', {}, 'l1', {}, 'criticality', {}, 'period', {}), ...
           'bp_types', {{}}, 'cycle_ends', {{}}, ...
           'events', struct('type', {}, 'lam', {}, 'branch', {}, 'source', {}, 'l1', {}, 'period', {}, 'detail', {}), ...
           'amplitude', struct('hopf_lam', {}, 'lam', {}, 'xmin', {}, 'xmax', {}, 'stable', {}, 'period', {}, 'end', {}, 'end_type', {}), ...
           'error', '', 'seconds', NaN, ...
           'branches', struct('lam', {}, 'x', {}, 'stable', {}, 'physical', {}, 'closed', {}), ...
           'points', struct('kind', {}, 'lam', {}, 'x', {}, 'branch', {}), ...
           'exhaustive', false, 'roots_found', 0, 'roots_on_branches', 0, 'cycles_time_limit', false);
t = tic;
try
    p = fixed;
    for k = 1:numel(names), p.(names{k}) = xrow(k); end
    res = bk_bifurcation(model, parameter, prange, 'parameters', p, bifo{:});
    s.exhaustive = logical(res.exhaustive);       % homotopy census used (polynomial models)
    if s.exhaustive && ~isempty(res.root_check)
        s.roots_found = sum(res.root_check(:, 2)); s.roots_on_branches = sum(res.root_check(:, 3));
    end
    if keepbr
        for b = res.branches
            s.branches(end+1) = struct('lam', b.lam(:), 'x', b.x, 'stable', logical(b.stable(:)), ...
                                       'physical', logical(b.physical(:)), 'closed', logical(b.closed));
        end
        for e = res.events
            s.points(end+1) = struct('kind', e.kind, 'lam', e.lam, 'x', e.x(:)', 'branch', e.branch);
        end
    end
    cycles = {};
    if docycles && isfinite(swall)                 % 'short': limit for the cycle stage only
        bkx_deadline('set', swall);
        clear_limit = onCleanup(@() bkx_deadline('clear'));   % removed however this sample ends (also Ctrl+C) %#ok<NASGU>
    end
    if docycles
        for e = res.events
            if strcmp(e.kind, 'HB') && e.lam >= prange(1) && e.lam <= prange(2) && bkx_physical(res.sys, e.x', e.lam)
                try
                    cy = bk_limit_cycles(res, e, 'message', false, cyco{:});
                catch
                    cy = [];
                end
                cycles{end+1} = cy; %#ok<AGROW>
                if ~isempty(cy) && ~isempty(cy.lam)
                    s.amplitude(end+1) = struct('hopf_lam', e.lam, 'lam', cy.lam, 'xmin', cy.xmin(:, iv), 'xmax', cy.xmax(:, iv), ...
                        'stable', cy.stable, 'period', cy.period, 'end', cy.end, 'end_type', cy.end_type);
                end
            end
        end
    end
    if docycles                       % cycles seen in simulations but not born at a Hopf point in range
        cycles = [cycles, bkx_more_cycles(res, cycles, cyco)];
        for k = 1:numel(cycles)
            cy = cycles{k};
            if ~isempty(cy) && ~isempty(cy.lam) && ~(isfield(cy.hopf, 'kind') && strcmp(cy.hopf.kind, 'HB'))
                s.amplitude(end+1) = struct('hopf_lam', NaN, 'lam', cy.lam, 'xmin', cy.xmin(:, iv), 'xmax', cy.xmax(:, iv), ...
                    'stable', cy.stable, 'period', cy.period, 'end', cy.end, 'end_type', strjoin({cy.end_type, cy.end_type2}, '/'));
            end
        end
    end
    if docycles && isfinite(swall), s.cycles_time_limit = bkx_deadline('passed'); bkx_deadline('clear'); end
    c = bk_classify(res, cycles, model.var_names{iv});
    s.label = c.label; s.counts = c.counts; s.codim1 = c.codim1; s.shape = c.shape; s.shape_label = c.shape_label;
    s.max_stable = c.max_stable; s.n_isolas = c.n_isolas; s.n_windows = c.n_windows; s.hopf = c.hopf;
    s.bp_types = c.bp_types; s.cycle_ends = c.cycle_ends;
    s.events = c.events;                 % every counted bifurcation point (type, location, ...)
catch err
    s.error = err.message;
end
bkx_deadline('clear');
s.seconds = toc(t);
end
