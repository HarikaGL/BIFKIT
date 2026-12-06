function R = ppm_run_block(n, seed, idx, file, varargin)
%PPM_RUN_BLOCK  Run bifkit, the inverse method and the pseudo-potential search on samples idx of
%   an n-point Latin hypercube design of the ppMISA parameters (ppm_setup().spec).
%   R = ppm_run_block(1000, 1, 1:1000)                 everything in this session
%   R = ppm_run_block(1000, 1, 1:500, 'block1.mat')    one block (another session runs 501:1000)
%   Options: 'Srange' ([0.01 1000]), 'parallel' (true: parfor when a pool is available),
%            'bif_options' (cell, appended to the defaults below)
%   The design depends only on (n, seed), so blocks computed in different sessions, on different
%   machines or in MATLAB and Python fit together (ppm_merge_blocks).
%   R.out  bk_lhs_classify result (with the branches of every sample)
%   R.cmp  table-like struct, one entry per sample: index, name_inv/name_bk/name_pot, SN_inv,
% SN_bk, SN_pot, t_inv, t_bk, t_pot, err
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('Srange', [0.01 1000], 'parallel', true, 'bif_options', {{}}), varargin{:});
if nargin < 4, file = ''; end
P = ppm_setup();
iB = find(strcmp(P.model.var_names, 'B'));
bifo = [{'n_grid', 16, 'n_starts', 10, 'n_roots', 4, 'simulate_seeds', false, 'n_sim_starts', 0, ...
         'max_steps', 3000}, o.bif_options];
t0 = tic;
% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(P.model, 'S', o.Srange, P.spec, 'n_samples', n, 'seed', seed, 'indices', idx, ...
                      'bif_options', bifo, 'store_branches', true, 'amplitude_var', 'B', ...
                      'parallel', o.parallel, 'verbose', true);
m = numel(out.index);
cmp = cell(m, 1);
X = out.X; S = out.samples; Sr = o.Srange;
nw = 0; if o.parallel && exist('gcp', 'file'), p = gcp('nocreate'); if ~isempty(p), nw = p.NumWorkers; end, end
fprintf('inverse method and pseudo-potential search on %d samples ...\n', m);
t1 = tic;
parfor (k = 1:m, nw)
    cmp{k} = one(X(k, :), S(k), Sr, iB);
end
R.out = out;
R.cmp = vertcat(cmp{:});
tt = [[R.cmp.t_inv], [R.cmp.t_pot]]; tt = tt(isfinite(tt));
bkx_runlog('add', toc(t1), sum(tt), nw);
R.elapsed = toc(t0);
R.seed = seed; R.n = n; R.Srange = o.Srange; R.bif_options = bifo;
if ~isempty(file), bkx_save(file, 'R'); end
fprintf('block of %d samples done in %.1f s\n', m, R.elapsed);
end

function c = one(v, s, Sr, iB)
c = struct('index', s.index, 'name_inv', '', 'name_bk', '', 'name_pot', '', 'SN_inv', [], 'SN_bk', [], ...
           'SN_pot', [], 'jump_inv', [], 'jump_bk', [], 'jump_pot', [], 'max_stable_inv', NaN, ...
           't_inv', NaN, 't_bk', s.seconds, 't_pot', NaN, 'bk_label', s.shape_label, 'n_isolas', s.n_isolas, 'err', s.error);
try
    a = ppm_inverse(v, 'Srange', Sr);
    c.name_inv = a.name; c.SN_inv = a.sig.SN; c.jump_inv = a.sig.jump; c.max_stable_inv = a.sig.max_stable; c.t_inv = a.seconds;
catch e
    c.err = [c.err, ' inverse: ', e.message];
end
try
    b = ppm_from_bifkit(s.branches, s.points, Sr, iB);
    c.name_bk = b.name; c.SN_bk = b.sig.SN; c.jump_bk = b.sig.jump;
catch e
    c.err = [c.err, ' bifkit: ', e.message];
end
try
    q = ppm_potential(v, 'mode', 'search', 'Smax', Sr(2));
    c.name_pot = q.name; c.SN_pot = q.sig.SN; c.jump_pot = q.sig.jump; c.t_pot = q.seconds;
catch e
    c.err = [c.err, ' potential: ', e.message];
end
end
