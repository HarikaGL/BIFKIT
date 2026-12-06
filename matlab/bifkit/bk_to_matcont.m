function info = bk_to_matcont(model, file, res, varargin)
%BK_TO_MATCONT  Write a bifkit model as a MatCont system file, plus one starting point per branch.
%   info = bk_to_matcont(model, 'ppmisa_mc.m')
%   info = bk_to_matcont(model, 'ppmisa_mc.m', res)               also starting points from a diagram
%   info = bk_to_matcont(model, 'ppmisa_mc.m', res, 'parameters', struct('k1', 2))
%
%   The system file has the layout of the files MatCont's system editor generates
%   (out{1} = @init, out{2} = @fun_eval, out{3..9} = [] so MatCont differentiates numerically).
%   fun_eval(t, kmrgd, par_<name1>, par_<name2>, ...) takes the parameters in the order of
%   model.par_names. The right-hand side is the code bifkit compiled for the model, so the two
%   programs integrate and continue exactly the same equations. The file calls bifkit's small
%   helpers (bkx_pow, bkx_heav, ...) where the model uses them, so keep bifkit on the path.
%
%   With a diagram res, the file <name>_start.mat holds a struct array 'start' with one entry per
%   branch: x0 (state), p (full parameter vector, model.par_names order, the bifurcation
%   parameter set to the starting value), ap (index of the bifurcation parameter), lam, closed
%   (isola), stable, and the branch's lam range. In MatCont (command line), e.g.
%       load ppmisa_mc_start.mat; s = start(2);
%       [x0, v0] = init_EP_EP(@ppmisa_mc, s.x0, s.p, s.ap);
%       opt = contset; opt = contset(opt, 'MaxNumPoints', 3000); opt = contset(opt, 'Singularities', 1);
%       [x, v, sg, h, f] = cont(@equilibrium, x0, v0, opt);
%   continues that branch (for an isola, a closed curve, continue until it returns).
%
%   Conservation laws: MatCont needs a system without conservation laws (its Jacobian is
%   otherwise singular along the whole branch). Declare totals in the model (definitions such as
%   'A = ATOT - B - C', as bifkit's examples do) before exporting; a warning is given when res
%   reports undeclared conservation laws.
%   info: struct with file, start_file, par_names, ap, n_branches.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('parameters', struct(), 'tspan', [0 100]), varargin{:});
[d, name, e] = fileparts(file); if isempty(e), e = '.m'; end
if ~isvarname(name), error('bifkit:matcont', 'the file name must be a valid MATLAB name (got %s)', name); end
path = fullfile(d, [name, e]);
pn = model.par_names; pv = model.par_values(:)';
fn = fieldnames(o.parameters);
for q = 1:numel(fn)
    j = find(strcmp(pn, bkx_key(model, fn{q})), 1);
    if isempty(j), error('bifkit:matcont', 'unknown parameter %s', fn{q}); end
    pv(j) = o.parameters.(fn{q});
end
fid = fopen(path, 'w');
if fid < 0, error('bifkit:matcont', 'cannot write %s', path); end
fprintf(fid, 'function out = %s\n', name);
fprintf(fid, '%% MatCont system file written by bifkit (bk_to_matcont) for model ''%s''.\n', model.name);
fprintf(fid, '%% States (kmrgd): %s\n', strjoin(model.var_names, ', '));
fprintf(fid, '%% Parameters (in this order): %s\n', strjoin(pn, ', '));
fprintf(fid, 'out{1} = @init;\nout{2} = @fun_eval;\n');
for k = 3:9, fprintf(fid, 'out{%d} = [];\n', k); end
fprintf(fid, 'end\n\n');
args = strjoin(cellfun(@(s) ['par_', s], pn, 'UniformOutput', false), ', ');
fprintf(fid, 'function dydt = fun_eval(t, kmrgd, %s)\n', args);
fprintf(fid, 'X = kmrgd(:);\nP = [%s];\n', args);
for k = 1:numel(model.fun_names)
    a = strjoin(cellfun(@(s) ['a_', s], model.fun_args{k}, 'UniformOutput', false), ',');
    fprintf(fid, 'uf_%s = @(%s,P) %s;\n', model.fun_names{k}, a, model.fun_code{k});
end
fprintf(fid, 'dydt = %s;\ndydt = dydt(:);\nend\n\n', model.rhs_code);
x0 = model.initial(:)'; x0(isnan(x0)) = 0;
fprintf(fid, 'function [tspan, y0, options] = init\n');
fprintf(fid, 'handles = feval(@%s);\n', name);
fprintf(fid, 'y0 = [%s];\n', strjoin(arrayfun(@(v) sprintf('%.17g', v), x0, 'UniformOutput', false), ', '));
fprintf(fid, 'options = odeset(''Jacobian'', [], ''JacobianP'', [], ''Hessians'', [], ''HessiansP'', []);\n');
fprintf(fid, 'tspan = [%.17g %.17g];\nend\n', o.tspan(1), o.tspan(2));
fclose(fid);
info = struct('file', path, 'start_file', '', 'par_names', {pn}, 'par_values', pv, 'ap', [], 'n_branches', 0);
if nargin < 3 || isempty(res), return; end
if isfield(res, 'conservation') && ~isempty(res.conservation)
    warning('bifkit:matcont', ['the diagram used %d conservation law(s) that the model does not declare; ' ...
            'MatCont will see a singular Jacobian. Declare the totals in the model and export again.'], size(res.conservation, 1));
end
ap = res.num.jlam;                       % index of the bifurcation parameter in model.par_names
pv = res.num.P(:)';                      % parameter values used for the diagram
start = struct('x0', {}, 'p', {}, 'ap', {}, 'lam', {}, 'closed', {}, 'stable', {}, 'lam_range', {}, 'branch', {});
for k = 1:numel(res.branches)
    b = res.branches(k);
    ok = find(b.physical(:) & b.lam(:) >= res.lam_range(1) & b.lam(:) <= res.lam_range(2));
    if isempty(ok), continue; end
    st = ok(b.stable(ok)); if ~isempty(st), ok = st; end          % prefer a stable point
    i = ok(ceil(numel(ok) / 2));
    p = pv; p(ap) = b.lam(i);
    start(end+1) = struct('x0', b.x(i, :)', 'p', p', 'ap', ap, 'lam', b.lam(i), 'closed', logical(b.closed), ...
                          'stable', logical(b.stable(i)), 'lam_range', [min(b.lam(b.physical)), max(b.lam(b.physical))], ...
                          'branch', k); %#ok<AGROW>
end
sf = fullfile(d, [name, '_start.mat']);
bkx_save(sf, 'start');
info.start_file = sf; info.ap = ap; info.n_branches = numel(start); info.par_values = pv;
end
