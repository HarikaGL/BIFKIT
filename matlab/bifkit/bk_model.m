function model = bk_model(equations, varargin)
%BK_MODEL  Model from structs (the Python dict form):
%   model = bk_model(struct('x','mu*x - x^3', 'y','-y + x^2'), ...
%                    'parameters', struct('mu',0.5), 'initial', struct('x',0,'y',0), ...
%                    'definitions', struct(...), 'auxiliary', struct(...), ...
%                    'functions', struct('f', {{{'x','k'}, 'x/(k+x)'}}), ...
%                    'totals', struct('T','x + y'), 'name', 'pitchfork')
%   equations may also be a cell array of lines {'x'' = ...', ...}.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('parameters', struct(), 'definitions', struct(), 'initial', struct(), ...
                    'auxiliary', struct(), 'functions', struct(), 'totals', struct(), ...
                    'name', 'model', 'case_sensitive', true), varargin{:});
kw = struct('eq_names', {{}}, 'eq_exprs', {{}}, 'par_names', {{}}, 'par_values', [], ...
            'def_names', {{}}, 'def_exprs', {{}}, 'init_names', {{}}, 'init_values', [], ...
            'aux_names', {{}}, 'aux_exprs', {{}}, 'fun_names', {{}}, 'fun_args', {{}}, ...
            'fun_bodies', {{}}, 'tot_names', {{}}, 'tot_exprs', {{}});
if iscell(equations)
    k2 = bkx_parse_statements(equations, true, false);
    kw.eq_names = k2.eq_names; kw.eq_exprs = k2.eq_exprs;
else
    kw.eq_names = fieldnames(equations)';
    kw.eq_exprs = cellfun(@(f) num2str_expr(equations.(f)), kw.eq_names, 'UniformOutput', false);
end
[kw.par_names, v] = s2c(o.parameters); kw.par_values = cell2mat(v);
[kw.def_names, kw.def_exprs] = s2c(o.definitions);
kw.def_exprs = cellfun(@num2str_expr, kw.def_exprs, 'UniformOutput', false);
[kw.init_names, v] = s2c(o.initial); kw.init_values = cell2mat(v);
[kw.aux_names, kw.aux_exprs] = s2c(o.auxiliary);
[kw.tot_names, kw.tot_exprs] = s2c(o.totals);
[kw.fun_names, fv] = s2c(o.functions);
for k = 1:numel(fv)
    kw.fun_args{k} = fv{k}{1}; kw.fun_bodies{k} = fv{k}{2};
end
model = bkx_model_from_kw(kw, o.name, o.case_sensitive);
end

function [n, v] = s2c(s)
if isempty(s) || (isstruct(s) && isempty(fieldnames(s)))
    n = {}; v = {}; return
end
n = fieldnames(s)'; v = cellfun(@(f) s.(f), n, 'UniformOutput', false);
end

function e = num2str_expr(e)
if isnumeric(e), e = sprintf('%.17g', e); end
end
