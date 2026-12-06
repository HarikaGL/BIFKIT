function model = bkx_model_from_kw(kw, name, case_sensitive)
%BKX_MODEL_FROM_KW  Build the model struct (names, values, compiled right-hand side) from parsed parts.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if ~case_sensitive
    low = @(c) cellfun(@lower, c, 'UniformOutput', false);
    kw.eq_names = low(kw.eq_names); kw.eq_exprs = low(kw.eq_exprs);
    kw.par_names = low(kw.par_names); kw.def_names = low(kw.def_names); kw.def_exprs = low(kw.def_exprs);
    kw.init_names = low(kw.init_names); kw.aux_names = low(kw.aux_names); kw.aux_exprs = low(kw.aux_exprs);
    kw.fun_names = low(kw.fun_names); kw.fun_bodies = low(kw.fun_bodies);
    kw.fun_args = cellfun(low, kw.fun_args, 'UniformOutput', false);
    kw.tot_names = low(kw.tot_names); kw.tot_exprs = low(kw.tot_exprs);
end
model = struct();
model.name = name;
model.case_sensitive = case_sensitive;
model.var_names = kw.eq_names(:)';
model.n = numel(model.var_names);
model.eq_exprs = kw.eq_exprs(:)';
model.par_names = kw.par_names(:)';
model.par_values = double(kw.par_values(:)');
model.def_names = kw.def_names(:)'; model.def_exprs = kw.def_exprs(:)';
model.aux_names = kw.aux_names(:)'; model.aux_exprs = kw.aux_exprs(:)';
model.fun_names = kw.fun_names(:)'; model.fun_args = kw.fun_args(:)'; model.fun_bodies = kw.fun_bodies(:)';
model.initial = nan(model.n, 1);
for k = 1:numel(kw.init_names)
    iv = find(strcmp(model.var_names, kw.init_names{k}), 1);
    if ~isempty(iv), model.initial(iv) = kw.init_values(k); end
end
% totals become parameters (value from 'par' if given, else from the initial state)
for k = 1:numel(kw.tot_names)
    if ~any(strcmp(model.par_names, kw.tot_names{k}))
        model.par_names{end+1} = kw.tot_names{k};
        model.par_values(end+1) = NaN;                 % filled in below
    end
end
% names used but not defined anywhere -> parameters with value 0 (warning)
builtin = {'exp','log','ln','log10','sqrt','sin','cos','tan','asin','acos','atan','atan2','sinh', ...
           'cosh','tanh','abs','fabs','heav','heaviside','sign','min','max','pow','hill','floor', ...
           'flr','ceil','mod','pi'};
known = [model.var_names, model.par_names, model.def_names, model.aux_names, model.fun_names, builtin];
used = {};
allexp = [model.eq_exprs, model.def_exprs, model.aux_exprs, kw.tot_exprs(:)'];
for k = 1:numel(allexp), used = [used, idents(allexp{k}, {})]; end %#ok<AGROW>
for k = 1:numel(model.fun_bodies), used = [used, idents(model.fun_bodies{k}, model.fun_args{k})]; end %#ok<AGROW>
missing = setdiff(unique(used), known);
if ~isempty(missing)
    warning('bifkit:missing', 'symbols without a value (treated as parameters, value 0 until set): %s', ...
            strjoin(missing, ', '));
    for k = 1:numel(missing)
        model.par_names{end+1} = missing{k}; model.par_values(end+1) = 0;
    end
end
model.ctx = struct('var_names', {model.var_names}, 'par_names', {model.par_names}, ...
                   'def_names', {model.def_names}, 'def_exprs', {model.def_exprs}, ...
                   'def_code', {repmat({''}, 1, numel(model.def_names))}, 'fun_names', {model.fun_names});
ctx = model.ctx;
rows = cell(1, model.n);
for i = 1:model.n
    [c, ctx] = bkx_translate(model.eq_exprs{i}, ctx);
    rows{i} = ['(', c, ')+0*X(1,:)'];
end
model.fun_code = cell(1, numel(model.fun_names));
for k = 1:numel(model.fun_names)
    [model.fun_code{k}, ctx] = bkx_translate(model.fun_bodies{k}, ctx, model.fun_args{k});
end
model.out_names = [model.def_names, model.aux_names];
orows = cell(1, numel(model.out_names));
for k = 1:numel(model.def_names)
    [c, ctx] = bkx_translate(model.def_exprs{k}, ctx);
    orows{k} = ['(', c, ')+0*X(1,:)'];
end
for k = 1:numel(model.aux_names)
    [c, ctx] = bkx_translate(model.aux_exprs{k}, ctx);
    orows{numel(model.def_names) + k} = ['(', c, ')+0*X(1,:)'];
end
model.ctx = ctx;
model.rhs_code = ['[', strjoin(rows, '; '), ']'];
model.F = bkx_build_handle(model, model.rhs_code);
if isempty(orows)
    model.out_code = 'zeros(0,size(X,2))';
else
    model.out_code = ['[', strjoin(orows, '; '), ']'];
end
model.O = bkx_build_handle(model, model.out_code);
% declared totals: linear rows c with total = c . x
model.total_names = kw.tot_names(:)';
model.total_rows = zeros(numel(model.total_names), model.n);
x0 = model.initial; x0(isnan(x0)) = 0;
for k = 1:numel(model.total_names)
    [c, ctx] = bkx_translate(kw.tot_exprs{k}, model.ctx);
    T = bkx_build_handle(model, ['(', c, ')+0*X(1,:)']);
    P = model.par_values; P(isnan(P)) = 0;
    t0 = T(zeros(model.n, 1), P(:));
    row = T(eye(model.n), P(:)) - t0;
    r = rand(model.n, 1);
    if abs(t0) > 1e-12 || abs(T(r, P(:)) - row * r) > 1e-9 * max(1, abs(row * r))
        error('bifkit:total', 'total %s must be a linear combination of the variables', model.total_names{k});
    end
    model.total_rows(k, :) = row;
    j = find(strcmp(model.par_names, model.total_names{k}), 1);
    if isnan(model.par_values(j))
        model.par_values(j) = row * x0;
    end
end
end

function c = idents(e, args)
s = regexprep(strrep(e, '**', '^'), '(?<![\w.])(\d+)\.(?![\d])', '$1.0');
[tok, en] = regexp(s, '(?<![\w.])[A-Za-z_]\w*', 'match', 'end');
c = {};
for k = 1:numel(tok)
    if ~isempty(regexp(s(en(k)+1:end), '^\s*\(', 'once')), continue; end   % function name
    if any(strcmp(args, tok{k})), continue; end
    c{end+1} = tok{k}; %#ok<AGROW>
end
end
