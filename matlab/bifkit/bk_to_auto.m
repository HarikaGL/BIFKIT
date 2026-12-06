function info = bk_to_auto(model, name, res, varargin)
%BK_TO_AUTO  Write a bifkit model for AUTO-07P (equations, constants, starting points, driver).
%   info = bk_to_auto(model, 'ppm', res)
%   info = bk_to_auto(model, 'ppm', res, 'second', 'gab', 'directory', 'auto_run')
%   info = bk_to_auto(model, 'ppm', [], 'parameter', 'S')            equations and constants only
%
%   Files (the same as the Python exporter bifkit.to_auto writes, so one driver serves both):
%     <name>.f90          FUNC (right-hand side, translated from the model text to Fortran 95) and
%                         STPNT; AUTO differentiates numerically (JAC = 0)
%     c.<name>            constants, with parnames/unames so AUTO's Python interface can use the
%                         model's names: ICP = ['S'], UZSTOP at the ends of the range, ...
%     <name>_starts.json  one starting point per branch of res (isolas flagged, with their number
%                         of folds), and the events
%     <name>_auto.py      driver: continues every branch bifkit found (an isola once around),
%                         then the first fold in two parameters (if 'second' is given) and the
%                         cycles of the first Hopf point. Run it in AUTO's Python environment.
%   Parameter map: the bifurcation parameter is PAR(1), 'second' PAR(2), the others PAR(3..10),
%   PAR(15...) (PAR(11) is AUTO's period; 12-14 are left free). Definitions become local
%   variables, user functions internal Fortran functions; bifkit's heav, hill, pow and sign are
%   provided. Conservation laws must be eliminated in the model (declare totals as definitions).
%   Options: parameter, second, parameters (struct of values), directory ('.'), nmx (5000)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('parameter', '', 'second', '', 'parameters', struct(), 'directory', '.', 'nmx', 5000), varargin{:});
if nargin < 3, res = []; end
key = @(s) bkx_key(model, s);
par = o.parameter;
if isempty(par)
    if isempty(res), error('bifkit:auto', 'give a diagram res or the option ''parameter'''); end
    par = res.lam_name;
end
par = key(par);
pn = model.par_names; pv = model.par_values(:)';
if ~isempty(res), pv = res.num.P(:)'; end
fn = fieldnames(o.parameters);
for q = 1:numel(fn)
    j = find(strcmp(pn, key(fn{q})), 1);
    if isempty(j), error('bifkit:auto', 'unknown parameter %s', fn{q}); end
    pv(j) = o.parameters.(fn{q});
end
if ~any(strcmp(pn, par)), error('bifkit:auto', 'unknown bifurcation parameter %s', par); end
order = {par};
if ~isempty(o.second), order{end+1} = key(o.second); end
order = [order, pn(~ismember(pn, order))];
pidx = zeros(1, numel(order));
for k = 1:numel(order), pidx(k) = k + 4 * (k > 10); end            % skip PAR(11..14)
npar = max(pidx);
% ---- translation tables
T.state = model.var_names; T.par = order; T.pidx = pidx;
dn = model.def_names; de = model.def_exprs;
T.defs = dn; T.fun = model.fun_names;
T.case = model.case_sensitive;
% order the definitions so that each uses only earlier ones
dorder = toposort(dn, de, T);
T.defs = dn(dorder); de = de(dorder);
T.args = {};
used = struct('heav', false, 'hill', false, 'pow', false, 'sgn', false);
L = {};
L{end+1} = '!---------------------------------------------------------------------------------------------';
L{end+1} = sprintf('! AUTO-07P equations file written by bifkit (bk_to_auto) for model ''%s''', model.name);
L{end+1} = ['! states   U(i): ', strjoin(arrayfun(@(i) sprintf('%d=%s', i, model.var_names{i}), 1:model.n, 'UniformOutput', false), ', ')];
L{end+1} = ['! parameters PAR(k): ', strjoin(arrayfun(@(k) sprintf('%d=%s', pidx(k), order{k}), 1:numel(order), 'UniformOutput', false), ', ')];
if ~isempty(T.defs)
    L{end+1} = ['! definitions D(j): ', strjoin(arrayfun(@(j) sprintf('%d=%s', j, T.defs{j}), 1:numel(T.defs), 'UniformOutput', false), ', ')];
end
L{end+1} = '!---------------------------------------------------------------------------------------------';
L = [L, {'SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)', '  IMPLICIT NONE', ...
         '  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC', '  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)', ...
         '  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)', '  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,NDIM), DFDP(NDIM,*)'}];
if ~isempty(T.defs), L{end+1} = sprintf('  DOUBLE PRECISION :: D(%d)', numel(T.defs)); end
for j = 1:numel(T.defs)
    [s, used] = tr(de{j}, T, used);
    L = [L, wrap(sprintf('  D(%d) = %s', j, s))]; %#ok<AGROW>
end
for i = 1:model.n
    [s, used] = tr(model.eq_exprs{i}, T, used);
    L = [L, wrap(sprintf('  F(%d) = %s', i, s))]; %#ok<AGROW>
end
fl = {};
for k = 1:numel(model.fun_names)
    a = model.fun_args{k};
    T2 = T; T2.args = cellfun(key, a, 'UniformOutput', false);
    [s, used] = tr(model.fun_bodies{k}, T2, used);
    an = strjoin(arrayfun(@(j) sprintf('A_%d', j), 1:numel(a), 'UniformOutput', false), ', ');
    fl = [fl, {sprintf('  DOUBLE PRECISION FUNCTION UF_%d(%s)', k, an), ...
               sprintf('    DOUBLE PRECISION, INTENT(IN) :: %s', an)}, wrap(sprintf('    UF_%d = %s', k, s)), ...
               {sprintf('  END FUNCTION UF_%d', k)}]; %#ok<AGROW>
end
if used.heav, fl = [fl, {'  DOUBLE PRECISION FUNCTION HEAV(X)', '    DOUBLE PRECISION, INTENT(IN) :: X', ...
        '    HEAV = 0.0d0', '    IF (X >= 0.0d0) HEAV = 1.0d0', '  END FUNCTION HEAV'}]; end
if used.sgn, fl = [fl, {'  DOUBLE PRECISION FUNCTION SGN(X)', '    DOUBLE PRECISION, INTENT(IN) :: X', ...
        '    SGN = SIGN(1.0d0, X)', '    IF (X == 0.0d0) SGN = 0.0d0', '  END FUNCTION SGN'}]; end
if used.hill, fl = [fl, {'  DOUBLE PRECISION FUNCTION HILL(X, K, N)', '    DOUBLE PRECISION, INTENT(IN) :: X, K, N', ...
        '    HILL = X**N / (K**N + X**N)', '  END FUNCTION HILL'}]; end
if used.pow, fl = [fl, {'  DOUBLE PRECISION FUNCTION POWF(X, Y)', '    DOUBLE PRECISION, INTENT(IN) :: X, Y', ...
        '    POWF = X**Y', '  END FUNCTION POWF'}]; end
if ~isempty(fl), L = [L, {'CONTAINS'}, fl]; end
L{end+1} = 'END SUBROUTINE FUNC';
L{end+1} = '';
% ---- STPNT
x0 = model.initial(:)'; x0(isnan(x0)) = 0;
p0 = pv;
if ~isempty(res) && ~isempty(res.branches)
    x0 = res.branches(1).x(1, :); p0(strcmp(pn, par)) = res.branches(1).lam(1);
end
L = [L, {'SUBROUTINE STPNT(NDIM,U,PAR,T)', '  IMPLICIT NONE', '  INTEGER, INTENT(IN) :: NDIM', ...
         '  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)', '  DOUBLE PRECISION, INTENT(IN) :: T'}];
for k = 1:numel(order), L{end+1} = sprintf('  PAR(%d) = %s', pidx(k), fnum(p0(strcmp(pn, order{k})))); end %#ok<AGROW>
for i = 1:model.n, L{end+1} = sprintf('  U(%d) = %s', i, fnum(x0(i))); end %#ok<AGROW>
L = [L, {'END SUBROUTINE STPNT', ''}];
subs = {'BCND', 'NDIM,PAR,ICP,NBC,U0,U1,FB,IJAC,DBC'; 'ICND', 'NDIM,PAR,ICP,NINT,U,UOLD,UDOT,UPOLD,FI,IJAC,DINT'; ...
        'FOPT', 'NDIM,U,ICP,PAR,IJAC,FS,DFDU,DFDP'; 'PVLS', 'NDIM,U,PAR'};
for k = 1:4, L = [L, {sprintf('SUBROUTINE %s(%s)', subs{k, 1}, subs{k, 2}), sprintf('END SUBROUTINE %s', subs{k, 1}), ''}]; end %#ok<AGROW>
if ~exist(o.directory, 'dir'), mkdir(o.directory); end
feq = fullfile(o.directory, [name, '.f90']);
writelines(feq, L);
% ---- constants
if ~isempty(res), lr = res.lam_range; else, v = p0(strcmp(pn, par)); lr = [v - 1, v + 1]; end
span = abs(diff(lr)); ds = 1e-3 * span; dsmax = 2e-2 * span;
pnm = strjoin(arrayfun(@(k) sprintf('%d: ''%s''', pidx(k), order{k}), 1:numel(order), 'UniformOutput', false), ', ');
unm = strjoin(arrayfun(@(i) sprintf('%d: ''%s''', i, model.var_names{i}), 1:model.n, 'UniformOutput', false), ', ');
C = {sprintf('# AUTO-07P constants written by bifkit (bk_to_auto) for model ''%s''', model.name), ...
     ['parnames = {', pnm, '}'], ['unames   = {', unm, '}'], ...
     sprintf('NDIM = %d, IPS = 1, IRS = 0, ILP = 1', model.n), sprintf('ICP = [''%s'']', par), ...
     'NTST = 50, NCOL = 4, IAD = 3, ISP = 2, ISW = 1, IPLT = 0, NBC = 0, NINT = 0', ...
     sprintf('NMX = %d, NPR = 0, MXBF = 10, IID = 2, ITMX = 8, ITNW = 7, NWTN = 3, JAC = 0', o.nmx), ...
     'EPSL = 1e-07, EPSU = 1e-07, EPSS = 1e-05', ...
     sprintf('DS = %.6g, DSMIN = %.6g, DSMAX = %.6g, IADS = 1', ds, 1e-7 * span, dsmax), ...
     sprintf('NPAR = %d, THL = {11: 0.0}, THU = {}', npar), ...
     sprintf('UZSTOP = {''%s'': [%.10g, %.10g]}', par, lr(1), lr(2))};
fc = fullfile(o.directory, ['c.', name]);
writelines(fc, C);
info = struct('equations', feq, 'constants', fc, 'starts', '', 'driver', '', 'par_names', {order}, 'par_index', pidx);
if isempty(res), return; end
if isfield(res, 'conservation') && ~isempty(res.conservation) && isempty(model.total_names)
    warning('bifkit:auto', ['the diagram used %d conservation law(s) that the model does not declare; AUTO ' ...
            'will see a singular Jacobian. Declare the totals as definitions and export again.'], size(res.conservation, 1));
end
% ---- starting points (JSON, written by hand so that it works in old MATLAB versions too)
J = {'{', sprintf(' "model": "%s",', model.name), sprintf(' "parameter": "%s",', par)};
if isempty(o.second), J{end+1} = ' "second": null,'; else, J{end+1} = sprintf(' "second": "%s",', key(o.second)); end
J{end+1} = [' "par_map": {', strjoin(arrayfun(@(k) sprintf('"%s": %d', order{k}, pidx(k)), 1:numel(order), 'UniformOutput', false), ', '), '},'];
ev = {};
for e = res.events, ev{end+1} = sprintf('{"kind": "%s", "lam": %.17g, "branch": %d}', e.kind, e.lam, e.branch - 1); end %#ok<AGROW>
J{end+1} = [' "events": [', strjoin(ev, ', '), '],'];
st = {};
for k = 1:numel(res.branches)
    b = res.branches(k);
    ok = find(b.physical(:) & b.lam(:) >= lr(1) & b.lam(:) <= lr(2));
    if isempty(ok), continue; end
    s1 = ok(b.stable(ok)); if ~isempty(s1), ok = s1; end
    i = ok(floor(numel(ok) / 2) + 1);
    nlp = sum(strcmp({res.events.kind}, 'LP') & [res.events.branch] == k);
    dsk = min(ds, max(1e-3 * abs(b.lam(i)), 1e-7 * span));
    p = p0; p(strcmp(pn, par)) = b.lam(i);
    U = strjoin(arrayfun(@(j) sprintf('"%d": %.17g', j, b.x(i, j)), 1:model.n, 'UniformOutput', false), ', ');
    PP = strjoin(arrayfun(@(q) sprintf('"%d": %.17g', pidx(q), p(strcmp(pn, order{q}))), 1:numel(order), 'UniformOutput', false), ', ');
    lam_ph = b.lam(b.physical);
    st{end+1} = sprintf(['  {"branch": %d, "closed": %s, "n_lp": %d, "ds": %.10g, "stable": %s, "lam": %.17g, ' ...
                         '"U": {%s}, "PAR": {%s}, "lam_range": [%.17g, %.17g]}'], k - 1, tf(b.closed), nlp, dsk, ...
                         tf(b.stable(i)), b.lam(i), U, PP, min(lam_ph), max(lam_ph)); %#ok<AGROW>
end
J{end+1} = ' "starts": [';
J{end+1} = strjoin(st, sprintf(',\n'));
J{end+1} = ' ]';
J{end+1} = '}';
fs = fullfile(o.directory, [name, '_starts.json']);
writelines(fs, J);
tpl = fileread(fullfile(fileparts(mfilename('fullpath')), 'bkx_auto_driver.txt'));
tpl = strrep(strrep(tpl, '@NAME@', name), '@MODEL@', model.name);
fd = fullfile(o.directory, [name, '_auto.py']);
fid = fopen(fd, 'w'); fwrite(fid, tpl); fclose(fid);
info.starts = fs; info.driver = fd; info.n_branches = numel(st);
end

% ------------------------------------------------------------------------------------------------
function t = tf(b)
if b, t = 'true'; else, t = 'false'; end
end

function writelines(f, L)
fid = fopen(f, 'w');
if fid < 0, error('bifkit:auto', 'cannot write %s', f); end
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function s = fnum(v)
% double-precision Fortran literal
s = sprintf('%.17g', v);
if any(s == 'e')
    [m, e] = strtok(s, 'e'); if ~any(m == '.'), m = [m, '.0']; end
    s = sprintf('%sd%d', m, str2double(e(2:end)));
else
    if ~any(s == '.'), s = [s, '.0']; end
    s = [s, 'd0'];
end
end

function L = wrap(line)
% free-form Fortran: continue lines longer than 100 characters after an operator
L = {};
while numel(line) > 100
    cut = 0;
    for c = 100:-1:40
        if any(line(c) == '+-*/,') && line(c - 1) ~= '*' && (c == numel(line) || line(c + 1) ~= '*') && line(c - 1) ~= 'd'
            cut = c; break
        end
    end
    if cut == 0, break, end
    L{end+1} = [line(1:cut), ' &']; %#ok<AGROW>
    line = ['        ', line(cut+1:end)];
end
L{end+1} = line;
end

function ord = toposort(dn, de, T)
% order definitions so that each refers only to earlier ones
n = numel(dn); ord = []; done = false(1, n);
deps = cell(1, n);
for j = 1:n
    ids = regexp(de{j}, '[A-Za-z_]\w*', 'match');
    if ~T.case, ids = lower(ids); end
    deps{j} = find(ismember(dn, ids));
end
for it = 1:n
    for j = 1:n
        if ~done(j) && all(done(deps{j}(deps{j} ~= j)))
            ord(end+1) = j; done(j) = true; %#ok<AGROW>
        end
    end
end
if numel(ord) < n, error('bifkit:auto', 'definitions refer to each other in a cycle'); end
end

function [out, used] = tr(expr, T, used)
% translate one expression of the model language to Fortran 95
toks = regexp(expr, '(\d+\.?\d*([eEdD][+-]?\d+)?|\.\d+([eEdD][+-]?\d+)?|[A-Za-z_]\w*|\*\*|\^|\S)', 'match');
out = ''; prev = '';
k = 1;
while k <= numel(toks)
    t = toks{k}; nxt = ''; if k < numel(toks), nxt = toks{k + 1}; end
    if strcmp(t, '^') || strcmp(t, '**')
        t = '**';
        if strcmp(nxt, '-') && k + 2 <= numel(toks)                 % x^-n -> x**(-n)
            [num, used] = tr(toks{k + 2}, T, used);
            out = [out, '**(-', num, ')']; prev = ')'; k = k + 3; continue
        end
        out = [out, t]; prev = t; k = k + 1; continue
    end
    if ~isempty(regexp(t, '^(\d|\.\d)', 'once'))                   % number
        if strcmp(prev, '**') && isempty(regexp(t, '[\.eEdD]', 'once'))
            out = [out, t];                                         % integer exponent stays integer
        else
            out = [out, fnum(str2double(strrep(lower(t), 'd', 'e')))];
        end
        prev = t; k = k + 1; continue
    end
    if ~isempty(regexp(t, '^[A-Za-z_]', 'once'))                   % identifier
        nm = t; if ~T.case, nm = lower(nm); end
        if strcmp(nxt, '(')                                         % function call
            j = find(strcmp(T.fun, nm), 1);
            if ~isempty(j), out = [out, sprintf('UF_%d', j)];
            else
                switch lower(t)
                    case {'exp', 'log', 'log10', 'sqrt', 'abs', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', ...
                          'atan2', 'sinh', 'cosh', 'tanh', 'min', 'max'}
                        out = [out, upper(t)];
                    case 'ln', out = [out, 'LOG'];
                    case 'fabs', out = [out, 'ABS'];
                    case {'heav', 'heaviside'}, out = [out, 'HEAV']; used.heav = true;
                    case 'hill', out = [out, 'HILL']; used.hill = true;
                    case 'pow', out = [out, 'POWF']; used.pow = true;
                    case 'sign', out = [out, 'SGN']; used.sgn = true;
                    otherwise, error('bifkit:auto', 'function %s cannot be written in Fortran', t);
                end
            end
        else
            a = find(strcmp(T.args, nm), 1); i = find(strcmp(T.state, nm), 1);
            p = find(strcmp(T.par, nm), 1); d = find(strcmp(T.defs, nm), 1);
            if ~isempty(a), out = [out, sprintf('A_%d', a)];
            elseif ~isempty(i), out = [out, sprintf('U(%d)', i)];
            elseif ~isempty(p), out = [out, sprintf('PAR(%d)', T.pidx(p))];
            elseif ~isempty(d), out = [out, sprintf('D(%d)', d)];
            elseif strcmpi(t, 'pi'), out = [out, '3.141592653589793d0'];
            else, error('bifkit:auto', 'unknown symbol %s', t);
            end
        end
        prev = t; k = k + 1; continue
    end
    out = [out, t]; prev = t; k = k + 1;
end
end
