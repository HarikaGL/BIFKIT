function [code, ctx] = bkx_translate(expr, ctx, args, depth)
%BKX_TRANSLATE  Model expression -> vectorised MATLAB code in X (n x K states) and P (parameters).
%   Variables become X(i,:), parameters P(j), definitions are inlined (recursively), user functions
%   become uf_<name>(..., P), and * / ^ become element-wise. Functions that are not complex-analytic
%   (abs, min, max, heav, sign) map to helpers that keep the complex-step Jacobian exact.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, args = {}; end
if nargin < 4, depth = 0; end
if depth > 50
    error('bifkit:defs', 'definitions refer to each other in a cycle');
end
s = strrep(expr, '**', '^');
check_power_chain(s, expr);
s = regexprep(s, '(?<![\w.])(\d+)\.(?![\d])', '$1.0');      % "2." -> "2.0" before operators
[tok, st, en] = regexp(s, '(?<![\w.])[A-Za-z_]\w*', 'match', 'start', 'end');
% positions of closing parentheses of user-function calls (they get ",P" appended)
closeP = false(1, numel(s));
out = '';
pos = 1;
for k = 1:numel(tok)
    name = tok{k};
    out = [out, s(pos:st(k)-1)]; %#ok<AGROW>
    pos = en(k) + 1;
    nxt = regexp(s(pos:end), '^\s*\(', 'once');
    if ~isempty(nxt)                                   % function call
        [mname, isuser] = funmap(name, ctx);
        if isuser
            p0 = pos + find(s(pos:end) == '(', 1) - 1;
            c = matchparen(s, p0);
            closeP(c) = true;
        end
        out = [out, mname]; %#ok<AGROW>
        continue
    end
    ia = find(strcmp(args, name), 1);
    if ~isempty(ia), out = [out, 'a_', name]; continue; end %#ok<AGROW>
    iv = find(strcmp(ctx.var_names, name), 1);
    if ~isempty(iv), out = [out, sprintf('X(%d,:)', iv)]; continue; end %#ok<AGROW>
    id = find(strcmp(ctx.def_names, name), 1);
    if ~isempty(id)
        if isempty(ctx.def_code{id})
            [dc, ctx] = bkx_translate(ctx.def_exprs{id}, ctx, {}, depth + 1);
            ctx.def_code{id} = dc;
        end
        out = [out, '(', ctx.def_code{id}, ')']; %#ok<AGROW>
        continue
    end
    ip = find(strcmp(ctx.par_names, name), 1);
    if ~isempty(ip), out = [out, sprintf('P(%d)', ip)]; continue; end %#ok<AGROW>
    if strcmp(name, 'pi'), out = [out, 'pi']; continue; end %#ok<AGROW>
    error('bifkit:parse', 'unknown name ''%s'' in expression ''%s''', name, expr);
end
out = [out, s(pos:end)];
% re-scan to append ",P" before the marked closing parentheses (positions refer to s; map them)
if any(closeP)
    out = append_P(s, out, closeP, tok, st, en, ctx, args);
end
code = elementwise(out);
end

function code = elementwise(s)
code = regexprep(s, '(?<!\.)\^', '.^');
code = regexprep(code, '(?<!\.)\*', '.*');
code = regexprep(code, '(?<!\.)/', './');
end

function c = matchparen(s, p0)
d = 0;
for c = p0:numel(s)
    if s(c) == '(', d = d + 1; elseif s(c) == ')', d = d - 1; if d == 0, return; end, end
end
error('bifkit:parse', 'unbalanced parentheses in ''%s''', s);
end

function out = append_P(s, ~, closeP, tok, st, en, ctx, args)
% rebuild the output character by character so that ",P" lands at the right closing parentheses
out = '';
k = 1; pos = 1;
while pos <= numel(s)
    if k <= numel(tok) && pos == st(k)
        name = tok{k};
        nxt = regexp(s(en(k)+1:end), '^\s*\(', 'once');
        if ~isempty(nxt)
            out = [out, funmap(name, ctx)]; %#ok<AGROW>
        elseif any(strcmp(args, name))
            out = [out, 'a_', name]; %#ok<AGROW>
        elseif any(strcmp(ctx.var_names, name))
            out = [out, sprintf('X(%d,:)', find(strcmp(ctx.var_names, name), 1))]; %#ok<AGROW>
        elseif any(strcmp(ctx.def_names, name))
            out = [out, '(', ctx.def_code{find(strcmp(ctx.def_names, name), 1)}, ')']; %#ok<AGROW>
        elseif any(strcmp(ctx.par_names, name))
            out = [out, sprintf('P(%d)', find(strcmp(ctx.par_names, name), 1))]; %#ok<AGROW>
        else
            out = [out, name]; %#ok<AGROW>
        end
        pos = en(k) + 1; k = k + 1;
        continue
    end
    if closeP(pos), out = [out, ',P)']; else, out = [out, s(pos)]; end %#ok<AGROW>
    pos = pos + 1;
end
end

function [m, isuser] = funmap(name, ctx)
isuser = false;
map = {'exp','exp'; 'log','log'; 'ln','log'; 'log10','log10'; 'sqrt','sqrt'; 'sin','sin'; ...
       'cos','cos'; 'tan','tan'; 'asin','asin'; 'acos','acos'; 'atan','atan'; 'atan2','atan2'; ...
       'sinh','sinh'; 'cosh','cosh'; 'tanh','tanh'; 'abs','bkx_abs'; 'fabs','bkx_abs'; ...
       'heav','bkx_heav'; 'heaviside','bkx_heav'; 'sign','bkx_sign'; 'min','bkx_min'; ...
       'max','bkx_max'; 'pow','bkx_pow'; 'hill','bkx_hill'; 'floor','bkx_floor'; 'flr','bkx_floor'; ...
       'ceil','bkx_ceil'; 'mod','bkx_mod'};
if any(strcmp(ctx.fun_names, name))
    m = ['uf_', name]; isuser = true; return
end
k = find(strcmp(map(:, 1), name), 1);
if isempty(k)
    error('bifkit:parse', 'unknown function ''%s''', name);
end
m = map{k, 2};
end

function check_power_chain(s, expr)
% stop at a chain of powers without brackets, a^b^c: it can be read as (a^b)^c or as a^(b^c),
% and the two readings give different equations
n = numel(s);
for i = find(s == '^')
    j = i + 1;
    while j <= n && s(j) == ' ', j = j + 1; end
    if j <= n && any(s(j) == '+-'), j = j + 1; end
    while j <= n && s(j) == ' ', j = j + 1; end
    % a number, a name or the name of a function
    e = regexp(s(j:end), '^(?:\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|[A-Za-z_]\w*)', 'end', 'once');
    if ~isempty(e), j = j + e; end
    while j <= n && s(j) == ' ', j = j + 1; end
    if j <= n && s(j) == '('                           % a bracket or the arguments of a function
        depth = 0;
        while j <= n
            depth = depth + (s(j) == '(') - (s(j) == ')');
            j = j + 1;
            if depth == 0, break; end
        end
    end
    while j <= n && s(j) == ' ', j = j + 1; end
    if j <= n && s(j) == '^'
        error('bifkit:parse', 'chain of powers without brackets in ''%s'': write (a^b)^c or a^(b^c)', expr);
    end
end
end
