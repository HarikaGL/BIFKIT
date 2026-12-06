function kw = bkx_parse_statements(lines, case_sensitive, xpp)
%BKX_PARSE_STATEMENTS  Split model text into equations, parameters, definitions, initial values,
%   aux outputs, user functions and declared totals (same rules as bifkit.py).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, xpp = false; end
kw = struct('eq_names', {{}}, 'eq_exprs', {{}}, 'par_names', {{}}, 'par_values', [], ...
            'def_names', {{}}, 'def_exprs', {{}}, 'init_names', {{}}, 'init_values', [], ...
            'aux_names', {{}}, 'aux_exprs', {{}}, 'fun_names', {{}}, 'fun_args', {{}}, ...
            'fun_bodies', {{}}, 'tot_names', {{}}, 'tot_exprs', {{}});
skip = {'@', 'done', 'd', 'set', 'only', 'table', 'wiener', 'global', 'bdry', 'markov', ...
        'export', 'volt', 'special', 'option', 'options', '#', '!'};
buf = '';
for li = 1:numel(lines)
    line = lines{li};
    h = strfind(line, '#');
    if ~isempty(h), line = line(1:h(1)-1); end
    line = regexprep(line, '\s+$', '');
    if ~isempty(line) && line(end) == '\'
        buf = [buf, line(1:end-1), ' ']; %#ok<AGROW>
        continue
    end
    line = strtrim([buf, line]);
    buf = '';
    if isempty(line), continue; end
    if ~case_sensitive, line = lower(line); end
    toks = regexp(line, '\S+', 'match');
    first = toks{1};
    % 'P = PTOT - x5' or 'i = ...' is a definition, not the XPP keyword 'p'/'i'/'d'
    if ~isempty(regexp(line, '^[A-Za-z_]\w*\s*=', 'once')) && ...
            isempty(regexpi(line, '^(par|param|params|p|number|init|i)\s+[A-Za-z_]\w*\s*=', 'once'))
        t = regexp(line, '^([A-Za-z_]\w*)\s*=\s*(.+)$', 'tokens', 'once');
        check_new_definition(kw, t{1}, strtrim(t{2}));
        kw.def_names{end+1} = t{1}; kw.def_exprs{end+1} = strtrim(t{2});
        continue
    end
    if first(1) == '@' || any(strcmp(first, skip))
        if xpp && ~any(strcmp(first, {'@', 'done', 'd'})) && first(1) ~= '@'
            warning('bifkit:xpp', 'XPP statement ignored: %s', line(1:min(60, end)));
        end
        continue
    end
    low = lower(first);
    rest = line(numel(first)+1:end);
    if any(strcmp(low, {'par', 'param', 'params', 'p', 'number'}))
        [nm, vv] = assignments(rest);
        for k = 1:numel(nm)
            kw = setpar(kw, nm{k}, numval(vv{k}, kw));
        end
        continue
    end
    if any(strcmp(low, {'init', 'i'}))
        [nm, vv] = assignments(rest);
        for k = 1:numel(nm)
            kw = setinit(kw, nm{k}, numval(vv{k}, kw));
        end
        continue
    end
    if strcmp(low, 'aux')
        e = strfind(rest, '=');
        kw.aux_names{end+1} = strtrim(rest(1:e(1)-1));
        kw.aux_exprs{end+1} = strtrim(rest(e(1)+1:end));
        continue
    end
    if any(strcmp(low, {'total', 'conserve', 'cons'}))
        e = strfind(rest, '=');
        kw.tot_names{end+1} = strtrim(rest(1:e(1)-1));
        kw.tot_exprs{end+1} = strtrim(rest(e(1)+1:end));
        continue
    end
    t = regexp(line, '^([A-Za-z_]\w*)\s*\(\s*0\s*\)\s*=\s*(.+)$', 'tokens', 'once');
    if ~isempty(t)
        kw = setinit(kw, t{1}, numval(t{2}, kw));
        continue
    end
    t = regexp(line, '^d\s*([A-Za-z_]\w*)\s*/\s*dt\s*=(.*)$', 'tokens', 'once');
    if isempty(t)
        t = regexp(line, '^([A-Za-z_]\w*)\s*''\s*=(.*)$', 'tokens', 'once');
    end
    if ~isempty(t)
        kw.eq_names{end+1} = t{1};
        kw.eq_exprs{end+1} = strtrim(t{2});
        continue
    end
    t = regexp(line, '^([A-Za-z_]\w*)\s*\(([\w,\s]+)\)\s*=\s*(.+)$', 'tokens', 'once');
    if ~isempty(t)
        a = regexp(t{2}, ',', 'split');
        kw.fun_names{end+1} = t{1};
        kw.fun_args{end+1} = cellfun(@strtrim, a, 'UniformOutput', false);
        kw.fun_bodies{end+1} = strtrim(t{3});
        continue
    end
    t = regexp(line, '^([A-Za-z_]\w*)\s*=\s*(.+)$', 'tokens', 'once');
    if ~isempty(t)
        check_new_definition(kw, t{1}, strtrim(t{2}));
        kw.def_names{end+1} = t{1};
        kw.def_exprs{end+1} = strtrim(t{2});
        continue
    end
    warning('bifkit:parse', 'line not understood and ignored: %s', line(1:min(60, end)));
end
if isempty(kw.eq_names)
    error('bifkit:parse', 'no differential equations found');
end
end

function [nm, vv] = assignments(s)
s = regexprep(s, '\<(par|param|params|p|number|init|i)\s+(?=[A-Za-z_]\w*\s*=)', ' ');
t = regexp(s, '([A-Za-z_]\w*)\s*(?:\(0\))?\s*=\s*([^,\s]+)', 'tokens');
nm = cellfun(@(c) c{1}, t, 'UniformOutput', false);
vv = cellfun(@(c) c{2}, t, 'UniformOutput', false);
end

function kw = setpar(kw, name, v)
k = find(strcmp(kw.par_names, name), 1);
if isempty(k), kw.par_names{end+1} = name; kw.par_values(end+1) = v;
else, kw.par_values(k) = v; end
end

function kw = setinit(kw, name, v)
k = find(strcmp(kw.init_names, name), 1);
if isempty(k), kw.init_names{end+1} = name; kw.init_values(end+1) = v;
else, kw.init_values(k) = v; end
end

function v = numval(s, kw)
v = str2double(s);
if ~isnan(v) || strcmpi(strtrim(s), 'nan'), return; end
% an expression of numbers and earlier parameters
e = strrep(strrep(s, '**', '^'), '^', '.^');
names = kw.par_names; vals = kw.par_values;
[~, ord] = sort(cellfun(@numel, names), 'descend');
for k = ord
    e = regexprep(e, ['(?<![\w.])', names{k}, '(?!\w)'], sprintf('(%.17g)', vals(k)));
end
v = eval(e);
end

function check_new_definition(kw, name, expr)
% the same name defined twice is an error (which one is meant is not known)
j = find(strcmp(kw.def_names, name), 1);
if ~isempty(j)
    error('bifkit:parse', '''%s'' is defined twice: ''%s = %s'' and ''%s = %s''', name, name, kw.def_exprs{j}, name, expr);
end
end
