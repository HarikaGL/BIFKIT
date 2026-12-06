function txt = bk_sbml_to_text(path, varargin)
%BK_SBML_TO_TEXT  Translate an SBML file (Level 2 Versions 1-5, Level 3 Versions 1-2) into the
%   bifkit text model format.
%   txt = bk_sbml_to_text('model.xml')                       refuses models with events
%   txt = bk_sbml_to_text('model.xml', 'events', 'ignore')   drops events (with a warning)
%   The text can be read by bk_model_from_text (bk_model_from_sbml does both steps). It starts
%   with comments: warnings, renamed identifiers and the SBML names of the species.
%   Same rules as sbml_to_text in bifkit.py; only base MATLAB is used (no toolbox, no libSBML).
%
%   Supported: species (concentration or amount), reactions with rate laws, local and global
%   parameters, constant compartments, assignment rules, rate rules, initial assignments,
%   function definitions, piecewise, conversion factors.
%   Refused (error 'bifkit:sbml'): events (unless 'events','ignore'), algebraic rules, delay,
%   time t, rateOf, fast reactions, compartments set by rules, stoichiometryMath or
%   stoichiometries set by rules, unit conversions inside the model (Level 2 kinetic-law units,
%   spatialSizeUnits), SBML Level 1, required SBML packages, missing values, invalid identifiers.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('events', 'error'), varargin{:});
if ~any(strcmp(o.events, {'error', 'ignore'}))
    error('bifkit:opts', 'events must be ''error'' or ''ignore''');
end
path = char(path);                   % a string or a char vector
T = xml_tree(read_xml_text(path));
W = containers.Map('KeyType', 'char', 'ValueType', 'any');      % warnings, in order
W('#n') = 0;
MATHML = 'http://www.w3.org/1998/Math/MathML';

% ------------------------------------------------------------------ document checks
rk = T.kids{1};
sbml = rk(strcmp(T.tag(rk), 'sbml'));
if numel(sbml) ~= 1 || numel(rk) ~= 1
    refuse('no single <sbml> root element; is this an SBML file?');
end
lvt = {strtrim(attr(T, sbml, 'level', '')), strtrim(attr(T, sbml, 'version', ''))};
if isempty(regexp(lvt{1}, '^[0-9]+$', 'once')) || isempty(regexp(lvt{2}, '^[0-9]+$', 'once'))
    refuse('the <sbml> element has no valid level and version');
end
level = str2double(lvt{1}); version = str2double(lvt{2});
if level == 1
    refuse('Level 1 is not supported (convert the file to Level 2 or 3 first)');
end
SB = core_ns(level, version);
if isempty(SB)
    refuse(sprintf('Level %d Version %d is not supported (supported: Level 2 Versions 1-5, Level 3 Versions 1-2)', ...
                   level, version));
end
if ~strcmp(T.ns{sbml}, SB)
    refuse(sprintf('the namespace of <sbml> is ''%s'', not the one of Level %d Version %d', ...
                   clean(T.ns{sbml}), level, version));
end
for ia = 1:numel(T.an{sbml})
    an = T.an{sbml}{ia};
    if numel(an) > 9 && strcmp(an(end-8:end), ':required')
        pfx = an(1:end-9);
        j = find(strcmp(T.nsp{sbml}, pfx), 1);
        if isempty(j), uri = pfx; else, uri = T.nsu{sbml}{j}; end
        if sbool(T, sbml, an, false)
            refuse(sprintf('the model needs the SBML package ''%s'' (%s)', clean(pfx), clean(uri)));
        end
        warn(W, sprintf('the optional SBML package ''%s'' is ignored', clean(pfx)));
    end
end
mdl = kid(T, sbml, 'model', SB);
if mdl == 0, refuse('no <model> element'); end

fdef_nodes = xlist(T, mdl, 'listOfFunctionDefinitions', {'functionDefinition'}, SB);
comps = xlist(T, mdl, 'listOfCompartments', {'compartment'}, SB);
species = xlist(T, mdl, 'listOfSpecies', {'species'}, SB);
params = xlist(T, mdl, 'listOfParameters', {'parameter'}, SB);
iassign = xlist(T, mdl, 'listOfInitialAssignments', {'initialAssignment'}, SB);
rules = xlist(T, mdl, 'listOfRules', {'assignmentRule', 'rateRule', 'algebraicRule'}, SB);
reactions = xlist(T, mdl, 'listOfReactions', {'reaction'}, SB);
events = xlist(T, mdl, 'listOfEvents', {'event'}, SB);
if ~isempty(xlist(T, mdl, 'listOfConstraints', {'constraint'}, SB))
    warn(W, 'SBML constraints are ignored');
end
if ~isempty(events)
    if strcmp(o.events, 'error')
        refuse(sprintf(['the model has %d event(s); use events=''ignore'' to drop them ', ...
                        '(the model then differs from the original)'], numel(events)));
    end
    warn(W, sprintf('%d event(s) dropped: the results describe the model without events', numel(events)));
end
for ir = rules
    if strcmp(T.tag{ir}, 'algebraicRule'), refuse('the model has an algebraic rule'); end
end

% ------------------------------------------------------------------ identifiers (SBML type SId)
for ic = comps, check_id(attr(T, ic, 'id', []), 'a compartment'); end
for is = species, check_id(attr(T, is, 'id', []), 'a species'); end
for ip = params, check_id(attr(T, ip, 'id', []), 'a parameter'); end
for irx = reactions, check_id(attr(T, irx, 'id', []), 'a reaction'); end
for ifd = fdef_nodes, check_id(attr(T, ifd, 'id', []), 'a function definition'); end
for ir = rules, check_id(attr(T, ir, 'variable', []), 'the variable of a rule'); end
for iia = iassign, check_id(attr(T, iia, 'symbol', []), 'the symbol of an initial assignment'); end

% ------------------------------------------------------------------ names
U.used = containers.Map('KeyType', 'char', 'ValueType', 'logical');
names = containers.Map('KeyType', 'char', 'ValueType', 'any');
renamed = {};
U.all_ids = {};
for in = [comps, species, params, reactions]
    U.all_ids{end+1} = attr(T, in, 'id', '');
end
rx_ids = cell(1, numel(reactions));
for q = 1:numel(reactions), rx_ids{q} = attr(T, reactions(q), 'id', ''); end
for q = 1:numel(U.all_ids)
    nid = U.all_ids{q};
    if isKey(names, nid), refuse(sprintf('identifier ''%s'' is used twice', nid)); end
    names(nid) = unique_name(U, nid);
    if ~strcmp(names(nid), nid) && ~any(strcmp(rx_ids, nid))
        renamed{end+1} = sprintf('%s -> %s', nid, names(nid)); %#ok<AGROW>
    end
end
rate_name = containers.Map('KeyType', 'char', 'ValueType', 'any');
for q = 1:numel(reactions)
    rid = rx_ids{q};
    rate_name(rid) = unique_name(U, ['v_', rid]);
    names(rid) = rate_name(rid);          % a reaction id in the maths means its rate (Level 3)
end
sref_ids = {};
for irx = reactions
    for lt = {'listOfReactants', 'listOfProducts'}
        for isr = xlist(T, irx, lt{1}, {'speciesReference'}, SB)
            id = attr(T, isr, 'id', []);
            if ~isempty(id), sref_ids{end+1} = check_id(id, 'a species reference'); end %#ok<AGROW>
        end
    end
end

fdefs = containers.Map('KeyType', 'char', 'ValueType', 'any');
for ifd = fdef_nodes
    fid = attr(T, ifd, 'id', '');
    lam = 0;
    mnode = kid(T, ifd, 'math', MATHML);
    if mnode ~= 0 && ~isempty(T.kids{mnode})
        lam = strip_sem(T, T.kids{mnode}(1));
    end
    if lam == 0 || ~strcmp(T.tag{lam}, 'lambda')
        refuse(sprintf('function definition ''%s'' has no <lambda>', fid));
    end
    bv = kids_of(T, lam, 'bvar', MATHML);
    bvars = cell(1, numel(bv));
    for q = 1:numel(bv)
        bk = T.kids{bv(q)};
        if numel(bk) ~= 1 || ~strcmp(T.tag{bk(1)}, 'ci')
            refuse(sprintf('function definition ''%s'' has a bad <bvar>', fid));
        end
        bvars{q} = check_id(strtrim(strrep(T.text{bk(1)}, char(1), '')), 'an argument of a function');
    end
    body = T.kids{lam}(~strcmp(T.tag(T.kids{lam}), 'bvar'));
    if numel(body) ~= 1
        refuse(sprintf('function definition ''%s'' has no body', fid));
    end
    fdefs(fid) = struct('bvars', {bvars}, 'body', body);
end

rule_vars = {};
rule_of = containers.Map('KeyType', 'char', 'ValueType', 'any');
for ir = rules
    var = attr(T, ir, 'variable', '');
    if ~isKey(rule_of, var), rule_vars{end+1} = var; end %#ok<AGROW>
    rule_of(var) = ir;
end
ia_vars = {};
ia_of = containers.Map('KeyType', 'char', 'ValueType', 'any');
for iia = iassign
    var = attr(T, iia, 'symbol', '');
    if ~isKey(ia_of, var), ia_vars{end+1} = var; end %#ok<AGROW>
    ia_of(var) = iia;
end
both = [rule_vars, ia_vars];
for q = 1:numel(both)
    if any(strcmp(sref_ids, both{q}))
        refuse(sprintf('a rule or initial assignment sets the stoichiometry ''%s'' (not supported)', both{q}));
    end
    if ~isKey(names, both{q}) || any(strcmp(rx_ids, both{q}))
        refuse(sprintf(['a rule or initial assignment sets ''%s'', which is not a compartment, ', ...
                        'species or parameter'], both{q}));
    end
end

% ------------------------------------------------------------------ compartments: size, dimensions, units
comp_size = containers.Map('KeyType', 'char', 'ValueType', 'any');
comp_dims = containers.Map('KeyType', 'char', 'ValueType', 'any');
comp_units = containers.Map('KeyType', 'char', 'ValueType', 'any');
nosize = containers.Map('KeyType', 'char', 'ValueType', 'any');      % compartment id -> why it has no size
for ic = comps
    cid = attr(T, ic, 'id', '');
    if isKey(rule_of, cid)
        refuse(sprintf('compartment ''%s'' is set by a rule (not supported)', cid));
    end
    if ~sbool(T, ic, 'constant', true)
        warn(W, sprintf('compartment ''%s'' is marked non-constant; it is treated as constant (no rule changes it)', cid));
    end
    sz = sfloat(T, ic, 'size');
    if isempty(attr(T, ic, 'spatialDimensions', []))
        if level == 2, dims = 3; else, dims = []; end
    else
        dims = sfloat(T, ic, 'spatialDimensions');
    end
    comp_size(cid) = sz;
    comp_dims(cid) = dims;
    un = attr(T, ic, 'units', []);
    if isempty(un) && ~isempty(dims)
        if dims == 3, un = 'volume'; elseif dims == 2, un = 'area'; elseif dims == 1, un = 'length'; end
    end
    comp_units(cid) = un;
    if ~isempty(dims) && dims == 0 && level == 2     % Level 2: a 0-dimensional compartment has no size
        if ~isempty(sz), refuse(sprintf('compartment ''%s'' has 0 dimensions and a size', cid)); end
        nosize(cid) = 'has 0 dimensions (no size)';
    elseif isempty(sz) && ~isKey(ia_of, cid)
        nosize(cid) = 'has no size';
    end
end
C = struct('T', T, 'names', names, 'fdefs', fdefs, 'sref', {sref_ids}, ...
           'br', containers.Map('KeyType', 'double', 'ValueType', 'any'), ...
           'l3v2', level == 3 && version >= 2, 'nosize', nosize, 'mathml', MATHML);

% ------------------------------------------------------------------ reaction rates, local parameters
def_names = {}; def_exprs = {};
ode_names = {}; ode_exprs = {};
par_names = {};
par_vals = containers.Map('KeyType', 'char', 'ValueType', 'any');
for q = 1:numel(reactions)
    irx = reactions(q);
    rid = rx_ids{q};
    if sbool(T, irx, 'fast', false), refuse(sprintf('reaction ''%s'' is marked fast', rid)); end
    kl = kid(T, irx, 'kineticLaw', SB);
    if kl == 0 || kid(T, kl, 'math', MATHML) == 0
        refuse(sprintf('reaction ''%s'' has no rate law', rid));
    end
    uas = {'timeUnits', 'substanceUnits'}; udef = {'time', 'substance'};
    for j = 1:2
        u = attr(T, kl, uas{j}, []);
        if ~isempty(u) && ~strcmp(strtrim(u), udef{j})
            refuse(sprintf(['the rate law of reaction ''%s'' has %s=''%s'' (unit conversion is not ', ...
                            'supported; convert the file to SBML Level 2 Version 4 or Level 3)'], rid, uas{j}, clean(u)));
        end
    end
    local = newmap();
    for ilp = [xlist(T, kl, 'listOfParameters', {'parameter'}, SB), ...
               xlist(T, kl, 'listOfLocalParameters', {'localParameter'}, SB)]
        lid = check_id(attr(T, ilp, 'id', []), sprintf('a local parameter of reaction ''%s''', rid));
        if isKey(local, lid)
            refuse(sprintf('local parameter ''%s'' of reaction ''%s'' is defined twice', lid, rid));
        end
        g = unique_name(U, [rid, '_', lid]);
        local(lid) = g;
        val = sfloat(T, ilp, 'value');
        if isempty(val)
            refuse(sprintf('local parameter ''%s'' of reaction ''%s'' has no value', lid, rid));
        end
        par_names{end+1} = g; %#ok<AGROW>
        par_vals(g) = val;
    end
    def_names{end+1} = rate_name(rid); %#ok<AGROW>
    def_exprs{end+1} = top(C, kid(T, kl, 'math', MATHML), local); %#ok<AGROW>
end

% ------------------------------------------------------------------ stoichiometry
flux = containers.Map('KeyType', 'char', 'ValueType', 'any');
for is = species, flux(attr(T, is, 'id', '')) = {}; end
lts = {'listOfReactants', 'listOfProducts'}; sgns = [-1, 1];
for q = 1:numel(reactions)
    irx = reactions(q);
    rid = rx_ids{q};
    for side = 1:2
        for isr = xlist(T, irx, lts{side}, {'speciesReference'}, SB)
            if kid(T, isr, 'stoichiometryMath', SB) ~= 0
                refuse(sprintf('stoichiometryMath in reaction ''%s'' is not supported', rid));
            end
            st = sfloat(T, isr, 'stoichiometry');
            if isempty(st)
                if level >= 3
                    refuse(sprintf(['a species reference of reaction ''%s'' has no stoichiometry ', ...
                                    '(Level 3 has no default value)'], rid));
                end
                st = 1;
            end
            den = attr(T, isr, 'denominator', '1');
            if isempty(regexp(den, '^\s*[+-]?[0-9]+\s*$', 'once')) || str2double(den) <= 0
                refuse(sprintf('cannot read the denominator ''%s'' in reaction ''%s''', clean(den), rid));
            end
            st = st / str2double(den);
            sid = attr(T, isr, 'species', '');
            if ~isKey(flux, sid)
                refuse(sprintf('reaction ''%s'' uses unknown species ''%s''', rid, clean(sid)));
            end
            fl = flux(sid);
            fl{end+1} = {sgns(side) * st, rate_name(rid)}; %#ok<AGROW>
            flux(sid) = fl;
        end
    end
    for isr = xlist(T, irx, 'listOfModifiers', {'modifierSpeciesReference'}, SB)
        sid = attr(T, isr, 'species', '');
        if ~isKey(flux, sid)
            refuse(sprintf('reaction ''%s'' has unknown modifier species ''%s''', rid, clean(sid)));
        end
    end
end
param_ids = cell(1, numel(params));
for q = 1:numel(params), param_ids{q} = attr(T, params(q), 'id', ''); end
model_cf = conv_factor(attr(T, mdl, 'conversionFactor', []), names, param_ids);

% ------------------------------------------------------------------ species, parameters, compartments
kind = containers.Map('KeyType', 'char', 'ValueType', 'any');     % 'ode' | 'def' | 'par'
for ic = comps, kind(attr(T, ic, 'id', '')) = 'par'; end
for ip = params
    pid = attr(T, ip, 'id', '');
    if ~isKey(rule_of, pid)
        kind(pid) = 'par';
    elseif strcmp(T.tag{rule_of(pid)}, 'assignmentRule')
        kind(pid) = 'def';
    else
        kind(pid) = 'ode';
    end
end
sp_ids = cell(1, numel(species));
sp_node = containers.Map('KeyType', 'char', 'ValueType', 'any');
sp_amount = containers.Map('KeyType', 'char', 'ValueType', 'logical');
for q = 1:numel(species)
    is = species(q);
    sid = attr(T, is, 'id', '');
    sp_ids{q} = sid;
    sp_node(sid) = is;
    cid = attr(T, is, 'compartment', '');
    if ~isKey(comp_size, cid)
        refuse(sprintf('species ''%s'' is in unknown compartment ''%s''', sid, clean(cid)));
    end
    % amount-valued: hasOnlySubstanceUnits, or (Level 2 only) a compartment with 0 dimensions;
    % in Level 3 a compartment with 0 dimensions may have a size and is used like any other
    dims = comp_dims(cid);
    hosu = sbool(T, is, 'hasOnlySubstanceUnits', false) || (~isempty(dims) && dims == 0 && level == 2);
    sp_amount(sid) = hosu;
    ssu = attr(T, is, 'spatialSizeUnits', []);
    if ~isempty(ssu) && ~strcmp(strtrim(ssu), comp_units(cid))
        refuse(sprintf(['species ''%s'' has spatialSizeUnits=''%s'', not the units of its compartment ', ...
                        '(unit conversion is not supported)'], sid, clean(ssu)));
    end
    if ~hosu && isKey(nosize, cid)
        refuse(sprintf('species ''%s'' is a concentration, but its compartment ''%s'' %s', sid, cid, nosize(cid)));
    end
    changed = ~isempty(flux(sid)) && ~sbool(T, is, 'boundaryCondition', false);
    if isKey(rule_of, sid)
        ir = rule_of(sid);
        if changed
            if strcmp(T.tag{ir}, 'rateRule'), what = 'a rate rule'; else, what = 'an assignment rule'; end
            refuse(sprintf('species ''%s'' is set by %s and is also changed by reactions', sid, what));
        end
        if strcmp(T.tag{ir}, 'assignmentRule'), kind(sid) = 'def'; else, kind(sid) = 'ode'; end
        continue
    end
    if ~changed || sbool(T, is, 'constant', false)
        kind(sid) = 'par';
        continue
    end
    kind(sid) = 'ode';
    fl = flux(sid);
    terms = cell(1, numel(fl));
    for j = 1:numel(fl)
        st = fl{j}{1}; rn = fl{j}{2};
        if st >= 0, sg = '+'; else, sg = '-'; end
        if abs(st) == 1
            terms{j} = [sg, rn];
        else
            terms{j} = sprintf('%s%.17g*%s', sg, abs(st), rn);
        end
    end
    rhs = strjoin(terms, ' ');
    cf = conv_factor(attr(T, is, 'conversionFactor', []), names, param_ids);
    if isempty(cf), cf = model_cf; end
    if ~isempty(cf), rhs = sprintf('%s*(%s)', cf, rhs); end
    if ~hosu, rhs = sprintf('(%s)/%s', rhs, names(cid)); end
    ode_names{end+1} = names(sid); %#ok<AGROW>
    ode_exprs{end+1} = rhs; %#ok<AGROW>
end
for q = 1:numel(rule_vars)
    var = rule_vars{q};
    e = top(C, kid(T, rule_of(var), 'math', MATHML), newmap());
    if strcmp(kind(var), 'def')
        def_names{end+1} = names(var); def_exprs{end+1} = e; %#ok<AGROW>
    else
        ode_names{end+1} = names(var); ode_exprs{end+1} = e; %#ok<AGROW>
    end
end

% ------------------------------------------------------------------ values at t = 0
% attributes, then initial assignments, assignment rules and reaction rates (any order).
% Values that cannot be found are refused, never replaced by 0.
values = containers.Map('KeyType', 'char', 'ValueType', 'double');
for ic = comps
    cid = attr(T, ic, 'id', '');
    if ~isKey(ia_of, cid) && ~isempty(comp_size(cid)), values(names(cid)) = comp_size(cid); end
end
for ip = params
    pid = attr(T, ip, 'id', '');
    val = sfloat(T, ip, 'value');
    rr_ok = ~isKey(rule_of, pid) || strcmp(T.tag{rule_of(pid)}, 'rateRule');
    if ~isKey(ia_of, pid) && rr_ok && ~isempty(val), values(names(pid)) = val; end
end
for q = 1:numel(par_names), values(par_names{q}) = par_vals(par_names{q}); end
pend_ids = {}; pend = {};
for q = 1:numel(sp_ids)
    sid = sp_ids{q}; is = sp_node(sid);
    if isKey(ia_of, sid) || (isKey(rule_of, sid) && strcmp(T.tag{rule_of(sid)}, 'assignmentRule'))
        continue
    end
    icn = sfloat(T, is, 'initialConcentration'); iam = sfloat(T, is, 'initialAmount');
    if ~isempty(icn) && ~isempty(iam)
        refuse(sprintf('species ''%s'' has both an initial amount and an initial concentration', sid));
    end
    pend_ids{end+1} = sid; %#ok<AGROW>
    pend{end+1} = {icn, iam, sp_amount(sid)}; %#ok<AGROW>
end
todo_name = {}; todo_expr = {}; todo_must = [];
for q = 1:numel(ia_vars)
    todo_name{end+1} = names(ia_vars{q}); %#ok<AGROW>
    todo_expr{end+1} = top(C, kid(T, ia_of(ia_vars{q}), 'math', MATHML), newmap()); %#ok<AGROW>
    todo_must(end+1) = true; %#ok<AGROW>
end
for q = 1:numel(rule_vars)
    var = rule_vars{q};
    if strcmp(T.tag{rule_of(var)}, 'assignmentRule') && ~isKey(ia_of, var)
        todo_name{end+1} = names(var); %#ok<AGROW>
        todo_expr{end+1} = def_exprs{find(strcmp(def_names, names(var)), 1)}; %#ok<AGROW>
        todo_must(end+1) = false; %#ok<AGROW>
    end
end
for q = 1:numel(reactions)
    rn = rate_name(rx_ids{q});
    todo_name{end+1} = rn; %#ok<AGROW>
    todo_expr{end+1} = def_exprs{find(strcmp(def_names, rn), 1)}; %#ok<AGROW>
    todo_must(end+1) = false; %#ok<AGROW>
end
undef_names = {}; undef_why = {};   % values not defined at t = 0 (an error only if needed)

% piecewise is written as c*a + (1 - c)*b, so every branch is computed, also where SBML does not
% use it. A branch that itself divides, takes a power, root, log, tan, asin or acos could be
% undefined there, and exp, sinh or cosh can overflow to infinity (0*inf is NaN): the result would
% be NaN (for example 1/S at S = 0). Such a piecewise is refused, also when the branch uses a
% definition (assignment rule or reaction rate) that can be undefined at some states.
memo = containers.Map('KeyType', 'char', 'ValueType', 'any');
risky_defs = {};
for q = 1:C.br.Count
    br = C.br(q);
    if can_fail(br)
        refuse(['piecewise with a branch that divides, takes a power, root, log, exp, sinh, cosh, ', ...
                'tan, asin or acos is not supported: bifkit computes every branch, so the result ', ...
                'would be NaN where the unused branch is undefined (for example 1/S at S = 0)']);
    end
    % (a loop over the index: "for u = unique(...)" runs once with an empty u when there is no name)
    ids = unique(regexp(br, '(?<![\w.])[A-Za-z_]\w*', 'match'));
    for j = 1:numel(ids)
        if any(strcmp(def_names, ids{j}))
            info = def_info(ids{j}, def_names, def_exprs, ode_names, memo);
            if all(info), risky_defs{end+1} = ids{j}; end %#ok<AGROW>
        end
    end
end
if ~isempty(risky_defs)
    quoted = cellfun(@(d) ['''', d, ''''], sort(unique(risky_defs)), 'UniformOutput', false);
    refuse(['a piecewise branch uses ', strjoin(quoted, ', '), ', which can be undefined at some ', ...
            'states (division, power, root, log or exp); bifkit computes every branch, so the result ', ...
            'would be NaN where SBML uses the other branch; not supported']);
end
for it = 1:(numel(todo_name) + numel(pend_ids) + 2)
    progress = false;
    q = 1;
    while q <= numel(pend_ids)
        sid = pend_ids{q}; icn = pend{q}{1}; iam = pend{q}{2}; amount = pend{q}{3};
        cname = names(attr(T, sp_node(sid), 'compartment', ''));
        if isKey(values, cname), V = values(cname); else, V = []; end
        ok = true;
        if isempty(icn) && isempty(iam)
            ok = false;
        elseif (amount && ~isempty(icn)) || (~amount && ~isempty(iam))
            if isempty(V)
                ok = false;
            else
                if ~(V > 0)
                    refuse(sprintf(['species ''%s'': its compartment size %.17g is not positive ', ...
                                    '(needed to convert between amount and concentration)'], sid, V));
                end
                if amount, values(names(sid)) = icn * V; else, values(names(sid)) = iam / V; end
                if ~isfinite(values(names(sid)))
                    refuse(sprintf(['species ''%s'': the initial value converted with the compartment size is ', ...
                                    'too large (not a finite double-precision number)'], sid));
                end
            end
        elseif ~isempty(icn)
            values(names(sid)) = icn;
        else
            values(names(sid)) = iam;
        end
        if ok
            pend_ids(q) = []; pend(q) = [];
            progress = true;
        else
            q = q + 1;
        end
    end
    q = 1;
    while q <= numel(todo_name)
        try
            val = sbml_eval(todo_expr{q}, values);
        catch err
            if todo_must(q) || ~strcmp(err.identifier, 'bifkit:sbml'), rethrow(err); end
            undef_names{end+1} = todo_name{q}; %#ok<AGROW>
            undef_why{end+1} = regexprep(err.message, '^SBML: ', ''); %#ok<AGROW>
            todo_name(q) = []; todo_expr(q) = []; todo_must(q) = [];
            continue
        end
        if ~isempty(val)
            values(todo_name{q}) = val;
            todo_name(q) = []; todo_expr(q) = []; todo_must(q) = [];
            progress = true;
        else
            q = q + 1;
        end
    end
    if ~progress, break; end
end
derived = {};
for q = 1:numel(ia_vars)
    if strcmp(kind(ia_vars{q}), 'par'), derived{end+1} = names(ia_vars{q}); end %#ok<AGROW>
end
if ~isempty(derived)
    warn(W, ['computed once from initial assignments (they do not follow later parameter changes): ', ...
             strjoin(sort(derived), ', ')]);
end

out_par = {};
for ic = comps
    cid = attr(T, ic, 'id', '');
    if ~isKey(nosize, cid), out_par{end+1} = names(cid); end %#ok<AGROW>
end
for ip = params
    if strcmp(kind(attr(T, ip, 'id', '')), 'par'), out_par{end+1} = names(attr(T, ip, 'id', '')); end %#ok<AGROW>
end
out_par = [out_par, par_names];
for q = 1:numel(sp_ids)
    if strcmp(kind(sp_ids{q}), 'par'), out_par{end+1} = names(sp_ids{q}); end %#ok<AGROW>
end
out_init = ode_names;
used_names = regexp(strjoin([def_exprs, ode_exprs], ' '), '(?<![\w.])[A-Za-z_]\w*', 'match');
unused = {};
for q = 1:numel(out_par)
    if ~isKey(values, out_par{q}) && ~any(strcmp(used_names, out_par{q})), unused{end+1} = out_par{q}; end %#ok<AGROW>
end
if ~isempty(unused)
    warn(W, ['no value and not used in any equation, so left out: ', strjoin(unused, ', ')]);
    out_par = out_par(~ismember(out_par, unused));
end
all_out = [out_par, out_init];
missing = all_out(~cellfun(@(nm) isKey(values, nm), all_out));
if ~isempty(missing)
    msg = ['no value at t = 0 for: ', strjoin(missing, ', ')];
    if ~isempty(undef_names)
        why = cellfun(@(a, b) sprintf('%s (%s)', a, b), undef_names, undef_why, 'UniformOutput', false);
        msg = [msg, '; undefined at t = 0: ', strjoin(why, '; ')];
    end
    refuse(msg);
end
signed = {};
for ip = params
    if strcmp(kind(attr(T, ip, 'id', '')), 'ode'), signed{end+1} = names(attr(T, ip, 'id', '')); end %#ok<AGROW>
end
if ~isempty(signed) && all(cellfun(@(nm) values(nm) >= 0, out_init))
    warn(W, ['set by a rate rule, can become negative: ', strjoin(signed, ', '), '; bifkit looks only for ', ...
             'states with all values >= 0 when all initial values are >= 0, so use positive=False ', ...
             '(Python) or ''positive'', false (MATLAB) in the bifurcation call if these can be negative']);
end
for ic = comps
    cid = attr(T, ic, 'id', '');
    if ~isKey(nosize, cid) && ~(values(names(cid)) > 0)
        for q = 1:numel(sp_ids)
            if ~sp_amount(sp_ids{q}) && strcmp(attr(T, sp_node(sp_ids{q}), 'compartment', ''), cid)
                refuse(sprintf('compartment ''%s'' has size %.17g; concentrations need a positive size', ...
                               cid, values(names(cid))));
            end
        end
    end
end
if isempty(ode_names), refuse('the model has no differential equations'); end

% ------------------------------------------------------------------ text
[~, fb, fe] = fileparts(path);
lines = {clean(sprintf('# BIFKIT model translated from SBML Level %d file %s%s (model id ''%s'')', ...
                       level, fb, fe, attr(T, mdl, 'id', '')))};
for q = 1:W('#n')
    msg = W(sprintf('%06d', q));
    lines{end+1} = clean(['# WARNING: ', msg]); %#ok<AGROW>
    warning('bifkit:sbml', '%s', ['SBML: ', msg]);
end
if ~isempty(renamed)
    lines{end+1} = ['# renamed identifiers: ', strjoin(renamed, ', ')];
end
for is = species
    nm = attr(T, is, 'name', '');
    if ~isempty(nm)
        lines{end+1} = clean(sprintf('# species %s: %s', names(attr(T, is, 'id', '')), nm)); %#ok<AGROW>
    end
end
body = {};
for q = 1:numel(def_names), body{end+1} = sprintf('%s = %s', def_names{q}, def_exprs{q}); end %#ok<AGROW>
for q = 1:numel(ode_names), body{end+1} = sprintf('%s'' = %s', ode_names{q}, ode_exprs{q}); end %#ok<AGROW>
body = [body, kv_lines('par', out_par, values), kv_lines('init', out_init, values)];
for q = 1:numel(body)            % defence in depth: statements hold only these characters
    if isempty(regexp(body{q}, '^[A-Za-z0-9_.+\-*/^(),='' ]*$', 'once'))
        refuse(sprintf('internal check: unexpected character in the translated text (%s)', ...
                       clean(body{q}(1:min(60, end)))));
    end
end
txt = [strjoin([lines, body], char(10)), char(10)];
end

% ====================================================================== helpers (no shared state)
function tf = can_fail(txt)
% true if the text divides (not by a number other than 0), takes a power (exponent not a whole
% number >= 0), a root, log, tan, asin or acos (it can be undefined at some states), or exp, sinh
% or cosh (it can overflow to infinity)
tf = ~isempty(regexp(txt, '(?<![\w.])(log|log10|sqrt|tan|asin|acos|exp|sinh|cosh)\(', 'once'));
if tf, return; end
pos = regexp(txt, '[/^]');
for k = pos
    rest = txt(k+1:end);
    if txt(k) == '/'
        num = regexp(rest, '^(?:\(-?\d[\d.]*(?:e[+-]?\d+)?\)|\d+(?![\d.]))', 'match', 'once');
        if ~isempty(num) && str2double(strrep(strrep(num, '(', ''), ')', '')) ~= 0
            continue    % division by a number that is not 0
        end
    end
    if txt(k) == '^' && ~isempty(regexp(rest, '^(?:\(\d+(?:\.0)?(?:e\+?\d+)?\)|\d+(?![\d.]))', 'once'))
        continue        % power with a whole number >= 0 as exponent
    end
    tf = true;
    return
end
end

function info = def_info(nm, def_names, def_exprs, ode_names, memo)
% [can be undefined, depends on the state] for a definition (memo is a handle object)
if isKey(memo, nm), info = memo(nm); return; end
memo(nm) = [false, false];          % (a definition cannot use itself)
ex = def_exprs{find(strcmp(def_names, nm), 1)};
info = [can_fail(ex), false];
ids = unique(regexp(ex, '(?<![\w.])[A-Za-z_]\w*', 'match'));
for j = 1:numel(ids)
    if any(strcmp(ode_names, ids{j}))
        info(2) = true;
    elseif any(strcmp(def_names, ids{j}))
        i2 = def_info(ids{j}, def_names, def_exprs, ode_names, memo);
        info = info | i2;
    end
end
memo(nm) = info;
end

function refuse(msg)
error('bifkit:sbml', '%s', ['SBML: ', msg]);
end

function s = clean(s)
% text from the file that goes into a comment: no character that could start a new line
s(s < 32 | s == 127 | s == 133 | s == 8232 | s == 8233) = ' ';
end

function warn(W, msg)
n = W('#n');
for q = 1:n
    if strcmp(W(sprintf('%06d', q)), msg), return; end
end
W(sprintf('%06d', n + 1)) = msg;     % W is a handle object: the caller sees the change
W('#n') = n + 1;
end

function ns = core_ns(level, version)
ns = '';
if level == 2 && version == 1
    ns = 'http://www.sbml.org/sbml/level2';
elseif level == 2 && any(version == 2:5)
    ns = sprintf('http://www.sbml.org/sbml/level2/version%d', version);
elseif level == 3 && any(version == 1:2)
    ns = sprintf('http://www.sbml.org/sbml/level3/version%d/core', version);
end
end

function v = check_id(v, what)
if isempty(v) && ~ischar(v), refuse(sprintf('%s has no id', what)); end
if isempty(regexp(v, '^[A-Za-z_][A-Za-z0-9_]*$', 'once'))
    refuse(sprintf('%s id ''%s'' is not a valid SBML identifier', what, clean(v)));
end
end

function s = conv_factor(cf, names, param_ids)
s = '';
if isempty(cf), return; end
if ~isKey(names, cf) || ~any(strcmp(param_ids, cf))
    refuse(sprintf('conversion factor ''%s'' is not a parameter', clean(cf)));
end
s = names(cf);
end

function r = reserved()
r = {'False', 'None', 'True', 'and', 'as', 'assert', 'async', 'await', 'break', 'class', ...
    'continue', 'def', 'del', 'elif', 'else', 'except', 'finally', 'for', 'from', 'global', 'if', ...
    'import', 'in', 'is', 'lambda', 'nonlocal', 'not', 'or', 'pass', 'raise', 'return', 'try', ...
    'while', 'with', 'yield', ...
    'exp', 'log', 'ln', 'log10', 'sqrt', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'atan2', ...
    'sinh', 'cosh', 'tanh', 'abs', 'fabs', 'heav', 'heaviside', 'sign', 'min', 'max', 'pow', 'hill', ...
    'floor', 'flr', 'ceil', 'mod', 'pi', ...
    'par', 'param', 'params', 'p', 'number', 'init', 'i', 'aux', 'total', 'conserve', 'cons', ...
    'done', 'd', 'set', 'only', 'table', 'wiener', 'bdry', 'markov', 'export', 'volt', 'special', ...
    'option', 'options', ...
    '__lam__'};      % internal symbol of the Python numeric layer (kept here so both give the same text)
end

function nm = unique_name(U, base)
% U.used is a handle object (containers.Map): names taken so far
if any(strcmp(reserved(), base)), nm = [base, '_']; else, nm = base; end
while isKey(U.used, nm) || (~strcmp(nm, base) && any(strcmp(U.all_ids, nm)))
    nm = [nm, '_']; %#ok<AGROW>
end
U.used(nm) = true;
end

function out = kv_lines(word, list, values)
out = {};
for j = 1:5:numel(list)
    part = list(j:min(j + 4, numel(list)));
    items = cell(1, numel(part));
    for q = 1:numel(part), items{q} = sprintf('%s=%.17g', part{q}, values(part{q})); end
    out{end+1} = [word, ' ', strjoin(items, ', ')]; %#ok<AGROW>
end
end

function m = newmap()
m = containers.Map('KeyType', 'char', 'ValueType', 'any');
end

% ---------------------------------------------------------------------- XML tree access
function v = attr(T, k, name, default)
j = find(strcmp(T.an{k}, name), 1);
if isempty(j), v = default; else, v = T.av{k}{j}; end
end

function c = kid(T, k, tag, ns)
c = 0;
for j = T.kids{k}
    if strcmp(T.tag{j}, tag) && strcmp(T.ns{j}, ns), c = j; return; end
end
end

function c = kids_of(T, k, tag, ns)
c = T.kids{k};
c = c(strcmp(T.tag(c), tag) & strcmp(T.ns(c), ns));
c = reshape(c, 1, []);
end

function c = xlist(T, k, list_tag, tags, ns)
l = kid(T, k, list_tag, ns);
if l == 0, c = zeros(1, 0); return; end
c = T.kids{l};
c = c(ismember(T.tag(c), tags) & strcmp(T.ns(c), ns));
c = reshape(c, 1, []);
end

function b = sbool(T, k, a, default)
s = attr(T, k, a, []);
if isempty(s) && ~ischar(s), b = default; return; end
s = strtrim(s);
if any(strcmp(s, {'true', '1'}))
    b = true;
elseif any(strcmp(s, {'false', '0'}))
    b = false;
else
    refuse(sprintf('cannot read the boolean %s="%s"', a, clean(s)));
end
end

function v = sfloat(T, k, a)
s = attr(T, k, a, []);
if isempty(s) && ~ischar(s), v = []; return; end
if ~isempty(regexp(s, '^\s*([+-]?INF|NaN)\s*$', 'once'))
    refuse(sprintf('%s="%s" is not a finite number (not supported)', a, clean(strtrim(s))));
end
if ~is_double_text(s)
    refuse(sprintf('cannot read the number %s="%s"', a, clean(s)));
end
v = str2double(s);
if ~isfinite(v)
    refuse(sprintf('%s="%s" is too large (not a finite double-precision number)', a, clean(strtrim(s))));
end
end

function b = is_double_text(s)
b = ~isempty(regexp(s, '^\s*[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?\s*$', 'once'));
end

function b = is_int_text(s)
b = ~isempty(regexp(s, '^\s*[+-]?[0-9]+\s*$', 'once'));
end

function k = strip_sem(T, k)
MATHML = 'http://www.w3.org/1998/Math/MathML';
while strcmp(T.tag{k}, 'semantics') && strcmp(T.ns{k}, MATHML) && ~isempty(T.kids{k})
    k = T.kids{k}(1);
end
if ~strcmp(T.ns{k}, MATHML)
    refuse(sprintf('element <%s> inside <math> is not MathML', clean(T.qn{k})));
end
end

% ---------------------------------------------------------------------- MathML -> text
% C: struct with T (tree), names (SBML id -> text name), fdefs, sref (species reference ids),
%    l3v2 (Level 3 Version 2: booleans and numbers mix), nosize (compartments without a size)
function s = top(C, mnode, local)
if mnode == 0, refuse('missing <math>'); end
if ~strcmp(C.T.ns{mnode}, C.mathml), refuse('<math> is not in the MathML namespace'); end
if numel(C.T.kids{mnode}) ~= 1, refuse('<math> must hold exactly one expression'); end
s = expr(C, C.T.kids{mnode}(1), local, newmap());
end

function s = expr(C, k, local, env)
k = strip_sem(C.T, k);
t = C.T.tag{k};
switch t
    case 'cn'
        s = fmt(cn(C, k));
    case 'ci'
        s = ci(C, strtrim(strrep(C.T.text{k}, char(1), '')), local, env);
    case 'csymbol'
        s = csym(C, k);
    case 'exponentiale'
        s = 'exp(1)';
    case 'pi'
        s = 'pi';
    case {'true', 'false'}
        if ~C.l3v2
            refuse(sprintf('<%s/> used as a number (allowed only in SBML Level 3 Version 2)', t));
        end
        if strcmp(t, 'true'), s = '(1)'; else, s = '(0)'; end
    case {'infinity', 'notanumber'}
        refuse(sprintf('<%s/> in the equations is not supported', t));
    case 'piecewise'
        s = piecewise(C, k, local, env);
    case 'apply'
        s = apply_(C, k, local, env);
    otherwise
        refuse(sprintf('MathML element <%s> is not supported', t));
end
end

function v = cn(C, k)
T = C.T;
typ = strtrim(attr(T, k, 'type', 'real'));
kk = T.kids{k};
if ~isempty(kk) && (numel(kk) ~= 1 || ~strcmp(T.tag{kk(1)}, 'sep'))
    refuse('<cn> holds an element other than one <sep/>');
end
parts = strtrim(strsplit(T.text{k}, char(1)));
badmsg = sprintf('cannot read the number <cn type=''%s''>''%s''', clean(typ), clean(strrep(T.text{k}, char(1), ' ')));
if any(strcmp(typ, {'e-notation', 'rational'}))
    if numel(parts) ~= 2, refuse(badmsg); end
elseif numel(parts) ~= 1
    refuse(badmsg);
end
switch typ
    case 'e-notation'
        if ~(is_double_text(parts{1}) && is_int_text(parts{2})), refuse(badmsg); end
        v = str2double([parts{1}, 'e', parts{2}]);     % Inf if too large (refused below)
    case 'rational'
        if ~(is_int_text(parts{1}) && is_int_text(parts{2})) || str2double(parts{2}) == 0, refuse(badmsg); end
        v = str2double(parts{1}) / str2double(parts{2});
    case 'integer'
        base = strtrim(attr(T, k, 'base', '10'));
        if ~strcmp(base, '10')
            refuse(sprintf('<cn base=''%s''> is not supported (only base 10)', clean(base)));
        end
        if ~is_int_text(parts{1}), refuse(badmsg); end
        v = str2double(parts{1});
    case 'real'
        if ~isempty(regexp(parts{1}, '^\s*([+-]?INF|NaN)\s*$', 'once'))
            refuse('infinite or NaN number in the equations');
        end
        if ~is_double_text(parts{1}), refuse(badmsg); end
        v = str2double(parts{1});
    otherwise
        refuse(sprintf('<cn type=''%s''> is not supported', clean(typ)));
end
if ~isfinite(v), refuse('infinite or NaN number in the equations (or a number too large for double precision)'); end
end

function s = fmt(x)
s = ['(', sprintf('%.17g', x), ')'];
end

function s = ci(C, name, local, env)
if isKey(env, name), s = env(name); return; end
if isKey(local, name), s = local(name); return; end
if isKey(C.nosize, name)
    refuse(sprintf('the equations use compartment ''%s'', which %s', name, C.nosize(name)));
end
if ~isKey(C.names, name)
    if any(strcmp(C.sref, name))
        refuse(sprintf('the equations use the stoichiometry ''%s'' (not supported)', name));
    end
    refuse(sprintf('unknown name ''%s'' in the equations', clean(name)));
end
s = C.names(name);
end

function s = csym(C, k)
url = strtrim(attr(C.T, k, 'definitionURL', ''));
while ~isempty(url) && url(end) == '/', url = url(1:end-1); end
s = '';
switch url
    case 'http://www.sbml.org/sbml/symbols/time'
        refuse('the equations use time t (the model is not autonomous)');
    case 'http://www.sbml.org/sbml/symbols/delay'
        refuse('the equations use delay()');
    case 'http://www.sbml.org/sbml/symbols/avogadro'
        s = '(6.02214179e+23)';      % value fixed by SBML Level 3 Versions 1 and 2
    case 'http://www.sbml.org/sbml/symbols/rateOf'
        refuse('the equations use rateOf()');
    otherwise
        refuse(sprintf('unknown csymbol %s', clean(url)));
end
end

function s = piecewise(C, k, local, env)
pieces = kids_of(C.T, k, 'piece', C.mathml);
other = kid(C.T, k, 'otherwise', C.mathml);
if other == 0
    refuse('piecewise() without <otherwise> (it has no value when no condition holds)');
end
if numel(C.T.kids{other}) ~= 1, refuse('<otherwise> must hold exactly one expression'); end
for j = 1:numel(pieces)
    if numel(C.T.kids{pieces(j)}) ~= 2, refuse('<piece> must hold a value and a condition'); end
end
s = expr(C, C.T.kids{other}(1), local, env);
C.br(C.br.Count + 1) = s;            % every branch, for the check of undefined branches
for j = numel(pieces):-1:1
    val = expr(C, C.T.kids{pieces(j)}(1), local, env);
    C.br(C.br.Count + 1) = val;
    c = cond(C, C.T.kids{pieces(j)}(2), local, env);
    s = sprintf('(%s*%s + (1 - %s)*%s)', c, val, c, s);
end
end

% conditions are written as expressions that are exactly 1 (true) or 0 (false), with sign():
%   y > 0 : (sign(y) + sign(y)^2)/2      y >= 0 : (2 + sign(y) - sign(y)^2)/2
%   y = 0 : 1 - sign(y)^2                y ~= 0 : sign(y)^2
function s = cond(C, k, local, env)
k = strip_sem(C.T, k);
t = C.T.tag{k};
if strcmp(t, 'true'), s = '(1)'; return; end
if strcmp(t, 'false'), s = '(0)'; return; end
op = '';
if strcmp(t, 'apply') && ~isempty(C.T.kids{k}), op = C.T.tag{strip_sem(C.T, C.T.kids{k}(1))}; end
if strcmp(op, 'ci')                   % a function definition that returns a condition
    head = strip_sem(C.T, C.T.kids{k}(1));
    fname = strtrim(strrep(C.T.text{head}, char(1), ''));
    if isKey(C.fdefs, fname)
        fd = C.fdefs(fname);
        if is_cond(C, fd.body, 0)
            rest = C.T.kids{k}(2:end);
            s = call(C, fname, rest(~strcmp(C.T.tag(rest), 'bvar')), local, env, true);
            return
        end
    end
end
if ~any(strcmp(op, {'gt', 'lt', 'geq', 'leq', 'eq', 'neq', 'and', 'or', 'not', 'xor', 'implies'}))
    if C.l3v2                         % a number used as a condition: true when it is not 0
        s = sprintf('(sign(%s)^2)', expr(C, k, local, env));
        return
    end
    if isempty(op), op = t; end
    refuse(sprintf('condition <%s> is not supported', op));
end
args = C.T.kids{k}(2:end);
switch op
    case {'gt', 'lt', 'geq', 'leq', 'eq', 'neq'}
        if numel(args) < 2 || (strcmp(op, 'neq') && numel(args) ~= 2)
            if strcmp(op, 'neq'), ex_ = ' (exactly two)'; else, ex_ = ''; end
            refuse(sprintf('<%s/> needs two arguments%s', op, ex_));
        end
        vals = cell(1, numel(args));
        for j = 1:numel(args), vals{j} = expr(C, args(j), local, env); end
        cs = cell(1, numel(args) - 1);
        for j = 1:numel(args) - 1
            if any(strcmp(op, {'gt', 'geq', 'eq', 'neq'}))
                y = sprintf('(%s - %s)', vals{j}, vals{j+1});
            else
                y = sprintf('(%s - %s)', vals{j+1}, vals{j});
            end
            sg = sprintf('sign(%s)', y);
            switch op
                case {'gt', 'lt'},   cs{j} = sprintf('((%s + %s^2)/2)', sg, sg);
                case {'geq', 'leq'}, cs{j} = sprintf('((2 + %s - %s^2)/2)', sg, sg);
                case 'eq',           cs{j} = sprintf('(1 - %s^2)', sg);
                otherwise,           cs{j} = sprintf('(%s^2)', sg);
            end
        end
        if numel(cs) == 1, s = cs{1}; else, s = ['(', strjoin(cs, '*'), ')']; end
    case 'and'
        if isempty(args), s = '(1)'; return; end
        cs = cell(1, numel(args));
        for j = 1:numel(args), cs{j} = cond(C, args(j), local, env); end
        s = ['(', strjoin(cs, '*'), ')'];
    case 'or'
        if isempty(args), s = '(0)'; return; end
        cs = cell(1, numel(args));
        for j = 1:numel(args), cs{j} = sprintf('(1 - %s)', cond(C, args(j), local, env)); end
        s = ['(1 - ', strjoin(cs, '*'), ')'];
    case 'not'
        if numel(args) ~= 1, refuse('<not/> needs one argument'); end
        s = sprintf('(1 - %s)', cond(C, args(1), local, env));
    case 'implies'
        if numel(args) ~= 2, refuse('<implies/> needs two arguments'); end
        s = sprintf('(1 - %s*(1 - %s))', cond(C, args(1), local, env), cond(C, args(2), local, env));
    otherwise   % xor
        s = '(0)';
        for j = 1:numel(args)
            c = cond(C, args(j), local, env);
            s = sprintf('(%s + %s - 2*%s*%s)', s, c, s, c);
        end
end
end

function s = apply_(C, k, local, env)
T = C.T;
if isempty(T.kids{k}), refuse('empty <apply>'); end
head = strip_sem(T, T.kids{k}(1));
op = T.tag{head};
rest = T.kids{k}(2:end);
rtags = T.tag(rest);
degree = rest(strcmp(rtags, 'degree'));
logbase = rest(strcmp(rtags, 'logbase'));
args = rest(~ismember(rtags, {'degree', 'logbase', 'bvar'}));
for q = [degree, logbase]
    if numel(T.kids{q}) ~= 1, refuse(sprintf('<%s> must hold exactly one expression', T.tag{q})); end
end
if strcmp(op, 'ci')
    s = call(C, strtrim(strrep(T.text{head}, char(1), '')), args, local, env);
    return
end
if strcmp(op, 'csymbol'), s = csym(C, head); return; end
if any(strcmp(op, {'gt', 'lt', 'geq', 'leq', 'eq', 'neq', 'and', 'or', 'not', 'xor', 'implies'}))
    if C.l3v2, s = cond(C, k, local, env); return; end
    refuse(sprintf(['a condition (<%s/>) is used as a number outside piecewise ', ...
                    '(allowed only in SBML Level 3 Version 2)'], op));
end
n = numel(args);
a = cell(1, n);
for j = 1:n, a{j} = expr(C, args(j), local, env); end
s = '';
switch op
    case 'plus'
        if n, s = ['(', strjoin(a, ' + '), ')']; else, s = '(0.0)'; end
    case 'times'
        if n, s = ['(', strjoin(a, '*'), ')']; else, s = '(1.0)'; end
    case 'minus'
        if n == 1, s = sprintf('(-%s)', a{1}); elseif n == 2, s = sprintf('(%s - %s)', a{1}, a{2}); end
    case 'divide'
        if n == 2, s = sprintf('(%s/%s)', a{1}, a{2}); end
    case 'power'
        if n == 2, s = sprintf('(%s^%s)', a{1}, a{2}); end
    case 'root'
        if n == 1
            if isempty(degree) || is_number(C, T.kids{degree(1)}(1), 2)
                s = sprintf('sqrt(%s)', a{1});
            else
                s = sprintf('(%s^(1/%s))', a{1}, expr(C, T.kids{degree(1)}(1), local, env));
            end
        end
    case 'log'
        if n == 1
            if isempty(logbase) || is_number(C, T.kids{logbase(1)}(1), 10)
                s = sprintf('log10(%s)', a{1});
            else
                s = sprintf('(log(%s)/log(%s))', a{1}, expr(C, T.kids{logbase(1)}(1), local, env));
            end
        end
    case {'abs', 'exp', 'sin', 'cos', 'tan', 'sinh', 'cosh', 'tanh'}
        if n == 1, s = sprintf('%s(%s)', op, a{1}); end
    case 'ln'
        if n == 1, s = sprintf('log(%s)', a{1}); end
    case {'arcsin', 'arccos', 'arctan'}
        if n == 1, s = sprintf('a%s(%s)', op(4:end), a{1}); end
    case {'sec', 'csc', 'cot', 'sech', 'csch', 'coth'}
        recip = struct('sec', 'cos', 'csc', 'sin', 'cot', 'tan', 'sech', 'cosh', 'csch', 'sinh', 'coth', 'tanh');
        if n == 1, s = sprintf('(1/%s(%s))', recip.(op), a{1}); end
    case 'arcsinh'
        if n == 1, s = sprintf('log(%s + sqrt(%s^2 + 1))', a{1}, a{1}); end
    case 'arccosh'
        if n == 1, s = sprintf('log(%s + sqrt(%s^2 - 1))', a{1}, a{1}); end
    case 'arctanh'
        if n == 1, s = sprintf('(0.5*log((1 + %s)/(1 - %s)))', a{1}, a{1}); end
    case {'min', 'max'}
        if n >= 1
            s = a{1};
            for j = 2:n, s = sprintf('%s(%s, %s)', op, s, a{j}); end
        end
end
if isempty(s)
    refuse(sprintf('MathML operator <%s/> with %d argument(s) is not supported', op, n));
end
end

function b = is_number(C, k, value)
k = strip_sem(C.T, k);
b = strcmp(C.T.tag{k}, 'cn') && cn(C, k) == value;
end

function tf = is_cond(C, k, depth)
% true if the MathML node is a condition (comparison, logic, true/false, or a call of a function
% definition whose body is a condition)
k = strip_sem(C.T, k);
t = C.T.tag{k};
tf = any(strcmp(t, {'true', 'false'}));
if tf || ~strcmp(t, 'apply') || isempty(C.T.kids{k}) || depth > 50, return; end
head = strip_sem(C.T, C.T.kids{k}(1));
op = C.T.tag{head};
if any(strcmp(op, {'gt', 'lt', 'geq', 'leq', 'eq', 'neq', 'and', 'or', 'not', 'xor', 'implies'}))
    tf = true;
elseif strcmp(op, 'ci')
    fname = strtrim(strrep(C.T.text{head}, char(1), ''));
    if isKey(C.fdefs, fname)
        fd = C.fdefs(fname);
        tf = is_cond(C, fd.body, depth + 1);
    end
end
end

function s = call(C, fname, args, local, env, as_condition)
if nargin < 6, as_condition = false; end
if ~isKey(C.fdefs, fname), refuse(sprintf('unknown function ''%s''', clean(fname))); end
fd = C.fdefs(fname);
if numel(fd.bvars) ~= numel(args)
    refuse(sprintf('function ''%s'' called with %d arguments, needs %d', fname, ...
                   numel(args), numel(fd.bvars)));
end
new_env = newmap();
for j = 1:numel(args)
    new_env(fd.bvars{j}) = ['(', expr(C, args(j), local, env), ')'];
end
% the body of a function definition sees only its own arguments (and other functions)
if as_condition
    s = ['(', cond(C, fd.body, newmap(), new_env), ')'];
else
    s = ['(', expr(C, fd.body, newmap(), new_env), ')'];
end
end

% ---------------------------------------------------------------------- initial values
function v = sbml_eval(ex, values)
%SBML_EVAL  Value of a text-format expression, or [] if a name has no value yet. Refuses a value
%   that is not a finite real number.
allowed = {'exp', 'log', 'log10', 'sqrt', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', ...
           'cosh', 'tanh', 'abs', 'sign', 'min', 'max', 'pi'};
if isempty(regexp(ex, '^[A-Za-z0-9_.+\-*/^(), ]*$', 'once'))
    refuse(sprintf('internal check: unexpected character in an expression (%s)', clean(ex(1:min(60, end)))));
end
[tk, st, en] = regexp(ex, '(?<![\w.])[A-Za-z_]\w*', 'match', 'start', 'end');
out = ''; pos = 1;
for k = 1:numel(tk)
    out = [out, ex(pos:st(k)-1)]; %#ok<AGROW>
    pos = en(k) + 1;
    if any(strcmp(allowed, tk{k}))
        out = [out, tk{k}]; %#ok<AGROW>
    elseif isKey(values, tk{k})
        out = [out, sprintf('(%.17g)', values(tk{k}))]; %#ok<AGROW>
    else
        v = [];
        return
    end
end
out = [out, ex(pos:end)];
% only numbers, operators, brackets and the listed functions may reach eval
rest = regexprep(out, ['\<(', strjoin(allowed, '|'), ')\>'], '');
if isempty(regexp(rest, '^[0-9eE.+\-*/^(), ]*$', 'once'))
    refuse(sprintf('internal check: unexpected text before evaluation (%s)', clean(out(1:min(60, end)))));
end
v = eval_isolated(out);
if numel(v) ~= 1 || ~isreal(v) || ~isfinite(v)
    refuse(sprintf('an initial value evaluates to %s (%s)', num2str(v), ex(1:min(60, end))));
end
end

function v = eval_isolated(s)
% s holds only numbers, operators and the functions listed in sbml_eval (checked by the caller)
v = eval(s);
end

% ---------------------------------------------------------------------- XML reader
function text = read_xml_text(path)
%READ_XML_TEXT  The file as text. SBML files must be UTF-8 (SBML specification); a file in another
%   encoding (unless all its bytes are ASCII), or with bytes that are not valid UTF-8, is refused
%   with a message saying so.
fid = fopen(path, 'r');
if fid < 0, error('bifkit:sbml', 'SBML: cannot open %s', path); end
b = fread(fid, Inf, '*uint8')';
fclose(fid);
if numel(b) >= 2 && ((b(1) == 255 && b(2) == 254) || (b(1) == 254 && b(2) == 255))
    refuse('the file is UTF-16; SBML files must be UTF-8 (save it as UTF-8)');
end
if numel(b) >= 4 && ((b(1) == 60 && b(2) == 0 && b(3) == 63 && b(4) == 0) || ...
                     (b(1) == 0 && b(2) == 60 && b(3) == 0 && b(4) == 63))
    refuse('the file is UTF-16; SBML files must be UTF-8 (save it as UTF-8)');
end
if numel(b) >= 3 && b(1) == 239 && b(2) == 187 && b(3) == 191, b = b(4:end); end
head = char(b(1:min(200, end)));
enc = regexp(head, '^<\?xml[^>]*?encoding\s*=\s*["'']([A-Za-z0-9._-]+)["'']', 'tokens', 'once');
% another declared encoding is accepted only when every byte is ASCII (then it is the same text)
if ~isempty(enc) && ~any(strcmpi(enc{1}, {'utf-8', 'utf8', 'us-ascii', 'ascii'})) && any(b >= 128)
    refuse(sprintf('the file declares the encoding ''%s''; SBML files must be UTF-8', enc{1}));
end
if ~valid_utf8(b), refuse('the file is not valid UTF-8 text; SBML files must be UTF-8'); end
text = native2unicode(b, 'UTF-8');
end

function ok = valid_utf8(b)
% strict UTF-8 check (as in Python's decoder): no stray continuation bytes, no overlong forms,
% no surrogates, nothing above U+10FFFF
ok = true;
if all(b < 128), return; end
ok = false;
n = numel(b); i = 1;
b = double(b);
while i <= n
    c = b(i);
    if c < 128, i = i + 1; continue; end
    if c >= 194 && c <= 223, m = 1; lo = 128; hi = 191;
    elseif c == 224, m = 2; lo = 160; hi = 191;
    elseif (c >= 225 && c <= 236) || c == 238 || c == 239, m = 2; lo = 128; hi = 191;
    elseif c == 237, m = 2; lo = 128; hi = 159;
    elseif c == 240, m = 3; lo = 144; hi = 191;
    elseif c >= 241 && c <= 243, m = 3; lo = 128; hi = 191;
    elseif c == 244, m = 3; lo = 128; hi = 143;
    else, return;
    end
    if i + m > n, return; end
    if b(i+1) < lo || b(i+1) > hi, return; end
    for j = 2:m
        if b(i+j) < 128 || b(i+j) > 191, return; end
    end
    i = i + m + 1;
end
ok = true;
end

function s = xml_unescape(s)
if ~any(s == '&'), return; end
[tk, st, en] = regexp(s, '&(#[0-9]+|#[xX][0-9a-fA-F]+|[A-Za-z]+);', 'tokens', 'start', 'end');
out = ''; pos = 1;
for k = 1:numel(tk)
    e = tk{k}{1};
    if numel(e) > 2 && e(1) == '#' && any(e(2) == 'xX')
        r = code_point(hex2dec(e(3:end)));
    elseif e(1) == '#'
        r = code_point(str2double(e(2:end)));
    else
        switch e
            case 'lt', r = '<';
            case 'gt', r = '>';
            case 'amp', r = '&';
            case 'quot', r = '"';
            case 'apos', r = '''';
            otherwise, refuse(sprintf('unknown XML entity &%s;', e));
        end
    end
    out = [out, s(pos:st(k)-1), r]; %#ok<AGROW>
    pos = en(k) + 1;
end
s = [out, s(pos:end)];
end

function r = code_point(n)
% one Unicode code point as MATLAB char (UTF-16: two chars above U+FFFF)
if n < 65536
    r = char(n);
else
    n = n - 65536;
    r = char([55296 + floor(n / 1024), 56320 + mod(n, 1024)]);
end
end

function T = xml_tree(text)
%XML_TREE  Minimal namespace-aware XML reader (the same steps as _xml_tree in bifkit.py). Notes and
%   annotations (with or without a prefix), which hold free text, are removed first. Node 1 is the
%   document root; for each node: tag (local name), qn (qualified name), ns (namespace URI), an/av
%   (attribute names and values), kids, text, nsp/nsu (namespace prefixes and URIs in scope).
%   A child element leaves char(1) in its parent's text (needed for <cn> ... <sep/> ...).
% comments, CDATA sections, processing instructions and a DOCTYPE, read in document order, so
% that "<!DOCTYPE" inside a comment is only text and "<!--" inside CDATA is not a comment
[mk, ms, me] = regexp(text, '<!--.*?-->|<!\[CDATA\[.*?\]\]>|<\?.*?\?>|<!DOCTYPE|<!ENTITY', 'match', 'start', 'end');
if ~isempty(mk)
    parts = cell(1, 2 * numel(mk) + 1); pos = 1;
    for j = 1:numel(mk)
        parts{2*j-1} = text(pos:ms(j)-1);
        if strncmp(mk{j}, '<!--', 4) || strncmp(mk{j}, '<?', 2)
            parts{2*j} = '';
        elseif strncmp(mk{j}, '<![CDATA[', 9)
            parts{2*j} = mk{j};
        else
            refuse('the file has a DOCTYPE (DTD); SBML files do not use one');
        end
        pos = me(j) + 1;
    end
    parts{end} = text(pos:end);
    text = [parts{:}];
end
rm = {'annotation-xml', 'annotation', 'notes'};
for k = 1:numel(rm)
    text = regexprep(text, ['<((?:[A-Za-z_][\w.-]*:)?)', rm{k}, '(?=[\s/>])[^>]*/>'], '');
    text = regexprep(text, ['<((?:[A-Za-z_][\w.-]*:)?)', rm{k}, '(?=[\s/>])[^>]*>.*?</\1', rm{k}, '\s*>'], '');
end
if ~isempty(strfind(text, '<![CDATA['))
    refuse('CDATA sections outside notes/annotations are not supported');
end
pat = ['<(?<close>/?)(?<tag>[\w:.-]+)(?<attrs>(?:\s+[\w:.-]+\s*=\s*(?:"[^"]*"|''[^'']*''))*)\s*(?<self>/?)>', ...
       '|(?<txt>[^<]+)|(?<bad><)'];
[tok, tstart] = regexp(text, pat, 'names', 'start');
N = numel(tok);
T.tag = cell(1, N + 1); T.qn = cell(1, N + 1); T.ns = cell(1, N + 1);
T.an = cell(1, N + 1); T.av = cell(1, N + 1);
T.kids = cell(1, N + 1); T.text = cell(1, N + 1); T.nsp = cell(1, N + 1); T.nsu = cell(1, N + 1);
T.tag{1} = '#root'; T.qn{1} = '#root'; T.ns{1} = ''; T.an{1} = {}; T.av{1} = {};
T.kids{1} = zeros(1, 0); T.text{1} = ''; T.nsp{1} = {''}; T.nsu{1} = {''};
nn = 1;
stack = 1;
for k = 1:N
    t = tok(k);
    if ~isempty(t.bad)
        refuse(['the file is not well-formed XML near: ', clean(text(tstart(k):min(end, tstart(k) + 59)))]);
    end
    if ~isempty(t.txt)
        p = stack(end);
        T.text{p} = [T.text{p}, xml_unescape(t.txt)];
        continue
    end
    qn = t.tag;
    if ~isempty(t.close)
        if numel(stack) < 2 || ~strcmp(T.qn{stack(end)}, qn)
            refuse(sprintf('the file is not well-formed XML (unexpected </%s>)', clean(qn)));
        end
        stack(end) = [];
        continue
    end
    at = regexp(t.attrs, '(?<n>[\w:.-]+)\s*=\s*(?<v>"[^"]*"|''[^'']*'')', 'names');
    if isempty(at)
        an = {}; av = {};
    else
        an = {at.n};
        av = cellfun(@(s) xml_unescape(s(2:end-1)), {at.v}, 'UniformOutput', false);
        [ua, ia_] = unique(an, 'stable');
        if numel(ua) < numel(an)
            dup = an(setdiff(1:numel(an), ia_));
            refuse(sprintf('the file is not well-formed XML (attribute ''%s'' given twice in <%s>)', ...
                           clean(dup{1}), clean(qn)));
        end
    end
    p = stack(end);
    nsp = T.nsp{p}; nsu = T.nsu{p};
    for j = 1:numel(an)
        if strcmp(an{j}, 'xmlns')
            pf = '';
        elseif strncmp(an{j}, 'xmlns:', 6)
            pf = an{j}(7:end);
        else
            continue
        end
        q = find(strcmp(nsp, pf), 1);
        if isempty(q), nsp{end+1} = pf; nsu{end+1} = av{j}; else, nsu{q} = av{j}; end %#ok<AGROW>
    end
    c = find(qn == ':', 1, 'last');
    if isempty(c), pf = ''; tg = qn; else, pf = qn(1:c-1); tg = qn(c+1:end); end
    q = find(strcmp(nsp, pf), 1);
    if isempty(q), refuse(sprintf('undeclared XML namespace prefix ''%s''', clean(pf))); end
    nn = nn + 1;
    T.tag{nn} = tg; T.qn{nn} = qn; T.ns{nn} = nsu{q}; T.an{nn} = an; T.av{nn} = av;
    T.kids{nn} = zeros(1, 0); T.text{nn} = ''; T.nsp{nn} = nsp; T.nsu{nn} = nsu;
    T.kids{p}(end+1) = nn;
    T.text{p} = [T.text{p}, char(1)];
    if isempty(t.self), stack(end+1) = nn; end %#ok<AGROW>
end
if numel(stack) ~= 1
    refuse(sprintf('the file is not well-formed XML (unclosed <%s>)', clean(T.qn{stack(end)})));
end
fl = {'tag', 'qn', 'ns', 'an', 'av', 'kids', 'text', 'nsp', 'nsu'};
for j = 1:numel(fl), T.(fl{j}) = T.(fl{j})(1:nn); end
end
