function test_bifkit_sbml()
%TEST_BIFKIT_SBML  Checks the SBML import of the MATLAB bifkit (bk_model_from_sbml).
%   Run from any folder (it finds matlab/bifkit itself):  test_bifkit_sbml   (or open it and press Run)
%   Needs only base MATLAB (no toolbox, no libSBML). Ends with an error if any check fails.
%
%   The SBML files are in tests/sbml/ (README_TEST_FILES.md there says where each comes from).
%   The expected numbers (sbml_reference.csv, sbml_jacobian.csv, hopf_reference.csv) were
%   computed with libRoadRunner, an SBML simulator that shares no code with bifkit, by
%   python/tests/sbml/make_sbml_reference.py (versions in tests/sbml/REFERENCE_VERSIONS.txt); the
%   Python test (python/tests/test_sbml.py) uses the same files.
%     1. every model translates, with the expected variables and initial values;
%     2. dx/dt agrees with libRoadRunner at the initial state, at a second state, and at the
%        second state with one parameter changed; every value is a finite number;
%     3. every entry of the Jacobian (complex step, bk_J) agrees with libRoadRunner (central
%        differences), row by row; for models with switches (piecewise, comparisons, abs, min,
%        max), dx/dt also agrees at states on both sides of each switch;
%     4. the translated text is the same as the Python translation in tests/sbml/expected_text
%        (numbers compared as numbers; this also checks the warnings, which are comment lines);
%     5. models with features that bifkit does not support are refused with the right reason;
%     6. a file name given as a char vector or as a string;
%     7. a bifurcation diagram from an SBML file: Kholodenko (2000) MAPK cascade, Hopf point,
%        compared with the Hopf point found by libRoadRunner alone;
%     8. every SBML file in tests/sbml is used, and the number of checks is the expected one.
%   Expected result: the last line says that all checks passed.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'bifkit'));
EX = bk_example('tests', 'test_bifkit_sbml'); bk_run_cleanup = onCleanup(@() bk_runreport('test_bifkit_sbml'));
sdir = fullfile(here, 'sbml');
wstate = warning('off', 'bifkit:sbml');
cleanup = onCleanup(@() warning(wstate)); %#ok<NASGU>
results = cell(0, 2);
t0 = tic;

ref = read_csv(fullfile(sdir, 'sbml_reference.csv'), '%s %s %f %s %f %f %f %f %f %f %s %f %f %f');
jac = read_csv(fullfile(sdir, 'sbml_jacobian.csv'), '%s %s %f %f %f %f');
keys = strcat(ref{1}, '|', ref{2});
jkeys = strcat(jac{1}, '|', jac{2});
ukeys = unique(keys, 'stable');
for k = 1:numel(ukeys)
    rows = strcmp(keys, ukeys{k});
    first = find(rows, 1);
    fname = ref{1}{first}; options = ref{2}{first};
    if strcmp(options, 'events=ignore')
        args = {'events', 'ignore'}; lab = [fname, ' (events=ignore)'];
    else
        args = {}; lab = fname;
    end
    try
        txt = bk_sbml_to_text(fullfile(sdir, fname), args{:});
        m = bk_model_from_sbml(fullfile(sdir, fname), args{:});
    catch err
        results(end+1, :) = report([lab, ': translation'], false, err.message); %#ok<AGROW>
        continue
    end
    try          % an error in one file is reported as a failure, and the next file is checked
        names = reshape(ref{4}(rows), 1, []);
        results(end+1, :) = report([lab, ': variables'], isequal(m.var_names, names), ...
                                   sprintf('%d variables', m.n)); %#ok<AGROW>
        if ~isequal(m.var_names, names), continue; end
        x0 = ref{5}(rows); f0 = ref{6}(rows); s0 = ref{7}(rows);
        x1 = ref{8}(rows); f1 = ref{9}(rows); s1 = ref{10}(rows);
        par = ref{11}{first}; parval = ref{12}(first);
        f2 = ref{13}(rows); s2 = ref{14}(rows);
        e = max([abs(m.initial(:) - x0) ./ max(abs(x0), 1e-300); 0]);
        results(end+1, :) = report([lab, ': initial values'], e <= 1e-12, ...
                                   sprintf('largest relative difference %.1e', e)); %#ok<AGROW>
        labs = {'initial state', 'second state'}; X = {x0, x1}; F = {f0, f1}; S = {s0, s1};
        P = {{}, {}};
        if ~strcmp(par, '-')
            labs{3} = sprintf('second state with %s = %.6g', par, parval);
            X{3} = x1; F{3} = f2; S{3} = s2; P{3} = {par, parval};
        end
        for q = 1:numel(labs)
            num = bkx_numeric(m, '', P{q});
            fb = bk_f(num, X{q}, []);
            name_ = sprintf('%s: dx/dt at the %s', lab, labs{q});
            if ~all(isfinite(fb(:)))
                results(end+1, :) = report(name_, false, 'not a finite number'); %#ok<AGROW>
                continue
            end
            floor_ = max([1e-12 * max(S{q}); 1e-300]);          % for components that are 0
            e = max([abs(fb(:) - F{q}) ./ max(S{q}, floor_); 0]);
            results(end+1, :) = report(name_, e <= 1e-8, ...
                                       sprintf('largest difference / term size %.1e', e)); %#ok<AGROW>
        end
        % every entry of the Jacobian, compared row by row with the largest entry of that row [BIFKIT]
        Jr = nan(m.n); rs = zeros(m.n, 1);
        jr = strcmp(jkeys, ukeys{k});
        ii = jac{3}(jr); jj = jac{4}(jr); vv = jac{5}(jr); ss = jac{6}(jr);
        for q = 1:numel(ii), Jr(ii(q), jj(q)) = vv(q); rs(ii(q)) = ss(q); end
        Jb = bk_J(bkx_numeric(m, ''), x1, []);
        if any(isnan(Jr(:))) || ~all(isfinite(Jb(:)))
            results(end+1, :) = report([lab, ': Jacobian'], false, ...
                                       'reference incomplete or bifkit value not finite'); %#ok<AGROW>
        else
            floor_ = 1e-8 * max([rs; 1e-300]);                  % a row that is 0 or nearly 0
            e = max([reshape(abs(Jb - Jr) ./ repmat(max(rs, floor_), 1, m.n), [], 1); 0]);
            results(end+1, :) = report(sprintf('%s: Jacobian (%d entries)', lab, m.n^2), e <= 1e-5, ...
                sprintf('largest difference / largest entry of its row %.1e', e)); %#ok<AGROW>
        end
        % the same text as the Python translation
        [ok, detail] = same_text(txt, read_utf8(fullfile(sdir, 'expected_text', [fname(1:end-4), '.txt'])));
        results(end+1, :) = report([lab, ': same text as Python (expected_text)'], ok, detail); %#ok<AGROW>
    catch err
        results(end+1, :) = report([lab, ': error'], false, err.message); %#ok<AGROW>
    end
end

% 3b. states on both sides of each switch (piecewise, comparisons, abs, min, max) [BIFKIT]
sw = read_csv(fullfile(sdir, 'sbml_switch_states.csv'), '%s %s %f %f %s %f %f %f');
swkeys = strcat(sw{1}, '|', sw{2});
uswk = unique(swkeys, 'stable');
for k = 1:numel(uswk)
    rows = strcmp(swkeys, uswk{k});
    first = find(rows, 1);
    fname = sw{1}{first}; options = sw{2}{first};
    if strcmp(options, 'events=ignore'), args = {'events', 'ignore'}; else, args = {}; end
    try
        m = bk_model_from_sbml(fullfile(sdir, fname), args{:});
        num = bkx_numeric(m, '');
        st = sw{3}(rows); ii = sw{4}(rows); xx = sw{6}(rows); ff = sw{7}(rows); sc = sw{8}(rows);
        ustates = unique(st);
        e = 0;
        for q = 1:numel(ustates)
            r = st == ustates(q);
            x = zeros(m.n, 1); f = x; s = x;
            x(ii(r)) = xx(r); f(ii(r)) = ff(r); s(ii(r)) = sc(r);
            fb = bk_f(num, x, []);
            floor_ = max([1e-12 * max(s); 1e-300]);
            if all(isfinite(fb(:)))
                e = max([e; abs(fb(:) - f) ./ max(s, floor_)]);
            else
                e = Inf;
            end
        end
        results(end+1, :) = report(sprintf('%s: dx/dt on both sides of its switches (%d states)', fname, ...
            numel(ustates)), e <= 1e-8, sprintf('largest difference / term size %.1e', e)); %#ok<AGROW>
    catch err
        results(end+1, :) = report([fname, ': dx/dt on both sides of its switches'], false, err.message); %#ok<AGROW>
    end
end

% 5. refusals (in the message, " is written as ' so that the CSV file needs no quotes) [BIFKIT]
rf = read_csv(fullfile(sdir, 'sbml_refusals.csv'), '%s %s');
for k = 1:numel(rf{1})
    fname = rf{1}{k}; reason = rf{2}{k};
    try
        bk_model_from_sbml(fullfile(sdir, fname));
        results(end+1, :) = report([fname, ': refused'], false, 'was accepted'); %#ok<AGROW>
    catch err
        msg = strrep(err.message, '"', '''');
        ok = strcmp(err.identifier, 'bifkit:sbml') && strncmp(msg, reason, numel(reason));
        results(end+1, :) = report([fname, ': refused'], ok, err.message); %#ok<AGROW>
    end
end

% 6. file name as a char vector or as a string: the same model [BIFKIT]
p = fullfile(sdir, 'feature_l3.xml');
try
    ma = bk_model_from_sbml(string(p)); mb = bk_model_from_sbml(p);
    ok = strcmp(bk_sbml_to_text(string(p)), bk_sbml_to_text(p)) && isequal(ma.var_names, mb.var_names);
    detail = '';
catch err
    ok = false; detail = err.message;
end
results(end+1, :) = report('file name as a string', ok, detail);

% 7. Kholodenko (2000): Hopf point in the input V1 (local parameter V1 of reaction J0) [BIFKIT]
try
    hopf = read_csv(fullfile(sdir, 'hopf_reference.csv'), '%s %s %f %f %f');
    want = hopf{3}(1);
    m = bk_model_from_sbml(fullfile(sdir, hopf{1}{1}));
    r = bk_bifurcation(m, hopf{2}{1}, [0.1 5]);
    hb = [];
    for ee = r.events
        if strcmp(ee.kind, 'HB') && bkx_physical(r.sys, ee.x', ee.lam), hb(end+1) = ee.lam; end %#ok<AGROW>   [BIFKIT]
    end
    ok = numel(hb) == 1 && abs(hb(1) - want) <= 1e-5 * want;
    results(end+1, :) = report('Kholodenko 2000 from SBML: Hopf point', ok, ...
        sprintf('got [%s], libRoadRunner alone gives %.9f', num2str(hb, '%.9f '), want));
catch err
    results(end+1, :) = report('Kholodenko 2000 from SBML: Hopf point', false, err.message);
end

% 8. every SBML file in tests/sbml is used: either compared with libRoadRunner or refused
try
    d = dir(fullfile(sdir, '*.xml'));
    files = sort({d.name});
    plain = unique(ref{1}(strcmp(ref{2}, '-')));
    used = unique([ref{1}; rf{1}]);
    inboth = intersect(plain, rf{1});
    ok = isequal(files(:), used(:)) && isempty(inboth);
    results(end+1, :) = report('every SBML file in tests/sbml is in exactly one list', ok, ...
        sprintf('not used: [%s], in both lists: [%s]', strjoin(setdiff(files, used), ' '), strjoin(inboth', ' ')));
catch err
    results(end+1, :) = report('every SBML file in tests/sbml is in exactly one list', false, err.message);
end

EXPECTED = 245;     % the number of checks; a file or a check that silently drops out is found
npass = sum([results{:, 2}]);
if size(results, 1) ~= EXPECTED
    fprintf('[FAIL] number of checks: %d, expected %d\n', size(results, 1), EXPECTED);
end
fprintf('\n%d/%d checks passed in %.0f s\n', npass, size(results, 1), toc(t0));
if npass ~= size(results, 1) || size(results, 1) ~= EXPECTED
    error('bifkit:test', '%d of %d SBML checks failed', size(results, 1) - npass, size(results, 1));
end
end

function row = report(name, ok, detail)
if ok, stt = 'PASS'; else, stt = 'FAIL'; end
if isempty(detail)
    fprintf('[%s] %s\n', stt, name);
else
    fprintf('[%s] %s: %s\n', stt, name, detail);
end
row = {name, logical(ok)};
end

function c = read_csv(path, fmt)
fid = fopen(path, 'r');
if fid < 0, error('cannot open %s', path); end
c = textscan(fid, fmt, 'Delimiter', ',', 'HeaderLines', 1);
fclose(fid);
end

function s = read_utf8(path)
fid = fopen(path, 'r', 'n', 'UTF-8');
if fid < 0, error('cannot open %s', path); end
s = fread(fid, [1, Inf], '*char');
fclose(fid);
end

function [ok, detail] = same_text(a, b)
% Same lines; inside a line the numbers are compared as numbers (MATLAB writes 0.3 as
% 0.29999999999999999 and 1.0 as 1, Python writes 0.3 and 1.0: the same double).
la = text_lines(a); lb = text_lines(b);
ok = true; detail = '';
if numel(la) ~= numel(lb)
    ok = false; detail = sprintf('%d lines, Python %d lines', numel(la), numel(lb)); return
end
pat = '(?<![A-Za-z0-9_.])(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?';
for k = 1:numel(la)
    [na, ta] = regexp(la{k}, pat, 'match', 'split');
    [nb, tb] = regexp(lb{k}, pat, 'match', 'split');
    if ~isequal(ta, tb) || numel(na) ~= numel(nb) || ~isequal(str2double(na), str2double(nb))
        ok = false; detail = sprintf('line %d differs: "%s" / Python: "%s"', k, la{k}, lb{k});
        return
    end
end
end

function c = text_lines(s)
c = regexp(s, '\r?\n', 'split');
while ~isempty(c) && isempty(strtrim(c{end})), c(end) = []; end
end
