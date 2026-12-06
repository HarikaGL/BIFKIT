function quick_tutorial_check()
%QUICK_TUTORIAL_CHECK  Runs every MATLAB box of the Quick tutorial and checks the numbers it states.
%   It is in matlab/tests and finds the BIFKIT functions (matlab/bifkit) itself. In MATLAB:
%       quick_tutorial_check
%   Each line prints [PASS] or [FAIL]; the last line gives the total.
%   Figures are closed at the end; Figure 1 of the tutorial is saved as
%   matlab/figures/tests/quick_tutorial_check/quick_tutorial_check_toggle_u.png.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'bifkit'));                 % the BIFKIT functions (matlab/bifkit)
EX = bk_example('tests', 'quick_tutorial_check');
bk_run_cleanup = onCleanup(@() bk_runreport('quick_tutorial_check'));
ok = [];
    function check(name, cond, detail)
        if nargin < 3, detail = ''; end
        ok(end+1) = logical(cond);
        if cond, tag = 'PASS'; else, tag = 'FAIL'; end
        fprintf('[%s] %s  %s\n', tag, name, detail);
    end
    function fold_ok(res, label)
        lps = res.events(strcmp({res.events.kind}, 'LP'));
        lam = [lps.lam];
        check([label ': one fold at s = 0.603896'], numel(lam) == 1 && abs(lam - 0.603896) < 5e-7, mat2str(lam, 7));
        w = bk_windows(res);
        check([label ': bistable 0 .. 0.603896'], size(w, 1) == 1 && w(1, 1) == 0 && abs(w(1, 2) - 0.603896) < 5e-7 && w(1, 3) == 2, mat2str(w, 7));
    end

% ---- Section 3.1: MATLAB finds bifkit [BIFKIT]
check('Sec 3.1 which bk_bifurcation', ~isempty(which('bk_bifurcation')), which('bk_bifurcation'));
bkdir = fileparts(which('bk_bifurcation'));

% ---- Section 3.3, Steps 1-4 [BIFKIT]
model = bk_model_from_text({
    'u'' = s + a1/(1 + v^n1) - u'
    'v'' = a2/(1 + u^n2) - v'
    'par s=0, a1=4, a2=4, n1=3, n2=3'
    'init u=0.1, v=3'}, 'name', 'toggle switch');
res = bk_bifurcation(model, 's', [0 3]);
txt = evalc('bk_summary(res)'); disp(txt)
lines = {'toggle switch: bifurcation parameter s in [0, 3]', 'LP  s = 0.603896', ...
         '0 .. 0.603896   (2 stable states)'};
for k = 1:numel(lines)
    check('Sec 3.3 Step 2 output line', ~isempty(strfind(txt, lines{k})), ['''' lines{k} '''']);
end
fold_ok(res, 'Sec 3.3 typed text');
lps = res.events(strcmp({res.events.kind}, 'LP'));
iu = find(strcmp(model.var_names, 'u')); iv = find(strcmp(model.var_names, 'v'));
check('Sec 3.3 fold u, v', abs(lps(1).x(iu) - 0.8655) < 5e-7 && abs(lps(1).x(iv) - 2.426687) < 5e-7, ...
      sprintf('u=%.6f v=%.6f', lps(1).x(iu), lps(1).x(iv)));
c = bk_classify(res);
txt3 = '';                      % the same format as the fprintf loop of Step 3 in the tutorial
for k = 1:numel(c.types)
    txt3 = [txt3, sprintf('%-17s %d\n', c.types{k}, c.counts(k))]; %#ok<AGROW>
end
fprintf('%s', txt3);
shown3 = sprintf('%s\n', 'LP                1', 'HB_super          0', 'HB_sub            0', 'BP_pitchfork      0', ...
    'BP_transcritical  0', 'LPC               0', 'PD                0', 'NS                0', 'SNIPER            0', 'HOM               0', ...
    'HB_unknown        0', 'BP_unknown        0');
check('Sec 3.3 Step 3 output is the one shown in the tutorial', strcmp(txt3, shown3));
check('Sec 3.3 Step 3 counts: LP 1, others 0', c.counts(strcmp(c.types, 'LP')) == 1 && sum(c.counts) == 1);
ax = bk_plot(res, 'u', 'legend', true);
bk_savefig(ancestor(ax, 'figure'), EX, 'toggle_u');
check('Sec 3.3 Step 4 plot', true);
csvfile = [tempname, '.csv']; bk_to_csv(res, csvfile);
check('Sec 3.3 bk_to_csv', exist(csvfile, 'file') == 2);
[cd_, cn_] = fileparts(csvfile); try, delete(csvfile); delete(fullfile(cd_, [cn_, '_events.csv'])); catch, end

% ---- Section 3.4, ways B, C, D [BIFKIT]
file  = fullfile(bkdir, '..', 'examples', 'models', 'toggle_switch.ode');
model = bk_model_from_xpp(file);
fold_ok(bk_bifurcation(model, 's', [0 3]), 'Sec 3.4 B XPPAUT');
eqs   = struct('u', 's + a1/(1 + v^n1) - u', ...
               'v', 'a2/(1 + u^n2) - v');
model = bk_model(eqs, ...
                 'parameters', struct('s', 0, 'a1', 4, 'a2', 4, 'n1', 3, 'n2', 3), ...
                 'initial',    struct('u', 0.1, 'v', 3), ...
                 'name',       'toggle switch');
check('Sec 3.4 C variable order', isequal(model.var_names, {'u', 'v'}));
fold_ok(bk_bifurcation(model, 's', [0 3]), 'Sec 3.4 C struct');
file  = fullfile(bkdir, '..', 'examples', 'models', 'toggle_switch.xml');
model = bk_model_from_sbml(file);
res   = bk_bifurcation(model, 's', [0 3]);
fold_ok(res, 'Sec 3.4 D SBML');
t = bk_sbml_to_text(file); disp(t)
shown = { ...   % the MATLAB output box of the tutorial, Section 3.4
    '# BIFKIT model translated from SBML Level 3 file toggle_switch.xml (model id ''toggle_switch'')'
    'v_make_u = (s + (a1/((1) + (v^n1))))'
    'v_decay_u = u'
    'v_make_v = (a2/((1) + (u^n2)))'
    'v_decay_v = v'
    'u'' = (+v_make_u -v_decay_u)/cell'
    'v'' = (+v_make_v -v_decay_v)/cell'
    'par cell=1, s=0, a1=4, a2=4, n1=3'
    'par n2=3'
    'init u=0.10000000000000001, v=3'};
shown = strjoin(shown', newline);
check('Sec 3.4 D translation is the one shown in the tutorial', strcmp(strtrim(regexprep(t, '\r', '')), shown));
bk_plot(res, 'v_make_u'); check('Sec 3.4 D plot a reaction rate', true);
m = bk_model_from_sbml(file, 'events', 'ignore'); check('Sec 3.4 D ''events'',''ignore'' accepted', isequal(m.var_names, {'u', 'v'}));
try
    bk_model_from_sbml(fullfile(bkdir, '..', 'tests', 'sbml', 'refuse_events.xml'));
    check('Sec 3.4 D refusal', false);
catch err
    check('Sec 3.4 D refusal message names events', ~isempty(strfind(lower(err.message), 'event')), err.message);
end

% ---- Section 3.5: quote marks [BIFKIT]
check('Sec 3.5 disp(''u'''' = s - u'') shows u'' = s - u', strcmp(evalc('disp(''u'''' = s - u'')'), sprintf('u'' = s - u\n')));
model = bk_model_from_text({
    'du/dt = s + a1/(1 + v^n1) - u'
    'dv/dt = a2/(1 + u^n2) - v'
    'par s=0, a1=4, a2=4, n1=3, n2=3'
    'init u=0.1, v=3'}, 'name', 'toggle switch');
fold_ok(bk_bifurcation(model, 's', [0 3]), 'Sec 3.5 du/dt form');

% ---- Sections 3.6 and 3.7 [BIFKIT]
check('Sec 3.6 var_names', isequal(model.var_names, {'u', 'v'}));
lastwarn('');
w0 = warning('off', 'bifkit:missing'); m = bk_model_from_text({'u'' = s - k*u', 'par s=1'}); warning(w0);
[msg, id] = lastwarn;
check('Sec 3.6 warning for a name without a value', strcmp(id, 'bifkit:missing') && ~isempty(strfind(msg, 'symbols without a value')), msg);
check('Sec 3.7 MATLAB template exists', exist(fullfile(bkdir, '..', 'templates', 'TEMPLATE_my_model.m'), 'file') == 2);

close all
fprintf('\n%d/%d checks passed\n', sum(ok), numel(ok));
end
