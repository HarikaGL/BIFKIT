function test_bifkit_matlab()
%TEST_BIFKIT_MATLAB  Checks the MATLAB bifkit against known answers (the same cases as
%   tests/test_bifkit.py, plus limit-cycle, SNIPER/homoclinic and LHS checks).
%   Run from any folder (it finds matlab/bifkit itself):  test_bifkit_matlab   (or open it and press Run)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'bifkit'));
EX = bk_example('tests', 'test_bifkit_matlab'); bk_run_cleanup = onCleanup(@() bk_runreport('test_bifkit_matlab'));
results = {};
t0 = tic;
    function check(name, got, want, tol)
        got = sort(got(:)); want = sort(want(:));
        ok = numel(got) == numel(want) && all(abs(got - want) <= tol);
        results(end+1, :) = {name, ok};
        if ok, stt = 'PASS'; else, stt = 'FAIL'; end
        fprintf('[%s] %s: got [%s], expected [%s]\n', stt, name, num2str(got', '%.5g '), num2str(want', '%.5g '));
    end
    function out = lps(rr, lo, hi)
        out = evlist(rr, 'LP', lo, hi);
    end
    function out = hbs(rr, lo, hi)
        out = evlist(rr, 'HB', lo, hi);
    end
    function out = niso(rr)
        out = sum([rr.branches.closed]);
    end
% 1. positive-feedback switch: analytic folds [BIFKIT]
m = bk_model_from_text({'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4)', 'y'' = x - y', ...
                        'par a0=0.05, d1=1, b1=1.5, s=0.2', 'init x=0.1, y=0.1'}, 'name', 'switch');
r = bk_bifurcation(m, 's', [0 1]);
g = @(y) 1 - 1.5 * 4 * y.^3 ./ (1 + y.^4).^2;
yy = [fzero(g, [0.3 0.9]), fzero(g, [0.9 2])];
check('switch: limit points', lps(r, 0, 1), yy - 0.05 - 1.5 * yy.^4 ./ (1 + yy.^4), 1e-6);
% 2. pitchfork with signed variables [BIFKIT]
m = bk_model(struct('x', 'mu*x - x**3', 'y', '-y + x**2'), 'parameters', struct('mu', 0.5), ...
             'initial', struct('x', 0, 'y', 0), 'name', 'pitchfork');
r = bk_bifurcation(m, 'mu', [-1 1], 'positive', false);
bp = r.events(strcmp({r.events.kind}, 'BP'));
check('pitchfork: branch point', bp(1).lam, 0, 1e-6);
[~, lab] = bk_shapes(r, 'x');
check('pitchfork: shape label (pitchfork pair)', ~isempty(strfind(lab, 'pitchfork pair')), 1, 0);
% 3. Brusselator: Hopf at b = 1 + a^2, l1 < 0 [BIFKIT]
m = bk_model_from_text({'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}, 'name', 'Brusselator');
rb = bk_bifurcation(m, 'b', [0.5 3.5]);
check('Brusselator: Hopf point', hbs(rb, 0.5, 3.5), 2, 1e-6);
%    phase portrait (bk_phase_portrait): the steady state drawn at b = 1.5 (stable) and at b = 2.5 (unstable,
%    inside the stable limit cycle); the amplitude of the drawn cycle in x
fpp = figure('Visible', 'off');
ax = bk_phase_portrait(rb, 'x', 'y', 1.5, 'ax', axes(fpp));
q = findobj(ax, 'DisplayName', 'stable steady state');
if isempty(q), got = []; else, got = [q(1).XData, q(1).YData]; end
check('phase portrait: stable steady state at b = 1.5', got, [1 1.5], 1e-6);
ehb = rb.events(strcmp({rb.events.kind}, 'HB'));
cyb = bk_limit_cycles(rb, ehb(1), 'max_steps', 60);
clf(fpp); ax = bk_phase_portrait(rb, 'x', 'y', 2.5, 'cycles', cyb, 'ax', axes(fpp));
q = findobj(ax, 'DisplayName', 'unstable steady state');
if isempty(q), got = []; else, got = [q(1).XData, q(1).YData]; end
check('phase portrait: unstable steady state at b = 2.5', got, [1 2.5], 1e-6);
q = findobj(ax, 'DisplayName', 'stable limit cycle');
if isempty(q), got = []; else, got = [min(q(1).XData), max(q(1).XData)]; end
check('phase portrait: limit cycle drawn at b = 2.5 (min and max of x)', got, [0.4877 2.5060], 0.05);
close(fpp);
% 4. FitzHugh-Nagumo: two analytic Hopf points (subcritical) [BIFKIT]
m = bk_model_from_text({'v'' = v - v^3/3 - w + I', 'w'' = eps*(v + a - b*w)', 'par I=0, a=0.7, b=0.8, eps=0.08', ...
                        'init v=-1.2, w=-0.6'}, 'name', 'FitzHugh-Nagumo');
r = bk_bifurcation(m, 'I', [0 2], 'positive', false);
vh = sqrt(1 - 0.08 * 0.8); v = [-vh, vh];
check('FitzHugh-Nagumo: Hopf points', hbs(r, 0, 2), (v + 0.7) / 0.8 - v + v.^3 / 3, 1e-6);
% 5. conservation law detected automatically [BIFKIT]
m = bk_model_from_text({'A'' = -k0*A - k1*A*B^2/(1+B^2) + k2*B', 'B'' =  k0*A + k1*A*B^2/(1+B^2) - k2*B', ...
                        'par k0=0.05, k1=1, k2=1', 'init A=3, B=0.1'}, 'name', 'conserved switch');
r = bk_bifurcation(m, 'k0', [0.001 0.5], 'log_parameter', false);
Tt = 3.1; B = linspace(1e-4, Tt - 1e-4, 400001); k0 = (B - (Tt - B) .* B.^2 ./ (1 + B.^2)) ./ (Tt - B);
d = diff(k0); i = find(sign(d(1:end-1)) ~= sign(d(2:end))); ex = k0(i + 1); ex = ex(ex > 0.001 & ex < 0.5);
check('conserved switch: conservation laws found', size(r.conservation, 1), 1, 0);
check('conserved switch: limit point', lps(r, 0.001, 0.5), ex, 1e-5);
% 6. Barik's ppMISA: mushroom, isola, inverted isola, inverted mushroom [BIFKIT]
txt = {'H(x,J,n) = (x/J)^n/(1+(x/J)^n)', 'A'' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A', ...
       'B'' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B', 'par S=1', 'init A=100, B=100'};
names = strsplit('ga0 gas gab gb0 gbs gba gbb Jas Jbs Jab Jba Jbb nas nbs nab nba nbb gma gmb', ' ');
sets = {'Mushroom', [6.728, 69.71, 19.976, 9.016, 85.426, 84.17, 26.728, 206.145, 49.66, 1474.3, 689.8, 1647.3, 7, 9, 4, 7, 3, 0.022, 0.078], [52.294, 58.727, 133.993, 136.332], 0; ...
        'Isola', [8.626, 87.121, 26.57, 6.502, 68.618, 69.619, 83.937, 527.36, 140.48, 1344.7, 261.91, 1702.2, 10, 7, 6, 1, 10, 0.052, 0.087], [179.362, 427.965], 1; ...
        'Inverted isola', [4.94, 67.83, 17.59, 6.58, 54.04, 83.35, 95.88, 50.72, 177.13, 6214.3, 1068.3, 740.86, 6, 8, 7, 9, 4, 0.0422, 0.071], [49.365, 155.614], 1; ...
        'Inverted mushroom', [9.598, 51.036, 80.269, 2.798, 99.061, 80.335, 32.922, 43.718, 83.546, 1233.4, 1152.2, 425.716, 8, 8, 2, 3, 7, 0.053, 0.081], [33.214, 46.231, 56.471, 65.391], 0};
txt{end+1} = ['par ', strjoin(arrayfun(@(q) sprintf('%s=%.10g', names{q}, sets{1, 2}(q)), 1:numel(names), 'UniformOutput', false), ', ')];   % values of the first set; every set is given again below
m = bk_model_from_text(txt, 'name', 'ppMISA');
for s = 1:size(sets, 1)
    pars = cell2struct(num2cell(sets{s, 2}), names, 2);
    r = bk_bifurcation(m, 'S', [0.1 2000], 'parameters', pars);
    check(['ppMISA ', sets{s, 1}, ': limit points'], lps(r, 0.1, 2000), sets{s, 3}, 2e-3);
    check(['ppMISA ', sets{s, 1}, ': isolas'], niso(r), sets{s, 4}, 0);
    [~, lab] = bk_shapes(r, 'B');
    want_lab = 'isola (2 folds)';
    if strcmp(sets{s, 1}, 'Mushroom'), want_lab = 'S+Z (mushroom)'; end
    if strcmp(sets{s, 1}, 'Inverted mushroom'), want_lab = 'Z+S (inverted mushroom)'; end
    check(['ppMISA ', sets{s, 1}, ': shape label (', lab, ')'], ~isempty(strfind(lab, want_lab)), 1, 0);
end
% 7. HSP90 model straight from the XPPAUT file [BIFKIT]
m = bk_model_from_xpp(fullfile(here, '..', 'examples', 'models', 'pone_xppaut_HSP90.ode'));
mush = struct('hsf1tot', 288.742, 'hsetot', 1323.216, 'pp5tot', 92.0, 'mk3tot', 39.07797, 'kh2', 0.00013, 'kh22', 0.00006, ...
    'kh3', 0.00807, 'kh33', 0.00645, 'kh4', 0.0004, 'kh44', 0.00001, 'kd', 0.065, 'k1', 1.6, 'k11', 1.05061, 'k2', 0.08, ...
    'k3', 5.28762, 'k33', 1.06534, 'k4', 0.12916, 'h1', 0.36241, 'h11', 0.25773, 'h2', 0.94724, 'h3', 0.06404, 'h33', 0.00099, ...
    'h4', 0.02342, 'h44', 0.013, 'h5', 0.06271, 'h6', 0.53447, 'h66', 0.00128, 'k5', 0.02391, 'k55', 0.00084, 'k6', 2.88988, ...
    'h7', 0.00829, 'h77', 0.0064, 'h8', 0.01778, 'h9', 0.05795, 'h99', 0.013, 'k7', 0.01644, 'k77', 0.00088, 'k8', 2.39472, ...
    'h10', 0.06349, 'h101', 0.01089, 'h111', 0.06264, 'h12', 0.06391, 'h121', 0.00844, 'kl1', 8.73649, 'kl11', 1.2, ...
    'kl2', 0.00109, 'kl21', 0.05428, 'kd1', 0.0065, 'kd2', 0.35868);
cons = {'mk3', 'pp5', 'hsf1', 'hse'};
r = bk_bifurcation(m, 'kstress', [0.001 1.5], 'parameters', mush, 'constraints', cons, 'log_parameter', false);
check('HSP90 Fig 7 (mushroom): limit points', lps(r, 0, 1.5), [0.10932, 0.28191, 0.97472, 1.03746], 2e-4);
check('HSP90 Fig 7: Hopf point', hbs(r, 0, 1.5), 0.185614, 2e-5);   % Re of the complex pair = 0 at this value
[~, lab] = bk_shapes(r);
check(['HSP90 Fig 7: shape label (', lab, ')'], ~isempty(strfind(lab, 'S+Z (mushroom)')), 1, 0);
mush.k2 = 0.038;
r = bk_bifurcation(m, 'kstress', [0.001 1.5], 'parameters', mush, 'constraints', cons, 'log_parameter', false);
check('HSP90 Fig 11 (k2 = 0.038): isola found', niso(r), 1, 0);
check('HSP90 Fig 11: isola limit points', lps(r, 0, 1.5), [0.13664, 0.66216], 2e-4);
r = bk_bifurcation(m, 'kstress', [0.001 1.5], 'constraints', cons, 'log_parameter', false);
check('HSP90 Fig 8B (irreversible): limit point', lps(r, 0, 1.5), 0.08039, 2e-4);

% .mat files written by bifkit must be MATLAB-readable whatever the default format of save(). [BIFKIT]
% A readable file begins 'MATLAB 5.0 MAT-file'.
tmpf = [tempname() '.mat'];
q = magic(4); s_cell = {'p', 'q'}; s_struct = struct('u', {1, 2});                   %#ok<NASGU>
bkx_save(tmpf, 'q', 's_cell', 's_struct');
check('bkx_save: writes MATLAB format', mat_is_matlab(tmpf), 1, 0);
Z = load(tmpf);
check('bkx_save: round-trip intact', isequal(Z.q, magic(4)) && isequal(Z.s_cell, {'p', 'q'}), 1, 0);
delete(tmpf);

% step functions floor, ceil, mod in the model text; output values; printing the equations [BIFKIT]
m = bk_model_from_text({'x'' = a - x + 0.2*floor(x) + 0.1*ceil(x/2) + 0.05*mod(x,3) + 0.01*flr(-x)', ...
                        'par a=1', 'init x=1'}, 'name', 'steps');
num = bkx_numeric(m, 'a');
xt = [0.3, 1.7, 2.5, 4.2, -1.3];
want = 1 - xt + 0.2 * floor(xt) + 0.1 * ceil(xt / 2) + 0.05 * (xt - 3 * floor(xt / 3)) + 0.01 * floor(-xt);
got = arrayfun(@(x) bk_f(num, x, 1), xt);
check('step functions: values of floor, ceil, mod', got, want, 1e-12);
got = arrayfun(@(x) bk_J(num, x, 1), xt);
check('step functions: derivative away from the jumps', got, -0.95 * ones(1, 5), 1e-12);
m = bk_model_from_text({'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4) + 0*floor(x) + mod(0*y, 2)', 'y'' = x - y', ...
                        'par a0=0.05, d1=1, b1=1.5, s=0.2', 'init x=0.1, y=0.1'}, 'name', 'switch with step terms');
r = bk_bifurcation(m, 's', [0 1]);
g = @(y) 1 - 1.5 * 4 * y.^3 ./ (1 + y.^4).^2;
yy = [fzero(g, [0.3 0.9]), fzero(g, [0.9 2])];
check('step functions: folds of the switch unchanged by zero step terms', lps(r, 0, 1), yy - 0.05 - 1.5 * yy.^4 ./ (1 + yy.^4), 1e-6);
m = bk_model_from_text({'x'' = s + v - x', 'v = 2*x^2/(1 + x^2)', 'aux w = v + s', 'par s=0.1', 'init x=0.1'}, 'name', 'outputs');
r = bk_bifurcation(m, 's', [0 0.5]);
b = r.branches(1); vx = 2 * b.x(:, 1).^2 ./ (1 + b.x(:, 1).^2);
d = max(max(abs(bk_output(r.num, 'v', b.x, b.lam) - vx)), max(abs(bk_output(r.num, 'w', b.x, b.lam) - vx - b.lam(:))));
check('output: values of a definition and of an aux output (largest difference)', d, 0, 1e-12);
h = bk_expr_handle(m, 'v + 3*s'); hv = bk_expr_handle(m, 'v');
P = m.par_values(:); P1 = P; P1(strcmp(m.par_names, 's')) = 1;
check('expr_handle: value of an expression, model and changed parameter', [hv(2, P), h(2, P), h(2, P1)], [1.6, 1.9, 4.6], 1e-12);
lines = bk_show(m);
rhs_txt = lines{1}(strfind(lines{1}, '=') + 1:end);
check('show: one line per variable, definition substituted', [numel(lines), strncmp(lines{1}, 'dx/dt =', 7), ~isempty(regexp(rhs_txt, '(?<![\w.])v(?![\w(])', 'once'))], [1, 1, 0], 0);

extra_tests();
npass = sum([results{:, 2}]);
fprintf('\n%d/%d checks passed in %.0f s\n', npass, size(results, 1), toc(t0));
if npass ~= size(results, 1)          % so that a failed check fails a script or CI run
    error('bifkit:test', '%d of %d checks failed', size(results, 1) - npass, size(results, 1));
end
    function extra_tests()
        if exist('test_bifkit_matlab_cycles', 'file') && ~strcmp(getenv('BK_SKIP_CYCLES'), '1')   % set BK_SKIP_CYCLES=1 to run the cycle checks separately
            R = test_bifkit_matlab_cycles();
            results = [results; R];
        end
    end
end

function out = evlist(rr, kind, lo, hi)
out = [];
for ee = rr.events
    if strcmp(ee.kind, kind) && ee.lam >= lo && ee.lam <= hi && bkx_physical(rr.sys, ee.x', ee.lam)
        out(end+1) = ee.lam; %#ok<AGROW>
    end
end
end

function tf = mat_is_matlab(f)
% true when the file is a MAT-file 5 container (the only kind MATLAB opens); a text format
% starts with '# Created by' instead.
fd = fopen(f, 'r');
if fd < 0, tf = false; return; end
hdr = fread(fd, 10, '*char')';
fclose(fd);
tf = strncmp(hdr, 'MATLAB', 6);
end
