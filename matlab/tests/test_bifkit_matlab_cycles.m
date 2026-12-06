function R = test_bifkit_matlab_cycles()
%TEST_BIFKIT_MATLAB_CYCLES  Hopf criticality, limit cycles, SNIPER vs homoclinic, symmetry, LHS.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
R = cell(0, 2);
    function check(name, got, want, tol)
        got = sort(got(:)); want = sort(want(:));
        ok = numel(got) == numel(want) && all(abs(got - want) <= tol);
        R(end+1, :) = {name, ok};
        if ok, stt = 'PASS'; else, stt = 'FAIL'; end
        fprintf('[%s] %s: got [%s], expected [%s]\n', stt, name, num2str(got', '%.5g '), num2str(want', '%.5g '));
    end
% 8. Hopf normal form: l1 = sigma; cycle radius sqrt(mu); stability [BIFKIT]
for sigma = [-1, 0.5]
    m = bk_model_from_text({sprintf('x'' = mu*x - y + (%g)*x*(x^2 + y^2)', sigma), sprintf('y'' = x + mu*y + (%g)*y*(x^2 + y^2)', sigma), ...
                            'par mu=-0.5', 'init x=0.1, y=0'}, 'name', 'Hopf normal form');
    r = bk_bifurcation(m, 'mu', [-0.5 0.5], 'positive', false);
    hb = r.events(strcmp({r.events.kind}, 'HB'));
    check(sprintf('Hopf normal form sigma=%g: l1 (= sigma)', sigma), hb(1).info.l1, sigma, 1e-4);
    if sigma < 0
        cy = bk_limit_cycles(r, hb(1), 'max_steps', 60);
        rad = bkx_interp_branch(cy.lam, cy.xmax(:, 1), 0.25);
        check('Hopf normal form: cycle radius at mu = 0.25 (sqrt(mu)) and stability', [rad / 0.5, all(cy.stable)], [1, 1], 2e-3);
    end
end
% 9. Brusselator: limit-cycle envelope = simulation [BIFKIT]
m = bk_model_from_text({'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}, 'name', 'Brusselator');
r = bk_bifurcation(m, 'b', [0.5 3.5]);
hb = r.events(strcmp({r.events.kind}, 'HB'));
cy = bk_limit_cycles(r, hb(1));
od = bk_orbit_diagram(m, 'b', [2.5 3.0], 'x', 'both_directions', false);
check('Brusselator: cycle min/max at b = 2.5, 3 vs simulation', ...
      [bkx_interp_branch(cy.lam, cy.xmin(:, 1), [2.5 3]), bkx_interp_branch(cy.lam, cy.xmax(:, 1), [2.5 3])], [od(:, 2)', od(:, 3)'], 2e-3);
% 10. SNIPER: Hopf at lam = 0, saddle-node on the cycle at lam = 1, T ~ (1 - lam)^(-1/2) [BIFKIT]
m = bk_model_from_text({'x'' = x*(lam - x^2 - y^2) - y*(1 - y)', 'y'' = y*(lam - x^2 - y^2) + x*(1 - y)', ...
                        'par lam=0.5', 'init x=0.1, y=0'}, 'name', 'SNIPER test');
r = bk_bifurcation(m, 'lam', [-0.5 2], 'positive', false);
hb = r.events(strcmp({r.events.kind}, 'HB'));
cy = bk_limit_cycles(r, hb(1), 't_max_factor', 30);
check('SNIPER test: classified as SNIPER', strcmp(cy.end_type, 'SNIPER'), 1, 0);
check('SNIPER test: end value and period exponent', [cy.end_info.lam_end, cy.end_info.alpha], [1, -0.5], 5e-3);
% 11. homoclinic (saddle-loop): x' = y, y' = mu*y + x - x^2 + x*y; Hopf at -1, loop at -0.8645 [BIFKIT]
m = bk_model_from_text({'x'' = y', 'y'' = mu*y + x - x^2 + x*y', 'par mu=-1.5', 'init x=1, y=0'}, 'name', 'homoclinic test');
r = bk_bifurcation(m, 'mu', [-1.5 0], 'positive', false);
hb = r.events(strcmp({r.events.kind}, 'HB'));
cy = bk_limit_cycles(r, hb(1), 't_max_factor', 30);
check('homoclinic test: classified as homoclinic (SLC)', ~isempty(strfind(cy.end_type, 'homoclinic')), 1, 0);
check('homoclinic test: end value', cy.end_info.lam_end, -0.8645, 2e-3);
% 12. symmetry: Ramesh & Krishnan Fig 2A (ordered DSP) [BIFKIT]
m = bk_model_from_text({'A''    = -A*K + AK + 0.5*ApP', 'Ap''   = -Ap*K - Ap*P + 0.1*AK + ApK + ApP + 0.1*AppP', ...
    'App''  = -App*P + 0.5*ApK + AppP', 'AK''   = A*K - 1.1*AK', 'ApK''  = Ap*K - 1.5*ApK', 'AppP'' = App*P - 1.1*AppP', ...
    'ApP''  = Ap*P - 1.5*ApP', 'K''    = -A*K + 1.1*AK - Ap*K + 1.5*ApK', 'P''    = -App*P + 1.1*AppP - Ap*P + 1.5*ApP', ...
    'total ATotal = A + Ap + App + AK + ApK + AppP + ApP', 'total KTotal = K + AK + ApK', 'total PTotal = P + AppP + ApP', ...
    'par ATotal=1, KTotal=0.1, PTotal=0.1', 'init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1'}, 'name', 'ordered DSP');
swap = {'A', 'App'; 'AK', 'AppP'; 'ApK', 'ApP'; 'K', 'P'};
check('dual phosphorylation (Fig 2A): equivariance', bk_check_symmetry(m, swap), 0, 1e-12);
r = bk_bifurcation(m, 'ATotal', [0.01 10]);
sa = bk_symmetry_analysis(r, swap); sa = sa(strcmp({sa.event}, 'BP'));
check('dual phosphorylation (Fig 2A): one supercritical symmetry-breaking pitchfork at 3.245', ...
      [numel(sa), ~isempty(strfind(sa(1).classification, 'supercritical')), sa(1).lam], [1, 1, 3.245], 1e-3);
iA = find(strcmp(m.var_names, 'A')); iApp = find(strcmp(m.var_names, 'App')); iAp = find(strcmp(m.var_names, 'Ap'));
v = [];
for b = r.branches, sel = abs(b.x(:, iA) - b.x(:, iApp)) > 1e-2; v = [v; b.x(sel, iAp)]; end %#ok<AGROW>
check('dual phosphorylation (Fig 2A): invariant Ap = 0.375', [min(v), max(v)], [0.375, 0.375], 1e-6);
% 13. Latin hypercube: one point per stratum in every column; log columns stratified in log10 [BIFKIT]
X = bk_lhs(50, [1 2; 0.01 100], 'log', [false true], 'seed', 3);
s1 = sort(floor((X(:, 1) - 1) * 50)); s2 = sort(floor((log10(X(:, 2)) + 2) / 4 * 50));
check('LHS: stratification (linear and log columns)', [isequal(s1', 0:49), isequal(s2', 0:49)], [1, 1], 0);
X = bk_lhs(30, [1 10], 'integer', true, 'seed', 0);
check('LHS: integer column, each of 1..10 drawn exactly 3 times', accumarray(X, 1)', 3 * ones(1, 10), 0);
X = bk_lhs(5, [1 2; 0.01 100; 1 10], 'log', [false true false], 'integer', [false false true], 'seed', 7);
check('LHS: portable design (same values in MATLAB and Python)', [X(1, :), X(5, :)], ...
      [1.76141627498437, 4.51259249111973, 8, 1.00696116436739, 0.601552558739848, 5], 1e-12);
% 14. subcritical Hopf + fold of cycles (Bautin normal form): LPC at mu = -1/4 [BIFKIT]
m = bk_model_from_text({'x'' = x*(mu + (x^2+y^2) - (x^2+y^2)^2) - y', 'y'' = y*(mu + (x^2+y^2) - (x^2+y^2)^2) + x', ...
                        'par mu=-0.5', 'init x=0.1, y=0'}, 'name', 'Bautin');
r = bk_bifurcation(m, 'mu', [-0.5 0.5], 'positive', false);
hb = r.events(strcmp({r.events.kind}, 'HB'));
cy = bk_limit_cycles(r, hb(1));
lpc = cy.events(strcmp({cy.events.kind}, 'LPC'));
check('Bautin: subcritical Hopf (l1 = 1) and fold of cycles at -1/4', [hb(1).info.l1, lpc(1).lam], [1, -0.25], 5e-3);
check('Bautin: class label HB_sub+LPC', strcmp(bk_classify(r, {cy}).label, 'HB_sub+LPC'), 1, 0);
% 15. period doubling on a cycle found by simulation (Rossler, a = b = 0.2): first PD at c = 2.832 [BIFKIT]
m = bk_model_from_text({'x'' = -y - z', 'y'' = x + a*y', 'z'' = b + z*(x - c)', 'par a=0.2, b=0.2, c=2', 'init x=1, y=1, z=0'}, 'name', 'Rossler');
r = bk_bifurcation(m, 'c', [1.5 3.2], 'positive', false);
cy = bk_limit_cycles(r, struct('lam', 2, 'x', [1; 1; 0]), 'max_steps', 120);
pd = cy.events(strcmp({cy.events.kind}, 'PD'));
check('Rossler: period doubling at c = 2.832', pd(1).lam, 2.832, 5e-3);
% 16. SNIPER with no Hopf point: cycle started from simulation, continued down to the fold at 1 [BIFKIT]
m = bk_model_from_text({'x'' = x*(1 - x^2 - y^2) - y*(lam - y)', 'y'' = y*(1 - x^2 - y^2) + x*(lam - y)', ...
                        'par lam=1.5', 'init x=1, y=0'}, 'name', 'SNIC (no Hopf)');
r = bk_bifurcation(m, 'lam', [0.5 2], 'positive', false);
cy = bk_limit_cycles(r, struct('lam', 1.5, 'x', [1; 0]), 't_max_factor', 30);
check('SNIC without Hopf: SNIPER at lam = 1 from a simulated cycle', [strcmp(cy.end_type2, 'SNIPER'), cy.end_info2.lam_end], [1, 1], 5e-3);
% 17. LHS + classification (parfor): Brusselator, a sampled; Hopf in range iff 1 + a^2 < 3.5 [BIFKIT]
m = bk_model_from_text({'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}, 'name', 'Brusselator');
out = bk_lhs_classify(m, 'b', [0.5 3.5], {'a', [0.5 2], 'lin'}, 'n_samples', 8, 'cycles', false, 'verbose', false, ...
                      'parallel', false);     % serial: the check of the results does not need a pool
want = 1 + out.X(:, 1).^2 < 3.5;
check('LHS classification: HB_super exactly when 1 + a^2 < 3.5', sum(strcmp(out.label, 'HB_super') == want), 8, 0);
tmpd = tempname; mkdir(tmpd);          % a private temporary folder (shared servers: no fixed name in /tmp)
f = bk_lhs_to_csv(out, fullfile(tmpd, 'bk_lhs_test.csv'));
nrow = @(p) numel(regexp(fileread(p), '\n', 'match')) - 1;
check('LHS CSV export: 8 sample rows, one event row per counted bifurcation, all parameters listed', ...
      [nrow(f{1}), nrow(f{2}) - sum(out.counts(:)), nrow(f{3}), numel(out.par_names)], [8, 0, 2, 1], 0);
try, rmdir(tmpd, 's'); catch, end      % clean-up only; never fails the test
o1 = bk_lhs_classify(m, 'b', [0.5 3.5], {'a', [0.5 2], 'lin'}, 'n_samples', 8, 'cycles', false, 'verbose', false, 'indices', 1:3, 'parallel', false);
o2 = bk_lhs_classify(m, 'b', [0.5 3.5], {'a', [0.5 2], 'lin'}, 'n_samples', 8, 'cycles', false, 'verbose', false, 'indices', 4:8, 'parallel', false);
mg = bk_lhs_merge({o2, o1}, 'verbose', false);
check('LHS in blocks + bk_lhs_merge: same design and labels as one run', ...
      [isequal(mg.X, out.X), isequal(mg.label, out.label), isequal(mg.index', 1:8), isempty(mg.missing)], [1, 1, 1, 1], 0);
% 18. exhaustive search (homotopy): MAPK dual futile cycle with a DETACHED branch from a fold at [BIFKIT]
%     ATOT = 114.952, not connected to the low-ATOT branch (exact: Wang-Sontag parametrisation)
m = bk_model_from_text({'A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)', 'K = KTOT - (x3 + x4)', 'P = PTOT - (x5 + x6)', ...
    'x1'' = k2*x3 - (k3*x1*K - k33*x4) + k6*x5 - (k7*x1*P - k77*x6)', 'x2'' = k4*x4 - (k5*x2*P - k55*x5)', ...
    'x3'' = k1*A*K - k11*x3 - k2*x3', 'x4'' = k3*x1*K - k33*x4 - k4*x4', 'x5'' = k5*x2*P - k55*x5 - k6*x5', ...
    'x6'' = k7*x1*P - k77*x6 - k8*x6', 'par ATOT=1, KTOT=117.582333679, PTOT=72.0171550729, k1=0.00441397772725, k11=0.0245124940239, k2=0.0561300620748, k3=0.321817080688, k33=2.178617032, k4=0.113130274299, k5=0.927705694587, k55=0.00351571781233, k6=0.0221617289417, k7=4.41554807922, k77=0.0013030413213, k8=0.628744877813', ...
    'init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0'}, 'name', 'MAPK');
r = bk_bifurcation(m, 'ATOT', [1e-2 1e4], 'constraints', {'A', 'K', 'P'});
lpv = [];
for e = r.events, if strcmp(e.kind, 'LP') && bkx_physical(r.sys, e.x', e.lam), lpv(end+1) = e.lam; end, end %#ok<AGROW>   [BIFKIT]
check('MAPK: fold of the detached branch found by homotopy seeding', lpv, 114.95243, 1e-4);
check('MAPK: every homotopy steady state lies on a traced branch', [sum(r.root_check(:, 2) - r.root_check(:, 3)), r.exhaustive], [0, 1], 0);
[~, lab] = bk_shapes(r, 'x2');
check('MAPK: shape label (detached bistability)', ~isempty(strfind(lab, 'detached: 1 fold')), 1, 0);
% 19. polynomial test of the exhaustive search: MAPK is polynomial (degree 2 per equation); a Hill term [BIFKIT]
%     is rational, so its equation is replaced by its numerator (degree 11; needs the Symbolic Math
% Toolbox) and the one steady state x = 20 is found (the same result as the Python version)
[~, info] = bk_steady_states_at(r, 100);
mh = bk_model_from_text({'x'' = 1 + 50*(x/3000)^10/(1 + (x/3000)^10) - 0.05*x', 'par s=1', 'init x=100'}, 'name', 'Hill');
rh = bk_bifurcation(mh, 's', [0.1 10], 'n_grid', 2, 'exhaustive', false, 'simulate_seeds', false);
[Xh, ih] = bk_steady_states_at(rh, 1);
check('exhaustive search: MAPK polynomial (degrees 2); Hill model by its numerator (degree 11), steady state 20', ...
      [info.applies, max(info.degrees), ih.applies, max([ih.degrees, 0]), size(Xh, 1), sum(Xh(:))], [1, 2, 1, 11, 1, 20], 1e-6);
% 20. MatCont export: the system file evaluates the same right-hand side as bifkit [BIFKIT]
tmpd = tempname; mkdir(tmpd);
f = fullfile(tmpd, 'bk_mc_test.m');
info = bk_to_matcont(m, f, r);
addpath(tmpd); h = feval(@bk_mc_test); S = load(info.start_file);
s1 = S.start(1); pc = num2cell(s1.p); xq = s1.x0 .* (1 + 0.1 * (1:numel(s1.x0))');
check('MatCont export: fun_eval equals the bifkit right-hand side; one start per branch', ...
      [max(abs(h{2}(0, xq, pc{:}) - m.F(xq, s1.p))), numel(S.start)], ...
      [0, sum(arrayfun(@(b) any(b.physical(:) & b.lam(:) >= 1e-2 & b.lam(:) <= 1e4), r.branches))], 1e-12);
rmpath(tmpd);                          % tmpd is removed after check 21, which reads info.start_file
% 21. AUTO-07P export: files written, one start per branch; with gfortran, the Fortran right-hand [BIFKIT]
%     side equals bifkit's
d = tempname; mkdir(d);
inf2 = bk_to_auto(m, 'bkauto', r, 'directory', d);
ok = all(cellfun(@(f) exist(f, 'file') == 2, {inf2.equations, inf2.constants, inf2.starts, inf2.driver}));
dmax = 0;
[st, ~] = system('gfortran --version');
if st == 0
    S = load(info.start_file); s1 = S.start(1);         % the MatCont start of check 20 (same model and diagram)
    p = s1.p; x = s1.x0;
    L = {'program t', '  implicit none', sprintf('  double precision :: U(%d), PAR(%d), F(%d), DFDU(1,1), DFDP(1,1)', m.n, max(inf2.par_index), m.n), ...
         '  integer :: ICP(1)', '  PAR = 0d0', '  ICP(1) = 1'};
    for k = 1:numel(inf2.par_names)
        L{end+1} = sprintf('  PAR(%d) = %s', inf2.par_index(k), strrep(sprintf('%.17e', p(strcmp(m.par_names, inf2.par_names{k}))), 'e', 'd')); %#ok<AGROW>
    end
    for i = 1:m.n, L{end+1} = sprintf('  U(%d) = %s', i, strrep(sprintf('%.17e', x(i)), 'e', 'd')); end %#ok<AGROW>
    L = [L, {'  call FUNC(NDIM=size(U), U=U, ICP=ICP, PAR=PAR, IJAC=0, F=F, DFDU=DFDU, DFDP=DFDP)', ...
             '  print ''(ES25.16)'', F', 'end program t'}];
    L = strrep(L, 'call FUNC(NDIM=size(U), U=U, ICP=ICP, PAR=PAR, IJAC=0, F=F, DFDU=DFDU, DFDP=DFDP)', ...
               sprintf('call FUNC(%d, U, ICP, PAR, 0, F, DFDU, DFDP)', m.n));
    fid = fopen(fullfile(d, 't.f90'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    [c1, ~] = system(sprintf('gfortran -o "%s" "%s" "%s"', fullfile(d, 't'), fullfile(d, 't.f90'), inf2.equations));
    [c2, txt] = system(fullfile(d, 't'));
    if c1 == 0 && c2 == 0
        fv = sscanf(txt, '%f'); dmax = max(abs(fv - m.F(x, p)) ./ max(1, abs(m.F(x, p))));
    else
        dmax = 1;
    end
end
check('AUTO export: files written; Fortran right-hand side equals bifkit''s (when gfortran is present)', [ok, dmax], [1, 0], 1e-12);
try, rmdir(tmpd, 's'); rmdir(d, 's'); catch, end
% 22. Isola of limit cycles without a Hopf point (p53-Mdm2 model of Xu, Zhu, Lou & Wu 2026, Fig 4): [BIFKIT]
%     started from a simulated oscillation, traced once round, folds of cycles at both ends; the
%     Floquet multipliers at the paper's points A and B (1.36144 unstable, 0.0413680 stable)
m = bk_model_from_text({'x'' = a0 - g1*x*y - g2*x', 'y'' = a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y', ...
                        'par a0=0.052, g1=0.01, g2=0.0016, a1=3, k1=4, a2=2.5, k2=2, g3=0.02', 'init x=1, y=1'}, 'name', 'p53-Mdm2');
r = bk_bifurcation(m, 'g3', [0.002 0.1]);
more = bkx_more_cycles(r, {}, {'max_steps', 400}, 3);
ok = 0; lpc = [NaN NaN]; mu = [NaN NaN];
for k = 1:numel(more)
    cy = more{k};
    if strncmp(cy.end, 'closed isola', 12)
        ok = 1; e = cy.events(strcmp({cy.events.kind}, 'LPC')); lpc = sort([e.lam]);
        a = abs(cellfun(@(q) q(1), cy.multipliers(:)));
        for j = 1:2
            pt = [0.0141589 0.0242801]; st = [false true];
            for i = 1:numel(cy.lam) - 1
                if cy.stable(i) == st(j) && cy.stable(i+1) == st(j) && (cy.lam(i) - pt(j)) * (cy.lam(i+1) - pt(j)) <= 0
                    w = (pt(j) - cy.lam(i)) / (cy.lam(i+1) - cy.lam(i)); mu(j) = exp((1-w) * log(a(i)) + w * log(a(i+1))); break
                end
            end
        end
    end
end
check('isola of limit cycles found from a simulation and closed', ok, 1, 0);
check('isola of limit cycles: folds of cycles (LPC)', lpc, [0.009624 0.07992], 2e-4);
check('isola of limit cycles: Floquet multiplier at point A (unstable cycle)', mu(1), 1.36144, 0.03);
check('isola of limit cycles: Floquet multiplier at point B (stable cycle)', mu(2), 0.041368, 0.003);
end

