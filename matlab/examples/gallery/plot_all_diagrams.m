function R = plot_all_diagrams(which_cases)
%PLOT_ALL_DIAGRAMS  Every bifurcation diagram of the bifkit examples and tests, one figure each
%   (saved in matlab/figures/gallery/plot_all_diagrams/ as NN_name.png) plus an overview page (00_overview.png,
%   each panel labelled with the name of its file). Limit cycles (min/max envelopes) are continued from
%   every physical Hopf point, or from a simulated cycle where there is no Hopf point.
%
%   plot_all_diagrams                 all 22 cases; the diagrams are computed in parallel (parfor)
%   plot_all_diagrams([3 15 16])      only some cases (numbers as listed below)
%   R = plot_all_diagrams(...)        R{k} = struct with the result, the cycles and the shape label
%
%    1 positive-feedback switch (S)        12 HSP90 Fig 7: mushroom + Hopf
%    2 pitchfork                           13 HSP90 Fig 11: isola
%    3 Brusselator (supercritical Hopf)    14 HSP90 Fig 8B: irreversible switch
%    4 FitzHugh-Nagumo (two Hopf points)   15 SNIPER (cycle ends on a fold)
%    5 conserved switch, parameter k0      16 homoclinic / saddle-loop (SLC)
%    6 conserved switch, parameter Tot     17 Hopf normal form (radius sqrt(mu))
%    7 Ramesh & Krishnan Fig 2A pitchfork  18 Bautin: subcritical Hopf + fold of cycles
%    8 ppMISA mushroom                     19 Rossler: period doubling
%    9 ppMISA isola                        20 SNIC without a Hopf point
%   10 ppMISA inverted isola               21 MAPK dual futile cycle: detached bistability
%   11 ppMISA inverted mushroom            22 toggle switch (TEMPLATE_my_model)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('gallery', 'plot_all_diagrams');
bk_run_cleanup = onCleanup(@() bk_runreport('plot_all_diagrams'));
C = cases(here);
if nargin < 1 || isempty(which_cases), which_cases = 1:numel(C); end
R = cell(1, numel(C));
% ---- 1. compute every diagram and its cycles in parallel (parfor; serial without the toolbox) [BIFKIT]
nk = numel(which_cases); RES = cell(1, nk); CYC = cell(1, nk); TT = zeros(1, nk); ERR = cell(1, nk);
t_par = tic;
parfor j = 1:nk
    k = which_cases(j); c = C{k}; t = tic;
    try
        res = bk_bifurcation(c.model, c.par, c.range, c.opts{:});
        cycles = {};
        starts = c.cycles; if ~iscell(starts), starts = {starts}; end
        for qs = 1:numel(starts)                         % 'hopf' and/or struct('lam', .., 'x', ..)
            s0 = starts{qs};
            if ischar(s0) && strcmp(s0, 'hopf')
                for q = 1:numel(res.events)
                    e = res.events(q);
                    if strcmp(e.kind, 'HB') && e.lam >= c.range(1) && e.lam <= c.range(2) && bkx_physical(res.sys, e.x', e.lam)
                        try, cycles{end+1} = bk_limit_cycles(res, e, c.cyopts{:}); catch, end
                    end
                end
            elseif isstruct(s0)                           % a cycle found by simulation, continued both ways
                try, cycles{end+1} = bk_limit_cycles(res, s0, c.cyopts{:}); catch, end
            end
        end
        RES{j} = res; CYC{j} = cycles;
    catch err
        ERR{j} = err.message;
    end
    TT(j) = toc(t);
end
nw = 0; try, p = gcp('nocreate'); if ~isempty(p), nw = p.NumWorkers; end, catch, end
bkx_runlog('add', toc(t_par), sum(TT), nw);
% ---- 2. figures, one case after another
for j = 1:nk
    k = which_cases(j); c = C{k}; t = tic;
    if ~isempty(ERR{j}), fprintf('%2d %-42s FAILED: %s\n', k, c.title, ERR{j}); continue; end
    res = RES{j}; cycles = CYC{j};
    try
        [~, lab] = bk_shapes(res, c.var);
        cl = bk_classify(res, cycles, c.var);
        fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.6 5.2], 'Name', sprintf('%d %s', k, c.title));
        ax = gca;
        bk_plot(res, c.var, 'ax', ax, 'logx', c.logx, 'legend', false);
        ends = {};
        for q = 1:numel(cycles)
            cy = cycles{q};
            if isempty(cy) || isempty(cy.lam), continue; end
            bk_plot_cycles(res, cy, c.var, 'ax', ax);
            for et = {cy.end_type, cy.end_type2}
                if ~isempty(et{1}), ends{end+1} = et{1}; end %#ok<AGROW>
            end
        end
        if c.logx, set(ax, 'XScale', 'log'); end
        sub = sprintf('class: %s', cl.label);
        if ~isempty(ends), sub = [sub, '   |   cycle end: ', strjoin(unique(ends), ', ')]; end %#ok<AGROW>
        % the class and shape labels are printed in the log only, not on the figure (they would cover curves)
        bk_savefig(fig, bk_file(EX, 'figures', sprintf('%02d_%s.png', k, c.file)));
        % period-scaling evidence (SNIPER vs homoclinic) for every cycle branch with an infinite-period end
        ns = 0;
        for q = 1:numel(cycles)
            cy = cycles{q};
            if isempty(cy) || isempty(cy.lam), continue; end
            for w = 1:2
                if w == 1, et = cy.end_type; else, et = cy.end_type2; end
                if isempty(et) || ~isempty(strfind(et, 'Hopf-Hopf')), continue; end
                ns = ns + 1;
                bk_plot_cycle_scaling(cy, 'end', w, 'name', res.lam_name);
                set(gcf, 'Name', sprintf('%d %s: period scaling', k, c.title));
                bk_savefig(gcf, bk_file(EX, 'figures', sprintf('%02d_%s_scaling%d.png', k, c.file, ns)));   % save the figure
            end
        end
        R{k} = struct('title', c.title, 'res', res, 'cycles', {cycles}, 'shape', lab, 'class', cl.label);
        fprintf('%2d %-42s %6.1f s  class %-28s %s\n', k, c.title, TT(j) + toc(t), cl.label, lab);
    catch err
        fprintf('%2d %-42s FAILED: %s\n', k, c.title, err.message);
    end
end
if numel(which_cases) == numel(C), overview(R, C, EX); end    % the overview page only for a full run
end

% ------------------------------------------------------------------------------------------------
function overview(R, C, EX)
done = find(~cellfun(@isempty, R));
if isempty(done), return; end
nc = 4; nr = ceil(numel(done) / nc);
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.2 0.2 17, 3.3 * nr], 'Name', 'all bifurcation diagrams');
for j = 1:numel(done)
    k = done(j); c = C{k}; r = R{k};
    ax = subplot(nr, nc, j);
    % plot the diagram [BIFKIT]
    bk_plot(r.res, c.var, 'ax', ax, 'logx', c.logx);
    bk_panel_label(ax, sprintf('%02d_%s', k, c.file));
    for q = 1:numel(r.cycles)
        if ~isempty(r.cycles{q}) && ~isempty(r.cycles{q}.lam), bk_plot_cycles(r.res, r.cycles{q}, c.var, 'ax', ax); end
    end
    if c.logx, set(ax, 'XScale', 'log'); end
end
bk_savefig(fig, bk_file(EX, 'figures', '00_overview.png'));
end

% ------------------------------------------------------------------------------------------------
function C = cases(here)
C = {};
    function add(model, par, range, var, title, file, opts, cycles, cyopts, logx)
        if nargin < 7, opts = {}; end
        if nargin < 8, cycles = ''; end
        if nargin < 9, cyopts = {}; end
        if nargin < 10, logx = false; end
        C{end+1} = struct('model', model, 'par', par, 'range', range, 'var', var, 'title', title, ...
                          'file', file, 'opts', {opts}, 'cycles', {cycles}, 'cyopts', {cyopts}, 'logx', logx);
    end
% 1-7: tutorial models [BIFKIT]
add(bk_model_from_text({'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4)', 'y'' = x - y', ...
    'par a0=0.05, d1=1, b1=1.5, s=0.2', 'init x=0.1, y=0.1'}, 'name', 'switch'), ...
    's', [0 1], 'y', 'positive-feedback switch (S-shaped)', 'switch');
add(bk_model(struct('x', 'mu*x - x**3', 'y', '-y + x**2'), 'parameters', struct('mu', 0.5), ...
    'initial', struct('x', 0, 'y', 0), 'name', 'pitchfork'), 'mu', [-1 1], 'x', 'supercritical pitchfork', 'pitchfork', ...
    {'positive', false});
bru = bk_model_from_text({'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}, 'name', 'Brusselator');
add(bru, 'b', [0.5 3.5], 'x', 'Brusselator: supercritical Hopf', 'brusselator', {}, 'hopf');
add(bk_model_from_text({'v'' = v - v^3/3 - w + I', 'w'' = eps*(v + a - b*w)', 'par I=0, a=0.7, b=0.8, eps=0.08', ...
    'init v=-1.2, w=-0.6'}, 'name', 'FitzHugh-Nagumo'), 'I', [0 2], 'v', 'FitzHugh-Nagumo: two Hopf points', 'fhn', ...
    {'positive', false}, {'hopf', struct('lam', 0.9, 'x', [2; 1])}, {'max_steps', 300});   % + the relaxation cycle
cs = bk_model_from_text({'A'' = -k0*A - k1*A*B^2/(1+B^2) + k2*B', 'B'' =  k0*A + k1*A*B^2/(1+B^2) - k2*B', ...
    'total Tot = A + B', 'par k0=0.05, k1=1, k2=1, Tot=3.1', 'init A=3, B=0.1'}, 'name', 'conserved switch');
add(cs, 'k0', [0.001 0.5], 'B', 'conserved switch, parameter k0', 'conserved_k0', {'log_parameter', false});
add(cs, 'Tot', [0.1 10], 'B', 'conserved switch, parameter Tot', 'conserved_tot', {'log_parameter', false});
dsp = bk_model_from_text({'A''    = -A*K + AK + 0.5*ApP', 'Ap''   = -Ap*K - Ap*P + 0.1*AK + ApK + ApP + 0.1*AppP', ...
    'App''  = -App*P + 0.5*ApK + AppP', 'AK''   = A*K - 1.1*AK', 'ApK''  = Ap*K - 1.5*ApK', 'AppP'' = App*P - 1.1*AppP', ...
    'ApP''  = Ap*P - 1.5*ApP', 'K''    = -A*K + 1.1*AK - Ap*K + 1.5*ApK', 'P''    = -App*P + 1.1*AppP - Ap*P + 1.5*ApP', ...
    'total ATotal = A + Ap + App + AK + ApK + AppP + ApP', 'total KTotal = K + AK + ApK', 'total PTotal = P + AppP + ApP', ...
    'par ATotal=1, KTotal=0.1, PTotal=0.1', 'init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1'}, ...
    'name', 'ordered DSP');
add(dsp, 'ATotal', [0.01 10], 'A', 'dual phosphorylation: symmetry-breaking pitchfork', 'krishnan_fig2a');
% 8-11: Barik ppMISA
txt = {'H(x,J,n) = (x/J)^n/(1+(x/J)^n)', 'A'' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A', ...
       'B'' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B', 'par S=1', 'init A=100, B=100'};
names = strsplit('ga0 gas gab gb0 gbs gba gbb Jas Jbs Jab Jba Jbb nas nbs nab nba nbb gma gmb', ' ');
sets = {'ppMISA: mushroom', 'ppmisa_mushroom', [6.728, 69.71, 19.976, 9.016, 85.426, 84.17, 26.728, 206.145, 49.66, 1474.3, 689.8, 1647.3, 7, 9, 4, 7, 3, 0.022, 0.078]; ...
        'ppMISA: isola', 'ppmisa_isola', [8.626, 87.121, 26.57, 6.502, 68.618, 69.619, 83.937, 527.36, 140.48, 1344.7, 261.91, 1702.2, 10, 7, 6, 1, 10, 0.052, 0.087]; ...
        'ppMISA: inverted isola', 'ppmisa_inverted_isola', [4.94, 67.83, 17.59, 6.58, 54.04, 83.35, 95.88, 50.72, 177.13, 6214.3, 1068.3, 740.86, 6, 8, 7, 9, 4, 0.0422, 0.071]; ...
        'ppMISA: inverted mushroom', 'ppmisa_inverted_mushroom', [9.598, 51.036, 80.269, 2.798, 99.061, 80.335, 32.922, 43.718, 83.546, 1233.4, 1152.2, 425.716, 8, 8, 2, 3, 7, 0.053, 0.081]};
w = warning('off', 'all');
mm = bk_model_from_text(txt, 'name', 'ppMISA');
warning(w);
for s = 1:size(sets, 1)
    add(mm, 'S', [0.1 2000], 'B', sets{s, 1}, sets{s, 2}, {'parameters', cell2struct(num2cell(sets{s, 3}), names, 2)}, '', {}, true);
end
hsp = bk_model_from_xpp(fullfile(here, '..', 'models', 'pone_xppaut_HSP90.ode'));
f7 = struct('hsf1tot', 288.742, 'hsetot', 1323.216, 'pp5tot', 92.0, 'mk3tot', 39.07797, 'kh2', 0.00013, 'kh22', 0.00006, ...
    'kh3', 0.00807, 'kh33', 0.00645, 'kh4', 0.0004, 'kh44', 0.00001, 'kd', 0.065, 'k1', 1.6, 'k11', 1.05061, 'k2', 0.08, ...
    'k3', 5.28762, 'k33', 1.06534, 'k4', 0.12916, 'h1', 0.36241, 'h11', 0.25773, 'h2', 0.94724, 'h3', 0.06404, 'h33', 0.00099, ...
    'h4', 0.02342, 'h44', 0.013, 'h5', 0.06271, 'h6', 0.53447, 'h66', 0.00128, 'k5', 0.02391, 'k55', 0.00084, 'k6', 2.88988, ...
    'h7', 0.00829, 'h77', 0.0064, 'h8', 0.01778, 'h9', 0.05795, 'h99', 0.013, 'k7', 0.01644, 'k77', 0.00088, 'k8', 2.39472, ...
    'h10', 0.06349, 'h101', 0.01089, 'h111', 0.06264, 'h12', 0.06391, 'h121', 0.00844, 'kl1', 8.73649, 'kl11', 1.2, ...
    'kl2', 0.00109, 'kl21', 0.05428, 'kd1', 0.0065, 'kd2', 0.35868);
f11 = f7; f11.k2 = 0.038;
hv = hsp.var_names{end}; free = {'mk3', 'pp5', 'hsf1', 'hse'};
add(hsp, 'kstress', [0.001 1.5], hv, 'HSP90 Fig 7: mushroom + Hopf', 'hsp90_fig7', ...
    {'parameters', f7, 'constraints', free, 'log_parameter', false});
add(hsp, 'kstress', [0.001 1.5], hv, 'HSP90 Fig 11 (k2 = 0.038): isola', 'hsp90_fig11', ...
    {'parameters', f11, 'constraints', free, 'log_parameter', false});
add(hsp, 'kstress', [0.001 1.5], hv, 'HSP90 Fig 8B: irreversible switch', 'hsp90_fig8b', ...
    {'constraints', free, 'log_parameter', false});
% 15-20: limit-cycle bifurcations
add(bk_model_from_text({'x'' = x*(lam - x^2 - y^2) - y*(1 - y)', 'y'' = y*(lam - x^2 - y^2) + x*(1 - y)', ...
    'par lam=0.5', 'init x=0.1, y=0'}, 'name', 'SNIPER'), 'lam', [-0.5 2], 'x', 'SNIPER: cycle ends on a fold', 'sniper', ...
    {'positive', false}, 'hopf', {'t_max_factor', 30});
add(bk_model_from_text({'x'' = y', 'y'' = mu*y + x - x^2 + x*y', 'par mu=-1.5', 'init x=1, y=0'}, 'name', 'homoclinic'), ...
    'mu', [-1.5 0], 'x', 'homoclinic (saddle-loop, SLC)', 'homoclinic', {'positive', false}, 'hopf', {'t_max_factor', 30});
add(bk_model_from_text({'x'' = mu*x - y - x*(x^2 + y^2)', 'y'' = x + mu*y - y*(x^2 + y^2)', 'par mu=-0.5', ...
    'init x=0.1, y=0'}, 'name', 'Hopf normal form'), 'mu', [-0.5 0.5], 'x', 'Hopf normal form (supercritical)', 'hopf_normal_form', ...
    {'positive', false}, 'hopf', {'max_steps', 60});
add(bk_model_from_text({'x'' = x*(mu + (x^2+y^2) - (x^2+y^2)^2) - y', 'y'' = y*(mu + (x^2+y^2) - (x^2+y^2)^2) + x', ...
    'par mu=-0.5', 'init x=0.1, y=0'}, 'name', 'Bautin'), 'mu', [-0.5 0.5], 'x', 'Bautin: subcritical Hopf + LPC', 'bautin', ...
    {'positive', false}, 'hopf');
add(bk_model_from_text({'x'' = -y - z', 'y'' = x + a*y', 'z'' = b + z*(x - c)', 'par a=0.2, b=0.2, c=2', 'init x=1, y=1, z=0'}, ...
    'name', 'Rossler'), 'c', [1.5 3.2], 'x', 'Rossler: period doubling (PD)', 'rossler', {'positive', false}, ...
    struct('lam', 2, 'x', [1; 1; 0]), {'max_steps', 120});
add(bk_model_from_text({'x'' = x*(1 - x^2 - y^2) - y*(lam - y)', 'y'' = y*(1 - x^2 - y^2) + x*(lam - y)', ...
    'par lam=1.5', 'init x=1, y=0'}, 'name', 'SNIC'), 'lam', [0.5 2], 'x', 'SNIC without a Hopf point', 'snic_no_hopf', ...
    {'positive', false}, struct('lam', 1.5, 'x', [1; 0]), {'t_max_factor', 30});
% 21: MAPK with a detached branch
mapk = bk_model_from_text({'A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)', 'K = KTOT - (x3 + x4)', 'P = PTOT - (x5 + x6)', ...
    'x1'' = k2*x3 - (k3*x1*K - k33*x4) + k6*x5 - (k7*x1*P - k77*x6)', 'x2'' = k4*x4 - (k5*x2*P - k55*x5)', ...
    'x3'' = k1*A*K - k11*x3 - k2*x3', 'x4'' = k3*x1*K - k33*x4 - k4*x4', 'x5'' = k5*x2*P - k55*x5 - k6*x5', ...
    'x6'' = k7*x1*P - k77*x6 - k8*x6', 'par ATOT=1, KTOT=117.582333679, PTOT=72.0171550729, k1=0.00441397772725, k11=0.0245124940239, k2=0.0561300620748, k3=0.321817080688, k33=2.178617032, k4=0.113130274299, k5=0.927705694587, k55=0.00351571781233, k6=0.0221617289417, k7=4.41554807922, k77=0.0013030413213, k8=0.628744877813', ...
    'init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0'}, 'name', 'MAPK');
add(mapk, 'ATOT', [1e-2 1e4], 'x2', 'MAPK: detached bistability', 'mapk_detached', {'constraints', {'A', 'K', 'P'}}, '', {}, true);
% 22: TEMPLATE_my_model (toggle switch with inducer)
add(bk_model_from_text({'u'' = s + a1/(1 + v^n1) - u', 'v'' = a2/(1 + u^n2) - v', 'par s=0, a1=4, a2=4, n1=3, n2=3', ...
    'init u=0.1, v=3'}, 'name', 'toggle'), 's', [0 3], 'u', 'toggle switch (TEMPLATE): irreversible', 'toggle');
end
