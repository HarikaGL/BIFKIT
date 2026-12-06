%% BIFKIT applied to Ramesh & Krishnan, "Symmetry breaking meets multisite modification",
% eLife 2021;10:e65358. All parameter values from Appendix 2 (constants not listed there are 1).
%
% What this script does
%   1. Figure 2 (Case 1 / Case 2 symmetry breaking): steady-state diagrams in ATotal, the pitchfork, its
%      type, and the invariants (absolute concentration robustness) of the asymmetric branches compared
%      with the closed forms of Appendix 1.
%   2. Figure 3 and the figures of Appendix 2 (Case 3): Hopf points, pitchforks, folds.
%   3. Hopf analysis: first Lyapunov coefficient (super/subcritical), symmetric or symmetry-breaking Hopf
%      from the parity of the critical eigenvector, continuation of the periodic orbits with their
%      min/max, Floquet stability, growth of the period, and the spatiotemporal symmetry
%      x(t + T/2) = sigma x(t) of the orbits.
%
% compute_cycles = true (below) also computes the periodic orbits (slow, 10 to 40 minutes) and saves them;
% with false the saved orbits are read when they exist. This is the option --cycles of the Python script.
%
% Two ways to compute the steady states
%   Each diagram is computed by following the steady-state curves from many starting points (way 1; some
%   seconds per diagram). For mass-action models BIFKIT can in addition search for ALL steady states at 12
%   values of ATotal by homotopy continuation and confirm that each of them lies on a traced curve (way 2,
%   the option 'exhaustive' of bk_bifurcation, on by default for small models). For the models of this
%   article with 14 and 16 variables this search follows 2048 paths per value and takes 15 to 30 minutes
%   per diagram. This script therefore uses way 1 ('exhaustive', false).
%   verify = true (set it before running, as compute_cycles) also computes every diagram with way 2 and
%   compares the two results: number of physical branches, every physical bifurcation point, and the
%   number of steady states found by the homotopy search that lie on the traced curves. The comparison is
%   printed and saved in dual_phosphorylation_verify.txt (data folder). This is the option --verify of the
%   Python script.
% Output (group dual_phosphorylation, example dual_phosphorylation):
%   matlab/figures/dual_phosphorylation/dual_phosphorylation/dual_phosphorylation_<figure>.png
%   matlab/data/dual_phosphorylation/dual_phosphorylation/     results text and the cycles (<case>_cyc.mat)
%   matlab/logs/dual_phosphorylation/dual_phosphorylation/     Command Window output
% The panels carry letters (a), (b), ...; the log names the figure of the article that each panel reproduces.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);
if ~exist('compute_cycles', 'var'), compute_cycles = true; end
if ~exist('verify', 'var'), verify = false; end        % true: also compute every diagram with the search for all steady states (hours)
EX = bk_example('dual_phosphorylation', 'dual_phosphorylation');
LOG = fopen(bk_file(EX, 'data', 'dual_phosphorylation_results.txt'), 'w');
say = @(varargin) dp_say(LOG, varargin{:});

%% analytic invariants (Appendix 1); c = kb / (kub + k)
c = @(kb, kub, k) kb / (kub + k);
INV = struct();
% ordered, Case 1: Ap = k1 / (c2 (k2 - k1))
INV.Fig2A = struct('Ap', 0.1 / (c(1, 1, 0.5) * (0.5 - 0.1)));
% random system 1, Case 1: root of eq. (16)
f16 = @(c1, c2, d1, k1, k2, a1, a2) c1 * k1 * a2 / (-((k1 - k2) * c1 - d1 * k2) * c2 * a2 - c2 * d1 * k2 * a1);
INV.Fig2B = struct('A01', f16(c(1, 1, 0.1), c(1, 1, 1), c(1, 1, 0.25), 0.1, 1, 0.25, 0.4));
INV.Fig2C = struct('A01', 0.2222, 'A10', 1.25);          % system 3, Case 1 (Appendix 1)
INV.Fig2D = struct('A00', 2.948, 'A11', 0.9396);         % system 3, Case 2
INV.Fig2E = struct('A00', 0.1579, 'A11', 0.06604);       % mixed random 2, Case 2
% random system 1, Case 3: A01 + A10 = -(c1c2k1k2 + c3c4k3k4) / (c2c4((c1k1 - (c1+c3)k4)k2 + c3k3k4))
f3 = @(c1, c2, c3, c4, k1, k2, k3, k4) -(c1*c2*k1*k2 + c3*c4*k3*k4) / (c2*c4*((c1*k1 - (c1 + c3)*k4)*k2 + c3*k3*k4));
INV.Fig3A1 = struct('Apartial', f3(c(100, 1, 100), c(1, 1, 2), c(100, 1, 0.01), c(0.1, 1, 20), 100, 2, 0.01, 20));
INV.Fig3A2 = INV.Fig3A1;

%% the cases: key, model, symmetry, upper end of the range, pair of mirror variables, invariant variables, title
CASES = { ...
    'Fig2A',  'ordered', 'ordered_case1', 20, {'A', 'App'},   {'Ap'},         'Fig 2A  ordered DSP, Case 1'
    'Fig2B',  'system1', 'sys1_case1',    20, {'A00', 'A11'}, {'A01', 'A10'}, 'Fig 2B  random sys 1, Case 1'
    'Fig2C',  'system3', 'sys3_case1',    20, {'A00', 'A11'}, {'A01', 'A10'}, 'Fig 2C  random sys 3, Case 1'
    'Fig2D',  'system3', 'sys3_case2',    20, {'A01', 'A10'}, {'A00', 'A11'}, 'Fig 2D  random sys 3, Case 2'
    'Fig2E',  'mixed2',  'mixed2_case2',  20, {'A01', 'A10'}, {'A00', 'A11'}, 'Fig 2E  mixed random 2, Case 2'
    'Fig3A1', 'system1', 'sys1_case3',    30, {'A00', 'A11'}, {'Apartial'},   'Fig 3A-1  sys 1, Case 3 (Hopf + pitchfork)'
    'Fig3A2', 'system1', 'sys1_case3',    40, {'A00', 'A11'}, {'Apartial'},   'Fig 3A-2  sys 1, Case 3 (pitchfork)'
    'Fig3B1', 'system3', 'sys3_case3',    30, {'A00', 'A11'}, {'Aends'},      'Fig 3B-1  sys 3, Case 3 (Hopf)'
    'Fig3B2', 'system3', 'sys3_case3',    60, {'A00', 'A11'}, {'Aends'},      'Fig 3B-2  sys 3, Case 3 (pitchfork)'
    'App2A',  'system1', 'sys1_case3',    40, {'A00', 'A11'}, {'Apartial'},   'App 2-fig 2A  sys 1 (Hopf)'
    'App2C',  'system1', 'sys1_case3',    30, {'A00', 'A11'}, {'Apartial'},   'App 2-fig 2  sys 1 (supercritical pitchfork)'
    'App7L',  'system1', 'sys1_case3',    30, {'A00', 'A11'}, {'Apartial'},   'App fig  sys 1 (Hopf + pitchfork)'};
HOPF_CASES = {'Fig3A1', 'Fig3B1', 'App2A', 'App7L'};
keys = CASES(:, 1)';

R = struct(); MODELS = struct();
VER = {};                                               % comparison of the two ways, one entry per diagram (verify = true)
t0 = tic;
for q = 1:size(CASES, 1)
    key = CASES{q, 1}; hi = CASES{q, 4}; invs = CASES{q, 6};
    m = dp_models('model', CASES{q, 2}); swap = dp_models('symmetry', CASES{q, 3}); p = dp_models('parameters', key);
    % test whether swapping the variables leaves the equations unchanged (error near 1e-16: a symmetry) [BIFKIT]
    err = bk_check_symmetry(m, swap, p);
    % (way 1: the curves are followed from many starting points; 'exhaustive', false leaves out the search
    % for all steady states by homotopy, which takes 15 to 30 minutes per diagram for these models)
    r = bk_bifurcation(m, 'ATotal', [0.01 hi], 'parameters', p, 'exhaustive', false);
    R.(key) = r; MODELS.(key) = m;
    if verify
        tv = tic;
        rv = bk_bifurcation(m, 'ATotal', [0.01 hi], 'parameters', p, 'exhaustive', true);
        VER{end+1} = dp_compare_ways(key, r, rv, hi, toc(tv)); %#ok<SAGROW>
    end
    say('\n================ %s   (symmetry %s: equivariance error %.1e)\n', CASES{q, 7}, CASES{q, 3}, err);
    say('%s\n', bk_describe(r));
    if ~isempty(r.events)
        [~, ord] = sort([r.events.lam]);
        for e = r.events(ord)
            if ~bkx_physical(r.sys, e.x', e.lam), continue; end
            extra = '';
            if strcmp(e.kind, 'HB') && isfield(e.info, 'l1')
                extra = sprintf('  l1 = %.4g (%s), period %.4g', e.info.l1, e.info.criticality, 2 * pi / e.info.omega);
            end
            say('   %s  ATotal = %.6g%s\n', e.kind, e.lam, extra);
        end
    end
    for d = bk_symmetry_analysis(r, swap)
        if ~d.physical, continue; end
        if strcmp(d.event, 'LP') && ~d.symmetric_state && isempty(strfind(d.classification, 'vertex'))
            say('   -> %s %.5g: %s\n', d.event, d.lam, d.classification);
        else
            say('   -> %s %.5g: %s  [critical eigenvector %s]\n', d.event, d.lam, d.classification, d.eigenvector);
        end
    end
    S = bkx_perm_matrix(m, swap);
    for iv = 1:numel(invs)
        v = invs{iv}; vv = [];
        for b = r.branches
            asym = sqrt(sum((b.x * S' - b.x).^2, 2)) ./ sqrt(sum(b.x.^2, 2)) > 1e-3;
            sel = asym & b.physical(:) & b.lam(:) <= hi;
            % values of a variable or aux output along the branch
            if nnz(sel) > 3, vv = [vv; bk_output(r.num, v, b.x(sel, :), b.lam(sel))]; end %#ok<AGROW>   [BIFKIT]
        end
        if ~isempty(vv)
            spread = (max(vv) - min(vv)) / max(abs(mean(vv)), 1e-300);
            % called invariant only when it is constant to 1e-3 (Aends in Fig 3B-2 varies by 9 %)
            if spread <= 1e-3, word = 'invariant on asymmetric states'; else, word = 'NOT constant on asymmetric states'; end
            ref = '';
            if isfield(INV, key) && isfield(INV.(key), v), ref = sprintf(';  Appendix 1 closed form: %.6g', INV.(key).(v)); end
            say('   %s: %s = %.6g (relative spread %.1e)%s\n', word, v, mean(vv), spread, ref);
        end
    end
end
say('\nsteady-state part: %.0f s\n', toc(t0));
if verify
    fv = fopen(bk_file(EX, 'data', 'dual_phosphorylation_verify.txt'), 'w');
    say2 = @(varargin) dp_say([LOG fv], varargin{:});
    say('\n================ the two ways compared\n');
    say2('Dual phosphorylation: every diagram computed in two ways\n');
    say2('way 1: steady-state curves followed from many starting points (''exhaustive'', false)\n');
    say2('way 2: in addition all steady states by homotopy at 12 values of ATotal (''exhaustive'', true)\n\n');
    n_same = 0;
    for q = 1:numel(VER)
        v = VER{q}; word = 'DIFFERENT'; if v.same, word = 'SAME'; n_same = n_same + 1; end
        say2('%s: %s   (way 2: %.0f s)\n', v.key, word, v.seconds);
        say2('   physical branches: way 1 %d, way 2 %d\n', v.n1, v.n2);
        say2('   physical bifurcation points, way 1: %s\n', v.e1);
        say2('   physical bifurcation points, way 2: %s\n', v.e2);
        say2('   homotopy search: %d physical steady states at %d values of ATotal, %d of them on the traced curves\n', v.found, v.values, v.on);
    end
    say2('\n%d of %d diagrams are the same in both ways\n', n_same, numel(VER));
    fclose(fv);
end

%% figure: the panels of Figure 2 [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 8.5]);
for q = 1:5
    ax = subplot(2, 3, q);
    dp_panel(ax, R.(keys{q}), MODELS.(keys{q}), INV, keys{q}, CASES{q, 5}, CASES{q, 6}, CASES{q, 7}, [], false);
end
bk_savefig(gcf, EX, 'figure2_case1_case2'); close(gcf);   % save the figure

%% periodic orbits born at the Hopf points [BIFKIT]
CYC = struct();
for q = 1:numel(HOPF_CASES)
    key = HOPF_CASES{q};
    file = bk_file(EX, 'data', sprintf('dual_phosphorylation_%s_cyc.mat', key));
    CYC.(key) = [];
    if compute_cycles
        r = R.(key); m = MODELS.(key);
        hb = r.events(strcmp({r.events.kind}, 'HB')); hb = hb(1);
        t = tic;
        cy = bk_limit_cycles(r, hb, 'max_steps', 300, 'rtol', 1e-8, 'atol', 1e-11, 'ds_max', 0.2, 't_max_factor', 15, 'verbose', true);
        swap = dp_models('symmetry', CASES{strcmp(keys, key), 3});
        sts = zeros(size(cy.orbits, 1), 2);
        for i = 1:size(cy.orbits, 1)
            [sts(i, 1), sts(i, 2)] = bk_spatiotemporal_symmetry(m, swap, cy.orbits{i, 2}, cy.orbits{i, 3});
        end
        cyc = struct('lam', cy.lam, 'period', cy.period, 'xmin', cy.xmin, 'xmax', cy.xmax, 'stable', cy.stable, ...
                     'events', cy.events, 'orbits', {cy.orbits}, 'end', cy.end, 'mults', {cy.multipliers}, ...
                     'hopf_lam', hb.lam, 'l1', hb.info.l1, 'sts', sts, 'var_names', {m.var_names});
        bkx_save(file, 'cyc');
        say('   cycles %s: %d orbits in %.0f s, end: %s\n', key, numel(cy.lam), toc(t), cy.end);
        CYC.(key) = cyc;
    elseif exist(file, 'file')
        Z = load(file); CYC.(key) = Z.cyc;
    end
end
say('\n================ periodic orbits born at the Hopf points\n');
for q = 1:numel(HOPF_CASES)
    key = HOPF_CASES{q}; cy = CYC.(key);
    if isempty(cy), say('   %s: not computed (set compute_cycles = true)\n', key); continue; end
    [~, i] = max(cy.period);
    lpc = '';
    for e = cy.events, if strcmp(e.kind, 'LPC'), lpc = [lpc, sprintf(' %.6g', e.lam)]; end, end %#ok<AGROW>
    if isempty(lpc), lpc = ' none'; end
    say('   %s: Hopf at %.5g, l1 = %.3g;  %d orbits, ATotal %.5g..%.5g, period %.4g -> %.4g; stable: %d; folds of cycles:%s; end: %s\n', ...
        key, cy.hopf_lam, cy.l1, numel(cy.lam), min(cy.lam), max(cy.lam), cy.period(1), cy.period(i), all(cy.stable), lpc, cy.end);
    sh = median(cy.sts(:, 1));
    if abs(sh - 0.5) < 0.02
        say('      spatiotemporal symmetry: best shift tau/T = %.3f (mismatch <= %.1e)  -> x(t + T/2) = sigma x(t)\n', sh, max(cy.sts(:, 2)));
    else
        say('      spatiotemporal symmetry: shift %.3f\n', sh);
    end
end

%% figure: Figure 3 and the appendix panels [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 20 8.8]);
list = {'Fig3A1', 'Fig3A2', 'Fig3B1', 'Fig3B2', 'App2A', 'App2C', 'App7L'};
for q = 1:numel(list)
    k = find(strcmp(keys, list{q}), 1); cyc = [];
    if isfield(CYC, list{q}), cyc = CYC.(list{q}); end
    ax = subplot(2, 4, q);
    dp_panel(ax, R.(list{q}), MODELS.(list{q}), INV, list{q}, CASES{k, 5}, CASES{k, 6}, CASES{k, 7}, cyc, true);
end
bk_savefig(gcf, EX, 'figure3_case3_hopf_pitchfork'); close(gcf);   % save the figure

%% figure: details of the Hopf bifurcation of Fig 3A-1 [BIFKIT]
if isfield(CYC, 'Fig3A1') && ~isempty(CYC.Fig3A1)
    cy = CYC.Fig3A1; m = MODELS.Fig3A1; r = R.Fig3A1;
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 13 9]);
    ax = subplot(2, 2, 1); hold(ax, 'on');
    vs = {'A00', 'A01'};                         % A11 and A10 trace the same curves by symmetry
    for i = 1:2
        bk_plot(r, vs{i}, 'ax', ax, 'color', dp_colour(vs{i}), 'show_nonphysical', false, 'label', vs{i});
        dp_cyc_plot(ax, cy, m, vs{i}, dp_colour(vs{i}));
    end
    xlim(ax, [8 16]); set(ax, 'YScale', 'log'); ylim(ax, [1e-4 30]);
    ylabel(ax, 'concentration');
    bk_panel_label(ax, '(a)');
    ax = subplot(2, 2, 2);
    lp = [];
    for e = r.events, if strcmp(e.kind, 'LP') && bkx_physical(r.sys, e.x', e.lam), lp(end+1) = e.lam; end, end %#ok<AGROW>   [BIFKIT]
    lam_sn = min(lp); d = lam_sn - cy.lam(:);
    loglog(ax, d, cy.period, 'o-', 'MarkerSize', 8); hold(ax, 'on');
    ds = sort(d); sel = d <= ds(min(13, numel(d)));
    if nnz(sel) > 3
        pf = polyfit(log(d(sel)), log(cy.period(sel)), 1);
        loglog(ax, d(sel), exp(polyval(pf, log(d(sel)))), 'k--', 'DisplayName', sprintf('slope %.2f', pf(1)));
        say('   Fig3A1 period ~ (ATotal_SN - ATotal)^%.2f over the 13 orbits closest to the folds; -1/2 is the saddle-node-on-invariant-circle law\n', pf(1));
    end
    xlabel(ax, sprintf('%.4f - ATotal  (distance to the asymmetric folds)', lam_sn)); ylabel(ax, 'period');
    bk_panel_label(ax, '(b)');
    % time series of one orbit: A00(t) and A11(t + T/2)
    ax = subplot(2, 2, 3); hold(ax, 'on');
    o = cy.orbits(floor(size(cy.orbits, 1) / 2) + 1, :); tt = o{2}(:); X = o{3}; T = tt(end);
    names = {'A00', 'A11', 'A01', 'A10'};
    for i = 1:4
        j = find(strcmp(m.var_names, names{i}), 1);
        plot(ax, [tt; tt + T] / T, [X(:, j); X(:, j)], 'Color', dp_colour(names{i}), 'DisplayName', names{i});
    end
    j11 = find(strcmp(m.var_names, 'A11'), 1); sh = floor(numel(tt) / 2);
    y = circshift(X(:, j11), -sh);
    plot(ax, [tt; tt + T] / T, [y; y], 'k:', 'LineWidth', 3, 'DisplayName', 'A11(t + T/2)');
    xlabel(ax, 't / T'); ylabel(ax, 'concentration');
    bk_panel_label(ax, '(c)');
    say('   panel (c) of the Hopf details: orbit at ATotal = %.4g (T = %.4g): A00(t) = A11(t + T/2)\n', o{1}, T);
    ax = subplot(2, 2, 4);
    mm = zeros(numel(cy.mults), 3);
    for i = 1:numel(cy.mults)
        a = sort(abs(cy.mults{i}(:)), 'descend'); a(end+1:3) = NaN; mm(i, :) = a(1:3)';
    end
    semilogy(ax, cy.lam, mm, '.-'); hold(ax, 'on'); yline(ax, 1, 'k', 'LineWidth', 1.5);
    xlabel(ax, 'ATotal'); ylabel(ax, '|Floquet multiplier| (3 largest nontrivial)');
    bk_panel_label(ax, '(d)');
    bk_savefig(gcf, EX, 'hopf_details_fig3A1'); close(gcf);   % save the figure
end
say('\ntotal %.0f s\n', toc(t0));
fclose(LOG);
bk_runreport('dual_phosphorylation');
