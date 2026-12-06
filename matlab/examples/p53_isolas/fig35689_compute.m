%% Figs 3, 5, 6, 8, 9 of Xu et al. (2026) - computation (results saved in matlab/data/p53_isolas/p53_study/, resumable).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig35689_compute');
m2 = p53_model2(); m3 = p53_model3(); dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
ns = {'simulate_seeds', false};
%% Fig 5(a,b): alpha0 diagrams, alpha1 = 2, gamma3 = 0.05 ... 0.09 [BIFKIT]
f = fullfile(dd, 'fig5ab.mat');
if ~exist(f, 'file')
    R5 = {}; g3s = [0.05 0.06 0.07 0.08 0.09];
    for g3 = g3s, R5{end+1} = bk_bifurcation(m2, 'a0', [1e-3 3], 'parameters', struct('a1', 2, 'g3', g3)); end %#ok<SAGROW>   [BIFKIT]
    save(f, 'R5', 'g3s', '-v7'); fprintf('fig5ab done\n');
end
%% Fig 5(c): fold loci in (alpha0, gamma3) for alpha1 = 1.5 and 2
for a1 = [1.5 2]
    scan_loci(m2, 'a0', [1e-3 3], 'g3', [0.002:0.004:0.03, 0.035:0.005:0.16], struct('a1', a1), ...
              fullfile(dd, sprintf('fig5c_a1_%g.mat', a1)), ns{:});
end
fprintf('fig5c done\n');
%% Fig 3(a): alpha0 diagrams at gamma3 = 0.095 and 0.105; alpha1 = 3 (set (6)) and alpha1 = 2.3
f = fullfile(dd, 'fig3a.mat');
if ~exist(f, 'file')
    R3 = {}; C3 = {}; cases = [3 0.095; 3 0.105; 2.3 0.095; 2.3 0.105];
    for q = 1:size(cases, 1)
        r = bk_bifurcation(m2, 'a0', [1e-3 3], 'parameters', struct('a1', cases(q, 1), 'g3', cases(q, 2)));
        cyc = {};
        for e = r.events
            if strcmp(e.kind, 'HB') && bkx_physical(r.sys, e.x', e.lam)
                cy = bk_limit_cycles(r, e, 'max_steps', 300);
                if ~isempty(cy.lam), cyc{end+1} = cy; end %#ok<SAGROW>
            end
        end
        R3{q} = r; C3{q} = cyc; %#ok<SAGROW>
    end
    save(f, 'R3', 'C3', 'cases', '-v7'); fprintf('fig3a done\n');
end
%% Fig 3(b): bifkit check of the isola region in the (gamma3, alpha1) plane
f = fullfile(dd, 'fig3b.mat');
G = []; if exist(f, 'file'), S = load(f); G = S.G; end
for a1 = [1.2 1.6 2.0 2.4 2.8 3.2]
    for g3 = [0.005 0.02 0.04 0.06 0.08 0.10 0.12 0.15]
        if ~isempty(G) && any(abs(G(:, 1) - g3) < 1e-12 & abs(G(:, 2) - a1) < 1e-12), continue; end
        r = bk_bifurcation(m2, 'a0', [1e-3 3], 'parameters', struct('a1', a1, 'g3', g3), ns{:});
        [~, lab] = bk_shapes(r, 'x');
        code = 0;                                 % 0 no folds, 1 isola, 2 mushroom, 3 other folds
        if ~isempty(strfind(lab, 'isola')), code = 1;
        elseif ~isempty(strfind(lab, 'mushroom')), code = 2;
        elseif any(strcmp({r.events.kind}, 'LP')), code = 3; end
        G(end+1, :) = [g3, a1, code]; save(f, 'G', '-v7');
        fprintf('fig3b g3=%g a1=%g: %s\n', g3, a1, lab);
    end
end
%% Fig 6: fold and Hopf loci in (alpha0, alpha2), set (6)
scan_loci(m2, 'a0', [1e-3 0.5], 'a2', linspace(0.5, 15, 59), struct(), fullfile(dd, 'fig6.mat'), ns{:});
fprintf('fig6 done\n');
%% Fig 8: 3D model, k5 diagrams for several alpha0
f = fullfile(dd, 'fig8.mat');
if ~exist(f, 'file')
    R8 = {}; a0s = [0.038222 0.1 0.4 1.0];
    for a0 = a0s
        R8{end+1} = bk_bifurcation(m3, 'k5', [0.01 1], 'parameters', struct('a0', a0), 'constraints', {'w'}); %#ok<SAGROW>   [BIFKIT]
    end
    save(f, 'R8', 'a0s', '-v7'); fprintf('fig8 done\n');
end
%% Fig 9(c,d): alpha0 diagram at k5 = 0.4 and k5 = 0.461867
f = fullfile(dd, 'fig9cd.mat');
if ~exist(f, 'file')
    R9 = {}; k5s = [0.4 0.461867];
    for k5 = k5s
        R9{end+1} = bk_bifurcation(m3, 'a0', [1e-4 1], 'parameters', struct('k5', k5), 'constraints', {'w'}); %#ok<SAGROW>   [BIFKIT]
    end
    save(f, 'R9', 'k5s', '-v7'); fprintf('fig9cd done\n');
end
%% Fig 9(a,b): fold and Hopf loci in (alpha0, k5)
scan_loci(m3, 'a0', [1e-4 30], 'k5', [0.1 0.13 0.14 0.142 0.143 0.145 0.15:0.025:0.6 0.605 0.61 0.615 0.617 0.618 0.62 0.63], ...
          struct(), fullfile(dd, 'fig9ab.mat'), 'constraints', {'w'}, ns{:});
fprintf('fig9ab done\n');
bk_runreport(EX.run);
