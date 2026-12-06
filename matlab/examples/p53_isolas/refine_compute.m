%% Refinements (run after fig35689_compute.m): finer scans near codimension-2 points, Fig 8 at the
%  alpha0 implied by the paper's listed values, Fig 3(b) grid points re-checked on a wider alpha0
%  range, and a densely sampled alpha0 = 0.052 isola of cycles for the multipliers at A and B.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'refine_compute');
dd = EX.data; if ~exist(dd, 'dir'), mkdir(dd); end
m2 = p53_model2(); m3 = p53_model3(); ns = {'simulate_seeds', false};
% Fig 6: near CP/BT2/GH1, GH2 and BT1 [BIFKIT]
scan_loci(m2, 'a0', [1e-3 0.5], 'a2', [3.2:0.02:3.7, 1.8:0.05:2.2, 12.5:0.1:13.5], struct(), fullfile(dd, 'fig6.mat'), ns{:});
fprintf('fig6 refined\n');
% Fig 5(c): near the isola centres
scan_loci(m2, 'a0', [1e-3 3], 'g3', 0.136:0.001:0.146, struct('a1', 2), fullfile(dd, 'fig5c_a1_2.mat'), ns{:});
scan_loci(m2, 'a0', [1e-3 3], 'g3', 0.074:0.001:0.082, struct('a1', 1.5), fullfile(dd, 'fig5c_a1_1.5.mat'), ns{:});
fprintf('fig5c refined\n');
% Fig 8: computed at alpha0 = 0.038222 in fig35689_compute.m (implied by the paper's listed values)
% Fig 3(b): points whose fold pair did not close inside alpha0 <= 3
f = fullfile(dd, 'fig3b.mat'); S = load(f); G = S.G;
if size(G, 2) < 4, G(:, 4) = G(:, 3); end
for i = find(G(:, 3) == 3 & G(:, 4) == 3)'
    r = bk_bifurcation(m2, 'a0', [1e-3 100], 'parameters', struct('a1', G(i, 2), 'g3', G(i, 1)), ns{:});
    [~, lab] = bk_shapes(r, 'x'); code = 3;
    if ~isempty(strfind(lab, 'isola')), code = 1; elseif ~isempty(strfind(lab, 'mushroom')), code = 2; end
    G(i, 4) = code; save(f, 'G', '-v7'); fprintf('fig3b recheck g3=%g a1=%g: %s\n', G(i, 1), G(i, 2), lab);
end
% Fig 4: dense isola at alpha0 = 0.052
f = fullfile(dd, 'fig4_dense052.mat');
if ~exist(f, 'file')
    r = bk_bifurcation(m2, 'g3', [0.002 0.1], 'parameters', struct('a0', 0.052, 'a1', 3));
    o = r.oscillations; [~, k] = min(abs([o.lam] - 0.02));
    cy = bk_limit_cycles(r, o(k), 'max_steps', 2000, 'ds_max', 0.01);
    save(f, 'cy', '-v7'); fprintf('dense isola: %d orbits, %s\n', numel(cy.lam), cy.end);
end
bk_runreport(EX.run);
