%% Tutorial step 5 - reflection symmetry: symmetry-breaking pitchfork, its type, the invariant
% Ordered double phosphorylation (Ramesh & Krishnan, eLife 2021, Fig 2A). Exact: Ap = 0.375 on
% every asymmetric state.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step05_symmetry');
% model [BIFKIT]
model = bk_model_from_text({
    'A''    = -kb1*A*K + kub1*AK + k4*ApP'
    'Ap''   = -kb2*Ap*K - kb4*Ap*P + k1*AK + kub2*ApK + kub4*ApP + k3*AppP'
    'App''  = -kb3*App*P + k2*ApK + kub3*AppP'
    'AK''   = kb1*A*K - (kub1 + k1)*AK'
    'ApK''  = kb2*Ap*K - (kub2 + k2)*ApK'
    'AppP'' = kb3*App*P - (kub3 + k3)*AppP'
    'ApP''  = kb4*Ap*P - (kub4 + k4)*ApP'
    'K''    = -kb1*A*K + (kub1 + k1)*AK - kb2*Ap*K + (kub2 + k2)*ApK'
    'P''    = -kb3*App*P + (kub3 + k3)*AppP - kb4*Ap*P + (kub4 + k4)*ApP'
    'total ATotal = A + Ap + App + AK + ApK + AppP + ApP'
    'total KTotal = K + AK + ApK'
    'total PTotal = P + AppP + ApP'
    'par k1=0.1, k2=0.5, k3=0.1, k4=0.5, kb1=1, kb2=1, kb3=1, kb4=1, kub1=1, kub2=1, kub3=1, kub4=1'
    'par ATotal=1, KTotal=0.1, PTotal=0.1'
    'init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1'}, 'name', 'ordered DSP');
swap = {'A', 'App'; 'AK', 'AppP'; 'ApK', 'ApP'; 'K', 'P'};
fprintf('equivariance error: %.2g\n', bk_check_symmetry(model, swap));
res = bk_bifurcation(model, 'ATotal', [0.01 10]);
bk_summary(res);
for d = bk_symmetry_analysis(res, swap)
    fprintf('  %s at ATotal = %.5g: %s (eigenvector %s)\n', d.event, d.lam, d.classification, d.eigenvector);
end
iA = find(strcmp(model.var_names, 'A')); iApp = find(strcmp(model.var_names, 'App')); iAp = find(strcmp(model.var_names, 'Ap'));
v = [];
for b = res.branches, v = [v; b.x(abs(b.x(:, iA) - b.x(:, iApp)) > 1e-2, iAp)]; end %#ok<AGROW>
fprintf('Ap on asymmetric states: %.6f .. %.6f (Appendix 1: 0.375)\n', min(v), max(v));
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.2]);
subplot(1, 2, 1); bk_plot(res, 'A', 'ax', gca, 'title', 'A');
subplot(1, 2, 2); bk_plot(res, 'App', 'ax', gca, 'title', 'App (the mirror image of A)');
bk_savefig(gcf, EX);   % save the figure
bk_runreport('step05_symmetry');
