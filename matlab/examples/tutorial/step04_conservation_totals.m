%% Tutorial step 4 - conservation laws (automatic) and declared totals as the parameter
% A <-> B autocatalytic, A + B conserved. Exact: Tot = B + k2*B/(k0 + k1*B^2/(1+B^2)); folds at dTot/dB = 0.
%  Model reference: constructed teaching example (no published source)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step04_conservation_totals');
% model [BIFKIT]
model = bk_model_from_text({
    'A'' = -k0*A - k1*A*B^2/(1+B^2) + k2*B'
    'B'' =  k0*A + k1*A*B^2/(1+B^2) - k2*B'
    'total Tot = A + B'
    'par k0=0.05, k1=1, k2=1, Tot=3.1'
    'init A=3, B=0.1'}, 'name', 'conserved switch');
ra = bk_bifurcation(model, 'k0', [0.001 0.5], 'log_parameter', false);
bk_summary(ra);
rb = bk_bifurcation(model, 'Tot', [0.1 10]);
bk_summary(rb);
B = linspace(1e-4, 10, 2000001); Tot = B + B ./ (0.05 + B.^2 ./ (1 + B.^2));
d = diff(Tot); i = find(sign(d(1:end-1)) ~= sign(d(2:end)));
fprintf('folds in Tot found: %s   exact: %s\n', num2str(sort([rb.events(strcmp({rb.events.kind}, 'LP')).lam]), '%.5f '), ...
        num2str(sort(Tot(i + 1)), '%.5f '));
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.2]);
subplot(1, 2, 1); bk_plot(ra, 'B', 'ax', gca, 'title', '(a) parameter k0, Tot = 3.1');
subplot(1, 2, 2); bk_plot(rb, 'B', 'ax', gca, 'title', '(b) parameter Tot (declared total)');
bk_savefig(gcf, EX);   % save the figure
bk_runreport('step04_conservation_totals');
