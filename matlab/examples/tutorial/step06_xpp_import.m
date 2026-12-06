%% Tutorial step 6 - a published model from its XPPAUT file (HSP90, PLoS ONE 2012)
% XPP import (case-insensitive), parameter overrides, constraints (free species >= 0),
% mushroom, Hopf point and an isola.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step06_xpp_import');
% read the model from an XPPAUT .ode file [BIFKIT]
model = bk_model_from_xpp(fullfile(here, '..', 'models', 'pone_xppaut_HSP90.ode'));
fig7 = struct('hsf1tot', 288.742, 'hsetot', 1323.216, 'pp5tot', 92.0, 'mk3tot', 39.07797, 'kh2', 0.00013, 'kh22', 0.00006, ...
    'kh3', 0.00807, 'kh33', 0.00645, 'kh4', 0.0004, 'kh44', 0.00001, 'kd', 0.065, 'k1', 1.6, 'k11', 1.05061, 'k2', 0.08, ...
    'k3', 5.28762, 'k33', 1.06534, 'k4', 0.12916, 'h1', 0.36241, 'h11', 0.25773, 'h2', 0.94724, 'h3', 0.06404, 'h33', 0.00099, ...
    'h4', 0.02342, 'h44', 0.013, 'h5', 0.06271, 'h6', 0.53447, 'h66', 0.00128, 'k5', 0.02391, 'k55', 0.00084, 'k6', 2.88988, ...
    'h7', 0.00829, 'h77', 0.0064, 'h8', 0.01778, 'h9', 0.05795, 'h99', 0.013, 'k7', 0.01644, 'k77', 0.00088, 'k8', 2.39472, ...
    'h10', 0.06349, 'h101', 0.01089, 'h111', 0.06264, 'h12', 0.06391, 'h121', 0.00844, 'kl1', 8.73649, 'kl11', 1.2, ...
    'kl2', 0.00109, 'kl21', 0.05428, 'kd1', 0.0065, 'kd2', 0.35868);
free = {'mk3', 'pp5', 'hsf1', 'hse'};
r7 = bk_bifurcation(model, 'kstress', [0.001 1.5], 'parameters', fig7, 'constraints', free, 'log_parameter', false);
bk_summary(r7);
fig11 = fig7; fig11.k2 = 0.038;
r11 = bk_bifurcation(model, 'kstress', [0.001 1.5], 'parameters', fig11, 'constraints', free, 'log_parameter', false);
bk_summary(r11);
v = model.var_names{end};
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.2]);
subplot(1, 2, 1); bk_plot(r7, v, 'ax', gca, 'title', 'Fig 7 parameters: mushroom + Hopf');
subplot(1, 2, 2); bk_plot(r11, v, 'ax', gca, 'title', 'k2 = 0.038: isola');
bk_savefig(gcf, EX);   % save the figure
bk_runreport('step06_xpp_import');
