%% Tutorial step 1 - a bistable switch: folds (LP), hysteresis window, CSV output
% x' = a0 + s - d1*x + b1*y^4/(1+y^4),  y' = x - y.  Exact folds: ds/dy = 0 on s = y - a0 - b1*y^4/(1+y^4).
%  Model reference: constructed teaching example (no published source)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step01_fold_switch');

%% 1. the model as text (same format as bifkit.py) [BIFKIT]
model = bk_model_from_text({
    'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4)'
    'y'' = x - y'
    'par a0=0.05, d1=1, b1=1.5, s=0.2'
    'init x=0.1, y=0.1'}, 'name', 'positive-feedback switch');

%% 2. one call: parameter and range [BIFKIT]
res = bk_bifurcation(model, 's', [0 1]);

%% 3. read the result [BIFKIT]
bk_summary(res);
disp(bk_windows(res));

%% 4. check against the exact folds
g = @(y) 1 - 1.5 * 4 * y.^3 ./ (1 + y.^4).^2;
yy = [fzero(g, [0.3 0.9]), fzero(g, [0.9 2])];
exact = sort(yy - 0.05 - 1.5 * yy.^4 ./ (1 + yy.^4));
found = sort([res.events(strcmp({res.events.kind}, 'LP')).lam]);
fprintf('folds found : %s\nfolds exact : %s\n', num2str(found, '%.6f '), num2str(exact, '%.6f '));

%% 5. plot and save [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.2]);
subplot(1, 2, 1); bk_plot(res, 'y', 'ax', gca, 'title', 'switch: y');
subplot(1, 2, 2); bk_plot(res, 'x', 'ax', gca, 'title', 'switch: x');
bk_savefig(gcf, EX);   % save the figure
bk_to_csv(res, bk_file(EX, 'data', 'step01_fold_switch.csv'));

%% 6. phase portraits in the (x, y) plane: below, inside and above the bistable window [BIFKIT]
% phase portrait at one parameter value: trajectories, steady states (stable filled, unstable open) and nullclines
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 16 4.6]);
subplot(1, 3, 1); bk_phase_portrait(res, 'x', 'y', 0.05, 'ax', gca);
subplot(1, 3, 2); bk_phase_portrait(res, 'x', 'y', 0.25, 'ax', gca);
subplot(1, 3, 3); bk_phase_portrait(res, 'x', 'y', 0.60, 'ax', gca);
fprintf('phase portraits: (a) s = 0.05, (b) s = 0.25, (c) s = 0.6\n');
bk_savefig(gcf, EX, 'phase_portrait');   % save the figure

%% 7. (optional) fold loci in a second parameter (parfor over the b1 values) [BIFKIT]
pts = bk_two_parameter_scan(model, 's', [-0.6 1.5], 'b1', linspace(0.9, 2.0, 12));
bk_plot_two_parameter(pts, 's', 'b1'); title('fold loci in (s, b1): the window closes at a cusp');
bk_savefig(gcf, EX, 'two_parameter');   % save the figure
bk_runreport('step01_fold_switch');
