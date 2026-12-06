%% Tutorial step 2 - pitchfork: branch point (BP), automatic branch switching, signed variables
% x' = mu*x - x^3, y' = -y + x^2 : branches x = +-sqrt(mu) born at mu = 0.
%  Model reference: pitchfork normal form, Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 3.4
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step02_pitchfork');
% the struct form of a model (the Python dict form) [BIFKIT]
model = bk_model(struct('x', 'mu*x - x**3', 'y', '-y + x**2'), ...
                 'parameters', struct('mu', 0.5), 'initial', struct('x', 0, 'y', 0), 'name', 'pitchfork');
res = bk_bifurcation(model, 'mu', [-1 1], 'positive', false);
bk_summary(res);
bp = res.events(strcmp({res.events.kind}, 'BP'));
fprintf('branch point at mu = %.3g (exact 0)\n', bp(1).lam);
fprintf('type: %s\n', bk_pitchfork_type(res, bp(1)));
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.5 4.2]); bk_plot(res, 'x', 'ax', gca, 'title', 'pitchfork: x');
bk_savefig(gcf, EX);   % save the figure

%% phase portraits in the (x, y) plane, before and after the branch point [BIFKIT]
% phase portrait at one parameter value: trajectories, steady states (stable filled, unstable open) and nullclines
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.6]);
win = {'xlim', [-1.5 1.5], 'ylim', [-0.5 1.5]};       % the same window in both panels (x can be negative)
subplot(1, 2, 1); bk_phase_portrait(res, 'x', 'y', -0.5, 'ax', gca, win{:});
subplot(1, 2, 2); bk_phase_portrait(res, 'x', 'y', 0.5, 'ax', gca, win{:});
fprintf('phase portraits: (a) mu = -0.5, (b) mu = 0.5\n');
bk_savefig(gcf, EX, 'phase_portrait');   % save the figure
bk_runreport('step02_pitchfork');
