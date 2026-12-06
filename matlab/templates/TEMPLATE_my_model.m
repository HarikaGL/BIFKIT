%% TEMPLATE: bifurcation diagram of YOUR model with bifkit (MATLAB)
% Edit the three marked blocks and run section by section (Ctrl+Enter) or the whole file.
% Copy this file anywhere inside the matlab/ folder of BIFKIT, or put matlab/bifkit on the MATLAB path.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
if exist('bk_bifurcation', 'file') ~= 2, addpath(fullfile(here, '..', 'bifkit')); end   % the BIFKIT functions (matlab/bifkit)
EX = bk_example('my_models', 'my_model');

%% >>> 1. YOUR MODEL [BIFKIT] --------------------------------------------------------------------------
% One statement per line (same format as bifkit.py):  x' = ... (or dx/dt = ...), name = ...
% (definition), par a=1, b=2, init x=0.1, f(x,k) = ... (user function), aux name = ...,
% total T = x + y (conserved total usable as parameter). '#' starts a comment.
model = bk_model_from_text({
    '# example: genetic toggle switch with an inducer s acting on u'
    'u'' = s + a1/(1 + v^n1) - u'
    'v'' = a2/(1 + u^n2) - v'
    'par s=0, a1=4, a2=4, n1=3, n2=3'
    'init u=0.1, v=3'}, 'name', 'my model');
% ...or an XPPAUT file:   model = bk_model_from_xpp('my_model.ode');

%% >>> 2. WHAT TO VARY -------------------------------------------------------------------------
parameter = 's';                 % bifurcation parameter
prange = [0 3];                  % its range
overrides = struct();            % other parameter values for this run, e.g. struct('a1', 5)
plot_vars = {'u', 'v'};          % variables / definitions / aux outputs to plot
constraints = {};                % e.g. {'free_enzyme'}: definitions that must stay >= 0
portrait_at = 0.3;               % parameter value of the phase portrait of the first two plot_vars ([]: no portrait)

%% >>> 3. RUN [BIFKIT] -----------------------------------------------------------------------------------
res = bk_bifurcation(model, parameter, prange, 'parameters', overrides, 'constraints', constraints);
bk_summary(res);
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.5 * numel(plot_vars), 4.2]);
for k = 1:numel(plot_vars)
    subplot(1, numel(plot_vars), k); bk_plot(res, plot_vars{k}, 'ax', gca);
end
bk_to_csv(res, bk_file(EX, 'data', [EX.name, '.csv']));
% Hopf points -> limit cycles with min/max amplitude, and how the cycle branch ends
for e = res.events
    if strcmp(e.kind, 'HB') && bkx_physical(res.sys, e.x', e.lam)
        cy = bk_limit_cycles(res, e);
        fprintf('Hopf at %g (%s): cycles %g..%g, end: %s %s\n', e.lam, e.info.criticality, min(cy.lam), max(cy.lam), cy.end, cy.end_type);
        bk_plot_cycles(res, cy, plot_vars{1}, 'ax', subplot(1, numel(plot_vars), 1));
    end
end
bk_savefig(gcf, EX);
if ~isempty(portrait_at) && numel(plot_vars) >= 2
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.6 4.8]);
    bk_phase_portrait(res, plot_vars{1}, plot_vars{2}, portrait_at, 'ax', gca);
    bk_savefig(gcf, EX, 'phase_portrait');
end
disp(bk_classify(res));
bk_runreport(EX.run);
