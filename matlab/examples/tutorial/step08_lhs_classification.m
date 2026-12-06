%% Tutorial step 8 - Latin hypercube sampling + codimension-1 classification with parfor
% Each LHS parameter set gives one bifurcation diagram in 'lam'; each is labelled with the
% codimension-1 bifurcations it contains (LP, HB_super/HB_sub, BP_pitchfork/BP_transcritical,
% LPC, PD, NS, SNIPER, HOM) or 'non-singular'. Limit cycles are continued from every Hopf point,
% their min/max amplitude is stored, and their end is classified (SNIPER vs homoclinic).
% Run time: every sample is a full diagram plus limit-cycle continuation to the SNIPER (long
% periods), roughly 20-100 s per sample depending on the machine; with a parallel pool the samples
% run side by side and each finished sample is reported ("sample i of n: label, time").
%  Model reference: SNIPER family of step 7 (constructed); Latin hypercube sampling: McKay, Beckman and Conover, Technometrics 21:239 (1979)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step08_lhs_classification');
% model [BIFKIT]
model = bk_model_from_text({'x'' = x*(lam - x^2 - y^2) - y*(w - b*y)', 'y'' = y*(lam - x^2 - y^2) + x*(w - b*y)', ...
                            'par lam=0.5, w=1, b=1', 'init x=0.1, y=0'}, 'name', 'SNIPER family');
% which parameters to sample, their ranges and scale
spec = {'w', [0.5 1.5], 'lin'
        'b', [0.3 2.0], 'lin'};
% exact answer: a SNIPER lies in the range when (w/b)^2 < 2; otherwise only the Hopf point
out = bk_lhs_classify(model, 'lam', [-0.5 2], spec, 'n_samples', 24, 'seed', 1, 'n_jobs', -1, ...
                      'bif_options', {'positive', false}, 'cycle_options', {'max_steps', 300}, ...   % 300 steps: every cycle branch reaches its end
                      'amplitude_var', 'x', 'save_file', bk_file(EX, 'data', 'step08_lhs_classification.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'step08_lhs_classification.csv'));
% saved: step08_lhs.csv (one row per parameter set, every parameter), step08_lhs_events.csv (one row
% per bifurcation point, with its location), step08_lhs_parameters.csv, and step08_lhs.mat (everything)
expected = (out.X(:, 1) ./ out.X(:, 2)).^2 < 2;
got = strcmp(out.label, 'LP+HB_super+SNIPER');
fprintf('labels agree with the exact criterion for %d of %d samples\n', sum(expected == got), numel(got));
bk_lhs_report(out, 'title', 'Step 8: SNIPER family');
bk_savefig(gcf, EX, 'report');   % save the figure
% one sample in detail: diagram + amplitude
i = find(got, 1); if isempty(i), i = 1; end      % a SNIPER sample if there is one
bk_lhs_plot_sample(model, out, i, 'x');
bk_savefig(gcf, EX, 'sample');   % save the figure
bk_runreport('step08_lhs_classification');
