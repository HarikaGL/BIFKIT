%% LHS 6 - a published XPPAUT model sampled: how common are mushrooms and isolas?
% Companion to tutorial step 6. Step 6 imports the HSP90 chaperone model (PLoS ONE 2012) from its
% XPPAUT file and shows two diagrams: the published Fig 7 parameters give a mushroom with a Hopf
% point, and lowering k2 to 0.038 turns it into an isola. Here a Latin hypercube is drawn around
% the published set and every sample is classified AND shape-labelled, so the two published
% pictures become two cells of a frequency table rather than two anecdotes.
%
% There is no closed-form criterion for this model: 15 state variables, imported from somebody
% else's file. This is the exploratory use of LHS - the shape label (monotone, S, Z, mushroom,
% isola, ...) is the result, and the two published sets are included as reference points to
% confirm the pipeline reproduces them.
%
% Free species are constrained to be non-negative (as in step 6). Cycles are not continued: the
% shape of the steady-state diagram is what is being counted, and that keeps a sample to a few
% seconds.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs06_xpp_hsp90');

% read the model from an XPPAUT .ode file [BIFKIT]
model = bk_model_from_xpp(fullfile(here, '..', 'models', 'pone_xppaut_HSP90.ode'));
free = {'mk3', 'pp5', 'hsf1', 'hse'};

% the published Fig 7 parameter set (step 6)
fig7 = struct('hsf1tot', 288.742, 'hsetot', 1323.216, 'pp5tot', 92.0, 'mk3tot', 39.07797, ...
    'kh2', 0.00013, 'kh22', 0.00006, 'kh3', 0.00807, 'kh33', 0.00645, 'kh4', 0.0004, 'kh44', 0.00001, ...
    'kd', 0.065, 'k1', 1.6, 'k11', 1.05061, 'k2', 0.08, 'k3', 5.28762, 'k33', 1.06534, 'k4', 0.12916, ...
    'h1', 0.36241, 'h11', 0.25773, 'h2', 0.94724, 'h3', 0.06404, 'h33', 0.00099, 'h4', 0.02342, ...
    'h44', 0.013, 'h5', 0.06271, 'h6', 0.53447, 'h66', 0.00128, 'k5', 0.02391, 'k55', 0.00084, ...
    'k6', 2.88988, 'h7', 0.00829, 'h77', 0.0064, 'h8', 0.01778, 'h9', 0.05795, 'h99', 0.013, ...
    'k7', 0.01644, 'k77', 0.00088, 'k8', 2.39472, 'h10', 0.06349, 'h101', 0.01089, 'h111', 0.06264, ...
    'h12', 0.06391, 'h121', 0.00844, 'kl1', 8.73649, 'kl11', 1.2, 'kl2', 0.00109, 'kl21', 0.05428, ...
    'kd1', 0.0065, 'kd2', 0.35868);

parameter = 'kstress'; prange = [0.001 1.5];
% sample around the published values of four parameters that step 6 shows the diagram is sensitive to
spec = {'k2',  [0.030 0.120], 'log'      % 0.08 published; 0.038 gives the isola
        'kd',  [0.040 0.100], 'lin'      % 0.065 published
        'k4',  [0.080 0.200], 'log'      % 0.12916 published
        'h5',  [0.040 0.090], 'lin'};    % 0.06271 published

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 24, 'seed', 11, 'n_jobs', -1, ...
                      'fixed', fig7, 'cycles', false, ...
                      'bif_options', {'constraints', free, 'log_parameter', false}, ...
                      'save_file', bk_file(EX, 'data', 'lhs06_xpp_hsp90.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs06_xpp_hsp90.csv'));

%% shape labels: this is the result for a model with no closed-form criterion
shapes = {out.samples.shape_label};
shapes(cellfun(@isempty, shapes)) = {'(none)'};
[u, ~, j] = unique(shapes);
cnt = accumarray(j(:), 1);
[cnt, o] = sort(cnt, 'descend');
fprintf('\nshape of the steady-state diagram over %d samples:\n', numel(shapes));
for k = 1:numel(cnt)
    fprintf('   %-34s %4d  %5.1f%%\n', u{o(k)}, cnt(k), 100 * cnt(k) / numel(shapes));
end
fprintf('\nsamples with at least one isola      : %d\n', sum([out.samples.n_isolas] > 0));
fprintf('samples with 2 or more stable states : %d\n', sum([out.samples.max_stable] >= 2));
fprintf('samples with 3 or more stable states : %d\n', sum([out.samples.max_stable] >= 3));
fprintf('samples with a Hopf point            : %d\n', ...
        sum(arrayfun(@(s) ~isempty(s.hopf), out.samples)));

%% the two published sets as reference points [BIFKIT]
fprintf('\nreference points (step 6):\n');
for ref = {{'Fig 7 (k2 = 0.08)', 0.08}, {'k2 = 0.038', 0.038}}
    p = fig7; p.k2 = ref{1}{2};
    r = bk_bifurcation(model, parameter, prange, 'parameters', p, 'constraints', free, 'log_parameter', false);
    c = bk_classify(r, {}, model.var_names{end});
    fprintf('   %-20s label %-24s shape %s\n', ref{1}{1}, c.label, c.shape_label);
end

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 2], 'title', 'LHS 6: shapes of the HSP90 diagram across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs06_xpp_hsp90');
