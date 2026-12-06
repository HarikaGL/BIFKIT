%% LHS 12 - from a Latin hypercube to AUTO-07P: export the interesting samples only
% Companion to tutorial step 12. Step 12 exports ONE hand-picked diagram (Barik's isola) for
% continuation in AUTO-07P. In a parameter study the picking should not be by hand: sample, let
% bifkit classify, and export only the samples whose structure is worth continuing elsewhere.
%
% This script samples four ppMISA parameters, classifies every sample, selects the samples that
% have a detached branch (an isola in this model) or three or more folds, and writes an AUTO-07P
% deck for each selected sample - Fortran right-hand side, constants under the model's own names,
% one starting point per branch, and a Python driver. Nothing here needs AUTO to be installed; the
% decks are written either way, and the driver is run only if AUTO_DIR is set.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, '..', 'tutorial', 'ppmisa'));
EX = bk_example('lhs_tutorial', 'lhs12_auto_export');

P = ppm_setup();
v0 = P.published{2, 2};                       % centre the design on Barik's isola
Sr = [0.1 2000];
base = P.struct(v0);

parameter = 'S';
spec = {'gab', [v0(3)/2,  v0(3)*2 ], 'log'
        'gbb', [v0(7)/2,  v0(7)*2 ], 'log'
        'Jab', [v0(10)/2, v0(10)*2], 'log'
        'Jbb', [v0(12)/2, v0(12)*2], 'log'};

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(P.model, parameter, Sr, spec, 'n_samples', 10, 'seed', 21, 'n_jobs', -1, ...
                      'fixed', base, 'cycles', false, ...
                      'save_file', bk_file(EX, 'data', 'lhs12_auto_export.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs12_auto_export.csv'));

%% select the samples worth continuing in AUTO
nLP = zeros(numel(out.label), 1);
for i = 1:numel(out.label)
    s = out.samples(i);
    if ~isempty(s.events), nLP(i) = sum(strcmp({s.events.type}, 'LP')); end
end
nIso = [out.samples.n_isolas]';
pick = find(nIso > 0 | nLP >= 3);
fprintf('\n%4s %26s %8s %8s %10s %s\n', '#', 'label', 'folds', 'isolas', 'export?', 'shape');
for i = 1:numel(out.label)
    fprintf('%4d %26s %8d %8d %10s %s\n', i, out.label{i}, nLP(i), nIso(i), ...
            char(' ' * ones(1, 3 * ~ismember(i, pick))), out.samples(i).shape_label);
end
fprintf('\n%d of %d samples selected for AUTO export (detached branch, or 3+ folds)\n', ...
        numel(pick), numel(out.label));

%% write one AUTO deck per selected sample [BIFKIT]
for i = pick(:)'
    p = base;
    for q = 1:numel(out.names), p.(out.names{q}) = out.X(i, q); end
    res = bk_bifurcation(P.model, parameter, Sr, 'parameters', p);
    run_dir = bk_file(EX, 'data', sprintf('auto_sample%02d', i));
    info = bk_to_auto(P.model, sprintf('ppm%02d', i), res, 'second', 'gab', ...
                      'directory', run_dir, 'parameters', p);
    lp = res.events(strcmp({res.events.kind}, 'LP'));
    fprintf('sample %2d -> %s   (%d branches, %d folds, %d closed)\n', i, run_dir, ...
            numel(res.branches), numel(lp), sum([res.branches.closed]));
    if ~isempty(getenv('AUTO_DIR'))
        [st, o] = system(sprintf('cd "%s" && python3 ppm%02d_auto.py', run_dir, i));
        lines = strsplit(o, sprintf('\n'));
        keep = lines(~cellfun(@isempty, regexp(lines, '^(LP|HB|Saving)')));
        if ~isempty(keep), fprintf('   AUTO: %s\n', strjoin(keep, ' | ')); end
    end
end
if isempty(getenv('AUTO_DIR'))
    fprintf('\nAUTO_DIR is not set: the decks are written but not run. To continue them, build\n');
    fprintf('AUTO-07P, set AUTO_DIR and PYTHONPATH=$AUTO_DIR/python, then run the driver in each\n');
    fprintf('directory above.\n');
end
bk_runreport('lhs12_auto_export');
