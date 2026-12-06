%% LHS 1 - folds across a design: when does the switch exist at all?
% Companion to tutorial step 1. Step 1 computes ONE diagram of
%     x' = a0 + s - d1*x + b1*y^4/(1+y^4),   y' = x - y
% and checks its two folds against the exact condition. Here the same model is sampled over a
% Latin hypercube in (a0, b1) and every sample is classified, so the question becomes structural:
% for which part of the parameter space does a bistable switch exist?
%
% Exact criterion. With d1 = 1 the steady states satisfy s = y - a0 - b1*y^4/(1+y^4), so folds are
% the roots of ds/dy = 0, i.e. g(y) := 4*y^3/(1+y^4)^2 = 1/b1. Since g has a single maximum
% g* = max_y g(y), a fold pair EXISTS iff b1 > 1/g* (a cusp at b1 = 1/g*). Whether bifkit REPORTS
% a fold is a second question: the fold's s value must also lie inside the traced range. b1 alone
% decides existence; a0 shifts both folds along s and so decides how many of them the window sees.
%
% Two different questions, and they must be asked of the right quantity:
%   * bifkit's class label is 'LP' when AT LEAST ONE fold lies in the traced range, so the exact
%     counterpart of the label is nin >= 1;
%   * a usable bistable switch needs BOTH folds in the window, i.e. nin == 2. That is a property
%     of the window as much as of the model, and it is counted separately below.
% Comparing the label against nin >= 2 is the easy mistake: it marks every sample whose lower fold
% has slid below the left end of the range as a disagreement when bifkit is right.
%  Model reference: model of tutorial step 1, constructed teaching example (no published source)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs01_fold_switch');

% model [BIFKIT]
model = bk_model_from_text({
    'x'' = a0 + s - d1*x + b1*y^4/(1 + y^4)'
    'y'' = x - y'
    'par a0=0.05, d1=1, b1=1.5, s=0.2'
    'init x=0.1, y=0.1'}, 'name', 'positive-feedback switch');

parameter = 's'; prange = [-0.5 2.5];
spec = {'b1', [0.8 4.0], 'log'        % feedback strength: creates the folds
        'a0', [0.0 0.3], 'lin'};      % basal input: shifts them, must not change the label

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 40, 'seed', 1, 'n_jobs', -1, ...
                      'cycles', false, ...
                      'save_file', bk_file(EX, 'data', 'lhs01_fold_switch.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs01_fold_switch.csv'));

%% exact prediction for every sample
yy = linspace(1e-6, 20, 400001);
g  = 4 * yy.^3 ./ (1 + yy.^4).^2;
gstar = max(g);
fprintf('\ncusp of the exact criterion: b1* = 1/max(g) = %.6f\n', 1 / gstar);
pred = cell(size(out.label)); n_in = zeros(size(out.label)); pair_exists = false(size(out.label));
for i = 1:numel(out.label)
    b1 = out.X(i, 1); a0 = out.X(i, 2);
    sy = yy - a0 - b1 * yy.^4 ./ (1 + yy.^4);          % s(y) along the steady-state curve
    d  = diff(sy);
    j  = find(sign(d(1:end-1)) ~= sign(d(2:end)));      % turning points of s(y) = folds
    sf = sy(j + 1);
    nin = sum(sf >= prange(1) & sf <= prange(2));
    n_in(i) = nin; pair_exists(i) = b1 > 1 / gstar;
    if nin >= 1, pred{i} = 'LP'; else, pred{i} = 'non-singular'; end   % the label means >= 1 fold
end
agree = strcmp(pred, out.label);
fprintf('label agrees with the exact criterion for %d of %d samples\n', sum(agree), numel(agree));
if ~all(agree)
    for i = find(~agree(:)')
        fprintf('  mismatch: b1 = %.4f, a0 = %.4f -> bifkit "%s", exact "%s" (%d folds in range)\n', ...
                out.X(i, 1), out.X(i, 2), out.label{i}, pred{i}, n_in(i));
    end
end

%% existence of the fold pair is decided by b1 alone
fprintf('\nfold pair exists (b1 > b1* = %.6f)        : %d of %d samples\n', ...
        1 / gstar, sum(pair_exists), numel(out.label));
fprintf('both folds inside the traced range (nin = 2): %d  -> a usable bistable window\n', sum(n_in == 2));
fprintf('only one fold inside (nin = 1)              : %d  -> the window runs off the range end\n', sum(n_in == 1));
fprintf('no fold inside (nin = 0)                    : %d\n', sum(n_in == 0));
fprintf('every sample with a fold in range is labelled LP: %d\n', ...
        all(strcmp(out.label(:), 'LP') == (n_in(:) >= 1)));

isLP = strcmp(out.label, 'LP');
if any(isLP) && any(~isLP)
    fprintf('labelled LP   : b1 in [%.4f, %.4f], a0 in [%.4f, %.4f]\n', ...
            min(out.X(isLP, 1)), max(out.X(isLP, 1)), min(out.X(isLP, 2)), max(out.X(isLP, 2)));
    fprintf('non-singular : b1 in [%.4f, %.4f], a0 in [%.4f, %.4f]\n', ...
            min(out.X(~isLP, 1)), max(out.X(~isLP, 1)), min(out.X(~isLP, 2)), max(out.X(~isLP, 2)));
    fprintf('separating b1 (max non-singular .. min LP): %.4f .. %.4f, contains b1* = %.4f: %d\n', ...
            max(out.X(~isLP, 1)), min(out.X(isLP, 1)), 1 / gstar, ...
            1 / gstar >= max(out.X(~isLP, 1)) && 1 / gstar <= min(out.X(isLP, 1)));
end

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 2], 'title', 'LHS 1: where a bistable switch exists at all');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs01_fold_switch');
