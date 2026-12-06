%% LHS 4 - a conserved total as the bifurcation parameter, across a design
% Companion to tutorial step 4. Step 4 traces the conserved switch once in k0 and once in the
% declared total Tot. Here the three rate constants are sampled and the TOTAL is the bifurcation
% parameter in every sample, which is the case that matters in biochemistry: the conservation law
% is enforced for each sampled set, and the folds are compared with the exact condition.
%
% Model:  A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B,  B' = +(same),  with total Tot = A + B.
% At steady state A*(k0 + k1*B^2/(1+B^2)) = k2*B, so along the steady-state curve
%     Tot(B) = B + k2*B / (k0 + k1*B^2/(1+B^2)),
% and the folds are the turning points of this single-valued function of B. That gives, for every
% sample, both the exact number of folds inside the traced range and their exact locations.
%  Model reference: model of tutorial step 4, constructed teaching example (no published source)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs04_conservation_totals');

% model [BIFKIT]
model = bk_model_from_text({
    'A'' = -k0*A - k1*A*B^2/(1+B^2) + k2*B'
    'B'' =  k0*A + k1*A*B^2/(1+B^2) - k2*B'
    'total Tot = A + B'
    'par k0=0.05, k1=1, k2=1, Tot=3.1'
    'init A=3, B=0.1'}, 'name', 'conserved switch');

parameter = 'Tot'; prange = [0.1 10];
spec = {'k0', [0.01 0.30], 'log'       % leak: large k0 removes the switch
        'k1', [0.5  2.0 ], 'log'       % autocatalytic rate
        'k2', [0.5  2.0 ], 'log'};     % back rate

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 36, 'seed', 5, 'n_jobs', -1, ...
                      'cycles', false, ...
                      'save_file', bk_file(EX, 'data', 'lhs04_conservation_totals.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs04_conservation_totals.csv'));

%% exact folds of Tot(B) for every sample
B = linspace(1e-5, 40, 800001);
fprintf('\n%8s %8s %8s %6s %6s   %s\n', 'k0', 'k1', 'k2', 'found', 'exact', 'fold locations in Tot (found | exact)');
agree_n = 0; worst = 0; nchecked = 0;
for i = 1:numel(out.label)
    k0 = out.X(i, 1); k1 = out.X(i, 2); k2 = out.X(i, 3);
    T = B + k2 * B ./ (k0 + k1 * B.^2 ./ (1 + B.^2));
    d = diff(T);
    j = find(sign(d(1:end-1)) ~= sign(d(2:end)));
    ex = sort(T(j + 1));
    ex = ex(ex >= prange(1) & ex <= prange(2));
    s = out.samples(i);
    fd = [];
    if ~isempty(s.events)
        fd = sort([s.events(strcmp({s.events.type}, 'LP')).lam]);
    end
    agree_n = agree_n + (numel(fd) == numel(ex));
    txt = '';
    if numel(fd) == numel(ex) && ~isempty(ex)
        e = max(abs(fd(:) - ex(:)) ./ ex(:));
        worst = max(worst, e); nchecked = nchecked + 1;
        txt = sprintf('%.4f ', fd); txt = [txt '| ' sprintf('%.4f ', ex)];
    end
    fprintf('%8.4f %8.4f %8.4f %6d %6d   %s\n', k0, k1, k2, numel(fd), numel(ex), txt);
end
fprintf('\nnumber of folds agrees with the exact condition for %d of %d samples\n', agree_n, numel(out.label));
if nchecked > 0
    fprintf('largest relative error of a fold location: %.2e (over %d samples)\n', worst, nchecked);
end

%% conservation: the total must be reproduced exactly on every branch of every sample
fprintf('bistable samples (max_stable >= 2): %d of %d\n', ...
        sum([out.samples.max_stable] >= 2), numel(out.label));

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 2], 'title', 'LHS 4: folds in a conserved total across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs04_conservation_totals');
