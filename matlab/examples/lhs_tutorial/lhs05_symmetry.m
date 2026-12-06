%% LHS 5 - symmetry breaking across a design: is the pitchfork generic?
% Companion to tutorial step 5. Step 5 analyses ONE parameter set of the ordered double
% phosphorylation network (Ramesh & Krishnan, eLife 2021) and finds a symmetry-breaking pitchfork.
% Here the rate constants are sampled, so the question becomes: how often does the reflection
% symmetry break, and is the broken state always a pitchfork?
%
% The swap  A<->App, AK<->AppP, ApK<->ApP, K<->P  (Ap fixed) is an exact symmetry of the network
% only when the two halves have equal constants:
%     kb1 = kb3 (= kbA), kb2 = kb4 (= kbB), kub1 = kub3 (= kubA), kub2 = kub4 (= kubB),
%     k1 = k3 (= kcA),   k2 = k4 (= kcB),   KTotal = PTotal.
% The model below is therefore written with those shared names, so EVERY sample is equivariant by
% construction and the sampling explores the symmetric family rather than leaving it. (A single
% sampled name cannot feed two declared totals, so KTotal = PTotal is held fixed and the four
% shared rate constants are sampled.)
%
% Two exact checks per sample:
%   (1) a reflection symmetry forbids a transcritical branch point at a symmetric state, so every
%       branch point found must be classified as a pitchfork;
%   (2) on the asymmetric states Ap is an invariant of the network - it must be constant along the
%       whole asymmetric branch (step 5 finds the value 0.375 for its own parameter set).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs05_symmetry');

% model [BIFKIT]
model = bk_model_from_text({
    'A''    = -kbA*A*K + kubA*AK + kcB*ApP'
    'Ap''   = -kbB*Ap*K - kbB*Ap*P + kcA*AK + kubB*ApK + kubB*ApP + kcA*AppP'
    'App''  = -kbA*App*P + kcB*ApK + kubA*AppP'
    'AK''   = kbA*A*K - (kubA + kcA)*AK'
    'ApK''  = kbB*Ap*K - (kubB + kcB)*ApK'
    'AppP'' = kbA*App*P - (kubA + kcA)*AppP'
    'ApP''  = kbB*Ap*P - (kubB + kcB)*ApP'
    'K''    = -kbA*A*K + (kubA + kcA)*AK - kbB*Ap*K + (kubB + kcB)*ApK'
    'P''    = -kbA*App*P + (kubA + kcA)*AppP - kbB*Ap*P + (kubB + kcB)*ApP'
    'total ATotal = A + Ap + App + AK + ApK + AppP + ApP'
    'total KTotal = K + AK + ApK'
    'total PTotal = P + AppP + ApP'
    'par kcA=0.1, kcB=0.5, kbA=1, kbB=1, kubA=1, kubB=1'
    'par ATotal=1, KTotal=0.1, PTotal=0.1'
    'init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1'}, ...
    'name', 'ordered DSP (symmetric form)');

swap = {'A', 'App'; 'AK', 'AppP'; 'ApK', 'ApP'; 'K', 'P'};
% test whether swapping the variables leaves the equations unchanged (error near 1e-16: a symmetry) [BIFKIT]
fprintf('equivariance error of the symmetric form: %.2g  (0 = exact symmetry, holds for every sample)\n', ...
        bk_check_symmetry(model, swap));

parameter = 'ATotal'; prange = [0.01 10];
spec = {'kcA', [0.02 0.5], 'log'       % catalytic step of the first/third reaction
        'kcB', [0.1  2.0], 'log'       % catalytic step of the second/fourth reaction
        'kbB', [0.3  3.0], 'log'};     % binding of the second/fourth reaction

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 24, 'seed', 7, 'n_jobs', -1, ...
                      'cycles', false, 'store_branches', true, ...
                      'save_file', bk_file(EX, 'data', 'lhs05_symmetry.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs05_symmetry.csv'));

iA = find(strcmp(model.var_names, 'A'), 1);
iApp = find(strcmp(model.var_names, 'App'), 1);
iAp = find(strcmp(model.var_names, 'Ap'), 1);

fprintf('\n%8s %8s %8s %22s %7s %14s %12s\n', ...
        'kcA', 'kcB', 'kbB', 'label', 'n BP', 'Ap invariant', 'spread');
nbreak = 0; nfork = 0; ntrans = 0; worst_spread = 0;
for i = 1:numel(out.label)
    s = out.samples(i);
    nbp = 0; ntc = 0;
    if ~isempty(s.events)
        nbp = sum(strcmp({s.events.type}, 'BP_pitchfork'));
        ntc = sum(strcmp({s.events.type}, 'BP_transcritical'));
    end
    nfork = nfork + nbp; ntrans = ntrans + ntc;
    % Ap on the asymmetric states of this sample
    v = [];
    for b = s.branches
        m = abs(b.x(:, iA) - b.x(:, iApp)) > 1e-3;
        v = [v; b.x(m, iAp)];                                   %#ok<AGROW>
    end
    if isempty(v)
        fprintf('%8.4f %8.4f %8.4f %22s %7d %14s %12s\n', out.X(i,1), out.X(i,2), out.X(i,3), ...
                out.label{i}, nbp + ntc, '-', '-');
    else
        nbreak = nbreak + 1;
        spread = max(v) - min(v);
        worst_spread = max(worst_spread, spread);
        fprintf('%8.4f %8.4f %8.4f %22s %7d %14.6f %12.2e\n', out.X(i,1), out.X(i,2), out.X(i,3), ...
                out.label{i}, nbp + ntc, mean(v), spread);
    end
end
fprintf('\nsamples whose symmetry breaks (asymmetric states found): %d of %d\n', nbreak, numel(out.label));
fprintf('branch points classified as pitchforks   : %d\n', nfork);
fprintf('branch points classified as transcritical: %d  (a reflection symmetry forbids these: expected 0)\n', ntrans);
if nbreak > 0
    fprintf('largest spread of Ap along an asymmetric branch: %.2e (an invariant: expected ~0)\n', worst_spread);
end

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 2], 'title', 'LHS 5: symmetry breaking across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs05_symmetry');
