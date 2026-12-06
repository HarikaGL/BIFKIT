%% LHS 9 - how robust are the four published noncanonical switches?
% Companion to tutorial step 9. Step 9 reproduces Barik's four published ppMISA switches
% (mushroom, isola, inverted isola, inverted mushroom) at their published parameter values, with
% three methods. Step 10 samples the whole 19-parameter space globally. This script asks the
% question in between, which is the one a referee asks: each published set is a single point - how
% much can it be perturbed before the switch stops being that switch?
%
% For each published set a Latin hypercube is drawn in a +-25 % box around its 14 continuous
% parameters (the five Hill coefficients are integers and are held at their published values), and
% every sample is analysed twice:
%   bifkit          bk_lhs_classify  - codimension-1 label, shape label, fold count
%   inverse method  ppm_inverse      - exact for this model: the steady-state set is the zero
%                                      curve of f(B;S) in a bounded box, so no branch can be
%                                      missed, and the folds are solved by Newton
% The fold count of the two must agree sample by sample; the inverse method's switch name
% (ppm_name) then says how often the published switch survives the perturbation.
%
% Seeding note (this is the point of having an exact reference). bk_lhs_classify runs
% bk_bifurcation with lighter defaults than the standalone call - n_grid = 8 instead of 12 -
% because a sampling study pays that cost once per sample. On the inverted-isola set that is too
% coarse: the switch there lives on a branch DETACHED from the main one, and with n_grid = 8 the
% seeding grid steps over it, so bifkit reports 'non-singular' with 0 folds while the inverse
% method finds 2. Raising the grid to n_grid = 16 (below) recovers the detached branch on every
% sample at about twice the cost per sample. The lesson generalises: when detached branches are
% the object of the study, the seeding grid, not the optimiser, is what has to be paid for.
%  Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, '..', 'tutorial', 'ppmisa'));
EX = bk_example('lhs_tutorial', 'lhs09_published_robustness');

P = ppm_setup();
Sr = [0.01 1000];
FACT = 1.25;                       % +-25 % box around each published value
NS   = 12;                         % samples per published set (raise for a real study)
hill = {'nas', 'nbs', 'nab', 'nba', 'nbb'};

all_out = struct('name', {}, 'out', {}, 'inv_names', {}, 'agree', {}, 'survive', {});
for k = 1:size(P.published, 1)
    pname = P.published{k, 1};
    v0    = P.published{k, 2};
    ref   = ppm_inverse(v0, 'Srange', Sr);
    fprintf('\n================ %s (published name %s, inverse method: %s) ================\n', ...
            pname, P.published{k, 3}, ref.name);

    % spec: the continuous parameters in a factor box; Hill coefficients fixed
    spec = {}; fixed = struct();
    for q = 1:numel(P.names)
        nm = P.names{q};
        if ismember(nm, hill)
            fixed.(nm) = v0(q);
        else
            spec = [spec; {nm, [v0(q)/FACT, v0(q)*FACT], 'log'}];        %#ok<AGROW>
        end
    end

    % Latin hypercube study [BIFKIT]
    out = bk_lhs_classify(P.model, 'S', Sr, spec, 'n_samples', NS, 'seed', 100 + k, 'n_jobs', -1, ...
                          'fixed', fixed, 'cycles', false, ...
                          'bif_options', {'n_grid', 16}, ...   % detached branches: see the header
                          'save_file', bk_file(EX, 'data', sprintf('lhs09_published_robustness_set%d.mat', k)), ...
                          'csv_file', bk_file(EX, 'data', sprintf('lhs09_published_robustness_set%d.csv', k)));

    % the same samples through the exact inverse method
    inv_names = cell(NS, 1); nfold_inv = zeros(NS, 1); nfold_bk = zeros(NS, 1);
    for i = 1:NS
        v = v0;
        for q = 1:numel(out.names)
            v(strcmp(P.names, out.names{q})) = out.X(i, q);
        end
        r = ppm_inverse(v, 'Srange', Sr);
        inv_names{i} = r.name;
        nfold_inv(i) = numel(r.SN);
        s = out.samples(i);
        if ~isempty(s.events)
            nfold_bk(i) = sum(strcmp({s.events.type}, 'LP'));
        end
    end
    agree = nfold_bk == nfold_inv;
    survive = strcmp(inv_names, ref.name);

    fprintf('\n%4s %28s %10s %10s %8s %28s\n', '#', 'bifkit label', 'folds bk', 'folds inv', 'agree', 'inverse-method name');
    for i = 1:NS
        fprintf('%4d %28s %10d %10d %8d %28s\n', i, out.label{i}, nfold_bk(i), nfold_inv(i), agree(i), inv_names{i});
    end
    fprintf('\nfold count agrees with the exact inverse method : %d of %d\n', sum(agree), NS);
    fprintf('still named "%s" after a +-%.0f%% perturbation   : %d of %d (%.0f%%)\n', ...
            ref.name, 100 * (FACT - 1), sum(survive), NS, 100 * sum(survive) / NS);
    [u, ~, j] = unique(inv_names); c = accumarray(j(:), 1); [c, o] = sort(c, 'descend');
    fprintf('names found in the box:\n');
    for q = 1:numel(c), fprintf('   %-30s %4d\n', u{o(q)}, c(q)); end

    all_out(k) = struct('name', pname, 'out', out, 'inv_names', {inv_names}, ...
                        'agree', agree, 'survive', survive);
end

%% summary across the four published sets [BIFKIT]
fprintf('\n================ summary: robustness of the published switches ================\n');
fprintf('%-20s %12s %16s %16s\n', 'published set', 'samples', 'bk = exact', 'name survives');
for k = 1:numel(all_out)
    a = all_out(k);
    fprintf('%-20s %12d %16s %16s\n', a.name, numel(a.agree), ...
            sprintf('%d (%.0f%%)', sum(a.agree), 100*mean(a.agree)), ...
            sprintf('%d (%.0f%%)', sum(a.survive), 100*mean(a.survive)));
end
save(bk_file(EX, 'data', 'lhs09_published_robustness_all.mat'), 'all_out', 'FACT', 'NS', '-v7');
bk_runreport('lhs09_published_robustness');
