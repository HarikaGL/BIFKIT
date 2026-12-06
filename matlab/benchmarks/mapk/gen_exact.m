% MAPK benchmark, step 1: draws the 300 parameter sets (P.txt) and labels them with the exact parametrisation
% (exact.csv). Both files are written to matlab/data/benchmarks/mapk/. Run from any folder (or press Run).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));   % bk_lhs comes from the BIFKIT functions (matlab/bifkit)
EX = bk_example('benchmarks', 'mapk', 'log', 'gen_exact');
names = {'ATOT','KTOT','PTOT','k1','k11','k2','k3','k33','k4','k5','k55','k6','k7','k77','k8'};
base = [0.1,100,100,0.02,1,0.01,0.0024,1,0.21,0.198,1,0.01,0.0024,1,0.2];
B = struct();                                              % ranges of the three sets of parameter sets
B.Z = [10 100;100 500;1e-1 1e1;1e-3 1e-1;1e-3 1e-1;1e-1 1e1;1e-3 1e-1;1e-1 1e1;1e-3 1e-2;1e-3 1e1;1e-3 1e-1;1e-3 1e1;1e-3 1e1;1e-1 1e1];
B.S = [100 500;10 100;1e-3 1e-2;1e-3 1e1;1e-3 1e-1;1e-3 1;1e-3 1e1;1e-1 1e1;1e-1 1e1;1e-3 1e-1;1e-3 1e-1;1e-1 1e1;1e-3 1e-1;1e-3 1e1];
B.W = repmat([1e-3 1e1], 14, 1); B.W(1:2, :) = [10 500; 10 500];
sets = {'S', 120, 1; 'Z', 120, 2; 'SYM', 60, 3};
P = []; tag = {};
for s = 1:size(sets, 1)
    n = sets{s, 2};
    if strcmp(sets{s, 1}, 'SYM')
        % Latin-hypercube sample of the parameter ranges (same generator and seed in Python) [BIFKIT]
        X = bk_lhs(n, B.W, 'log', true(1, 14), 'seed', 7);
        % symmetric pairs, k5 and k55 sampled freely (keeps alpha*r + beta = 0 -> BP sets)
        X(:, 2) = X(:, 1); X(:, 9) = X(:, 3); X(:, 11) = X(:, 5); X(:, 12) = X(:, 6); X(:, 13) = X(:, 7); X(:, 14) = X(:, 8);
    else
        X = bk_lhs(n, B.(sets{s, 1}), 'log', true(1, 14), 'seed', sets{s, 3});
    end
    P = [P; [repmat(0.1, n, 1), X]];
    tag = [tag; repmat(sets(s, 1), n, 1)];
end
fid = fopen(bk_file(EX, 'data', 'exact.csv'), 'w');
fprintf(fid, 'idx,set,class,label,n_LP,LP_ATOT,LP_type,n_BP,BP_ATOT,has_detached,max_ss,bistable\n');
for i = 1:size(P, 1)
    S = ss_structure(P(i, :), struct('ATOT_min', 0, 'ATOT_max', 1e4, 'N', 6000));
    [L, LP, BP] = exact_labels(S);
    fprintf(fid, '%d,%s,%d,%s,%d,%s,%s,%d,%s,%d,%d,%d\n', i, tag{i}, L.class, L.label, numel(LP), ...
        sprintf('%.8g;', [LP.ATOT]), strjoin({LP.type}, ';'), numel(BP), sprintf('%.8g;', [BP.ATOT]), ...
        L.has_detached, L.max_ss, L.bistable);
end
fclose(fid);
dlmwrite(bk_file(EX, 'data', 'P.txt'), P, 'precision', '%.12g');
fprintf('wrote %s and %s (%d parameter sets)\n', bk_file(EX, 'data', 'P.txt'), bk_file(EX, 'data', 'exact.csv'), size(P, 1));
bk_runreport(EX.run);
