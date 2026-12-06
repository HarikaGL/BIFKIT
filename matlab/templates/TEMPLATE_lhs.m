%% TEMPLATE: Latin hypercube sampling + codimension-1 classification (parfor)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
if exist('bk_bifurcation', 'file') ~= 2, addpath(fullfile(here, '..', 'bifkit')); end   % the BIFKIT functions (matlab/bifkit)
EX = bk_example('my_models', 'my_lhs');

%% >>> 1. model (text, struct or XPP file) [BIFKIT]
model = bk_model_from_text({
    'H(x,J,n) = (x/J)^n/(1+(x/J)^n)'
    'A'' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A'
    'B'' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B'
    'par S=1, ga0=5, gas=50, gab=50, gb0=5, gbs=50, gba=50, gbb=50, Jas=100, Jbs=100, Jab=1000, Jba=1000, Jbb=1000'
    'par nas=4, nbs=4, nab=4, nba=4, nbb=4, gma=0.05, gmb=0.05'
    'init A=100, B=100'}, 'name', 'ppMISA');

%% >>> 2. bifurcation parameter and the parameters to sample
parameter = 'S'; prange = [0.1 2000];
spec = {'gab', [1 100], 'log'           % name, [lo hi], 'log', 'lin' or 'int'
        'gbb', [1 100], 'log'
        'Jab', [100 5000], 'log'
        'Jbb', [100 5000], 'log'
        'nbb', [1 10], 'int'};          % integer parameter (Hill coefficient)
fixed = struct();                        % other parameters changed for every sample

%% >>> 3. run (parfor over samples; starts a pool if the Parallel Computing Toolbox is present) [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 500, 'seed', 0, 'n_jobs', -1, 'fixed', fixed, ...
                      'cycles', true, 'amplitude_var', 'B', ...
                      'save_file', bk_file(EX, 'data', [EX.name, '.mat']), 'csv_file', bk_file(EX, 'data', [EX.name, '.csv']));
bk_lhs_report(out, 'pair', [1 2]); bk_savefig(gcf, EX, 'report');
% a sample in detail (recomputed): diagram + limit-cycle min/max
% bk_lhs_plot_sample(model, out, 7, 'B');

%% >>> 4. (optional) the same design in blocks: separate sessions, cores or cluster jobs [BIFKIT]
% each session runs its own indices of the same design (same n_samples and seed) ...
%   o = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 500, 'seed', 0, 'fixed', fixed, ...
%                       'indices', 1:250, 'save_file', bk_file(EX, 'data', 'lhs_part1.mat'));       % session 1
%   o = bk_lhs_classify(..., 'indices', 251:500, 'save_file', bk_file(EX, 'data', 'lhs_part2.mat')); % session 2
% ... and one session joins them:
%   out = bk_lhs_merge(bk_file(EX, 'data', 'lhs_part*.mat'), 'csv_file', bk_file(EX, 'data', [EX.name, '.csv']), 'save_file', bk_file(EX, 'data', [EX.name, '.mat']));
bk_runreport(EX.run);
