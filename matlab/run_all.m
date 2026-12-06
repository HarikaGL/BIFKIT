function run_all(blocks, varargin)
%RUN_ALL  Runs the examples of the MATLAB BIFKIT in order, block by block, and reports OK/FAIL with the time
%   of each script. No path to edit and no cd needed: open this file and press Run, or
%       run_all              blocks 1 to 9
%       run_all([2 3])       only these blocks
%       run_all(10)          the autophagy Latin-hypercube study (long)
%       run_all('list')      prints the blocks and their scripts, runs nothing
%       run_all([], 'jobs', 20)   'jobs', N: the parallel scripts use a pool of N workers (the same option as
%                            --jobs N of the Python version); also run_all(10, 'jobs', 20). Default: the
%                            pool that is open, or the default pool of MATLAB when a parallel script starts
%   Blocks:  1 tests   2 tutorial   3 gallery   4 LHS tutorial   5 detached branches   6 autophagy models
%            7 dual phosphorylation   8 p53 isolas (the longest)   9 benchmarks
%            10 autophagy LHS study (long)
%   Every script writes into matlab/data|figures|logs/<group>/<example>/ and saves its own Command Window
%   output there. The lines printed here are saved in matlab/logs/run_all/run_all/run_all.txt
%   (run_all_blocks_<numbers>.txt when blocks are named). On a computer with many cores the blocks can be
%   started at the same time, one MATLAB per block (for example matlab -batch "run_all(8)" and
%   matlab -batch "run_all([2 3 4])" in two terminals): the scripts write to different folders.
%   Not run here: scripts that need another program (examples/tutorial/step13_matcont.m,
%   examples/detached/embed_matcont.m) and examples/p53_isolas/fig7_explore.m (prints only).
%   Afterwards: check_outputs lists what is missing.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
root = fileparts(mfilename('fullpath')); if isempty(root), root = pwd; end
addpath(fullfile(root, 'bifkit'));
T = 'tests'; X = 'examples';
steps = {'step01_fold_switch', 'step02_pitchfork', 'step03_hopf_cycles', 'step04_conservation_totals', 'step05_symmetry', ...
         'step06_xpp_import', 'step07_sniper_homoclinic', 'step08_lhs_classification', 'step09_potential_vs_inverse', ...
         'step10_detached_lhs_parallel', 'step10_full1000', 'step11_mapk_detached_lhs', 'step12_auto07p', 'step14_cycles_beyond_hopf'};
lhs = {'lhs01_fold_switch', 'lhs02_pitchfork', 'lhs03_hopf_cycles', 'lhs04_conservation_totals', 'lhs05_symmetry', ...
       'lhs06_xpp_hsp90', 'lhs07_cycle_end', 'lhs09_published_robustness', 'lhs12_auto_export'};
keys = {'A', 'B', 'C', 'D', 'E', 'F', 'H'};
B = {1,  'tests', {[T '/test_bifkit_matlab'], [T '/test_bifkit_sbml'], [T '/quick_tutorial_check'], [T '/check_hopf_ns_fix'], [T '/results_table']}
     2,  'tutorial', strcat([X '/tutorial/'], steps)
     3,  'gallery', {[X '/gallery/plot_all_diagrams']}
     4,  'LHS tutorial', strcat([X '/lhs_tutorial/'], lhs)
     5,  'detached branches', {[X '/detached/run_all_detached'], [X '/detached/jce_lhs']}
     6,  'autophagy models', [{[X '/autophagy/run_autophagy_diagrams']}, strcat([X '/autophagy/run_bifkit_model'], keys)]
     7,  'dual phosphorylation', {[X '/dual_phosphorylation/dual_phosphorylation'], [X '/dual_phosphorylation/appendix1_symbolic']}
     8,  'p53 isolas', {[X '/p53_isolas/isola_variety'], [X '/p53_isolas/run_all']}
     9,  'benchmarks', {'benchmarks/mapk/gen_exact', 'benchmarks/mapk/run_bifkit', 'benchmarks/mapk/compare'}
     10, 'autophagy LHS study (long)', [strcat([X '/autophagy/run_lhs_model'], keys), {[X '/autophagy/run_lhs_figures']}]};
nums = [B{:, 1}];
named = nargin > 0 && ~isempty(blocks);          % blocks named by the user
if nargin < 1 || isempty(blocks), blocks = nums(nums ~= 10); end
if ischar(blocks)                                    % run_all('list')
    for b = 1:size(B, 1)
        fprintf('%2d  %s\n', B{b, 1}, B{b, 2});
        fprintf('      %s.m\n', B{b, 3}{:});
    end
    return
end
logdir = fullfile(root, 'logs', 'run_all', 'run_all');
if ~exist(logdir, 'dir'), mkdir(logdir); end
% run_all.txt, or run_all_blocks_<numbers>.txt when blocks are named, so that several blocks can be started
% at the same time (one MATLAB per block) without mixing their lines
logname = 'run_all.txt';
if named, logname = ['run_all_blocks', sprintf('_%d', blocks), '.txt']; end
fid = fopen(fullfile(logdir, logname), 'w');
% 'jobs', N: a pool of N workers for the parallel scripts (a pool of another size is closed first)
jobs = [];
k = find(strcmpi(varargin(1:2:end), 'jobs'), 1);
if ~isempty(k), jobs = varargin{2*k}; end
% the pool is kept for the whole run: MATLAB closes a pool that was not used for 30 minutes, and the next
% parallel script would then open a new pool of the default size
try
    pool = gcp('nocreate');
    if ~isempty(jobs) && (isempty(pool) || pool.NumWorkers ~= jobs)
        delete(pool); pool = parpool(jobs);
    end
    if ~isempty(pool), pool.IdleTimeout = Inf; end
catch err
    if ~isempty(jobs), say(fid, 'no pool of %d workers (%s); the parallel scripts decide themselves\n', jobs, err.message); end
end
closer = onCleanup(@() fclose(fid));
nok = 0; nrun = 0; failed = {}; t00 = tic;
for b = 1:size(B, 1)
    if ~any(blocks == B{b, 1}), continue; end
    say(fid, '\n=== %d. %s\n', B{b, 1}, B{b, 2});
    for q = 1:numel(B{b, 3})
        name = B{b, 3}{q};
        file = fullfile(root, [strrep(name, '/', filesep), '.m']);
        t = tic; nrun = nrun + 1;
        try
            evalin('base', 'clearvars');                         % no variable of an earlier script is seen by the next one
            rng('default');                                      % random numbers start as in a new MATLAB session
            evalin('base', sprintf('run(''%s'');', file));       % each script in the base workspace, as when run by hand
            say(fid, 'OK   %-58s %8.1f s\n', [name, '.m'], toc(t));
            nok = nok + 1;
        catch err
            say(fid, 'FAIL %-58s %8.1f s   %s\n', [name, '.m'], toc(t), err.message);
            failed{end+1} = name; %#ok<AGROW>
        end
        try, close all; catch, end
        try, set(0, 'DefaultFigureVisible', 'remove'); catch, end   % some scripts draw without showing the windows
    end
end
say(fid, '\n%d of %d runs completed in %.0f min\n', nok, nrun, toc(t00) / 60);
for q = 1:numel(failed), say(fid, 'FAILED: %s.m\n', failed{q}); end
say(fid, 'next: check_outputs\n');
end

function say(fid, varargin)
% prints a line in the Command Window and in the log of run_all
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
