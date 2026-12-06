% STEP10_FULL1000  Verification helper: the step-10 study with all 1000 parameter sets, recomputed
% (stored blocks in step10_blocks are not used). About 10 min with 10 workers.
%  Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
%% Tutorial step 10 - Detached (noncanonical) switches over a large number of parameter sets, in
%  parallel: bifkit, the inverse method and the pseudo-potential search on the same Latin
%  hypercube design of the 19 ppMISA parameters.
%
%  The design reproduces the ranges of Barik's parameter sampler (ppm_setup: uniform rates,
%  integer Hill coefficients 1..10 - the 'int' scale of bk_lhs - and log-uniform thresholds).
%  Every parameter set is analysed by
%    bifkit            bk_lhs_classify (codimension-1 label, shape, all branches stored)
%    inverse method    ppm_inverse (exact reference: it cannot miss a branch of this model)
%    pseudo-potential  ppm_potential in 'search' mode (Barik's two-stage grid pipeline)
%  and all three are named with Barik's switch names (ppm_name).
%
%  Parallel execution, three ways (the results are identical, because the design depends only on
%  n_samples and seed, and every sample is computed deterministically):
%   (a) one MATLAB session with a pool: ppm_run_block(n, seed, 1:n) runs the samples with parfor
%       (bk_lhs_classify for bifkit, a parfor loop for the other two methods);
%   (b) several sessions or cluster jobs, each with its own block of indices, e.g. job k of K:
%           idx = k:K:n;   % or a contiguous block
%           ppm_run_block(n, seed, idx, sprintf('step10_block%d.mat', k));
%       then ppm_merge_blocks joins the files (bk_lhs_merge checks they belong to one design);
%   (c) serially (no toolbox), simply ppm_run_block(n, seed, 1:n) - slow for large n.
%  This script uses block files if they exist in the data folder of this example (step10_blocks) (they were produced with
%  (b): two processes, one per core, each running every other block of 50 samples; a block
%  file is written as soon as it is finished, so an interrupted study resumes where it stopped),
%  and otherwise runs a small design with (a)/(c).
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, 'ppmisa'));
EX = bk_example('tutorial', 'step10_full1000');
bdir = fullfile(EX.data, 'step10_blocks');
files = [];                            % step10_full1000: always recompute (ignores the stored blocks)
if ~isempty(files)
    R = ppm_merge_blocks(cellfun(@(f) fullfile(bdir, f), {files.name}, 'UniformOutput', false));
    fprintf('merged %d blocks: %d samples of a %d-point design (seed %d)\n', R.n_blocks, numel(R.cmp), R.n, R.seed);
else
    n = 1000;                              % the full study of the Tutorials (n = 1000, seed 1)
    if exist('parpool', 'file') && isempty(gcp('nocreate')), try, parpool; catch, end, end
    R = ppm_run_block(n, 1, 1:n, bk_file(EX, 'data', 'step10_full1000.mat'));
end
st = ppm_compare_report(R, EX);
% bifkit's own shape labels for the same sets (detached branches = isolas in this model) [BIFKIT]
lab = {R.out.samples.shape_label};
fprintf('\nbifkit shape labels: %d with an isola, %d mushrooms (S+Z or Z+S)\n', ...
        sum(~cellfun(@isempty, strfind(lab, 'isola'))), sum(~cellfun(@isempty, strfind(lab, 'mushroom'))));
bk_lhs_to_csv(R.out, bk_file(EX, 'data', 'step10_full1000_bifkit.csv'));
fid = fopen(bk_file(EX, 'data', 'step10_full1000_comparison.csv'), 'w');
fprintf(fid, 'index,name_inverse,name_bifkit,name_potential,folds_inverse,folds_bifkit,folds_potential,t_inverse,t_bifkit,t_potential\n');
for c = R.cmp'
    fprintf(fid, '%d,"%s","%s","%s","%s","%s","%s",%.3f,%.3f,%.3f\n', c.index, c.name_inv, c.name_bk, c.name_pot, ...
            num2str(c.SN_inv, 8), num2str(c.SN_bk, 8), num2str(c.SN_pot(:)', 6), c.t_inv, c.t_bk, c.t_pot);
end
fclose(fid);
bk_runreport('step10_full1000');
