function R = ppm_merge_blocks(files)
%PPM_MERGE_BLOCKS  Join blocks written by ppm_run_block (any order) into one result.
%   R = ppm_merge_blocks({'step10_block1.mat', 'step10_block2.mat'})
%   The LHS parts are joined with bk_lhs_merge (which checks that they come from the same design);
%   the comparison entries are sorted by sample index.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
parts = cell(1, numel(files)); outs = cell(1, numel(files)); cmp = [];
for k = 1:numel(files)
    S = load(files{k}, 'R'); parts{k} = S.R; outs{k} = S.R.out;
    cmp = [cmp; S.R.cmp(:)]; %#ok<AGROW>
end
R = parts{1};
% join results of the study that were computed in blocks [BIFKIT]
R.out = bk_lhs_merge(outs, 'verbose', false);
[~, o] = sort([cmp.index]);
R.cmp = cmp(o);
R.block_elapsed = cellfun(@(p) p.elapsed, parts);
% wall clock of the whole study from the file times: first block start to last block end
% (blocks may run concurrently in several sessions and one after another within a session)
t_end = cellfun(@(f) getfield(dir(f), 'datenum'), files);
R.elapsed = (max(t_end) - min(t_end - R.block_elapsed / 86400)) * 86400;
R.n_blocks = numel(files);
end
