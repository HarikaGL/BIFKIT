% Runs all detached-branch examples (figures in matlab/figures/detached/<example>/), in parallel when a pool
% is available. The Command Window output of all examples is saved in
% matlab/logs/detached/run_all_detached/run_all_detached.txt.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('detached', 'run_all_detached');
E = detached_examples(); ids = {E.id}; tt = zeros(1, numel(ids)); t0 = tic;
parfor k = 1:numel(ids)
    t = tic; run_detached_example(ids{k}); close all; tt(k) = toc(t);
end
nw = 0; try, p = gcp('nocreate'); if ~isempty(p), nw = p.NumWorkers; end, catch, end
bkx_runlog('add', toc(t0), sum(tt), nw);
% galleries for the Tutorials: published models (D01-D11) and modified models (D12-D16) [BIFKIT]
pub = {}; modf = {};
for k = 1:numel(E)
    f = fullfile(EX.root, 'figures', 'detached', E(k).file, [E(k).file, '.png']);
    if ~exist(f, 'file'), continue; end
    if isempty(E(k).orig), pub{end+1} = f; else, modf{end+1} = f; end %#ok<AGROW>
end
if ~isempty(pub), imwrite(stack(pub, 3), bk_file(EX, 'figures', 'run_all_detached_gallery.png')); end
if ~isempty(modf), imwrite(stack(modf, 1), bk_file(EX, 'figures', 'run_all_detached_modified.png')); end
bk_runreport('run_all_detached');

function G = stack(files, ncol)
% images in rows of ncol (padded white to a common size)
I = cellfun(@imread, files, 'UniformOutput', false);
h = max(cellfun(@(a) size(a, 1), I)); w = max(cellfun(@(a) size(a, 2), I));
for q = 1:numel(I), a = 255 * ones(h, w, 3, 'uint8'); b = I{q}; if size(b, 3) == 1, b = repmat(b, 1, 1, 3); end
    a(1:size(b, 1), 1:size(b, 2), :) = b(:, :, 1:3); I{q} = a; end
G = [];
for r = 1:ncol:numel(I)                             % rows of ncol; a short last row is centred
    row = cat(2, I{r:min(r + ncol - 1, numel(I))});
    pad = ncol * w - size(row, 2); L = floor(pad / 2);
    row = [255 * ones(h, L, 3, 'uint8'), row, 255 * ones(h, pad - L, 3, 'uint8')];
    G = [G; row]; %#ok<AGROW>
end
end
