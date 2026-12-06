function segs = bkx_runs(mask)
%BKX_RUNS  [start end] index pairs of the runs of true values in a logical vector.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
mask = mask(:)'; d = diff([0, mask, 0]);
segs = [find(d == 1)', find(d == -1)' - 1];
end
