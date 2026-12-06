function sig = ppm_signature(SN, stableAt, Srange, jump_thr)
%PPM_SIGNATURE  Barik-style signature of a one-parameter diagram from exact fold locations.
%   sig = ppm_signature(SN, stableAt, [Slo Shi], jump_thr)
%   SN        locations of the saddle-node (fold) points in the bifurcation parameter
%   stableAt  function handle: stableAt(S) returns the stable steady-state values of B at S
%   The signature holds what Barik's classifier (BS_switchType_189BS) uses:
%     n_start, n_end   number of stable states at the two ends of the range
%     max_stable       largest number of coexisting stable states
%     SN               fold locations inside the range, sorted
%     jump             per fold: does the LOWEST stable state jump there (by more than jump_thr)?
%   The same signature is computed by the potential method (on its grid), by the inverse method
%   and from bifkit's branches, so the three are compared like for like (ppm_name names it).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4, jump_thr = 4; end
SN = sort(SN(SN > Srange(1) & SN <= Srange(2)));
SN = SN(:)';
n_start = numel(stableAt(Srange(1))); n_end = numel(stableAt(Srange(2)));
pts = [Srange(1), SN, Srange(2)];
mid = (pts(1:end-1) + pts(2:end)) / 2;
ms = max([n_start, n_end, arrayfun(@(s) numel(stableAt(s)), mid)]);
jump = false(size(SN));
for q = 1:numel(SN)
    s = SN(q);
    others = [Srange(1), SN([1:q-1, q+1:end]), Srange(2)];
    gap = min(abs(others(abs(others - s) > 1e-12 * max(1, s)) - s)); if isempty(gap), gap = s; end
    del = min(1e-4 * max(s, 1e-3), gap / 3);
    l = stableAt(s - del); rr = stableAt(s + del);
    for rep = 1:5                                % step out until the fold has really passed
        if numel(l) ~= numel(rr), break; end
        del = min(4 * del, gap / 2.5); l = stableAt(s - del); rr = stableAt(s + del);
    end
    if isempty(l) || isempty(rr), continue; end
    jump(q) = abs(min(l) - min(rr)) > jump_thr;
end
sig = struct('n_start', n_start, 'n_end', n_end, 'max_stable', ms, 'SN', SN, 'jump', jump);
end
