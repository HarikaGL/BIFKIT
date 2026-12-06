function extra = bkx_more_cycles(res, cycles, cyco, max_new, max_tries)
%BKX_MORE_CYCLES  Continue cycles that simulations found (res.oscillations) but that are not on a
%   branch already computed from a Hopf point (e.g. cycles born at a fold of cycles, a SNIPER or a
%   homoclinic orbit). At most max_new new branches.
%   Rules: only simulations with a physical final state are used (a state on a physical cycle
%   satisfies the constraints of the model), and not those with a relative amplitude below 1e-4
%   (slowly damped foci). At one parameter value they are tried with the larger final amplitude
%   first, at most max_tries of them, until one gives a cycle. A cycle is kept only if it is
%   physical somewhere (all states of the orbit satisfy the constraints of the model).
%   The same rules as _more_cycles in bifkit.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 4 || isempty(max_new), max_new = 2; end
if nargin < 5 || isempty(max_tries), max_tries = 3; end
extra = {};
lo = res.lam_range(1); hi = res.lam_range(2);
covered = zeros(0, 2);
for k = 1:numel(cycles)
    cy = cycles{k};
    if ~isempty(cy) && ~isempty(cy.lam), covered(end+1, :) = [min(cy.lam), max(cy.lam)]; end %#ok<AGROW>
end
osc = res.oscillations;
if isempty(osc), return; end
if isfield(osc, 'amp'), amp = [osc.amp]; else, amp = ones(1, numel(osc)); end
lams = [osc.lam];
for v = unique(lams)
    if numel(extra) >= max_new || bkx_deadline('passed'), break; end
    if v < lo || v > hi, continue; end
    idx = find(lams == v & amp >= 1e-4);
    if isempty(idx), continue; end
    phys = false(size(idx));
    for j = 1:numel(idx), phys(j) = bkx_physical(res.sys, osc(idx(j)).x(:), v, 1e-6); end   % 1e-6: tolerance for integrated states
    idx = idx(phys);
    if isempty(idx), continue; end
    [~, ord] = sortrows([-amp(idx)', idx(:)]);          % larger amplitude first, then the earlier start
    idx = idx(ord);
    for k = idx(1:min(max_tries, numel(idx)))
        if bkx_deadline('passed') || any(v >= covered(:, 1) & v <= covered(:, 2)), break; end
        rec = osc(k);
        try
            cy = bk_limit_cycles(res, rec, 'message', false, cyco{:});
        catch
            continue
        end
        if numel(cy.lam) < 3 || max(max(cy.xmax - cy.xmin, [], 2)) < 1e-4 * max(abs(rec.x(:))), continue; end
        if ~any(cy.physical), continue; end
        extra{end+1} = cy; %#ok<AGROW>
        covered(end+1, :) = [min(cy.lam), max(cy.lam)]; %#ok<AGROW>
        break
    end
end
end
