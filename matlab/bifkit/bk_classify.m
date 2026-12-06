function c = bk_classify(res, cycles, shape_var)
%BK_CLASSIFY  Codimension-1 bifurcations of one diagram (physical, inside the parameter range).
%   c = bk_classify(res)            steady-state events only
%   c = bk_classify(res, cycles)    plus the limit-cycle events from bk_limit_cycles (cell array)
%   Types: LP (fold / saddle-node), HB_super, HB_sub (Hopf), BP_pitchfork, BP_transcritical,
%          LPC (fold of cycles), PD (period doubling), NS (torus), SNIPER (saddle-node on invariant
%          circle), HOM (homoclinic / saddle-loop, SLC), HB_unknown (Hopf point whose first Lyapunov
%          coefficient is zero or could not be computed: type not determined), BP_unknown (branch
%          point whose type could not be decided from the branches that meet there).
%          No event in range = 'non-singular'.
%   c.events lists every counted bifurcation point (one entry per point, so it matches c.counts):
%   type, lam, branch (steady-state branch or cycle branch), source ('equilibria' | 'cycles'),
%   l1 and period (Hopf), detail (pitchfork/transcritical typing, basis of a cycle-end label).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, cycles = {}; end
if nargin < 3, shape_var = ''; end
types = {'LP', 'HB_super', 'HB_sub', 'BP_pitchfork', 'BP_transcritical', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM', 'HB_unknown', 'BP_unknown'};
names = {'fold (saddle-node)', 'Hopf (supercritical)', 'Hopf (subcritical)', 'pitchfork', 'transcritical', ...
         'fold of cycles (LPC)', 'period doubling', 'torus (Neimark-Sacker)', 'SNIPER', 'homoclinic (SLC)', ...
         'Hopf (type not determined)', 'branch point (type not determined)'};
order = [1 2 3 11 4 5 12 6 7 8 9 10];      % order of the types in the label
cnt = zeros(1, numel(types));
lo = res.lam_range(1); hi = res.lam_range(2); span = hi - lo;
ev = res.events;
hopf = struct('lam', {}, 'l1', {}, 'criticality', {}, 'period', {});
bpinfo = {};
bpseen = struct('lam', {}, 'x', {});   % branch points already counted
evt = struct('type', {}, 'lam', {}, 'branch', {}, 'source', {}, 'l1', {}, 'period', {}, 'detail', {});
    function addev(typ, lam, br, src, l1, per, det)
        evt(end+1) = struct('type', typ, 'lam', lam, 'branch', br, 'source', src, 'l1', l1, 'period', per, 'detail', det);
    end
for k = 1:numel(ev)
    e = ev(k);
    if e.lam < lo || e.lam > hi || ~bkx_physical(res.sys, e.x', e.lam), continue; end
    switch e.kind
        case 'LP'
            vertex = false;           % tip of a pitchfork branch is not a separate fold
            for b = ev
                if strcmp(b.kind, 'BP') && abs(b.lam - e.lam) < 1e-4 * span && bkx_same_state(b.x, e.x)
                    vertex = true;
                end
            end
            if ~vertex, cnt(1) = cnt(1) + 1; addev('LP', e.lam, e.branch, 'equilibria', NaN, NaN, ''); end
        case 'HB'
            % supercritical: first Lyapunov coefficient l1 < 0; subcritical: l1 > 0; l1 zero or not computed: type not determined
            if e.info.l1 > 0, cnt(3) = cnt(3) + 1; ht = 'HB_sub';
            elseif e.info.l1 < 0, cnt(2) = cnt(2) + 1; ht = 'HB_super';
            else, cnt(11) = cnt(11) + 1; ht = 'HB_unknown'; end
            addev(ht, e.lam, e.branch, 'equilibria', e.info.l1, e.info.period, e.info.criticality);
            hopf(end+1) = struct('lam', e.lam, 'l1', e.info.l1, 'criticality', e.info.criticality, 'period', e.info.period); %#ok<AGROW>
        case 'BP'
            dup = false;              % the same branch point found on both crossing branches counts once
            for q = 1:numel(bpseen)   % compared with the branch points already counted (as Python)
                f = bpseen(q);
                if abs(f.lam - e.lam) < 1e-4 * span && bkx_same_state(f.x, e.x), dup = true; end
            end
            if dup, continue; end
            bpseen(end+1) = struct('lam', e.lam, 'x', e.x); %#ok<AGROW>
            t = bk_pitchfork_type(res, e);
            bpinfo{end+1} = t; %#ok<AGROW>
            if ~isempty(strfind(t, 'transcritical')), cnt(5) = cnt(5) + 1; bt = 'BP_transcritical';
            elseif isempty(t) || strncmp(t, 'undetermined', 12), cnt(12) = cnt(12) + 1; bt = 'BP_unknown';
            else, cnt(4) = cnt(4) + 1; bt = 'BP_pitchfork'; end
            addev(bt, e.lam, e.branch, 'equilibria', NaN, NaN, t);
    end
end
ends = {};
for k = 1:numel(cycles)
    cy = cycles{k};
    if isempty(cy) || isempty(cy.lam), continue; end
    % as for steady states, only the physical part of a branch of cycles is counted
    ph = true(numel(cy.lam), 1);
    if isfield(cy, 'physical') && numel(cy.physical) == numel(cy.lam), ph = logical(cy.physical(:)); end
    for e = cy.events
        if e.lam < lo || e.lam > hi, continue; end
        [~, je] = min(abs(cy.lam(:) - e.lam));
        if ~ph(je), continue; end
        switch e.kind
            case 'LPC', cnt(6) = cnt(6) + 1;
            case 'PD', cnt(7) = cnt(7) + 1;
            case 'NS', cnt(8) = cnt(8) + 1;
            otherwise, continue
        end
        addev(e.kind, e.lam, k, 'cycles', NaN, NaN, '');
    end
    pairs = {cy.end_type, cy.end_info, ph(end)};
    if isfield(cy, 'end_type2') && ~isempty(cy.end_type2), pairs(end+1, :) = {cy.end_type2, cy.end_info2, ph(1)}; end
    for q = 1:size(pairs, 1)
        et = pairs{q, 1}; ei = pairs{q, 2};
        if isempty(et) || ~pairs{q, 3}, continue; end
        ends{end+1} = et; %#ok<AGROW>
        inr = isfield(ei, 'lam_end') && ei.lam_end >= lo && ei.lam_end <= hi;
        bas = ''; if isfield(ei, 'basis'), bas = ei.basis; end
        if strcmp(et, 'SNIPER') && inr, cnt(9) = cnt(9) + 1; addev('SNIPER', ei.lam_end, k, 'cycles', NaN, Inf, bas); end
        if ~isempty(strfind(et, 'homoclinic')) && inr, cnt(10) = cnt(10) + 1; addev('HOM', ei.lam_end, k, 'cycles', NaN, Inf, bas); end
    end
end
present = order(cnt(order) > 0);
c = struct();
c.types = types; c.counts = cnt;
c.codim1 = names(present);
if isempty(present)
    c.label = 'non-singular';
else
    c.label = strjoin(types(present), '+');
end
c.n_types = numel(present);
c.hopf = hopf;
c.bp_types = bpinfo;
c.events = evt;
c.cycle_ends = ends;
w = bk_windows(res);
c.n_windows = size(w, 1);
if isempty(w), c.max_stable = double(any(arrayfun(@(b) any(b.stable & b.physical), res.branches))); else, c.max_stable = max(w(:, 3)); end
c.n_isolas = sum(arrayfun(@(b) b.closed && any(b.physical), res.branches));
c.shape = bk_describe(res);
[~, c.shape_label] = bk_shapes(res, shape_var);
end
