function [res, cycles, c] = bk_autophagy_analyse(key, varargin)
%BK_AUTOPHAGY_ANALYSE  Full bifkit analysis of one autophagy model against stress.
%   [res, cycles, c] = bk_autophagy_analyse(key)
%   [res, cycles, c] = bk_autophagy_analyse(key, 'range', [lo hi], 'parameters', struct(...), ...
%                                           'plot', true, 'csv', 'file.csv', 'tag', 'text')
%
%   1. bk_bifurcation: every steady-state branch in the stress range, with the physical
%      constraints of bk_autophagy_model; LP, HB (period, first Lyapunov coefficient l1) and BP.
%   2. bk_limit_cycles from every distinct physical Hopf point: min/max envelope, period,
%      Floquet stability, LPC / PD / NS, and how the cycle branch ends (SNIPER, homoclinic,
%      Hopf-Hopf connection).
%   3. bk_classify: codimension-1 label of the diagram, e.g. 'LP+HB_super+LPC'.
%   4. Optional figure (all six variables, stable solid / unstable dashed / cycle band) and CSV.
%
%   key : 'A' (2018 NRF2), 'B' (2021 general), 'C' (2025 ER stress), 'D' (2013 Bcl2 switch)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

% model [BIFKIT]
[model, constraints, info] = bk_autophagy_model(key);
o = struct('range', info.range, 'parameters', struct(), 'plot', true, 'csv', '', 'tag', '', ...
           'cycles', true, 'cycle_wall', Inf);   % no time limit by default
for k = 1:2:numel(varargin), o.(varargin{k}) = varargin{k+1}; end
lo = o.range(1); hi = o.range(2);
logp = lo > 0 && hi / lo > 100;

fprintf('\n===== Model %s %s: stress in [%g, %g] =====\n', key, o.tag, lo, hi);
tic;
% bifurcation diagram [BIFKIT]
res = bk_bifurcation(model, 'stress', o.range, 'parameters', o.parameters, ...
                     'constraints', constraints, 'log_parameter', logp);
fprintf('steady states: %.0f s\n', toc);
bk_summary(res);

% --- limit cycles from each distinct physical Hopf point [BIFKIT]
cycles = {};
if o.cycles
    seen = [];
    for e = res.events
        if ~strcmp(e.kind, 'HB') || ~bkx_physical(res.sys, e.x(:)', e.lam), continue; end
        if any(abs(e.lam - seen) < 1e-4 * (hi - lo)), continue; end
        seen(end+1) = e.lam; %#ok<AGROW>
        tic;
        cy = bk_limit_cycles(res, e, 'wall', o.cycle_wall);
        cycles{end+1} = cy; %#ok<AGROW>
        if ~isempty(cy.lam)
            fprintf('HB at %.5g (l1 = %.3g, %s): %d orbits, stress %.4g..%.4g, period %.3g..%.3g, %d/%d stable (%.0f s)\n', ...
                e.lam, e.info.l1, e.info.criticality, numel(cy.lam), min(cy.lam), max(cy.lam), ...
                min(cy.period), max(cy.period), sum(cy.stable), numel(cy.stable), toc);
            fprintf('   cycle branch ends: %s | %s\n', cy.end, cy.end_type);
        end
    end
end

% --- codimension-1 classification [BIFKIT]
c = bk_classify(res, cycles);
fprintf('\nClass of Model %s %s: %s\n', key, o.tag, c.label);
fprintf('Shape: %s\n', c.shape_label);
% bifkit can report the same point once per branch that passes through it; print each once
done = {};
for j = 1:numel(c.events)
    key_j = sprintf('%s@%.4f', c.events(j).type, c.events(j).lam);
    if any(strcmp(done, key_j)), continue; end
    done{end+1} = key_j; %#ok<AGROW>
    fprintf('   %-16s stress = %9.5f   (%s)\n', c.events(j).type, c.events(j).lam, c.events(j).source);
end

% write all branch points and bifurcation points as CSV files [BIFKIT]
if ~isempty(o.csv), bk_to_csv(res, o.csv); end
if o.plot
    vars = model.var_names;
    nv = numel(vars); ncol = min(4, max(3, ceil(sqrt(nv)))); nrow = ceil(nv / ncol);   % grid fits every variable
    figure('Color', 'w', 'Name', sprintf('BIFKIT Model %s %s', key, o.tag), 'Units', 'inches', 'Position', [0.6 0.6 3.4 * ncol, 3.3 * nrow]);
    for iv = 1:nv
        ax = subplot(nrow, ncol, iv);
        bk_plot(res, vars{iv}, 'ax', ax, 'logx', info.logx && lo > 0, 'show_nonphysical', false, 'title', vars{iv});
        for k = 1:numel(cycles)
            if ~isempty(cycles{k}.lam), bk_plot_cycles(res, cycles{k}, vars{iv}, 'ax', ax); end
        end
    end
    sgtitle(sprintf('bifkit, Model %s %s: %s', key, o.tag, strrep(c.label, '_', '\_')), 'FontSize', 13);
end
end
