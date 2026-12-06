%% Fig 4 of Xu et al. (2026): isolas of limit cycles in the (alpha0, gamma3) plane - computation.
%  (1) Hopf locus: Hopf points in alpha0 for gamma3 on a log grid (scan_loci).
%  (2) Cycle branches in gamma3 at fixed alpha0: from every Hopf point, and from every simulation that
%      kept oscillating and is not on a branch already traced (isolas of cycles have no Hopf point;
%      bk_limit_cycles detects that the branch closes and traces it once). The folds of cycles (LPC)
%      give points of the SNLC curve. Results are saved per alpha0 and the script resumes.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig4_compute');
m = p53_model2(); base = struct('a1', 3);
% (2) cycle branches [BIFKIT]
f2 = bk_file(EX, 'data', 'fig4_cycles.mat');
D = struct('a0', {}, 'res', {}, 'cycles', {}, 'source', {});
if exist(f2, 'file'), S = load(f2); D = S.D; end
a0s = [0.052 0.053 0.054 0.0545 0.0535 0.0525 0.0518 0.0512 0.0505 0.049 0.047];
for a0 = a0s
    if any(abs([D.a0] - a0) < 1e-12), continue; end
    t = tic; p = base; p.a0 = a0;
    r = bk_bifurcation(m, 'g3', [5e-5 0.25], 'parameters', p, 'n_grid', 30);
    cyc = {}; src = {}; done_hb = [];
    for e = r.events
        if ~strcmp(e.kind, 'HB') || ~bkx_physical(r.sys, e.x', e.lam), continue; end
        if any(abs(done_hb - e.lam) < 1e-3 * e.lam), continue; end      % end point of a branch already traced
        % small steps: near a subcritical Hopf point the stable and unstable sheets lie close together
        cy = bk_limit_cycles(r, e, 'max_steps', 1500, 'ds_max', 0.02);
        if isempty(cy.lam), continue; end
        cyc{end+1} = cy; src{end+1} = sprintf('HB %.5g', e.lam); %#ok<SAGROW>
        if strncmp(cy.end, 'amplitude returned', 18)                     % mark the Hopf point it reached
            hl = arrayfun(@(q) q.lam, r.events(strcmp({r.events.kind}, 'HB')));
            [~, j] = min(abs(hl - cy.lam(end))); done_hb(end+1) = hl(j); %#ok<SAGROW>
        end
    end
    more = bkx_more_cycles(r, cyc, {'max_steps', 400}, 3);
    for k = 1:numel(more), cyc{end+1} = more{k}; src{end+1} = sprintf('simulation at %.5g', more{k}.hopf.lam); end %#ok<SAGROW>
    D(end+1) = struct('a0', a0, 'res', r, 'cycles', {cyc}, 'source', {src}); %#ok<SAGROW>
    save(f2, 'D', '-v7');
    fprintf('a0 = %.4g: %d cycle branches (%.0f s)\n', a0, numel(cyc), toc(t));
    for k = 1:numel(cyc)
        cy = cyc{k}; lp = cy.events(strcmp({cy.events.kind}, 'LPC'));
        fprintf('   from %s: g3 %.5g..%.5g, LPC at %s; %s\n', src{k}, min(cy.lam), max(cy.lam), mat2str([lp.lam], 6), cy.end);
    end
end
% (1) Hopf locus
L = scan_loci(m, 'a0', [0.02 0.1], 'g3', logspace(log10(5e-5), log10(0.25), 50), base, ...
              bk_file(EX, 'data', 'fig4_hopf.mat'), 'simulate_seeds', false);
fprintf('Hopf locus: %d points\n', sum(L(:, 2) == 2));
bk_runreport(EX.run);
