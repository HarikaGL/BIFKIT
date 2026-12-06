%% p53 isolas study, Fig 7: phase portraits at six points of the (alpha0, alpha2) plane of Fig 6.
%  Model: two-variable p53-Mdm2 model of Xu, Zhu, Lou & Wu (2026), J. Dyn. Diff. Equat.,
%  doi:10.1007/s10884-025-10471-1. The same figure as fig7_phase_portraits.py of the Python version.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
set(0, 'DefaultFigureVisible', 'off');
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
% 1. folders of the study and the model [BIFKIT]
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig7_phase_portraits');
m = p53_model2();
P = [0.0273 2; 0.0434 2; 0.149 2; 0.0406 3; 0.02507 3.5; 0.1098 8];      % (alpha0, alpha2)
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 15 9]);
fid = fopen(bk_file(EX, 'data', 'fig7_phase_portraits.txt'), 'w');
for q = 1:size(P, 1)
    a0 = P(q, 1); a2 = P(q, 2);
    % 2. steady states around alpha0 and the limit cycles born at the physical Hopf points [BIFKIT]
    r = bk_bifurcation(m, 'a0', [0.5 2] * a0, 'parameters', struct('a2', a2), 'simulate_seeds', false);
    hb = r.events(arrayfun(@(e) strcmp(e.kind, 'HB') && bkx_physical(r.sys, e.x', e.lam), r.events)); cys = cell(1, numel(hb));
    for k = 1:numel(hb), cys{k} = bk_limit_cycles(r, hb(k)); end
    % 3. phase portrait on logarithmic axes [BIFKIT]
    ax = subplot(2, 3, q);
    bk_phase_portrait(r, 'x', 'y', a0, 'cycles', cys, 'logx', true, 'logy', true, ...
                      'xlim', [10^-1.5 10^2.5], 'ylim', [10^-2.5 100], 'ax', ax);
    xlabel(ax, 'x (p53)'); ylabel(ax, 'y (Mdm2)');
    title(ax, sprintf('\\alpha_0 = %g, \\alpha_2 = %g', a0, a2), 'Interpreter', 'tex');
    % 4. type of every steady state at alpha0, from the eigenvalues of the Jacobian matrix [BIFKIT]
    E = zeros(0, 2); lab = {};
    for b = r.branches(:)'
        if ~all(b.physical), continue; end
        for j = 1:numel(b.lam) - 1
            if (b.lam(j) - a0) * (b.lam(j + 1) - a0) <= 0 && b.lam(j) ~= b.lam(j + 1)
                w = (a0 - b.lam(j)) / (b.lam(j + 1) - b.lam(j)); x = (1 - w) * b.x(j, :) + w * b.x(j + 1, :);
                if ~isempty(E) && min(sum(abs(log(E) - log(x)), 2)) < 1e-3, continue; end
                E(end + 1, :) = x; lab{end + 1} = eqclass(eig(bk_J(r.num, x', a0))); %#ok<SAGROW>
            end
        end
    end
    % 5. is there a stable limit cycle at alpha0 (stable orbits on both sides of alpha0) [BIFKIT]
    cyc = false;
    for k = 1:numel(cys)
        ls = cys{k}.lam(logical(cys{k}.stable));
        cyc = cyc || (~isempty(ls) && min(ls) <= a0 && a0 <= max(ls));
    end
    words = {'no', 'yes'};
    fprintf(fid, 'alpha0 = %g, alpha2 = %g: steady states %s; stable limit cycle: %s\n', a0, a2, ...
            strjoin(cellfun(@(c, k) sprintf('%s (%.3g, %.3g)', c, E(k, 1), E(k, 2)), lab, num2cell(1:numel(lab)), 'UniformOutput', false), ', '), words{cyc + 1});
end
fclose(fid);
% save the figure [BIFKIT]
bk_savefig(fig, bk_file(EX, 'figures', 'fig7_phase_portraits.png'));
type(bk_file(EX, 'data', 'fig7_phase_portraits.txt'));
bk_runreport(EX.run);
