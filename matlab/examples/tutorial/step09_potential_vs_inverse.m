%% Tutorial step 9 - Barik's pseudo-potential method, the inverse method and bifkit on the four
%  published noncanonical switches of the ppMISA network (mushroom, isola, inverted isola,
%  inverted mushroom; Das & Barik, STAR Protocols 2023 and iScience 2023).
%
%  Three ways to obtain the same one-parameter diagram in the signal S:
%   1. pseudo-potential (Barik): A is eliminated by its quasi-steady state, so B' = f(B;S); for
%      every S on a grid the potential U(B;S) = -int f dB is computed on a B grid; its minima are
%      the stable states, its maxima the unstable ones (ppm_potential, 1-parameter mode:
%      S = 0:0.1:1000, B = 0:1:10000, as in Barik's 1p code).
%   2. inverse method: S is not stepped; the steady states are the zero curve of f(B,S) over the
%      bounded box of B, traced once; folds are solved exactly (ppm_inverse).
%   3. bifkit: the full two-variable model, seeded and continued (bk_bifurcation).
%  All three are named with Barik's switch names from the same signature (ppm_signature,
%  ppm_name): number of stable states at the ends, fold locations, and at which folds the lowest
%  stable state jumps.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, 'ppmisa'));
EX = bk_example('tutorial', 'step09_potential_vs_inverse');
P = ppm_setup(); iB = find(strcmp(P.model.var_names, 'B'));
Sr = [0.01 1000];
fprintf('%-18s %-6s | %-6s %-34s %7s | %-6s %-34s %7s | %-6s %-30s %7s\n', 'set', 'paper', ...
        'inv.', 'folds (exact)', 'time', 'bifkit', 'folds', 'time', 'pot.', 'folds (grid)', 'time');
results = struct('name', {}, 'inv', {}, 'bk', {}, 'res', {}, 'pot', {}, 't_bk', {});
for k = 1:size(P.published, 1)
    v = P.published{k, 2};
    inv = ppm_inverse(v, 'Srange', Sr);
    % bifurcation diagram [BIFKIT]
    t = tic; res = bk_bifurcation(P.model, 'S', Sr, 'parameters', P.struct(v)); tb = toc(t);
    bk = ppm_from_bifkit(res.branches, res.events, Sr, iB);
    ku = []; if k == 2, ku = [20 10]; end                            % keep the landscape of the isola
    pot = ppm_potential(v, 'keep_U', ku);
    results(k) = struct('name', P.published{k, 1}, 'inv', inv, 'bk', bk, 'res', res, 'pot', pot, 't_bk', tb);
    fprintf('%-18s %-6s | %-6s %-34s %6.2fs | %-6s %-34s %6.1fs | %-6s %-30s %6.1fs\n', P.published{k, 1}, ...
            P.published{k, 3}, inv.name, mat2str(inv.SN, 6), inv.seconds, bk.name, mat2str(bk.SN, 6), tb, ...
            pot.name, mat2str(pot.SN', 5), pot.seconds);
end
% no Hopf points: at every steady state of every branch the 2x2 Jacobian has det > 0 or trace < 0
nh = 0;
for k = 1:numel(results), nh = nh + sum(strcmp({results(k).res.events.kind}, 'HB')); end
fprintf('Hopf points found by bifkit in the four diagrams: %d (so potential minima = stable states)\n', nh);
% ---- figure: the three methods on top of each other
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 8]);
for k = 1:numel(results)
    subplot(2, 2, k); hold on
    pot = results(k).pot;
    sS = []; sB = []; uS = []; uB = [];
    for j = 1:max(1, floor(numel(pot.S) / 40)):numel(pot.S)         % about 40 grid values of S
        sS = [sS, repmat(pot.S(j), 1, numel(pot.stable{j}))]; sB = [sB, pot.stable{j}]; %#ok<AGROW>
        uS = [uS, repmat(pot.S(j), 1, numel(pot.unstable{j}))]; uB = [uB, pot.unstable{j}]; %#ok<AGROW>
    end
    % diagram of B in the standard style [BIFKIT]
    bk_plot(results(k).res, 'B', 'ax', gca);
    % minima and maxima of the pseudo-potential (at about 40 values of S), folds of the inverse method
    plot(sS, sB, '.', 'Color', 'k', 'MarkerSize', 12, 'HandleVisibility', 'off');
    plot(uS, uB, '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 12, 'HandleVisibility', 'off');
    fo = results(k).inv.folds; fo = fo(fo(:, 1) <= Sr(2), :);
    plot(fo(:, 1), fo(:, 2), 'o', 'MarkerSize', 14, 'MarkerEdgeColor', 'k', 'LineWidth', 1.8, 'HandleVisibility', 'off');
    xlim([0 max(500, 1.15 * max(fo(:, 1)))]); box on
    if k == 1                                                       % legend names of the two other methods
        plot(NaN, NaN, '.', 'Color', 'k', 'MarkerSize', 12, 'DisplayName', 'pseudo-potential: minima');
        plot(NaN, NaN, '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 12, 'DisplayName', 'pseudo-potential: maxima');
        plot(NaN, NaN, 'o', 'MarkerSize', 14, 'MarkerEdgeColor', 'k', 'LineWidth', 1.8, 'DisplayName', 'inverse method: LP (fold)');
    end
    xlabel('S'); ylabel(sprintf('B   (%s)', results(k).name));        % the panel is named on its axis (no titles)
end
bk_savefig(gcf, EX, 'three_methods');   % save the figure
% ---- figure: pseudo-potential landscape of the isola with the bifkit branches
pot = results(2).pot; res = results(2).res;
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.6]); hold on
E = pot.U - min(pot.U(:));                                         % lowest energy scaled to 0
contour(pot.U_S, pot.U_B, log(E' + 1), 30);
bk_plot(res, 'B', 'ax', gca);
xlim([0 600]); ylim([0 2500]); box on; cb = colorbar; ylabel(cb, 'log(U - U_{min} + 1), U = pseudo-potential');
xlabel('S'); ylabel('B'); title('isola: log pseudo-potential (contours) and bifkit branches');
bk_savefig(gcf, EX, 'isola_landscape');   % save the figure
bk_runreport('step09_potential_vs_inverse');
