%% bifkit analysis of Model H: Holczer et al. 2020 (Sci Rep 10:17803), AMPK-ULK1-mTORC1 triangle
% Three variants: H1 direct AMPK -> ULK1 -| AMPK, H2 AMPK -> Prot -> ULK1 -| AMPK, H3 multiphosphorylation.
% Two bifurcation parameters: starvation STARV (bifkit name 'stress', log axis 0.001-100) and total
% mTORC1 mTORT (rapamycin lowers it; linear 0.01-1, STARV = 0). n_grid = 30 for detached branches.
% Expected (Python bifkit):
%   H1 STARV: LP 0.427, 1.386; HB_super 0.4646 (l1 = -92) and 3.033 (l1 = -1.59); rest stable to 1.386,
%             oscillation 1.23-3.03 (coexists with rest for 1.23-1.39); class LP+HB_super
%   H1 mTORT: LP 0.133, 0.150 only (Z-shape); no oscillation (homeostatic response to rapamycin)
%   H2 STARV: LP 0.411 (rest lost), HB_super 1.040 (l1 = -9.5), cycles 0.188-1.04; LP 1.129, 1.132;
%             rest and oscillation coexist for 0.19-0.41; class LP+HB_super
%   H2 mTORT: HB_super 0.138; the rest state lies on a DETACHED branch that starts at a fold at 0.825;
%             cycles to 0.89, so rest and oscillation coexist for 0.825-0.89
%   H3 STARV: HB_sub 0.0718 (l1 = +0.79), LP 0.0773, LPC 0.1012 (PD flag at 0.0666 is the low end of
%             the cycle branch); rest, steady autophagy and oscillation coexist for 0.0718-0.0773
%   H3 mTORT: HB_super 0.1123; detached rest branch from a fold at 0.5619; the cycles end at 0.5621 in
%             a SNIPER (period -> infinity) on that fold
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(here);   % the BIFKIT functions (matlab/bifkit) and the autophagy functions
EX = bk_example('autophagy', 'run_bifkit_modelH');
keys = {'H1', 'H2', 'H3'};
for j = 1:3
    % starvation axis [BIFKIT]
    [res, cy, c] = bk_autophagy_analyse(keys{j}, 'csv', bk_file(EX, 'data', sprintf('run_bifkit_modelH_%s_STARV.csv', keys{j})), 'tag', 'STARV');
    [model, constraints] = bk_autophagy_model(keys{j});
    resM = bk_bifurcation(model, 'mTORT', [0.01 1], 'constraints', constraints, 'log_parameter', false, 'n_grid', 30);
    cyM = {};
    for e = resM.events
        if strcmp(e.kind, 'HB') && bkx_physical(resM.sys, e.x(:)', e.lam), cyM{end+1} = bk_limit_cycles(resM, e); end %#ok<AGROW>   [BIFKIT]
    end
    cM = bk_classify(resM, cyM);
    fprintf('\n%s, mTORT axis: %s | %s\n', keys{j}, cM.label, cM.shape_label);
    v = model.var_names{end - 1};             % AMPK
    % H2 and H3: the rest state lies on a detached branch that starts at a fold close to the bottom of the
    % diagram; a second panel zooms on that fold (the physical fold with the largest mTORT)
    jv = find(strcmp(model.var_names, v)); lam_fold = -Inf; y_fold = NaN;
    for e = resM.events
        if strcmp(e.kind, 'LP') && bkx_physical(resM.sys, e.x(:)', e.lam) && e.lam > lam_fold, lam_fold = e.lam; y_fold = e.x(jv); end
    end
    zoom = any(strcmp(keys{j}, {'H2', 'H3'})) && isfinite(lam_fold);
    if zoom
        figure('Color', 'w', 'Name', sprintf('%s: mTORT axis', keys{j}), 'Units', 'inches', 'Position', [1 1 13 4.8]);
        axs = [subplot(1, 2, 1), subplot(1, 2, 2)];
    else
        figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.8], 'Name', sprintf('%s: mTORT axis', keys{j}));
        axs = gca;
    end
    for q = 1:numel(axs)
        bk_plot(resM, v, 'ax', axs(q), 'show_nonphysical', false, 'title', sprintf('%s vs mTORT: %s', keys{j}, cM.label));
        for k = 1:numel(cyM), if ~isempty(cyM{k}.lam), bk_plot_cycles(resM, cyM{k}, v, 'ax', axs(q)); end, end
    end
    if zoom
        xlim(axs(2), [lam_fold - 0.05, 1]); ylim(axs(2), [0, 4.5 * y_fold]);
        bk_panel_label(axs(1), '(a)'); bk_panel_label(axs(2), '(b)');
        fprintf(['%s, mTORT axis: panel (a) whole diagram, panel (b) zoom on the fold at mTORT = %.4g (%s = %.3g), ', ...
                 'where the detached branch of the rest state starts\n'], keys{j}, lam_fold, v, y_fold);
    end
end
bk_savefigs(EX);
bk_runreport('run_bifkit_modelH');
