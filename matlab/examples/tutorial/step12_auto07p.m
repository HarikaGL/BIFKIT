%% Tutorial step 12 - continuing bifkit's branches in AUTO-07P
% bifkit finds every branch (here the isola of Barik's ppMISA network); bk_to_auto writes the model
% for AUTO-07P (Fortran right-hand side, constants with the model's names, one starting point per
% branch, and a Python driver). The driver continues every branch in AUTO (the isola once around),
% the first fold in two parameters (S, gab) and the cycles of the first Hopf point, if any.
% AUTO-07P is run from its Python interface: build it (https://github.com/auto-07p/auto-07p, needs
% gfortran), set AUTO_DIR and PYTHONPATH=$AUTO_DIR/python, then run the driver (below, or by hand).
% The script also follows the isola in a second parameter with bifkit alone: diagrams at fixed values of
% gab, with the folds of each (the isola shrinks and vanishes near gab = 117). The figure shows bifkit's
% diagram and these folds. (The Python step draws AUTO's branches and fold curve over them when AUTO-07P is
% available: it reads them through AUTO's Python interface.)
%  Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, 'ppmisa'));
EX = bk_example('tutorial', 'step12_auto07p');
P = ppm_setup();
v = P.published{2, 2};                                   % Barik's isola
% bifurcation diagram [BIFKIT]
res = bk_bifurcation(P.model, 'S', [0.1 2000], 'parameters', P.struct(v));
lp = res.events(strcmp({res.events.kind}, 'LP'));
fprintf('bifkit folds: %s; closed branches: %d\n', mat2str([lp.lam], 9), sum([res.branches.closed]));
run_dir = bk_file(EX, 'data', 'auto_isola');
info = bk_to_auto(P.model, 'ppmm', res, 'second', 'gab', 'directory', run_dir);
disp(info)
if ~isempty(getenv('AUTO_DIR'))
    [st, out] = system(sprintf('cd "%s" && python3 ppmm_auto.py', run_dir));
    lines = strsplit(out, sprintf('\n'));
    disp(strjoin(lines(~cellfun(@isempty, regexp(lines, '^(LP|HB|Saving)'))), sprintf('\n')));
else
    fprintf('AUTO_DIR is not set: run  python3 ppmm_auto.py  in %s inside AUTO''s environment\n', run_dir);
end
%% bifkit diagrams at fixed gab: the folds of the isola in the second parameter
gabs = [5 15 26.57 50 80 110 115]; checks = cell(size(gabs));
for q = 1:numel(gabs)
    % a very small isola close to the value where it vanishes (here gab = 115, near the end of the fold
    % curve at gab = 117.29) can lie between the default starting points: use a finer starting grid there
    seeding = {}; if gabs(q) >= 110, seeding = {'n_grid', 60, 'n_starts', 40}; end
    pg = P.struct(v); pg.gab = gabs(q);
    rg = bk_bifurcation(P.model, 'S', [0.1 2000], 'parameters', pg, seeding{:});
    e = rg.events(strcmp({rg.events.kind}, 'LP'));
    e = e(arrayfun(@(w) bkx_physical(rg.sys, w.x', w.lam), e));
    checks{q} = sort([e.lam]);
    fprintf('  bifkit at gab = %6.2f: folds [%s]\n', gabs(q), strtrim(sprintf('%.3f ', checks{q})));
end
%% figure: (a) the diagram, (b) the folds in the (S, gab) plane
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.2]);
ax = subplot(1, 2, 1); hold(ax, 'on');
bk_plot(res, 'B', 'ax', ax);
xlim(ax, [0 700]); xlabel(ax, 'S'); ylabel(ax, 'B'); box(ax, 'on');
ax = subplot(1, 2, 2); hold(ax, 'on');
for q = 1:numel(gabs)
    plot(ax, checks{q}, gabs(q) * ones(size(checks{q})), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k', 'HandleVisibility', 'off');
end
plot(ax, NaN, NaN, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k', 'DisplayName', 'BIFKIT: LP (fold) at fixed gab');
xlabel(ax, 'S'); ylabel(ax, 'gab'); box(ax, 'on');
bk_savefig(fig, EX);   % save the figure
bk_runreport('step12_auto07p');
