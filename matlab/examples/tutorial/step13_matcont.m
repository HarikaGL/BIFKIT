%% Tutorial step 13 - continuing bifkit's branches in MatCont
% bifkit finds every branch (here the isola of Barik's ppMISA network, which a MatCont session started
% from a simulation does not reach); bk_to_matcont writes the model as a MatCont system file and one
% starting point per branch. If MatCont is available, this script then continues the isola and the
% main branch in MatCont and compares MatCont's folds with bifkit's.
%
% MatCont is NOT needed for bifkit and is NOT part of it. Keep MatCont in its own folder and give
% that folder here (the folder that contains MatCont's init.m); leave it empty to only write the files.
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
matcont_dir = '';                                   % e.g. '/home/user/MatCont7p6'
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit')); addpath(fullfile(here, 'ppmisa'));
EX = bk_example('tutorial', 'step13_matcont');
P = ppm_setup();
v = P.published{2, 2};                              % Barik's isola
pars = P.struct(v);
% bifurcation diagram [BIFKIT]
res = bk_bifurcation(P.model, 'S', [0.1 2000], 'parameters', pars);
lp = res.events(strcmp({res.events.kind}, 'LP'));
fprintf('bifkit folds: %s; closed branches: %d\n', mat2str(sort([lp.lam]), 9), sum([res.branches.closed]));
run_dir = bk_file(EX, 'data', 'matcont_isola'); if ~exist(run_dir, 'dir'), mkdir(run_dir); end
info = bk_to_matcont(P.model, fullfile(run_dir, 'ppmisa_mc.m'), res, 'parameters', pars);
disp(info)
addpath(run_dir);
% ---- MatCont (optional)
if ~isempty(matcont_dir) && exist(fullfile(matcont_dir, 'init.m'), 'file') && exist('init_EP_EP', 'file') ~= 2
    old = cd(matcont_dir); init; cd(old);           % MatCont's own set-up (adds its folders to the path)
end
if exist('init_EP_EP', 'file') ~= 2
    fprintf(['MatCont is not on the path: the files are written in %s.\n' ...
             'Set matcont_dir at the top of this script to run the MatCont part.\n'], run_dir);
else
    S = load(info.start_file); st = S.start;
    iB = find(strcmp(P.model.var_names, 'B'));
    opt = contset; opt = contset(opt, 'MaxNumPoints', 4000); opt = contset(opt, 'Singularities', 1);
    opt = contset(opt, 'MaxStepsize', 5); opt = contset(opt, 'MinStepsize', 1e-6);
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7 4.8]); ax = axes(fig);
    bk_plot(res, 'B', 'ax', ax);
    mc_lp = [];
    for k = 1:numel(st)
        for back = 0:double(~st(k).closed)          % an open branch: both directions; an isola: once round
            o = contset(opt, 'Backward', back);
            [x0, v0] = init_EP_EP(@ppmisa_mc, st(k).x0, st(k).p, st(k).ap);
            [x, ~, sg] = cont(@equilibrium, x0, v0, o);
            lam = x(end, :);
            plot(ax, lam, x(iB, :), 'k:', 'LineWidth', 2.25, 'HandleVisibility', 'off');
            for q = 1:numel(sg)
                if strcmp(strtrim(sg(q).label), 'LP'), mc_lp(end+1) = lam(sg(q).index); end %#ok<SAGROW>
            end
        end
    end
    mc_lp = unique(round(mc_lp(mc_lp >= 0.1 & mc_lp <= 2000), 6));
    fprintf('MatCont folds: %s\n', mat2str(mc_lp, 9));
    bl = sort([lp.lam]);
    if numel(mc_lp) == numel(bl)
        fprintf('largest difference bifkit - MatCont: %.3g (relative)\n', max(abs(mc_lp(:) - bl(:)) ./ abs(bl(:))));
    else
        fprintf('MatCont found %d folds, bifkit %d (MatCont continues only the branches it is started on)\n', numel(mc_lp), numel(bl));
    end
    title(ax, 'ppMISA isola: bifkit (colour) and MatCont (black dotted)');
    bk_savefig(fig, EX);   % save the figure
end
bk_runreport('step13_matcont');
