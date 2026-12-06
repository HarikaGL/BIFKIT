%% EMBED examples in MatCont: why a single starting point misses detached branches, and how
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
%% bifkit's starting points let MatCont trace them (examples D14-D16, published and modified)
%
% The EMBED pipeline (Harika & Sriram 2026, ACS Omega) continues each parameter set in MatCont from one
% steady state found by simulation. A branch that is not connected to that state (a detached branch) is
% then never traced. Here, for the three 1D models of the EMBED Supporting Information (SNTC with
% LP > BP, SNTC with LP < BP, SNPF), both as published and with the constant flux h that makes a branch
% detached (Tutorials, Part G1), the script
%   1. runs MatCont from one simulated steady state, as EMBED does ("single start");
%   2. runs bifkit, exports the model and one starting point per branch (bk_to_matcont), and continues
%      every exported start in MatCont, in both directions ("bifkit starts");
%   3. prints the folds (LP) and branch points (BP) found by bifkit and by the two MatCont runs, and saves a
%      figure per example (left: single start, right: bifkit starts; bifkit's diagram underneath).
%
% MatCont is not part of bifkit. Keep it in its own folder and give that folder below (the folder with
% MatCont's init.m). Without MatCont the script stops after writing the export files.
matcont_dir = '';                                    % e.g. '/home/user/MatCont7p6'
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('detached', 'embed_matcont');
if ~isempty(matcont_dir) && exist(fullfile(matcont_dir, 'init.m'), 'file') && exist('init_EP_EP', 'file') ~= 2
    old = cd(matcont_dir); init; cd(old);
end
have_mc = exist('init_EP_EP', 'file') == 2;
out_dir = EX.data; if ~exist(out_dir, 'dir'), mkdir(out_dir); end   % the MatCont export files (matlab/data/detached/embed_matcont)
addpath(out_dir);
E = detached_examples(); E = E(ismember({E.id}, {'D14', 'D15', 'D16'}));
for k = 1:numel(E)
    e = E(k);
    for version = {'published', 'modified'}
        v = version{1};
        if strcmp(v, 'published'), txt = e.orig; else, txt = e.text; end
        name = lower(sprintf('%s_%s', e.id, v));
        % model [BIFKIT]
        model = bk_model_from_text(txt, 'name', name);
        res = bk_bifurcation(model, e.par, e.range, 'positive', e.positive);
        bkpts = res.events(ismember({res.events.kind}, {'LP', 'BP'}));
        [~, label] = bk_shapes(res, e.var);
        fprintf('\n%s (%s): %s\n', e.id, v, txt{1});
        fprintf('   bifkit           : %s   [%s]\n', fmt_pts(bkpts), label);
        info = bk_to_matcont(model, fullfile(out_dir, [name, '_mc.m']), res);
        if ~have_mc
            fprintf('   MatCont not on the path: files written to %s\n', out_dir); continue
        end
        sys = str2func([name, '_mc']);
        S = load(info.start_file); st = S.start;
        opt = contset; opt = contset(opt, 'MaxNumPoints', 3000); opt = contset(opt, 'Singularities', 1);
        opt = contset(opt, 'MaxStepsize', 0.01); opt = contset(opt, 'MinStepsize', 1e-7);
        % 1) EMBED style: one steady state from a simulation at the left end of the range [BIFKIT]
        p0 = st(1).p; p0(st(1).ap) = e.range(1);
        pars = cell2struct(num2cell(p0(:)'), info.par_names, 2);
        [~, X] = bk_simulate(model, 'parameters', pars, 't_end', 500);
        single = run_mc(sys, X(end, :)', p0, st(1).ap, opt, e.range);
        % 2) every starting point exported by bifkit [BIFKIT]
        starts = struct('lam', {}, 'x', {}, 'pts', {});
        for j = 1:numel(st)
            starts = [starts, run_mc(sys, st(j).x0, st(j).p, st(j).ap, opt, e.range)]; %#ok<AGROW>
        end
        fprintf('   MatCont, single  : %s\n', fmt_pts([single.pts]));
        fprintf('   MatCont, bifkit  : %s\n', fmt_pts([starts.pts]));
        fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 4.6]);
        ttl = {'MatCont from one simulated state (EMBED)', 'MatCont from bifkit''s starting points'};
        curves = {single, starts};
        for q = 1:2
            ax = subplot(1, 2, q, 'Parent', fig); hold(ax, 'on');
            bk_plot(res, e.var, 'ax', ax, 'color', [0.7 0.7 0.7]);
            for c = curves{q}, plot(ax, c.lam, c.x, 'k-', 'LineWidth', 2.25, 'HandleVisibility', 'off'); end
            P = [curves{q}.pts];
            for pt = P, plot(ax, pt.lam, pt.x, 'mo', 'MarkerSize', 9, 'LineWidth', 2, 'HandleVisibility', 'off'); end
            title(ax, {sprintf('%s %s', e.id, v), ttl{q}}); xlabel(ax, e.par); ylabel(ax, e.var); bkx_pub_axes(ax);
        end
        bk_savefig(fig, EX, name, 'legend', false);
    end
end
bk_runreport('embed_matcont');

function C = run_mc(sys, x0, p, ap, opt, rng)
% continue one starting point in both directions; returns the curves and their LP/BP points
C = struct('lam', {}, 'x', {}, 'pts', {});
for back = [0 1]
    try
        o = contset(opt, 'Backward', back);
        [x0c, v0] = init_EP_EP(sys, x0, p, ap);
        [x, ~, sg] = cont(@equilibrium, x0c, v0, o);
        keep = x(end, :) >= rng(1) - 0.05 & x(end, :) <= rng(2) + 0.05;
        pts = struct('kind', {}, 'lam', {}, 'x', {});
        for q = 1:numel(sg)
            lab = strtrim(sg(q).label);
            if any(strcmp(lab, {'LP', 'BP'}))
                pts(end+1) = struct('kind', lab, 'lam', x(end, sg(q).index), 'x', x(1, sg(q).index)); %#ok<AGROW>
            end
        end
        C(end+1) = struct('lam', x(end, keep), 'x', x(1, keep), 'pts', pts); %#ok<AGROW>
    catch err
        fprintf('   (MatCont run failed: %s)\n', err.message);
    end
end
end

function s = fmt_pts(P)
if isempty(P), s = 'none'; return; end
lam = [P.lam]; kinds = {P.kind};
[lam, o] = sort(lam); kinds = kinds(o);
keep = [true, abs(diff(lam)) > 1e-6 | ~strcmp(kinds(2:end), kinds(1:end-1))];
s = strjoin(arrayfun(@(i) sprintf('%s %.5g', kinds{i}, lam(i)), find(keep), 'UniformOutput', false), ', ');
end
