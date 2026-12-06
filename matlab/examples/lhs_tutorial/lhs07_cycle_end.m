%% LHS 7 - how a branch of limit cycles ends, across a design
% Companion to tutorial step 7. Step 7 shows two single cases: a cycle that dies at a saddle-node
% ON the cycle (SNIPER) and a cycle that grows into a homoclinic loop. Step 8 already samples the
% SNIPER family. Here the HOMOCLINIC family is sampled, and the sampling is arranged so that the
% Hopf point itself has a closed-form location - so each sample checks both the Hopf detector and
% the cycle-end classifier.
%
% Model:  x' = y,  y' = mu*y + x - x^2 + c*x*y.
% The fixed points are (0,0) (a saddle) and (1,0). At (1,0) the Jacobian is [0 1; -1, mu + c], so
% det = 1 and trace = mu + c:
%     Hopf at mu = -c,  omega = 1,  period = 2*pi,
% for every sampled c. The cycle born there grows as mu increases until it collides with the
% saddle at the origin: the branch ends in a homoclinic (saddle-loop) connection, not a SNIPER.
% bifkit distinguishes the two from the way the period diverges (-log law versus a -1/2 power law),
% so the expected cycle-end label is the same for every sample while the Hopf location moves.
%  Model reference: homoclinic example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs07_cycle_end');

% model [BIFKIT]
model = bk_model_from_text({
    'x'' = y'
    'y'' = mu*y + x - x^2 + c*x*y'
    'par mu=-1.5, c=1'
    'init x=1, y=0'}, 'name', 'homoclinic family');

parameter = 'mu'; prange = [-2.5 0.2];
spec = {'c', [0.6 2.0], 'lin'};         % Hopf at mu = -c, inside prange throughout

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 20, 'seed', 13, 'n_jobs', -1, ...
                      'bif_options', {'positive', false}, 'cycles', true, 'amplitude_var', 'x', ...
                      'cycle_options', {'max_steps', 400, 't_max_factor', 30}, ...
                      'save_file', bk_file(EX, 'data', 'lhs07_cycle_end.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs07_cycle_end.csv'));

fprintf('\n%7s %14s %14s %11s %11s %11s  %s\n', ...
        'c', 'mu_HB found', 'mu_HB exact', 'err', 'T found', 'T exact', 'cycle end');
e_lam = []; e_per = []; nhb = 0; ends = {};
for i = 1:numel(out.label)
    c = out.X(i, 1);
    muex = -c; Tex = 2*pi;
    s = out.samples(i);
    endtxt = '-';
    if ~isempty(s.amplitude)
        et = s.amplitude(1).end_type; if isempty(et), et = s.amplitude(1).end; end
        endtxt = et; ends{end+1} = et;                           %#ok<AGROW>
    end
    if isempty(s.hopf)
        fprintf('%7.4f %14s %14.6f %11s %11s %11.4f  %s\n', c, '-', muex, '-', '-', Tex, endtxt);
        continue;
    end
    h = s.hopf(1); nhb = nhb + 1;
    e_lam(end+1) = abs(h.lam - muex);                            %#ok<AGROW>
    e_per(end+1) = abs(h.period - Tex);                          %#ok<AGROW>
    fprintf('%7.4f %14.6f %14.6f %11.2e %11.4f %11.4f  %s\n', ...
            c, h.lam, muex, abs(h.lam - muex), h.period, Tex, endtxt);
end
fprintf('\n%d of %d samples have a Hopf point in range\n', nhb, numel(out.label));
if nhb > 0
    fprintf('Hopf location error: max %.2e, median %.2e   (exact mu = -c)\n', max(e_lam), median(e_lam));
    fprintf('Hopf period error  : max %.2e, median %.2e   (exact T = 2*pi)\n', max(e_per), median(e_per));
end

%% distribution of cycle-end labels: the expected answer is homoclinic for every sample
if ~isempty(ends)
    [u, ~, j] = unique(ends);
    cnt = accumarray(j(:), 1);
    fprintf('\ncycle-end labels over %d continued branches:\n', numel(ends));
    for k = 1:numel(u), fprintf('   %-28s %4d\n', u{k}, cnt(k)); end
    nhom = sum(~cellfun(@isempty, regexpi(ends, 'hom|saddle')));
    fprintf('classified as homoclinic / saddle-loop: %d of %d (expected: all)\n', nhom, numel(ends));
end

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 1], 'title', 'LHS 7: how a cycle branch ends, across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs07_cycle_end');
