%% LHS 2 - pitchfork criticality across a design: supercritical or subcritical?
% Companion to tutorial step 2. Step 2 finds the branch point of x' = mu*x - x^3, y' = -y + x^2 and
% reports its type once. Here the cubic coefficient is sampled with BOTH signs, so each sample has
% a pitchfork of a different criticality, and the classification is checked against the exact
% answer on every one of them.
%
% Model: x' = mu*x - c*x^3, y' = -y + x^2. The non-trivial branches are x = +-sqrt(mu/c), so
%   c > 0  ->  the pair exists for mu > 0, where x = 0 is unstable  -> supercritical
%   c < 0  ->  the pair exists for mu < 0, where x = 0 is stable    -> subcritical
% The branch point sits at mu = 0 for every c, which is a second, independent check: the located
% BP must not drift with c.
%  Model reference: pitchfork normal form, Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 3.4
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs02_pitchfork');

% model [BIFKIT]
model = bk_model_from_text({
    'x'' = mu*x - c*x^3'
    'y'' = -y + x^2'
    'par mu=0.5, c=1'
    'init x=0, y=0'}, 'name', 'pitchfork');

parameter = 'mu'; prange = [-1 1];
spec = {'c', [-2 2], 'lin'};            % the sign of c decides the criticality

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 30, 'seed', 3, 'n_jobs', -1, ...
                      'bif_options', {'positive', false}, 'cycles', false, ...
                      'save_file', bk_file(EX, 'data', 'lhs02_pitchfork.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs02_pitchfork.csv'));

%% every sample: is there a BP, where is it, and is its criticality the exact one?
fprintf('\n%8s %18s %12s %16s %16s\n', 'c', 'label', 'mu at BP', 'bifkit', 'exact');
nbp = 0; ok_loc = 0; ok_type = 0; degenerate = 0;
for i = 1:numel(out.label)
    c = out.X(i, 1);
    s = out.samples(i);
    k = [];
    if ~isempty(s.events), k = find(strncmp({s.events.type}, 'BP', 2), 1); end
    if isempty(k)
        fprintf('%8.4f %18s %12s %16s %16s\n', c, out.label{i}, '-', '-', '-');
        continue;
    end
    nbp = nbp + 1;
    lam = s.events(k).lam;
    exact = 'supercritical'; if c < 0, exact = 'subcritical'; end
    txt = s.bp_types{1};
    if ~isempty(strfind(txt, 'supercritical')), got = 'supercritical';
    elseif ~isempty(strfind(txt, 'subcritical')),  got = 'subcritical';
    else, got = 'undetermined'; end
    if abs(c) < 0.1, degenerate = degenerate + 1; end    % the cubic term nearly vanishes
    ok_loc  = ok_loc  + (abs(lam) < 1e-4);
    ok_type = ok_type + strcmp(got, exact);
    fprintf('%8.4f %18s %12.2e %16s %16s\n', c, out.label{i}, lam, got, exact);
end
fprintf('\n%d of %d samples have a branch point\n', nbp, numel(out.label));
fprintf('branch point within 1e-4 of mu = 0 : %d of %d\n', ok_loc, nbp);
fprintf('criticality agrees with sign(c)    : %d of %d', ok_type, nbp);
if degenerate > 0
    fprintf('   (%d samples have |c| < 0.1, where the cubic term nearly vanishes)', degenerate);
end
fprintf('\n');

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 1], 'title', 'LHS 2: pitchfork criticality across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs02_pitchfork');
