%% LHS 3 - Hopf points across a design: location, criticality and amplitude
% Companion to tutorial step 3. Step 3 locates the Hopf point of the Brusselator once and checks it
% against b = 1 + a^2. Here a is sampled, so every sample has its Hopf point in a different place,
% and the LOCATION and the PERIOD are checked against the exact formulae on every sample. This is
% the strongest validation in the tutorial, because the exact answer is a closed form.
%
% Brusselator: x' = a - (b+1)*x + x^2*y,  y' = b*x - x^2*y.  The steady state is (a, b/a) and its
% Jacobian has trace b - 1 - a^2 and determinant a^2, so
%   Hopf at  b = 1 + a^2,   omega = a,   period = 2*pi/a,
% and the Hopf is supercritical throughout this range. A sample's Hopf point is inside the traced
% range only when 1 + a^2 lies in prange, which gives the exact expected label as well.
%  Model reference: Brusselator, Prigogine and Lefever, J. Chem. Phys. 48:1695 (1968)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('lhs_tutorial', 'lhs03_hopf_cycles');

% model [BIFKIT]
model = bk_model_from_text({
    'x'' = a - (b+1)*x + x^2*y'
    'y'' = b*x - x^2*y'
    'par a=1, b=1'
    'init x=1, y=1'}, 'name', 'Brusselator');

parameter = 'b'; prange = [0.5 3.5];
spec = {'a', [0.4 1.6], 'lin'};         % Hopf at b = 1 + a^2: inside prange for a < sqrt(2.5)

% Latin hypercube study [BIFKIT]
out = bk_lhs_classify(model, parameter, prange, spec, 'n_samples', 24, 'seed', 2, 'n_jobs', -1, ...
                      'cycles', true, 'amplitude_var', 'x', ...
                      'cycle_options', {'max_steps', 60}, ...
                      'save_file', bk_file(EX, 'data', 'lhs03_hopf_cycles.mat'), ...
                      'csv_file', bk_file(EX, 'data', 'lhs03_hopf_cycles.csv'));

%% exact check, sample by sample
fprintf('\n%7s %14s %14s %11s %11s %11s %9s\n', ...
        'a', 'b_HB found', 'b_HB exact', 'err', 'T found', 'T exact', 'l1 sign');
e_lam = []; e_per = []; nsuper = 0; nhb = 0; pred_ok = 0;
for i = 1:numel(out.label)
    a = out.X(i, 1);
    bex = 1 + a^2; Tex = 2*pi/a;
    inrange = bex >= prange(1) && bex <= prange(2);
    pred_ok = pred_ok + (inrange == ~isempty(out.samples(i).hopf));
    if isempty(out.samples(i).hopf)
        fprintf('%7.4f %14s %14.6f %11s %11s %11.4f %9s\n', a, '-', bex, '-', '-', Tex, '-');
        continue;
    end
    h = out.samples(i).hopf(1);
    nhb = nhb + 1;
    e_lam(end+1) = abs(h.lam - bex);                       %#ok<AGROW>
    e_per(end+1) = abs(h.period - Tex);                    %#ok<AGROW>
    nsuper = nsuper + strcmp(h.criticality, 'supercritical');
    fprintf('%7.4f %14.6f %14.6f %11.2e %11.4f %11.4f %9s\n', ...
            a, h.lam, bex, abs(h.lam - bex), h.period, Tex, h.criticality(1:5));
end
fprintf('\n%d of %d samples have a Hopf point in range; "in range" predicted correctly %d of %d\n', ...
        nhb, numel(out.label), pred_ok, numel(out.label));
if nhb > 0
    fprintf('Hopf location error : max %.2e, median %.2e   (exact b = 1 + a^2)\n', max(e_lam), median(e_lam));
    fprintf('Hopf period error   : max %.2e, median %.2e   (exact T = 2*pi/a)\n', max(e_per), median(e_per));
    fprintf('supercritical       : %d of %d (exact: all)\n', nsuper, nhb);
end

%% amplitude envelopes: every sample that oscillates
namp = sum(arrayfun(@(s) numel(s.amplitude), out.samples));
fprintf('limit-cycle branches continued: %d\n', namp);

try
    % figures of the study [BIFKIT]
    bk_lhs_report(out, 'pair', [1 1], 'title', 'LHS 3: Hopf location, criticality and amplitude across a design');
    bk_savefig(gcf, EX, 'report');   % save the figure
catch err
    fprintf('(report figure skipped: %s)\n', err.message);
end
bk_runreport('lhs03_hopf_cycles');
