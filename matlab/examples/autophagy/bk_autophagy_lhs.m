function out = bk_autophagy_lhs(key, n_samples, varargin)
%BK_AUTOPHAGY_LHS  Latin hypercube study of one autophagy model with bifkit.
%   out = bk_autophagy_lhs(key, n_samples)
%   out = bk_autophagy_lhs(key, n_samples, 'indices', 1:60, 'save_file', 'lhsA_part1.mat', ...)
%
%   Every nonzero rate constant (parameter name starting with k) is sampled log-uniformly over
%   0.1x .. 10x its published value. Totals, Michaelis constants and the drug terms of Model C
%   (kaua1, kaui2, kapa3, inactive when TG = 0) stay fixed. For every sample bk_lhs_classify
%   computes the full stress diagram (with the physical constraints of bk_autophagy_model),
%   continues the limit cycles of every Hopf point (Models A and B) and labels the sample with its
%   codimension-1 bifurcations. Branches are stored, so bk_autophagy_lhs_analyse can classify the
%   biological regime of each sample without recomputing.
%
%   Same design as the study in the report (section 15): seed 2026, maximin; stress on a log axis,
%   A [0.01 50], B [0.01 100], C [0.01 300], D [0.001 100], E (cisplatin C) [0.01 1000],
%   F [0.001 100]; 120 samples (A), 80 (B), 300 (C-F); 25, 29, 18, 15, 19 and 17 sampled parameters.
%   H1, H2, H3: stress [0.001 100], 100 samples; H2m, H3m (total mTORC1 as the bifurcation parameter):
%   [0.01 1], 80 samples, limit cycles not continued (as lhs_run.py).
%   Model E samples its rate constants k*, the protein rate constants c* (gamma in the paper) and the
%   interaction coefficients wHS, wHCa; the sigmoid offsets w*0 and steepness r* stay fixed (like J).
%   The design is the same Latin hypercube as in Python (bk_lhs and bifkit.lhs use the same generator
%   and seed), so sample number i is the same parameter set in both languages.
%   Cycle continuation stops after a number of steps, not seconds (A, F, H 150; B 120; E 100; the same in
%   lhs_run.py), so the labels are the same on every machine.
%   Extra name-value options are passed to bk_lhs_classify (indices, save_file, csv_file, n_workers ...).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

% model [BIFKIT]
[model, constraints] = bk_autophagy_model(key);
ranges = struct('A', [0.01 50], 'B', [0.01 100], 'C', [0.01 300], 'D', [0.001 100], 'E', [0.01 1000], 'F', [0.001 100], ...
                'H1', [0.001 100], 'H2', [0.001 100], 'H3', [0.001 100], 'H2M', [0.01 1], 'H3M', [0.01 1]);
shape  = struct('A', 'DEATH', 'B', 'DEATH', 'C', 'APOA', 'D', 'Casp', 'E', 'BH3', 'F', 'ULK1', 'H1', 'ATG', 'H2', 'ATG', 'H3', 'ATG', 'H2M', 'ATG', 'H3M', 'ATG');
drug = {'kaua1', 'kaui2', 'kapa3'};
spec = cell(0, 3);
for k = 1:numel(model.par_names)
    nm = model.par_names{k}; v = model.par_values(k);
    isE = strcmp(upper(key), 'E') && (~isempty(regexp(nm, '^c[A-Z]$', 'once')) || any(strcmp(nm, {'wHS', 'wHCa'})));
    if (nm(1) == 'k' || isE) && v > 0 && ~any(strcmp(nm, drug))
        spec(end+1, :) = {nm, [0.1 10] * v, 'log'}; %#ok<AGROW>
    end
end
prange = ranges.(upper(key));
cyco = {'max_steps', 150};                                    % step limits only, as lhs_run.py
if strcmp(upper(key), 'B'), cyco = {'max_steps', 120}; end
if strcmp(upper(key), 'E'), cyco = {'max_steps', 100}; end
fprintf('Model %s: %d sampled rate constants, stress in [%g, %g]\n', key, size(spec, 1), prange);
out = bk_lhs_classify(model, 'stress', prange, spec, 'n_samples', n_samples, 'seed', 2026, 'n_jobs', -1, ...
        'bif_options', {'constraints', constraints, 'log_parameter', prange(1) > 0, ...
                        'n_grid', 12, 'n_starts', 20, 'n_roots', 6}, ...   % the search of a single diagram (the lighter LHS default can miss a detached branch)
        'cycles', any(strcmp(upper(key), {'A', 'B', 'E', 'F', 'H1', 'H2', 'H3'})), 'cycle_options', cyco, 'amplitude_var', shape.(upper(key)), ...
        'store_branches', true, varargin{:});
end
