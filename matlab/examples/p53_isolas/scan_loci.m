function L = scan_loci(model, par, prange, second, values, pars, file, varargin)
%SCAN_LOCI  Two-parameter loci of folds (LP) and Hopf points (HB) by repeated one-parameter
%   diagrams (bifkit's bk_two_parameter_scan, plus the first Lyapunov coefficient and the state).
%   Rows of L: [second value, kind (1 LP, 2 HB), parameter value, l1 (HB, else NaN), x(1..n)].
%   Physical points only. Saves after every value to 'file' and resumes from it.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
L = zeros(0, 4 + numel(model.var_names)); done = [];
if ~isempty(file) && exist(file, 'file'), S = load(file); L = S.L; done = S.done; end
for v = values(:)'
    if any(abs(done - v) <= 1e-12 * max(1, abs(v))), continue; end
    p = pars; p.(second) = v;
    try
        % bifurcation diagram [BIFKIT]
        r = bk_bifurcation(model, par, prange, 'parameters', p, varargin{:});
        for e = r.events
            if ~any(strcmp(e.kind, {'LP', 'HB'})) || ~bkx_physical(r.sys, e.x', e.lam), continue; end
            if e.lam < prange(1) || e.lam > prange(2), continue; end
            l1 = NaN; if strcmp(e.kind, 'HB'), l1 = ifelse_l1(e); end
            L(end+1, :) = [v, 1 + strcmp(e.kind, 'HB'), e.lam, l1, e.x(:)']; %#ok<AGROW>
        end
    catch err
        fprintf('  %s = %g failed: %s\n', second, v, err.message);
    end
    done(end+1) = v; %#ok<AGROW>
    if ~isempty(file), save(file, 'L', 'done', '-v7'); end
end
end
