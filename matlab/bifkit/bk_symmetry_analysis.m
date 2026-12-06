function out = bk_symmetry_analysis(res, swaps, tol)
%BK_SYMMETRY_ANALYSIS  Classify events by the parity of the critical eigenvector under a reflection
%   symmetry (variable swaps). At a symmetric state J commutes with the swap, so eigenvectors are
%   symmetric or antisymmetric:
%     zero eigenvalue, antisymmetric -> symmetry-breaking pitchfork; symmetric -> fold in the subspace
%     Hopf pair, symmetric -> symmetric Hopf; antisymmetric -> symmetry-breaking Hopf, x(t+T/2) = S x(t)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, tol = 1e-6; end %#ok<NASGU>
S = bkx_perm_matrix(res.model, swaps);
sys = res.sys; span = diff(res.lam_range);
out = struct('event', {}, 'lam', {}, 'physical', {}, 'symmetric_state', {}, 'eigenvector', {}, ...
             'parity_error', {}, 'classification', {});
if isempty(res.events), return; end
[~, ord] = sort([res.events.lam]);
for e = res.events(ord)
    x = e.x(:); lam = e.lam;
    symst = norm(S * x - x) / (norm(x) + 1e-300) < 1e-3;
    A = sys.N' * bk_J(sys.num, x, lam) * sys.N;
    [V, D] = eig(A); ev = diag(D);
    if strcmp(e.kind, 'HB')
        cand = find(imag(ev) > 1e-12); [~, kk] = min(abs(real(ev(cand)))); k = cand(kk);
    else
        [~, k] = min(abs(ev));
    end
    v = sys.N * V(:, k); v = v / norm(v);
    sp = norm(S * v - v); sm = norm(S * v + v);
    if sp < sm, parity = 'symmetric'; else, parity = 'antisymmetric'; end
    at_bp = false;
    if strcmp(e.kind, 'LP')
        for b = res.events
            % the tip of the asymmetric pair is located only to 0.07-0.3 % near the branch point,
            % so here (symmetric models only) the state test is 1 %, not the strict bkx_same_state of bk_classify
            if strcmp(b.kind, 'BP') && abs(b.lam - lam) < 1e-4 * span && norm(b.x(:) - x) <= 1e-2 * norm(b.x(:))
                at_bp = true;
            end
        end
    end
    if at_bp
        kind = 'vertex of the asymmetric pair at the pitchfork (not a separate fold)';
    elseif ~symst
        kind = [lower(e.kind), ' (asymmetric state)'];
        if strcmp(e.kind, 'LP'), kind = 'fold (asymmetric state)'; elseif strcmp(e.kind, 'HB'), kind = 'Hopf (asymmetric state)'; else, kind = 'branch point (asymmetric state)'; end
    elseif strcmp(e.kind, 'HB')
        if strcmp(parity, 'symmetric'), kind = 'symmetric Hopf'; else, kind = 'symmetry-breaking Hopf (x(t+T/2) = S x(t))'; end
    else
        if strcmp(parity, 'antisymmetric'), kind = 'symmetry-breaking pitchfork'; else, kind = 'fold within the symmetric subspace'; end
        if strcmp(e.kind, 'BP') && strcmp(parity, 'antisymmetric')
            c = bk_pitchfork_type(res, e);
            if ~isempty(c), kind = [kind, ' (', c, ')']; end
        end
    end
    out(end+1) = struct('event', e.kind, 'lam', lam, 'physical', bkx_physical(sys, x, lam), ...
        'symmetric_state', symst, 'eigenvector', parity, 'parity_error', min(sp, sm), 'classification', kind); %#ok<AGROW>
end
end
