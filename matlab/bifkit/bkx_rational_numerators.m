function [fi, why, Ji] = bkx_rational_numerators(num)
%BKX_RATIONAL_NUMERATORS  Numerators of the right-hand sides of a rational model (Michaelis-Menten
%   terms, Hill functions with integer exponents), so that its steady-state equations become
%   polynomial and the search for all steady states (bk_steady_states_at) applies; as the step in
%   _complex_funcs of bifkit.py. Needs the Symbolic Math Toolbox (this step only).
%   [fi, why, Ji] = bkx_rational_numerators(num)
%   fi: 1 x n cell, fi{i}(X, lam) is the numerator of equation i for states X (n x K, complex) at the
%       parameter value lam; empty when the step is not possible, with the reason in why.
%   Ji: 1 x n cell with the exact derivatives of the numerators (as the Jacobian of SymPy in bifkit.py):
%       Ji{i}.cols are the states on which numerator i depends and [d{1:numel(cols)}] = Ji{i}.fun(X, lam)
%       are its derivatives with respect to these states; empty when they could not be formed.
%   Roots of a numerator that are no steady states (a denominator vanishes too) are removed by the
%   caller, which tests every end point on the original equations.
%   The numerators of a model are kept (parameter values other than the bifurcation parameter are
%   part of them), so a scan over the bifurcation parameter builds them once.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
persistent cache
if isempty(cache) || cache.Count > 200, cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
fi = {}; why = ''; Ji = {};
Pk = num.P(:).'; if num.jlam, Pk(num.jlam) = 0; end
key = [func2str(num.F), sprintf('|%d|', num.jlam), sprintf('%.17g,', Pk)];
if isfield(num, 'model') && isfield(num.model, 'fun_code'), key = [key, strjoin(num.model.fun_code, ';')]; end
if isKey(cache, key)
    c = cache(key); fi = c.fi; why = c.why; Ji = c.Ji; return
end
if isempty(which('numden')) || isempty(which('matlabFunction'))
    why = ['not a polynomial system in the state variables; for a rational model (Michaelis-Menten, ', ...
           'Hill functions) this search needs the Symbolic Math Toolbox, which is not installed'];
else
    try
        n = num.n;
        xs = sym('bkx_x', [n 1]); L = sym('bkx_lam');
        Ps = sym(num.P(:)); if num.jlam, Ps(num.jlam) = L; end
        Fs = num.F(xs, Ps);                            % the right-hand sides as symbolic expressions
        fi = cell(1, n); as = cell(1, n);
        for i = 1:n
            [a, ~] = numden(Fs(i));                    % numerator over the common denominator
            fi{i} = matlabFunction(a, 'Vars', {xs, L});
            as{i} = a;
        end
        try                                            % exact derivatives of the numerators
            Ji = cell(1, n);
            for i = 1:n
                d = cell(1, n); cols = false(1, n);
                for j = 1:n
                    d{j} = diff(as{i}, xs(j)); cols(j) = ~isequal(d{j}, sym(0));
                end
                cols = find(cols); g = [];
                if ~isempty(cols), g = matlabFunction(d{cols}, 'Vars', {xs, L}); end
                Ji{i} = struct('cols', cols, 'fun', g);
            end
        catch
            Ji = {};                                   % the caller then uses its numerical Jacobian
        end
    catch err
        fi = {}; Ji = {};
        why = sprintf('not a polynomial system in the state variables, and its numerators could not be formed (%s)', err.message);
    end
end
cache(key) = struct('fi', {fi}, 'why', why, 'Ji', {Ji});
end
