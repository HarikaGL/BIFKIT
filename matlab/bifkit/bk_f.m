function f = bk_f(num, x, lam)
%BK_F  Right-hand side f(x, lam) (column vector), NaN on failure.
%   a complex value (for example sqrt or log of a negative number) gives NaN in that
%   component, as in Python, instead of being replaced silently by its real part.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
persistent warned
P = num.P; if num.jlam && ~isempty(lam), P(num.jlam) = lam; end
try
    f = num.F(x(:), P);
    if ~isreal(f)
        bad = abs(imag(f)) > 1e-12 * max(1, abs(real(f)));
        f = real(f); f(bad) = NaN;
        if any(bad)
            if isempty(warned)
                warning('bifkit:complex', 'the right-hand side is complex at some states (e.g. sqrt or log of a negative value); these values are treated as NaN');
                warned = true;
            end
        end
    end
catch
    f = nan(num.n, 1);
end
end
