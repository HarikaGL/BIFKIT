function [f, fB] = ppm_force(B, S, v)
%PPM_FORCE  Reduced one-dimensional force of the ppMISA network: A is eliminated with its
%   quasi-steady state A*(B,S) (A' = 0 is solved exactly for A), so B' = f(B; S).
%   f = ppm_force(B, S, v)   B and S arrays of compatible size; v the 19 parameters (Barik order)
%   fB = df/dB (analytic), returned when asked for.
%   The steady states of the full 2-variable model are exactly the zeros of f, and, because
%   dA'/dA = -gma < 0, a steady state is stable when df/dB < 0 (here no state with
%   df/dB < 0 has a positive trace, so there are no Hopf points; checked in step 9).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
c = num2cell(v(:)');
[ga0, gas, gab, gb0, gbs, gba, gbb, Jas, Jbs, Jab, Jba, Jbb, nas, nbs, nab, nba, nbb, gma, gmb] = c{:};
hp = @(x, J, n) (x ./ J).^n ./ (1 + (x ./ J).^n);
A = (ga0 + gas .* hp(S, Jas, nas) + gab .* (1 - hp(B, Jab, nab))) ./ gma;
f = gb0 + gbs .* hp(S, Jbs, nbs) + gba .* (1 - hp(A, Jba, nba)) + gbb .* hp(B, Jbb, nbb) - gmb .* B;
if nargout > 1
    dh = @(x, J, n) n .* (x ./ J).^(n - 1) ./ J ./ (1 + (x ./ J).^n).^2;   % d hp / dx
    dA = -gab .* dh(B, Jab, nab) ./ gma;
    fB = -gba .* dh(A, Jba, nba) .* dA + gbb .* dh(B, Jbb, nbb) - gmb;
end
end
