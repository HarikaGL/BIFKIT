function [mu, T, ymax] = interp_mult(cy, lam, want_stable)
%INTERP_MULT  Nontrivial Floquet multiplier |mu|, period and max y at parameter lam on the part of a
%   cycle branch with the requested stability, by linear interpolation between neighbouring orbits.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
mu = NaN; T = NaN; ymax = NaN;
a = abs(cellfun(@(m) m(1), cy.multipliers(:)));
for i = 1:numel(cy.lam) - 1
    if cy.stable(i) ~= want_stable || cy.stable(i + 1) ~= want_stable, continue; end
    if (cy.lam(i) - lam) * (cy.lam(i + 1) - lam) > 0, continue; end
    w = (lam - cy.lam(i)) / (cy.lam(i + 1) - cy.lam(i));
    mu = exp((1 - w) * log(a(i)) + w * log(a(i + 1)));
    T = (1 - w) * cy.period(i) + w * cy.period(i + 1);
    ymax = (1 - w) * cy.xmax(i, 2) + w * cy.xmax(i + 1, 2);
    return
end
end
