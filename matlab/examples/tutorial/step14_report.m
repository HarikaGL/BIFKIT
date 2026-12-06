function step14_report(tag, cy)
%STEP14_REPORT  One block of lines for a branch of cycles (used by step14_cycles_beyond_hopf.m): range,
%   period, stable part, special points (LPC, PD, NS) and how the branch ends at both ends.
%   Model reference: Bautin normal form, Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed. (1998), Sec. 8.3; Rossler, Phys. Lett. A 57:397 (1976); SNIC example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4; FitzHugh, Biophys. J. 1:445 (1961) and Nagumo, Arimoto and Yoshizawa, Proc. IRE 50:2061 (1962)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
ev = '';
for e = cy.events, ev = [ev, sprintf('%s at %.4f, ', e.kind, e.lam)]; end %#ok<AGROW>
if isempty(ev), ev = 'none'; else, ev = ev(1:end-2); end
fprintf('%s: %d cycles, parameter %.4f .. %.4f, period %.3f .. %.3f, %d stable\n', tag, numel(cy.lam), ...
        min(cy.lam), max(cy.lam), min(cy.period), max(cy.period), sum(cy.stable));
fprintf('    special points on the branch: %s\n', ev);
fprintf('    end: %s%s\n', cy.end, arrow(cy.end_type));
if isfield(cy, 'end2') && ~isempty(cy.end2), fprintf('    other end: %s%s\n', cy.end2, arrow(cy.end_type2)); end
end

function s = arrow(type)
% ' -> type' when the end of the branch has been classified, nothing otherwise
if isempty(type), s = ''; else, s = [' -> ', type]; end
end
