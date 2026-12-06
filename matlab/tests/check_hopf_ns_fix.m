% check_hopf_ns_fix.m  -  MATLAB check of the Hopf and torus (NS) detection rules.
% Run from any folder (open it and press Run).  Expected with the corrected code:
%   Case 1: HB events = 0 (the complex pair stays at -0.2 +/- i)
%   Case 2: HB at k6 = 0.364066 and 1.462589, and NS events = 0
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath'));                 % matlab/tests
addpath(fullfile(here, '..', 'bifkit'));                 % the BIFKIT functions (matlab/bifkit)
EX = bk_example('tests', 'check_hopf_ns_fix');

% Case 1: two real eigenvalues cross zero in one step; complex pair fixed at -0.2 +/- i [BIFKIT]
m1 = bk_model_from_text({'x1'' = (lam-1)*x1 - x1^3', 'x2'' = (lam-1.001)*x2 - x2^3', ...
    'x3'' = -0.2*x3 - x4', 'x4'' = x3 - 0.2*x4', 'par lam=0.5', 'init x1=0, x2=0, x3=0, x4=0'}, 'name', 'falseHopf');
r1 = bk_bifurcation(m1, 'lam', [0 2], 'positive', false);
nHB = sum(strcmp({r1.events.kind}, 'HB'));
c1 = bk_classify(r1);
fprintf('Case 1: HB events = %d (expected 0); label = %s\n', nHB, c1.label);

% Case 2: planar Tyson 1991 model (BIOMD0000000006) [BIFKIT]
m2 = bk_model_from_sbml(fullfile(here, 'sbml', 'BIOMD0000000006.xml'));
r2 = bk_bifurcation(m2, 'k6', [0.1 10]);
hb = r2.events(strcmp({r2.events.kind}, 'HB'));
fprintf('Case 2: HB at k6 = %s (expected 0.364066 1.462589)\n', num2str([hb.lam], '%.6f '));
nNS = 0;
for i = 1:numel(hb)
    cy = bk_limit_cycles(r2, hb(i));
    if ~isempty(cy.events), nNS = nNS + sum(strcmp({cy.events.kind}, 'NS')); end
end
fprintf('Case 2: NS events = %d (expected 0)\n', nNS);
bk_runreport('check_hopf_ns_fix');
