%% Tutorial step 7 - how a branch of limit cycles ends: SNIPER versus homoclinic (saddle-loop, SLC)
% (a) Hopf at lam = 0; on r^2 = lam the phase obeys theta' = 1 - sqrt(lam)*sin(theta): a saddle-node
%     appears ON the cycle at lam = 1 (SNIPER), period T = 2*pi/sqrt(1 - sqrt(lam)) ~ (1 - lam)^(-1/2).
% (b) x' = y, y' = mu*y + x - x^2 + x*y: Hopf at mu = -1 (at (1,0)); the cycle grows until it hits
%     the saddle at (0,0) (homoclinic loop, mu = -0.8645), period ~ -ln(mu_hc - mu).
%  Model reference: constructed SNIPER example; homoclinic example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step07_sniper_homoclinic');
% model [BIFKIT]
ma = bk_model_from_text({'x'' = x*(lam - x^2 - y^2) - y*(1 - y)', 'y'' = y*(lam - x^2 - y^2) + x*(1 - y)', ...
                         'par lam=0.5', 'init x=0.1, y=0'}, 'name', 'SNIPER example');
ra = bk_bifurcation(ma, 'lam', [-0.5 2], 'positive', false);
hb = ra.events(strcmp({ra.events.kind}, 'HB'));
ca = bk_limit_cycles(ra, hb(1), 't_max_factor', 30);
fprintf('(a) end: %s -> %s\n    basis: %s; lam_end = %.4f, period exponent %.3f (SNIPER: -0.5)\n', ...
        ca.end, ca.end_type, ca.end_info.basis, ca.end_info.lam_end, ca.end_info.alpha);
mb = bk_model_from_text({'x'' = y', 'y'' = mu*y + x - x^2 + x*y', 'par mu=-1.5', 'init x=1, y=0'}, 'name', 'homoclinic example');
rb = bk_bifurcation(mb, 'mu', [-1.5 0], 'positive', false);
hb = rb.events(strcmp({rb.events.kind}, 'HB'));
cb = bk_limit_cycles(rb, hb(1), 't_max_factor', 30);
fprintf('(b) end: %s -> %s\n    basis: %s; mu_end = %.4f; R2 of -ln law %.4f vs power law %.4f\n', ...
        cb.end, cb.end_type, cb.end_info.basis, cb.end_info.lam_end, cb.end_info.r2_homoclinic, cb.end_info.r2_sniper);
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 17 8.5]);
% left: diagram with cycle envelopes; middle and right: the period-scaling evidence. The SNIPER law
% is a straight line of slope -1/2 on log-log axes, the homoclinic law a straight line on log-x axes.
subplot(2, 3, 1); bk_plot(ra, 'x', 'ax', gca, 'title', '(a) SNIPER: x with cycle min/max'); bk_plot_cycles(ra, ca, 'x', 'ax', gca);
bk_plot_cycle_scaling(ca, 'axes', [subplot(2, 3, 2), subplot(2, 3, 3)], 'name', 'lam');
subplot(2, 3, 4); bk_plot(rb, 'x', 'ax', gca, 'title', '(b) homoclinic: x with cycle min/max'); bk_plot_cycles(rb, cb, 'x', 'ax', gca);
bk_plot_cycle_scaling(cb, 'axes', [subplot(2, 3, 5), subplot(2, 3, 6)], 'name', 'mu');
bk_savefig(gcf, EX);   % save the figure
% phase portraits in the (x, y) plane: the cycle of (a), the two states left on it after the SNIPER, the cycle of (b)
% phase portrait at one parameter value: trajectories, steady states, nullclines and the limit cycle
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 16 4.6]);
subplot(1, 3, 1); bk_phase_portrait(ra, 'x', 'y', 0.5, 'cycles', ca, 'ax', gca);
subplot(1, 3, 2); bk_phase_portrait(ra, 'x', 'y', 1.5, 'ylim', [-1.8 1.8], 'ax', gca);
subplot(1, 3, 3); bk_phase_portrait(rb, 'x', 'y', -0.9, 'cycles', cb, 'xlim', [-0.5 2.0], 'ylim', [-1.2 1.0], 'ax', gca);
fprintf('phase portraits: (a) lam = 0.5, (b) lam = 1.5, (c) mu = -0.9\n');
bk_savefig(gcf, EX, 'phase_portrait');   % save the figure
bk_runreport('step07_sniper_homoclinic');
