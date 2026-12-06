%% Tutorial step 14 - limit cycles beyond the Hopf point: a fold of cycles, a period doubling, and
%  Model reference: Bautin normal form, Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed. (1998), Sec. 8.3; Rossler, Phys. Lett. A 57:397 (1976); SNIC example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4; FitzHugh, Biophys. J. 1:445 (1961) and Nagumo, Arimoto and Yoshizawa, Proc. IRE 50:2061 (1962)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
%% cycles started from a simulation
% (a) Bautin normal form, r' = r (mu + r^2 - r^4): subcritical Hopf at mu = 0; the unstable cycle born
%     there turns back at a fold of cycles (LPC) at mu = -1/4 and becomes stable. Between -1/4 and 0 the
%     stable steady state and a stable cycle coexist.
% (b) Rossler system: no Hopf point in the range of c, so the cycle is found by simulation at c = 2 and
%     continued in both directions; it loses stability at a period doubling (PD) near c = 2.83.
% (c) A cycle without any Hopf point: on the circle r = 1 the phase obeys theta' = lam - sin(theta). The
%     cycle exists for lam > 1 and ends at lam = 1, where a saddle-node appears on it (SNIPER / SNIC).
% (d) FitzHugh-Nagumo: two subcritical Hopf points. The large relaxation cycle between them is found by
%    simulation at I = 0.9 and continued in both directions; the small unstable cycles are continued from the
%    two Hopf points. Each small cycle grows to the size of the large one within a very narrow range of I
%    (canard explosion, near I = 0.324 and I = 1.426), where the continuation stops (end 'continuation stalled').
% Same models and options as python/examples/tutorial/step14_cycles_beyond_hopf.py.
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));            % the BIFKIT functions (matlab/bifkit)
EX = bk_example('tutorial', 'step14_cycles_beyond_hopf');

%% (a) Bautin normal form: subcritical Hopf and fold of cycles [BIFKIT]
ma = bk_model_from_text({'x'' = x*(mu + (x^2+y^2) - (x^2+y^2)^2) - y', 'y'' = y*(mu + (x^2+y^2) - (x^2+y^2)^2) + x', ...
                         'par mu=-0.5', 'init x=0.1, y=0'}, 'name', 'Bautin normal form');
ra = bk_bifurcation(ma, 'mu', [-0.5 0.5], 'positive', false);
hb = ra.events(strcmp({ra.events.kind}, 'HB')); hb = hb(1);
fprintf('(a) Hopf point at mu = %.5f (exact 0), %s, l1 = %.3f\n', hb.lam, hb.info.criticality, hb.info.l1);
ca = bk_limit_cycles(ra, hb);
step14_report('(a) cycles from the Hopf point', ca);
lpc = ca.events(strcmp({ca.events.kind}, 'LPC'));
fprintf('    fold of cycles found at mu = %s (exact -0.25)\n', num2str([lpc.lam], '%.5f  '));

%% (b) Rossler: cycle found by simulation, period doubling [BIFKIT]
mb = bk_model_from_text({'x'' = -y - z', 'y'' = x + a*y', 'z'' = b + z*(x - c)', 'par a=0.2, b=0.2, c=2', ...
                         'init x=1, y=1, z=0'}, 'name', 'Rossler');
rb = bk_bifurcation(mb, 'c', [1.5 3.2], 'positive', false);
cb = bk_limit_cycles(rb, struct('lam', 2, 'x', [1; 1; 0]), 'max_steps', 120);
step14_report('(b) cycles from the simulated cycle at c = 2', cb);

%% (c) a cycle that is not born at a Hopf point and ends on a saddle-node (SNIPER) [BIFKIT]
mc = bk_model_from_text({'x'' = x*(1 - x^2 - y^2) - y*(lam - y)', 'y'' = y*(1 - x^2 - y^2) + x*(lam - y)', ...
                         'par lam=1.5', 'init x=1, y=0'}, 'name', 'cycle without a Hopf point');
rc = bk_bifurcation(mc, 'lam', [0.5 2], 'positive', false);
kinds = {rc.events.kind};
fprintf('(c) Hopf points in the range: %d ; folds (LP) at %s\n', sum(strcmp(kinds, 'HB')), num2str([rc.events(strcmp(kinds, 'LP')).lam], '%.4f  '));
cc = bk_limit_cycles(rc, struct('lam', 1.5, 'x', [1; 0]), 't_max_factor', 30);
step14_report('(c) cycles from the simulated cycle at lam = 1.5', cc);

%% (d) FitzHugh-Nagumo: the relaxation cycle between two Hopf points [BIFKIT]
md = bk_model_from_text({'v'' = v - v^3/3 - w + I', 'w'' = eps*(v + a - b*w)', 'par I=0, a=0.7, b=0.8, eps=0.08', ...
                         'init v=-1.2, w=-0.6'}, 'name', 'FitzHugh-Nagumo');
rd = bk_bifurcation(md, 'I', [0 2], 'positive', false);
fprintf('(d) Hopf points at I =');
for e = rd.events(strcmp({rd.events.kind}, 'HB')), fprintf(' %.5f (%s)', e.lam, e.info.criticality); end
fprintf('\n');
cd_ = bk_limit_cycles(rd, struct('lam', 0.9, 'x', [2; 1]), 'max_steps', 300);
step14_report('(d) cycles from the simulated cycle at I = 0.9', cd_);
% continue the small unstable cycles from the two Hopf points
hbd = rd.events(strcmp({rd.events.kind}, 'HB'));
ch = cell(1, numel(hbd));
for k = 1:numel(hbd)
    ch{k} = bk_limit_cycles(rd, hbd(k), 'max_steps', 200);
    step14_report(sprintf('(d) cycles from the Hopf point at I = %.5f', hbd(k).lam), ch{k});
end

%% diagrams with the minimum and maximum of the cycles [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 9]);
R = {ra, rb, rc, rd}; C = {ca, cb, cc, cd_}; V = {'x', 'x', 'x', 'v'};
for k = 1:4
    subplot(2, 2, k); bk_plot(R{k}, V{k}, 'ax', gca);
    bk_plot_cycles(R{k}, C{k}, V{k}, 'ax', gca);
end
for k = 1:numel(ch)
    bk_plot_cycles(rd, ch{k}, 'v', 'ax', gca);
end
bk_savefig(gcf, EX);   % save the figure

%% phase portraits: one parameter value of each model [BIFKIT]
% phase portrait at one parameter value: trajectories, steady states, nullclines, separatrix and the limit cycle
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 12 10]);
subplot(2, 2, 1); bk_phase_portrait(ra, 'x', 'y', -0.1, 'cycles', ca, 'xlim', [-1.5 1.5], 'ylim', [-1.5 1.5], 'ax', gca);
% (b) c = 2.5: the cycle, projected on (x, y). Every trajectory starts with z = 0 (x0), in the given window,
% and is followed for t_end = 40 (about seven periods): one steady state of this model is almost neutral,
% so the automatic time would be very long
subplot(2, 2, 2); bk_phase_portrait(rb, 'x', 'y', 2.5, 'cycles', cb, 'x0', [0 0 0], 'n_starts', 3, 'xlim', [-7 9], 'ylim', [-8 6], 't_end', 40, 'ax', gca);
subplot(2, 2, 3); bk_phase_portrait(rc, 'x', 'y', 1.5, 'cycles', cc, 'ax', gca);
subplot(2, 2, 4); bk_phase_portrait(rd, 'v', 'w', 0.9, 'cycles', cd_, 'ax', gca);
fprintf('phase portraits: (a) mu = -0.1, (b) c = 2.5, (c) lam = 1.5, (d) I = 0.9\n');
bk_savefig(gcf, EX, 'phase_portrait');   % save the figure
bk_runreport('step14_cycles_beyond_hopf');
