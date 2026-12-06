%% Tutorial step 3 - Hopf: location, l1 (super/subcritical), limit cycles, min/max amplitude
% Brusselator x' = a - (b+1)x + x^2 y, y' = b x - x^2 y. Exact: Hopf at b = 1 + a^2, omega = a.
%  Model reference: Brusselator, Prigogine and Lefever, J. Chem. Phys. 48:1695 (1968)
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('tutorial', 'step03_hopf_cycles');
% model [BIFKIT]
model = bk_model_from_text({'x'' = a - (b+1)*x + x^2*y', 'y'' = b*x - x^2*y', 'par a=1, b=1', 'init x=1, y=1'}, ...
                           'name', 'Brusselator');
res = bk_bifurcation(model, 'b', [0.5 3.5]);
bk_summary(res);
hb = res.events(strcmp({res.events.kind}, 'HB'));
fprintf('Hopf at b = %.8f (exact 2), period %.6f (exact %.6f)\n', hb(1).lam, hb(1).info.period, 2*pi);
fprintf('l1 = %.4g -> %s\n', hb(1).info.l1, hb(1).info.criticality);

%% continue the periodic orbits from the Hopf point [BIFKIT]
cy = bk_limit_cycles(res, hb(1));
fprintf('%d orbits, b %.4f .. %.4f, all stable: %d, end: %s\n', numel(cy.lam), min(cy.lam), max(cy.lam), all(cy.stable), cy.end);

%% cross-check with simulation (bk_orbit_diagram integrates and records min/max) [BIFKIT]
od = bk_orbit_diagram(model, 'b', [2.5 3.0], 'x', 'both_directions', false);
for k = 1:size(od, 1)
    fprintf('b = %.1f: simulation %.3f/%.3f, continuation %.3f/%.3f\n', od(k, 1), od(k, 2), od(k, 3), ...
            bkx_interp_branch(cy.lam, cy.xmin(:, 1), od(k, 1)), bkx_interp_branch(cy.lam, cy.xmax(:, 1), od(k, 1)));
end

%% figure: steady states + min/max band; period; one orbit [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 16 4.2]);
subplot(1, 3, 1); bk_plot(res, 'x', 'ax', gca, 'title', 'x with limit-cycle min/max'); bk_plot_cycles(res, cy, 'x', 'ax', gca); ylim([0 5.5]);
subplot(1, 3, 2); plot(cy.lam, cy.period, '.-', 'Color', [0.13 0.55 0.13], 'MarkerSize', 12); xlabel('b'); ylabel('period of the limit cycle'); title('period of the cycles');
o = cy.orbits(floor(size(cy.orbits, 1) / 2) + 1, :);      % the middle stored orbit (the same one as the Python version)
subplot(1, 3, 3); plot(o{3}(:, 1), o{3}(:, 2), '-', 'Color', [0.13 0.55 0.13], 'LineWidth', 3); xlabel('x'); ylabel(sprintf('y   (one orbit, b = %.3f)', o{1})); title(sprintf('orbit at b = %.3f', o{1})); axis padded;
bk_savefig(gcf, EX);   % save the figure

%% phase portraits in the (x, y) plane, before and after the Hopf point [BIFKIT]
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.6]);
% phase portrait at one parameter value: trajectories, steady states, nullclines and the limit cycle
subplot(1, 2, 1); bk_phase_portrait(res, 'x', 'y', 1.5, 'ax', gca);
subplot(1, 2, 2); bk_phase_portrait(res, 'x', 'y', 2.5, 'cycles', cy, 'ax', gca);
fprintf('phase portraits: (a) b = 1.5, (b) b = 2.5\n');
bk_savefig(gcf, EX, 'phase_portrait');   % save the figure
bk_runreport('step03_hopf_cycles');
