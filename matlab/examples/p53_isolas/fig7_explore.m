% Census of the equilibria used to choose the points of fig7_phase_portraits.m (prints only).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'fig7_explore');
m = p53_model2();
for a2 = [1.0 2.0 3.0 3.5 8.0]
  % bifurcation diagram [BIFKIT]
  r = bk_bifurcation(m, 'a0', [1e-3 0.5], 'parameters', struct('a2', a2), 'simulate_seeds', false);
  ev = r.events(arrayfun(@(e) bkx_physical(r.sys, e.x', e.lam) && any(strcmp(e.kind, {'LP','HB'})), r.events));
  L = sort([ev.lam]); fprintf('a2=%g events: ', a2); for e = ev, fprintf('%s %.5g; ', e.kind, e.lam); end; fprintf('\n');
  edges = [1e-3 L 0.5];
  for i = 1:numel(edges)-1
    a0 = sqrt(edges(i)*edges(i+1)); s = '';
    for b = r.branches(:)'
      if ~all(b.physical), continue; end
      for j = 1:numel(b.lam)-1
        if (b.lam(j)-a0)*(b.lam(j+1)-a0) <= 0
          x = b.x(j,:); J = bk_J(r.num, x', a0); ee = eig(J);
          s = [s sprintf(' [%.3g,%.3g]%s', x(1), x(2), eqclass(ee))];
        end
      end
    end
    fprintf('   a0=%.4g:%s\n', a0, s);
  end
end
bk_runreport(EX.run);
