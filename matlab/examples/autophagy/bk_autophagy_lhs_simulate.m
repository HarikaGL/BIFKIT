function R = bk_autophagy_lhs_simulate(key, out, index, stress, t_end, varargin)
%BK_AUTOPHAGY_LHS_SIMULATE  Simulate one LHS sample at one stress value and characterise the attractor
%   (MATLAB port of simcheck2.py / simfine.py; used for report Fig. 23).
%   R = bk_autophagy_lhs_simulate(key, out, index, stress, t_end)
%   R = bk_autophagy_lhs_simulate(..., 'window', 200, 'plot', true, 'n_points', 60000, 'max_evals', 1e7)
%     max_evals : limit of the work of each time course (evaluations of the right-hand side), as in
%                 bk_simulate; 1e7 here, because the fast oscillation of Model C needs more than the default
%     index : design index of the sample (as in out.index / the gallery titles)
%   Integrates from the model's resting state, discards the first half, and reports for every
%   variable the min, max, number of peaks, mean period and the number of distinct peak heights in
%   the last 40 peaks (1 = period-1 oscillation, 2 = period-2, many = complex or undersampled).
%   For fast oscillations (Model C) use a short 'window' so the output is finely sampled.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

o = struct('window', [], 'plot', true, 'n_points', 60000, 'max_evals', 1e7);
for k = 1:2:numel(varargin), o.(varargin{k}) = varargin{k+1}; end
% model [BIFKIT]
[model, ~] = bk_autophagy_model(key);
row = find(out.index == index, 1);
if isempty(row), error('bk_autophagy_lhs_simulate:index', 'sample %d is not in this result', index); end
p = cell2struct(num2cell(out.samples(row).params(:)), out.names(:), 1);
p.stress = stress;
if isempty(o.window)
    [t, X] = bk_simulate(model, 'parameters', p, 't_end', t_end, 'n_points', o.n_points, 'max_evals', o.max_evals);
    keep = t > t_end / 2;
else
    [~, X1] = bk_simulate(model, 'parameters', p, 't_end', t_end - o.window, 'n_points', 2000, 'max_evals', o.max_evals);
    [t, X] = bk_simulate(model, 'x0', X1(end, :)', 'parameters', p, 't_end', o.window, 'n_points', 40000, 'max_evals', o.max_evals);
    t = t + t_end - o.window; keep = true(size(t));
end
t = t(keep); X = X(keep, :);
R = struct('var', {model.var_names}, 'min', [], 'max', [], 'peaks', [], 'period', [], 'n_heights', []);
fprintf('Model %s sample #%d, stress %g:\n', key, index, stress);
for v = 1:numel(model.var_names)
    z = X(:, v); amp = max(z) - min(z);
    pk = find(z(2:end-1) > z(1:end-2) & z(2:end-1) >= z(3:end) & z(2:end-1) > min(z) + 0.01 * max(amp, eps)) + 1;
    per = NaN; if numel(pk) > 2, per = mean(diff(t(pk))); end
    h = round(z(pk(max(1, end-39):end)), 3); nh = numel(unique(h));
    R(v).min = min(z); R(v).max = max(z); R(v).peaks = numel(pk); R(v).period = per; R(v).n_heights = nh;
    fprintf('  %-6s min %.4f  max %.4f  peaks %4d  period %8.3f  distinct peak heights %d\n', ...
            model.var_names{v}, min(z), max(z), numel(pk), per, nh);
end
if o.plot
    figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.4 4.8], 'Name', sprintf('Model %s #%d, stress %g', key, index, stress));
    w = t > t(end) - min(200, (t(end) - t(1)));
    plot(t(w), X(w, :), 'LineWidth', 2.25); legend(model.var_names, 'Location', 'eastoutside');
    xlabel('time'); ylabel('activity'); title(sprintf('Model %s sample #%d, stress = %g', key, index, stress));
end
end
