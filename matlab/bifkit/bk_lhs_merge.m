function out = bk_lhs_merge(parts, varargin)
%BK_LHS_MERGE  Join LHS results computed in blocks (separate sessions, cluster jobs) into one.
%   out = bk_lhs_merge({out1, out2, ...})
%   out = bk_lhs_merge({'part1.mat', 'part2.mat', ...}, 'save_file', 'all.mat', 'csv_file', 'all.csv')
%   out = bk_lhs_merge('lhs_part_*.mat')              (wildcard; every file holds a variable 'out')
%   Each part comes from bk_lhs_classify with the same model, bifurcation parameter and range,
%   spec, n_samples, seed and criterion, and its own 'indices'. The parts are checked for
%   consistency, rows are sorted by design index, duplicate indices are kept once, and the class
%   statistics are recomputed. Missing indices are reported (out.missing).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('save_file', '', 'csv_file', '', 'verbose', true), varargin{:});
if ischar(parts)
    L = dir(parts); dr = fileparts(parts);
    parts = cellfun(@(f) fullfile(dr, f), {L.name}, 'UniformOutput', false);
    parts = sort(parts);
end
if isempty(parts), error('bifkit:lhs_merge', 'no parts given'); end
P = cell(1, numel(parts));
for k = 1:numel(parts)
    if ischar(parts{k}), S = load(parts{k}, 'out'); P{k} = S.out; else, P{k} = parts{k}; end
end
ref = P{1};
for k = 2:numel(P)
    q = P{k};
    same = strcmp(q.model_name, ref.model_name) && strcmp(q.parameter, ref.parameter) && ...
           isequal(q.prange, ref.prange) && isequal(q.names, ref.names) && isequal(q.ranges, ref.ranges) && ...
           isequal(q.log, ref.log) && isequal(q.n_samples, ref.n_samples) && isequal(q.seed, ref.seed) && ...
           strcmpi(q.criterion, ref.criterion) && isequal(q.par_names, ref.par_names);
    if ~same, error('bifkit:lhs_merge', 'part %d was computed with a different design or model', k); end
end
out = ref;
X = []; Pm = []; idx = []; samples = []; el = 0; ss = 0;
for k = 1:numel(P)
    q = P{k};
    X = [X; q.X]; Pm = [Pm; q.P]; idx = [idx; q.index(:)]; %#ok<AGROW>
    samples = [samples; q.samples(:)]; %#ok<AGROW>
    el = max(el, q.elapsed); ss = ss + q.sample_seconds;
end
[idx, ord] = unique(idx, 'first');          % sorted; duplicates kept once
out.X = X(ord, :); out.P = Pm(ord, :); out.index = idx; out.samples = samples(ord);
out.label = {out.samples.label}';
out.counts = vertcat(out.samples.counts);
out.elapsed = el;                           % longest part (parts are assumed to run concurrently)
out.sample_seconds = ss;
out.n_parts = numel(P);
out.missing = setdiff(1:out.n_samples, idx');
[u, ~, j] = unique(out.label);
freq = accumarray(j, 1);
[freq, so] = sort(freq, 'descend');
out.classes = u(so); out.class_counts = freq;
if o.verbose
    fprintf('merged %d parts: %d of %d samples', numel(P), numel(idx), out.n_samples);
    if ~isempty(out.missing), fprintf(' (%d missing)', numel(out.missing)); end
    fprintf('\n%-45s %8s %8s\n', 'class', 'count', 'percent');
    for k = 1:numel(freq), fprintf('%-45s %8d %7.1f%%\n', out.classes{k}, freq(k), 100 * freq(k) / numel(idx)); end
end
if ~isempty(o.save_file), bkx_save(o.save_file, 'out'); end
if ~isempty(o.csv_file), bk_lhs_to_csv(out, o.csv_file); end
end
