function pts = bk_two_parameter_scan(model, parameter, prange, second, values, varargin)
%BK_TWO_PARAMETER_SCAN  bk_bifurcation for each value of a second parameter; LP and HB points.
%   Rows of pts: [second value, kind (1 LP, 2 HB), parameter value, physical].
%   Option 'n_jobs' (the same name and default as the Python version): number of workers of the
%   parallel pool used for the diagrams; 1 (default) = one after the other, without a pool;
%   -1 = all workers of the pool; N = at most N workers. The result does not depend on n_jobs.
%   Other name-value options go to bk_bifurcation.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
pars = struct(); args = varargin; n_jobs = 1;
k = find(strcmpi(args(1:2:end), 'parameters'), 1);
if ~isempty(k), pars = args{2*k}; args(2*k-1:2*k) = []; end
k = find(strcmpi(args(1:2:end), 'n_jobs'), 1);
if ~isempty(k), n_jobs = args{2*k}; args(2*k-1:2*k) = []; end
res = cell(numel(values), 1); tt = zeros(numel(values), 1);
% largest number of workers the loop may use: 0 runs it in this MATLAB, one diagram after the other
if isempty(n_jobs) || n_jobs == 0 || n_jobs == 1, maxw = 0; elseif n_jobs < 0, maxw = 1024; else, maxw = n_jobs; end
t1 = tic;
parfor (i = 1:numel(values), maxw)
    ti = tic;
    p = pars; p.(second) = values(i);
    rows = zeros(0, 4);
    try
        r = bk_bifurcation(model, parameter, prange, 'parameters', p, args{:});
        rows = event_rows(r, values(i));
    catch
    end
    res{i} = rows;
    tt(i) = toc(ti);
end
nw = 0;
if maxw > 0
    try, if exist('gcp', 'file'), pp = gcp('nocreate'); if ~isempty(pp), nw = min(pp.NumWorkers, maxw); end, end, catch, end
end
bkx_runlog('add', toc(t1), sum(tt), nw);        % for bk_runreport (core-hours)
pts = vertcat(res{:});
end

function rows = event_rows(r, v)
% LP and HB rows of one diagram (kept outside the parfor body: MATLAB does not allow indexing
% a nested for-loop variable inside parfor)
rows = zeros(0, 4);
for q = 1:numel(r.events)
    ev = r.events(q);
    if any(strcmp(ev.kind, {'LP', 'HB'}))
        rows(end+1, :) = [v, 1 + strcmp(ev.kind, 'HB'), ev.lam, bkx_physical(r.sys, ev.x', ev.lam)]; %#ok<AGROW>
    end
end
end
