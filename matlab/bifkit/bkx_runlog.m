function out = bkx_runlog(action, varargin)
%BKX_RUNLOG  Book-keeping for bk_runstart / bk_runreport: a stack of the runs in progress, each
%   with its start time and the parallel work done inside it ('add' is called by bk_lhs_classify,
%   bk_two_parameter_scan and the step-10 helper after each parallel loop).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
persistent S
if isempty(S), S = struct('name', {}, 't0', {}, 'depth', {}, 'par_wall', {}, 'par_task', {}, 'workers', {}, 'diary', {}); end
out = [];
switch action
    case 'start'
        name = varargin{1}; d = varargin{2};
        S = S([S.depth] < d);                          % runs at this depth or deeper are finished or stale
        S(end+1) = struct('name', name, 't0', tic, 'depth', d, 'par_wall', 0, 'par_task', 0, 'workers', 0, 'diary', '');
        out = numel(S);
    case 'setdiary'
        if ~isempty(S), S(end).diary = varargin{1}; end
    case 'add'
        w = varargin{1}; t = varargin{2}; nw = varargin{3};
        for k = 1:numel(S)
            S(k).par_wall = S(k).par_wall + w; S(k).par_task = S(k).par_task + t;
            S(k).workers = max(S(k).workers, nw);
        end
    case 'stop'
        name = varargin{1};
        k = find(strcmp({S.name}, name), 1, 'last');
        if isempty(k), return; end
        out = S(k); out.wall = toc(S(k).t0); out.level = k;
        S = S(1:k-1);
end
end
