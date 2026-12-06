function out = bkx_deadline(action, seconds)
%BKX_DEADLINE  Time limit for the limit-cycle stage of one parameter set (used by bk_lhs_classify
%   with 'cycle_time', 'short'). bkx_deadline('set', s) starts a limit of s seconds, bkx_deadline('clear')
%   removes it, bkx_deadline('passed') is true once the limit has passed (always false without a limit),
%   bkx_deadline('active') is true while a limit is set.
%   One limit per MATLAB process, so every parallel worker has its own.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
persistent t0 lim
if isempty(lim), lim = Inf; end
out = false;
switch action
    case 'set',    t0 = tic; lim = seconds;
    case 'clear',  lim = Inf;
    case 'passed', out = isfinite(lim) && toc(t0) > lim;
    case 'active', out = isfinite(lim);
end
end
