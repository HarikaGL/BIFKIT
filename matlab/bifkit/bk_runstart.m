function bk_runstart(name, logfile, extra)
%BK_RUNSTART  Start timing a script or function for the hardware and core-hour report; end it with
%   bk_runreport(name). Runs can be nested (a script that runs others); each is reported once.
%   A top-level run also saves everything it prints in the Command Window (MATLAB diary), closed by
%   bk_runreport:
%   bk_runstart(name)            in <root>/logs/console/<name>_<date-time>.txt (<root> = bk_root)
%   bk_runstart(name, logfile)   in logfile (used by bk_example: <root>/logs/<group>/<example>/<name>.txt).
%       Only the latest run is kept. While the script runs the file is called <name>_incomplete.txt;
%       bk_runreport gives it its final name, so a run that stopped with an error leaves _incomplete.
%   extra (used by bk_example): number of helper functions between the script and this call.
%   On a worker of a parallel pool (a script run inside parfor) no log file is written: the output of
%   the workers is shown in the Command Window of the calling script and saved in its log.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, logfile = ''; end
if nargin < 3 || isempty(extra), extra = 0; end
st = dbstack;
bk_figure_style(true);                      % publication style for every figure of the run
try, bkx_deadline('clear'); catch, end   % no time limit left over from an interrupted run
k = bkx_runlog('start', name, numel(st) - 1 - extra);
onworker = false; try, onworker = ~isempty(getCurrentTask()); catch, end   % inside parfor: the output goes to the log of the calling script
if k == 1 && ~onworker                                 % top level: one log file per script
    try
        if strcmp(get(0, 'Diary'), 'on'), diary('off'); end
        if isempty(logfile)
            d = fullfile(bk_root(), 'logs', 'console');
            f = fullfile(d, sprintf('%s_%s.txt', name, datestr(now, 'yyyymmdd_HHMMSS')));
            shown = f;
        else
            [d, b] = fileparts(logfile);
            f = fullfile(d, [b, '_incomplete.txt']);
            shown = fullfile(d, [b, '.txt']);
            if exist(shown, 'file'), delete(shown); end          % the log of the latest run only
            if exist(f, 'file'), delete(f); end
        end
        if ~exist(d, 'dir'), mkdir(d); end
        diary(f);
        bkx_runlog('setdiary', f);
        fprintf('Command Window output of %s is saved in %s\n', name, shown);
    catch
    end
end
end
