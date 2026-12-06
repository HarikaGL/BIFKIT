function r = bk_runreport(name, quiet)
%BK_RUNREPORT  End the run started by bk_runstart(name): prints the wall-clock time, the workers and
%   the core-hours, and appends one row to <root>/logs/runtime_report.csv (<root> = bk_root, the matlab/
%   folder of the package) together with the hardware (bk_hardware). Core time = serial wall-clock time
%   (one core) + the summed times of the tasks of every parallel loop inside the run.
%   bk_runtime_summary prints all rows as a table and as a methods paragraph.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, quiet = false; end
r = bkx_runlog('stop', name);
if isempty(r), return; end
serial = max(r.wall - r.par_wall, 0);
core_s = serial + r.par_task;
hw = bk_hardware();
r.core_hours = core_s / 3600; r.serial_s = serial; r.hardware = hw;
if ~quiet
    if r.workers > 0
        fprintf('[cost] %s: %.1f s wall clock on %s (%d cores, %.0f GB RAM, MATLAB %s), %d workers; %.4g core-hours (serial %.1f s + parallel tasks %.1f s)\n', ...
                name, r.wall, hw.cpu, hw.cores, hw.ram_gb, hw.matlab, r.workers, r.core_hours, serial, r.par_task);
    else
        fprintf('[cost] %s: %.1f s wall clock on %s (%d cores, %.0f GB RAM, MATLAB %s), serial; %.4g core-hours\n', ...
                name, r.wall, hw.cpu, hw.cores, hw.ram_gb, hw.matlab, r.core_hours);
    end
end
try
    d = fullfile(bk_root(), 'logs');
    if ~exist(d, 'dir'), mkdir(d); end
    f = fullfile(d, 'runtime_report.csv');
    newf = ~exist(f, 'file');
    fid = fopen(f, 'a');
    if newf
        fprintf(fid, 'date,run,level,wall_s,workers,core_hours,serial_s,parallel_wall_s,parallel_task_s,host,os,cpu,cores,threads,ram_gb,matlab\n');
    end
    q = @(s) ['"', strrep(s, '"', ''''), '"'];
    fprintf(fid, '%s,%s,%d,%.3f,%d,%.6f,%.3f,%.3f,%.3f,%s,%s,%s,%d,%d,%.1f,%s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'), ...
            q(name), r.level, r.wall, r.workers, r.core_hours, serial, r.par_wall, r.par_task, q(hw.host), q(hw.os), ...
            q(hw.cpu), round(hw.cores), round(hw.threads), hw.ram_gb, q(hw.matlab));
    fclose(fid);
catch err
    warning('bifkit:runreport', 'could not write the runtime report (%s)', err.message);
end
if ~isempty(r.diary)                                   % close the Command Window log of a top-level run
    try, diary('off'); catch, end
    try                                                % a log started by bk_example gets its final name
        tail = '_incomplete.txt'; nt = numel(tail);
        if numel(r.diary) > nt && strcmp(r.diary(end-nt+1:end), tail)
            movefile(r.diary, [r.diary(1:end-nt), '.txt'], 'f');
        end
    catch
    end
end
end
