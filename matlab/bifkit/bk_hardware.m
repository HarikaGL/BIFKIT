function hw = bk_hardware()
%BK_HARDWARE  Description of the computer and software a run uses (for the methods section):
%   host, operating system, processor, physical cores, logical processors, memory (GB), MATLAB
%   release and the number of workers of the current parallel pool (0 if none).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
hw = struct('host', '', 'os', '', 'cpu', '', 'cores', NaN, 'threads', NaN, 'ram_gb', NaN, ...
            'matlab', version('-release'), 'pool_workers', 0);
try, [~, h] = system('hostname'); hw.host = strtrim(h); catch, end
try, hw.cores = feature('numcores'); catch, end
try
    if ispc
        [~, s] = system('ver'); hw.os = strtrim(s);
        hw.cpu = strtrim(getenv('PROCESSOR_IDENTIFIER'));
        [~, s] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
        if ~isempty(strtrim(s)), hw.cpu = strtrim(s); end
        hw.threads = str2double(getenv('NUMBER_OF_PROCESSORS'));
        [~, sys] = memory(); hw.ram_gb = sys.PhysicalMemory.Total / 2^30;
    elseif ismac
        [~, s] = system('sw_vers -productVersion'); hw.os = ['macOS ', strtrim(s)];
        [~, s] = system('sysctl -n machdep.cpu.brand_string'); hw.cpu = strtrim(s);
        [~, s] = system('sysctl -n hw.logicalcpu'); hw.threads = str2double(s);
        [~, s] = system('sysctl -n hw.memsize'); hw.ram_gb = str2double(s) / 2^30;
    else
        [~, s] = system('. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME"');
        hw.os = strtrim(s); if isempty(hw.os), hw.os = 'Linux'; end
        [~, s] = system('grep -m1 "model name" /proc/cpuinfo | cut -d: -f2'); hw.cpu = strtrim(s);
        [~, s] = system('nproc'); hw.threads = str2double(s);
        [~, s] = system('grep MemTotal /proc/meminfo | awk ''{print $2}'''); hw.ram_gb = str2double(s) / 2^20;
    end
catch
end
try
    if exist('gcp', 'file')
        p = gcp('nocreate'); if ~isempty(p), hw.pool_workers = p.NumWorkers; end
    end
catch
end
end
