function EX = bk_example(group, name, varargin)
%BK_EXAMPLE  Folders of one example, with no path to edit and no cd needed (as bk.example in
%   bifkit.py):
%       EX = bk_example('tutorial', 'step01_fold_switch');
%       EX.data    = <root>/data/tutorial/step01_fold_switch
%       EX.figures = <root>/figures/tutorial/step01_fold_switch
%       EX.logs    = <root>/logs/tutorial/step01_fold_switch
%   <root> is bk_root() (the matlab/ folder of the package). The folders are created when they are first
%   used: bk_file(EX, 'data', 'x.csv') gives the path of a file, bk_savefig(gcf, EX) saves a figure as
%   <figures>/<name>.png and bk_savefig(gcf, EX, 'suffix') as <figures>/<name>_suffix.png.
%   bk_example also starts the run (bk_runstart): the publication figure style, the timing for the
%   hardware and core-hour report, and the Command Window output, which is saved in
%   <logs>/<name>.txt (the latest run only; <name>_incomplete.txt while the script runs or when it
%   stopped with an error). End the script with bk_runreport(name).
%   EX = bk_example(group, name, 'console', false)   only the folders, no run and no log
%   EX = bk_example(group, name, 'log', 'step')      for an example made by several scripts: the run is
%       called <name>_step and its output goes to <logs>/<name>_step.txt; end with bk_runreport(EX.run).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('console', true, 'log', ''), varargin{:});
root = bk_root();
run = name; if ~isempty(o.log), run = [name, '_', o.log]; end
EX = struct('group', group, 'name', name, 'root', root, 'run', run, ...
            'data', fullfile(root, 'data', group, name), ...
            'figures', fullfile(root, 'figures', group, name), ...
            'logs', fullfile(root, 'logs', group, name));
if o.console
    bk_runstart(run, fullfile(EX.logs, [run, '.txt']), 1);
end
end
