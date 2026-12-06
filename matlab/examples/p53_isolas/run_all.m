%% Reproduce the figures of Xu, Zhu, Lou & Wu (2026), "Isolas dynamics: a potential mechanism
%  underlying DNA damage repair", J. Dyn. Diff. Equat., with MATLAB bifkit.
%  The compute scripts save to matlab/data/p53_isolas/p53_study/ and resume after an interruption; the plot
%  scripts only read that folder and write matlab/figures/p53_isolas/p53_study/ (event tables: the data folder).
%  Total compute time: up to about 2.5 hours on 2 cores (less with the two
%  compute scripts in separate sessions).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); addpath(fullfile(here, '..', '..', 'bifkit'));
EX = bk_example('p53_isolas', 'p53_study', 'log', 'run_all');
run(fullfile(here, 'fig4_compute.m'));         % Fig 4: Hopf locus, cycle branches (isolas of cycles)
run(fullfile(here, 'fig35689_compute.m'));     % Figs 3, 5, 6, 8, 9
run(fullfile(here, 'refine_compute.m'));       % finer scans near codim-2 points, dense alpha0 = 0.052 isola
for f = {'fig3_plot', 'fig4_plot', 'fig5_plot', 'fig6_plot', 'fig7_phase_portraits', 'fig8_plot', 'fig9_plot'}
    run(fullfile(here, [f{1} '.m']));
end
bk_runreport('p53_study_run_all');
