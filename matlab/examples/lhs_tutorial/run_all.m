%% Run every LHS example in order and report pass/fail.
%   Usage:  run('<...>/matlab/examples/lhs_tutorial/run_all.m')   (from any folder)
% Each lhs0*.m script samples the model of the tutorial step of the same number over a Latin
% hypercube, classifies every sample, and - where the model has a closed-form criterion - checks
% the classification against the exact answer sample by sample. Each script writes into the folders
% of its own name: matlab/figures/lhs_tutorial/<name>/, matlab/data/lhs_tutorial/<name>/ (.mat, .csv)
% and matlab/logs/lhs_tutorial/<name>/ (Command Window output).
%  Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'bifkit'));

d = dir(fullfile(here, 'lhs*.m'));
names = sort({d.name});
fprintf('running %d LHS examples\n\n', numel(names));
nok = 0;
for i = 1:numel(names)
    f = names{i};
    t = tic;
    try
        evalin('base', sprintf('run(''%s'');', fullfile(here, f)));
        fprintf('OK   %-34s %6.1f s\n', f, toc(t));
        nok = nok + 1;
    catch err
        fprintf('FAIL %-34s %6.1f s   %s\n', f, toc(t), err.message);
    end
end
fprintf('\n%d of %d examples completed; output in matlab/figures|data|logs/lhs_tutorial/<name>/\n', nok, numel(names));
