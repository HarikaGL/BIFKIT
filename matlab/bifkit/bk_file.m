function f = bk_file(EX, kind, name)
%BK_FILE  Path of a file in one of the folders of an example (bk_example); the folder is created when
%   it is missing.   f = bk_file(EX, 'data', 'step01_fold_switch.csv');   kind: 'data', 'figures' or 'logs'.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
d = EX.(kind);
if ~exist(d, 'dir'), mkdir(d); end
f = fullfile(d, name);
end
