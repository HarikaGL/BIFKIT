function root = bk_root()
%BK_ROOT  Folder that holds data/, figures/ and logs/ of the MATLAB BIFKIT: the matlab/ folder of the
%   package (the parent of the folder matlab/bifkit that holds this file), or the folder named by the
%   environment variable BIFKIT_OUT. As bifkit_root() in bifkit.py.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
root = getenv('BIFKIT_OUT');
if isempty(root), root = fileparts(fileparts(mfilename('fullpath'))); end
end
