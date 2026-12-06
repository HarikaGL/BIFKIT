function fmt = bkx_save(file, varargin)
%BKX_SAVE  Save variables to a .mat file in MATLAB v7 format (also read by Python's scipy.io).
%   fmt = bkx_save(file, 'a', 'b', ...) saves the named variables from the CALLER's workspace.
%
%   Why this exists. A plain save() may use another default format, set by the user's
%   preferences; a file in a text format (it begins "# Created by" instead of "MATLAB 5.0
%   MAT-file") cannot be opened later, and the failure only shows up when the run is over. Every
%   bifkit function that writes a .mat file therefore goes through here and asks for MATLAB v7.
%
%   v7 is compressed and needs zlib. On the rare installation without it, this falls back to the
%   uncompressed v6 format, which MATLAB also reads (the file is simply larger), and warns once.
%   Both formats are MAT-file 5 and open in MATLAB R2006a and later.
%
%   Returns the format actually used: '-v7' or '-v6'.
%   See also BK_MAT_CONVERT, which repairs .mat files written by earlier versions.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if isempty(varargin), error('bifkit:save', 'bkx_save needs at least one variable name'); end
for k = 1:numel(varargin)
    v.(varargin{k}) = evalin('caller', varargin{k});
end
try
    save(file, '-struct', 'v', '-v7');
    fmt = '-v7';
catch
    save(file, '-struct', 'v', '-v6');          % no zlib: uncompressed, still MATLAB-readable
    fmt = '-v6';
    warning('bifkit:savev6', ...
        ['saved %s in the uncompressed -v6 format: this build cannot write -v7. ' ...
         'MATLAB reads it normally, the file is just larger.'], file);
end
end
