function dp_say(fid, varargin)
%DP_SAY  Print a line in the Command Window and in the text file(s) of the example (fprintf format).
%   fid: one file identifier, or several (the line is written to each file).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
fprintf(varargin{:});
for f = fid(:)', fprintf(f, varargin{:}); end
end
