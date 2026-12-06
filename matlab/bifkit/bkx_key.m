function k = bkx_key(model, name)
%BKX_KEY  Name of a variable or parameter as stored in the model (lower case when the model is not case sensitive).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if model.case_sensitive, k = name; else, k = lower(name); end
end
