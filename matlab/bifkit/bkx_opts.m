function o = bkx_opts(o, varargin)
%BKX_OPTS  Merge name-value pairs (or a struct) into the defaults struct o.
%   Names are matched case-insensitively against the fields of o; unknown names are an error.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if numel(varargin) == 1 && isstruct(varargin{1})
    s = varargin{1}; f = fieldnames(s);
    args = cell(1, 2*numel(f));
    for k = 1:numel(f), args{2*k-1} = f{k}; args{2*k} = s.(f{k}); end
    varargin = args;
end
if mod(numel(varargin), 2)
    error('bifkit:opts', 'options must come in name-value pairs');
end
names = fieldnames(o);
for k = 1:2:numel(varargin)
    nm = varargin{k};
    hit = find(strcmpi(names, nm), 1);
    if isempty(hit)
        error('bifkit:opts', 'unknown option ''%s''. Valid options: %s', nm, strjoin(names', ', '));
    end
    o.(names{hit}) = varargin{k+1};
end
end
