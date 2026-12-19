function tf = any_placeholder(S)
%ANY_PLACEHOLDER  True if S, or anything inside it, is placeholder data.
%
%   tf = any_placeholder(S)   searches structs, struct arrays and cells.

tf = false;
if isstruct(S)
    if isfield(S, 'isPlaceholder') && any([S.isPlaceholder])
        tf = true;
        return
    end
    f = fieldnames(S);
    for m = 1:numel(S)
        for k = 1:numel(f)
            if any_placeholder(S(m).(f{k}))
                tf = true;
                return
            end
        end
    end
elseif iscell(S)
    for k = 1:numel(S)
        if any_placeholder(S{k})
            tf = true;
            return
        end
    end
end
end
