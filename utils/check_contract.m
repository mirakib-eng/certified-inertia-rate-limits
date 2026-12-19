function missing = check_contract(S, paths)
%CHECK_CONTRACT  List the required output fields that a phase result lacks.
%
%   missing = check_contract(S, paths)
%
%   paths is a cell array of field paths such as 'box.Jbox'. A part ending
%   in {} means "every element of this cell array", e.g. 'local{}.verified'.
%   The contracts of all phases are in config/phase_contracts.m.

missing = {};
for p = 1:numel(paths)
    if ~has_path(S, strsplit(paths{p}, '.'))
        missing{end+1} = paths{p}; %#ok<AGROW>
    end
end
end

function ok = has_path(S, parts)
% True if the field path parts exists in S.
if isempty(parts)
    ok = true;
    return
end
name   = parts{1};
isCell = endsWith(name, '{}');
if isCell
    name = name(1:end-2);
end
ok = isstruct(S) && isscalar(S) && isfield(S, name);
if ~ok
    return
end
v = S.(name);
if isCell
    ok = iscell(v) && ~isempty(v) && all(cellfun(@(e) has_path(e, parts(2:end)), v));
else
    ok = has_path(v, parts(2:end));
end
end
