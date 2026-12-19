function ok = phase_is_current(cfg, P, S, upstream, k)
%PHASE_IS_CURRENT  True if a saved phase result can be re-used.
%
%   ok = phase_is_current(cfg, P, S, upstream)
%   ok = phase_is_current(cfg, P, S, upstream, k)   compare only the
%        settings phase k depends on (settings_signature(cfg, k))
%
%   A saved result is re-used only if
%     - it has its metadata and gate result (current file format),
%     - it was computed with the same parameters P,
%     - it was computed with the same numerical settings (settings_signature;
%       with k, settings added after the result was saved are ignored),
%     - it used the same results of all earlier phases (upstream run IDs),
%     - and, in a real run, it is not placeholder data.

if nargin < 5
    sameSettings = @(old) isequaln(old, settings_signature(cfg));
else
    sameSettings = @(old) same_subset(old, settings_signature(cfg, k));
end
ok = isstruct(S) && isfield(S, 'meta') && isfield(S, 'isPlaceholder') ...
    && isfield(S, 'gate') ...
    && isequaln(S.meta.P, P) ...
    && sameSettings(S.meta.settings) ...
    && isequal(S.meta.upstream, upstream) ...
    && ~(S.isPlaceholder && ~cfg.dryRun);
end

function ok = same_subset(old, new)
f  = fieldnames(new);
ok = isstruct(old) && all(isfield(old, f));
for j = 1:numel(f)
    if ~ok
        return
    end
    ok = same_known(old.(f{j}), new.(f{j}));
end
end

function ok = same_known(old, new)
% Equal on every setting the saved result knew about. A setting added to
% default_settings later is ignored for results saved before it existed:
% every new setting must default to the old behaviour (e.g. 'auto' modes
% that only change cases with more inverters). To force a recomputation
% after a change of method, add a field to the phase contract instead.
if isstruct(old) && isstruct(new) && isscalar(old) && isscalar(new)
    f  = intersect(fieldnames(old), fieldnames(new));
    ok = true;
    for j = 1:numel(f)
        ok = same_known(old.(f{j}), new.(f{j}));
        if ~ok
            return
        end
    end
else
    ok = isequaln(old, new);
end
end
