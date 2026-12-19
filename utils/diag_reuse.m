function diag_reuse(caseName)
%DIAG_REUSE  Why would a saved phase be recomputed? (diagnosis only)
root = fileparts(fileparts(mfilename('fullpath')));
opts = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
              'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(opts, root);
cfg.quiet = true;
P = feval(['params_' caseName]);
C = phase_contracts();
R = struct();
for k = 0:5
    S = load_phase(cfg, k);
    up = upstream_ids(R, k);
    dP = diff_fields(S.meta.P, P, 'P');
    sNew = settings_signature(cfg, k);
    dS = {};
    for f = fieldnames(sNew)'
        if ~isfield(S.meta.settings, f{1})
            dS{end+1} = [f{1} ' (missing)']; %#ok<AGROW>
        else
            dS = [dS, diff_fields(S.meta.settings.(f{1}), sNew.(f{1}), f{1})]; %#ok<AGROW>
        end
    end
    miss = check_contract(S, C{k+1});
    fprintf('%s phase %d: current=%d | P diffs: %s | settings diffs: %s | upstream same: %d | contract missing: %s\n', ...
        caseName, k, phase_is_current(cfg, P, S, up, k), strjoin(dP, ', '), strjoin(dS, ', '), ...
        isequal(S.meta.upstream, up), strjoin(miss, ', '));
    R.(sprintf('phase%d', k)) = S;
end
end

function d = diff_fields(a, b, pre)
d = {};
if isstruct(a) && isstruct(b)
    if ~isequal(size(a), size(b))
        d{end+1} = [pre ' (size)'];
        return
    end
    for f = union(fieldnames(a), fieldnames(b))'
        n = f{1};
        if ~isfield(a, n)
            d{end+1} = [pre '.' n ' (new)']; %#ok<AGROW>
            continue
        end
        if ~isfield(b, n)
            d{end+1} = [pre '.' n ' (removed)']; %#ok<AGROW>
            continue
        end
        for e = 1:numel(a)
            d = [d, diff_fields(a(e).(n), b(e).(n), sprintf('%s(%d).%s', pre, e, n))]; %#ok<AGROW>
        end
    end
elseif ~isequaln(a, b)
    d{end+1} = pre;
end
end
