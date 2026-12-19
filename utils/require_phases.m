function R = require_phases(cfg, P, R, k)
%REQUIRE_PHASES  Make sure phases 0..k-1 are in R and may be used by phase k.
%
%   R = require_phases(cfg, P, R, k)
%
%   Phases already in R (run earlier in this session) are kept; missing
%   ones are loaded from disk. It stops with a clear message if a needed
%   phase
%     - was never run                                  (GFM:missingPhase)
%     - is out of date or placeholder in a real run    (GFM:stalePhase)
%     - failed its gate                                (GFM:upstreamFailed)
%     - is NOT_EVALUATED in a real run                 (GFM:upstreamNotEvaluated)
%   The last two are allowed only with opts.continueAfterFail = true
%   (diagnosis only; phase k is then marked NOT_EVALUATED).

for j = 0:k-1
    tag = sprintf('phase%d', j);

    if ~isfield(R, tag)
        f = phase_file(cfg, j);
        if ~exist(f, 'file')
            error('GFM:missingPhase', ...
                'Phase %d needs the results of phase %d, which are not saved yet. Run phases %d:%d.', ...
                k, j, j, k);
        end
        S = load_phase(cfg, j);
        if ~phase_is_current(cfg, P, S, upstream_ids(R, j), j)
            error('GFM:stalePhase', ...
                ['Saved phase %d is out of date (parameters, settings, dry-run flag ' ...
                 'or an earlier phase changed). Run phases %d:%d again.'], j, j, k);
        end
        R.(tag) = S;
        log_msg(cfg, 'Loaded phase %d from disk (gate: %s).', j, S.gate.status);
    end

    st = R.(tag).gate.status;
    if cfg.continueAfterFail
        continue
    end
    if strcmp(st, 'FAIL')
        error('GFM:upstreamFailed', ...
            ['Phase %d failed its gate, so phase %d must not use it. Fix phase %d, or set ' ...
             'opts.continueAfterFail = true to run phase %d for diagnosis only.'], j, k, j, k);
    end
    if strcmp(st, 'NOT_EVALUATED') && ~cfg.dryRun
        error('GFM:upstreamNotEvaluated', ...
            'Phase %d was not evaluated (%s), so phase %d must not use it.', ...
            j, R.(tag).gate.reason, k);
    end
end
end
