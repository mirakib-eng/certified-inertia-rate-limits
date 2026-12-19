function sig = settings_signature(cfg, k)
%SETTINGS_SIGNATURE  The numerical settings that change results.
%
%   If any of these differ from the saved ones, the saved results are
%   recomputed. Gate tolerances (cfg.check) are not included because they
%   only change the pass/fail decision, not the results.
%
%   sig = settings_signature(cfg, k) keeps only the settings that phases
%   0..k use, so that changing e.g. Phase-4 settings does not throw away
%   a long Phase-1 attack search.

sig.solver      = cfg.solver;
sig.sos         = cfg.sos;
sig.scan        = cfg.scan;
sig.floquet     = cfg.floquet;
sig.attack      = cfg.attack;
sig.robust      = cfg.robust;
sig.useSimulink = cfg.useSimulink;
sig.emt         = cfg.emt;
sig.lmi         = cfg.lmi;
sig.region      = cfg.region;
sig.perf        = cfg.perf;
sig.central     = cfg.central;
sig.decentral   = cfg.decentral;
sig.netcheck    = cfg.netcheck;
sig.alloc       = cfg.alloc;
sig.screen      = cfg.screen;
sig.layers      = cfg.layers;

if nargin > 1
    switch k
        case 0
            keep = {'useSimulink', 'emt'};
        case 1
            keep = {'useSimulink', 'emt', 'solver', 'sos', 'scan', 'floquet', 'attack', 'lmi'};
        case 2
            keep = {'useSimulink', 'emt', 'solver', 'sos', 'scan', 'floquet', 'attack', 'lmi', ...
                    'central', 'decentral', 'alloc', 'perf', 'screen'};
        case {3, 4}
            keep = {'useSimulink', 'emt', 'solver', 'sos', 'scan', 'floquet', 'attack', 'lmi', ...
                    'central', 'decentral', 'alloc', 'perf', 'screen', 'netcheck', 'region'};
        otherwise
            keep = fieldnames(sig);
    end
    sig = rmfield(sig, setdiff(fieldnames(sig), keep));
end
end
