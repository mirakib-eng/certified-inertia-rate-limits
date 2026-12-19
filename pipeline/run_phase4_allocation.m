function out = run_phase4_allocation(cfg, P, R)
%RUN_PHASE4_ALLOCATION  Phase 4 - rate-budget allocation, centralised
%   design enforced locally (O4; Section 8.7). Checked by Gate G4.
%
%   out = run_phase4_allocation(cfg, P, R)
%
%   SAVES
%     out.alloc    deployed budgets with margin (alloc_central)  (Fig. R8, Table R7)
%     out.central  the largest certified scale t* of Phase 2 (reference)
%     out.base     equal split, local rule of [16], decentralised (impossible)
%     out.gap      share of the certified budget kept as margin,
%                  g = (t_central - t_alloc) / t_central

out.alloc   = alloc_central(cfg, P, R.phase0, R.phase2);
out.central = struct('t', R.phase2.cert.t, 'verified', R.phase2.cert.verified, ...
                     'gamma', R.phase2.cert.gamma);
out.base    = baselines(cfg, P, R.phase0, R.phase2);
if out.central.t > 0
    out.gap = (out.central.t - out.alloc.t) / out.central.t;
else
    out.gap = NaN;
end
end
