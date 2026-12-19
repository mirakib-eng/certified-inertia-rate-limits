function out = run_phase5_validation(cfg, P, R)
%RUN_PHASE5_VALIDATION  Phase 5 - screening module, implementation bound
%   and EMT validation (O5, weeks 8-9; Section 8.8, Algorithm 1, Lemma 1,
%   Corollary 2, Table 7). Checked by check_success (Section 9.4).
%
%   out = run_phase5_validation(cfg, P, R)
%
%   SAVES
%     out.limits   what is loaded into each screening module:
%                  certified box (phase 1) and budgets gamma_i (phase 4)
%     out.dtBound  largest admissible update interval, eq. (7)  (Table R10)
%     out.layers   validation layers A-E                        (Table 7)

lim.Jbox   = R.phase1.box.Jbox;       % certified box C_i, nInv x 2
lim.gamma  = R.phase4.alloc.gamma;    % allocated budgets gamma_i, 1 x nInv
lim.delta  = R.phase4.alloc.delta;    % margin of the deployed storage (physical)
lim.lamUp  = R.phase4.alloc.lamUp;
lim.cert   = R.phase4.alloc.cert;     % deployed certificate (decay rate alpha)
lim.tauMax = cfg.screen.tauMax;

out.dtBound = dt_max_bound(cfg, P, R.phase0, lim);
lim.dtMax   = out.dtBound.dtMax;
out.limits  = lim;
out.layers  = run_layers(cfg, P, R, lim);
end
