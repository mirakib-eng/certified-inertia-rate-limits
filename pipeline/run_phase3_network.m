function out = run_phase3_network(cfg, P, R)
%RUN_PHASE3_NETWORK  Phase 3 - network theorem (centralised form),
%   certified region and grid-code performance certificate (O3, O6;
%   Section 8.6, Theorem 2, Corollary 1, Theorem 3). Checked by Gate G3;
%   the Theorem 3 part is also checked by Gate G4.
%
%   out = run_phase3_network(cfg, P, R)
%
%   SAVES
%     out.netcheck  independent re-check of the network certificate
%                   (replaces the coupling LMI (4) of the decentralised design)
%     out.omega     certified region Omega (Corollary 1)
%     out.perf      peak bounds on |delta f| and RoCoF (Theorem 3, Table R11)

out.netcheck = network_check(cfg, P, R.phase2);
out.omega    = region_omega(cfg, P, R.phase0, R.phase2, out.netcheck);
out.perf     = perf_cert(cfg, P, R.phase0, R.phase2);
end
