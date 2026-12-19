function out = run_phase1_threat(cfg, P, R)
%RUN_PHASE1_THREAT  Phase 1 - frozen-stable box and threat validation
%   (O1, weeks 2-3; Section 8.4). Checked by Gate G1.
%
%   out = run_phase1_threat(cfg, P, R)
%
%   SAVES
%     out.scan    eigenvalue scan of the (J1..JN) grid (exploration only)
%     out.box     SOS-certified frozen-stable box C          (Fig. R3)
%     out.floq    Floquet map of periodic attacks            (Fig. R4)
%     out.attack  seeded attack search and gamma_crit        (Table 5, Fig. R5)

M = R.phase0;
out.scan   = eig_scan(cfg, P, M);
out.box    = sos_frozen_box(cfg, P, M, out.scan);
out.floq   = floquet_map(cfg, P, M, out.box);
out.attack = attack_search(cfg, P, M, out.box);
end
