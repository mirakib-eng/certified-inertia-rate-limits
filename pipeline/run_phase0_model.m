function out = run_phase0_model(cfg, P, R) %#ok<INUSD>
%RUN_PHASE0_MODEL  Phase 0 - model building (WP1, weeks 1-2; Section 8.2).
%
%   out = run_phase0_model(cfg, P, R)
%
%   Solves the operating point, builds the port-based LPV model (eq. 2)
%   of every inverter, line and load with the interconnection (T, N) used
%   by Theorem 2, and (optionally) compares with the Simulink EMT model.
%   Checked by gate_G0_model.
%
%   SAVES
%     out.eq        equilibrium, Proposition 1 check, load-step direction
%     out.net       network model and its self-checks
%     out.linCheck  EMT steady state vs equilibrium (opts.useSimulink only)

if ~P.complete && ~cfg.dryRun
    error('GFM:params', 'Case %s: parameters are not filled in yet (P.complete = false).', P.name);
end

out.eq  = equilibrium(cfg, P);
out.net = build_network(cfg, P, out.eq);
if cfg.useSimulink
    out.linCheck = check_against_simulink(cfg, P, out.net, out.eq);
end
end
