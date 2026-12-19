function kasis = kasis_check(cfg, P)
%KASIS_CHECK  Sanity check against the inertia rule Mdot < 2*rho of [16]
%   (Section 8.5). Run before trusting the rate certificates.
%
%   kasis = kasis_check(cfg, P)
%
%   Swing model  M omega_dot = -Dsw*omega + u,  y = omega,  supply u*y.
%   With storage (M/2) omega^2 the rule of [16] is Mdot < 2*Dsw. The SAME
%   rate LMI form (rate_lmi_J, storage affine in J) is solved
%   by bisection on the rate; it must reproduce 2*Dsw. Dsw = K + D of
%   inverter 1, so the rule equals the 'local inertia rule' baseline.
%
%   OUTPUT
%     kasis.rateRule   2*Dsw (rule of [16])
%     kasis.rateCert   largest rate certified by condition (3)
%     kasis.relErr     |rateCert - rateRule| / rateRule
%     kasis.pass       relErr < 0.02

Dsw = P.inv(1).K + P.inv(1).D;
sys = struct('A0', 0, 'Aq', -Dsw, 'B0', 0, 'Bq', 1, 'C', 1, 'D', 0);
Jb  = P.inv(1).Jbox;
Pi  = supply_matrix('swing');
ops = lmi_options(cfg);

feasible = @(gam) solve_swing(sys, Jb, gam, Pi, cfg, ops);
lo = 0;
hi = 4 * Dsw;
if ~feasible(lo)
    kasis = struct('rateRule', 2*Dsw, 'rateCert', 0, 'relErr', 1, 'pass', false);
    log_msg(cfg, '   kasis_check: not even the frozen swing model is certified - check YALMIP/MOSEK.');
    return
end
while (hi - lo) > 1e-3 * hi
    mid = (lo + hi) / 2;
    if feasible(mid)
        lo = mid;
    else
        hi = mid;
    end
end
kasis.rateRule = 2 * Dsw;
kasis.rateCert = lo;
kasis.relErr   = abs(lo - 2*Dsw) / (2*Dsw);
kasis.pass     = kasis.relErr < 0.02;
log_msg(cfg, '   kasis_check: rule of [16] 2*rho = %.3f, certified %.3f (error %.2f %%)', ...
        kasis.rateRule, kasis.rateCert, 100 * kasis.relErr);
end

function ok = solve_swing(sys, Jb, gam, Pi, cfg, ops)
yalmip('clear');
P0 = sdpvar(1);
P1 = sdpvar(1);
F  = rate_lmi_J(sys, Jb, P0, P1, gam, Pi, cfg.lmi.deltaMin, 0, 0);
F  = [F, P0 + Jb(1)*P1 >= cfg.lmi.epsP, P0 + Jb(2)*P1 >= cfg.lmi.epsP];
dg = optimize(F, [], ops);
info = check_solve(dg, F, cfg.check.tolSolve);
ok = info.ok;
end
