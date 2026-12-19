function loc = local_cert_J(cfg, P, M, p1, i)
%LOCAL_CERT_J  DIAGNOSTIC: rate-dependent certificate of inverter i ALONE
%   with the pure power-balance (passivity) supply rate (Theorem 1, eq. 3).
%   The certificates used by phases 3-5 come from joint_certs, which
%   chooses the supply matrices together with the coupling condition.
%   This version shows whether simple local passivity is enough; it is
%   used by the "local only" baseline. A VSM's output impedance is usually
%   not positive real, so expect it to fail or give a low rate.
%
%   loc = local_cert_J(cfg, P, M, p1, i)
%
%   Port model from phase 0 (vsm_lin): A(J) = A0 + Aq/J, B(J) = B0 + Bq/J,
%   u = [i_o; omega_com], y = [v_c; omega]. Balanced coordinates.
%   Storage  P(J) = P0 + J*P1  (affine in J, see rate_lmi_J)
%   Supply   power-balance rate (supply_matrix 'inv'):
%            inverter 1 (frequency reference) provides nu*|omega|^2,
%            the others need mu*|omega_com|^2  (coupling: nu_1 >= sum mu)
%   Margins  delta*|xi|^2 and kappa*|i_o|^2 (kappa is needed by Corollary 2)
%   Steps
%     1. bisection on the rate |dJ/dt| <= gamma (cfg.sos.gammaBisect)
%     2. final solve at the certified gamma with the objective
%        min mu (or max nu for inverter 1) + levelWeight * level - small*kappa,
%        level = max_J Ed_i' P(J) Ed_i (Stage-1 performance term, Theorem 3)
%     3. independent check of the original inequality at cfg.sos.nUnseen
%        random J (rate_lmi_check)
%
%   OUTPUT (physical coordinates unless marked Z)
%     loc.P0, loc.P1         storage P(J) = P0 + J*P1   (frozen for phases 3-5)
%     loc.mu, loc.nu         frequency budget weights of the supply rate
%     loc.delta, loc.kappa   state and input margins (deltaZ: scaled)
%     loc.epsLow, loc.lamUp  bounds of P(J) over the box (A2)
%     loc.ell1               local level max_J Ed_i' P(J) Ed_i
%     loc.gammaCert          certified |dJ/dt| (Gate G2, Table R6)
%     loc.verified           solver ok AND independent check passed
%     loc.S, loc.sysZ, loc.Pz0, loc.Pz1, loc.Jbox   data for Phase 4

mdl = M.net.inv{i};
s   = M.net.lay.subs{i};
Jb  = p1.box.Jbox(i, :);
J0  = P.inv(i).J0;
S   = state_scaling(mdl.A0 + mdl.Aq / J0);
Si  = diag(1 ./ diag(S));
sys = struct('A0', Si*mdl.A0*S, 'Aq', Si*mdl.Aq*S, 'B0', Si*mdl.B0, ...
             'Bq', Si*mdl.Bq, 'C', mdl.C*S, 'D', mdl.D);
kmask = [1; 1; 0];
Edz = Si * M.eq.Ed(s.ix);
ops = lmi_options(cfg);
solveAt = @(gam, withObj) solve_local(sys, Jb, gam, s.isRef, kmask, Edz, cfg, ops, withObj);

% 1. Bisection on the rate
best = solveAt(0, false);
gam  = 0;
if best.ok
    hi = cfg.sos.gammaBisect(2);
    rh = solveAt(hi, false);
    if rh.ok
        gam = hi;
        best = rh;
    else
        lo = 0;
        while (hi - lo) > cfg.sos.gammaBisect(3) * max(hi, 1e-3)
            mid = (lo + hi) / 2;
            r = solveAt(mid, false);
            if r.ok
                lo = mid;
                best = r;
            else
                hi = mid;
            end
        end
        gam = lo;
    end
    % 2. Final solve with the Stage-1 objective
    rf = solveAt(gam, true);
    if rf.ok
        best = rf;
    end
end

loc.name      = s.name;
loc.isRef     = s.isRef;
loc.Jbox      = Jb;
loc.gammaCert = gam;
loc.solveInfo = best.info;
loc.S         = S;
loc.sysZ      = sys;
loc.kmask     = kmask;
if ~best.ok
    loc.verified = false;
    [loc.P0, loc.P1, loc.Pz0, loc.Pz1] = deal(zeros(numel(s.ix)));
    [loc.mu, loc.nu, loc.delta, loc.deltaZ, loc.kappa, loc.epsLow, loc.lamUp, loc.ell1] = deal(NaN);
    loc.gammaCert = 0;
    log_msg(cfg, '   local_cert_J(%d): no certificate even for frozen J (%s).', i, best.info.text);
    return
end

% 3. Independent check
rs = RandStream('mt19937ar', 'Seed', 100 + i);
Pi = supply_matrix('inv', best.mu, best.nu);
worst = rate_lmi_check(sys, Jb, best.P0, best.P1, gam, Pi, best.delta, best.kappa, kmask, ...
                       cfg.sos.nUnseen, rs);

loc.Pz0    = best.P0;
loc.Pz1    = best.P1;
loc.P0     = Si' * best.P0 * Si;
loc.P1     = Si' * best.P1 * Si;
loc.mu     = best.mu;
loc.nu     = best.nu;
loc.deltaZ = best.delta;
loc.delta  = best.delta / max(diag(S))^2;
loc.kappa  = best.kappa;
ev = [eig(loc.P0 + Jb(1)*loc.P1); eig(loc.P0 + Jb(2)*loc.P1)];
loc.epsLow = min(ev);
loc.lamUp  = max(ev);
loc.ell1   = max(Edz' * (best.P0 + Jb(1)*best.P1) * Edz, Edz' * (best.P0 + Jb(2)*best.P1) * Edz);
loc.worstCheck = worst;
loc.verified   = worst <= cfg.check.tolSolve;
log_msg(cfg, ['   local_cert_J(%d): certified |dJ/dt| <= %.3g s/s; mu %.3g, nu %.3g, ' ...
              'kappa %.2g; independent check %.1e -> verified %d'], ...
        i, gam, loc.mu, loc.nu, loc.kappa, worst, loc.verified);
end

% -------------------------------------------------------------------------
function r = solve_local(sys, Jb, gam, isRef, kmask, Edz, cfg, ops, withObj)
yalmip('clear');
n  = size(sys.A0, 1);
P0 = sdpvar(n);
P1 = sdpvar(n);
mu = sdpvar(1);
nu = sdpvar(1);
delta = sdpvar(1);
kappa = sdpvar(1);
ell   = sdpvar(1);
if isRef
    muE = 0;  nuE = nu;
else
    muE = mu; nuE = 0;
end
Pi = supply_matrix('inv', muE, nuE);
F  = rate_lmi_J(sys, Jb, P0, P1, gam, Pi, delta, kappa, kmask);
F  = [F, delta >= cfg.lmi.deltaMin, kappa >= 0, mu >= 0, nu >= 0];
for J = Jb
    PJ = P0 + J * P1;
    F  = [F, PJ >= cfg.lmi.epsP * eye(n), ell >= Edz' * PJ * Edz]; %#ok<AGROW>
end
obj = [];
if withObj
    if isRef
        obj = -nu;
    else
        obj = mu;
    end
    obj = obj + cfg.sos.levelWeight * ell - 1e-3 * kappa;
end
dg = optimize(F, obj, ops);
r.info = check_solve(dg, F, cfg.check.tolSolve);
r.ok   = r.info.ok;
if r.ok
    r.P0 = value(P0);
    r.P1 = value(P1);
    r.mu = value(muE);
    r.nu = value(nuE);
    r.delta = value(delta);
    r.kappa = value(kappa);
end
end
