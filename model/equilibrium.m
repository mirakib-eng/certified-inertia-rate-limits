function eq = equilibrium(cfg, P)
%EQUILIBRIUM  Operating point and Proposition 1 check (Section 8.2).
%
%   eq = equilibrium(cfg, P)
%
%   1. Solves the steady state of the nonlinear model (vsm_nonlinear = 0)
%      with fsolve, at the nominal J0 and D.
%   2. Proposition 1: solves again for cfg.check.nProp1 random (J, D) in
%      the box, from the same flat start; the largest change of x* is
%      eq.prop1Error (should be ~0: J and D do not move the equilibrium).
%   3. Load-step direction for Theorem 3: Ed = -dx*/dP_load, so a step dP
%      on load P.gridCode.stepLoad starts the system at xi(0) = Ed*dP.
%
%   OUTPUT
%     eq.x           equilibrium state (order: lay.stateNames)
%     eq.c0          nInv x 2 [J0 D] used
%     eq.omegaStar   equilibrium frequency [pu];  eq.fStar [Hz]
%     eq.prop1Error  largest change of x* over the box (gate_G0_model)
%     eq.Ed          initial deviation per unit load step
%     eq.summary     P, Q, |V|, delta of each inverter; |V| of each bus
%     eq.residual    max |f(x*)|

lay = network_layout(P);
c0  = [[P.inv.J0]', [P.inv.D]'];

% 1. Equilibrium at the nominal parameters
[x, res] = solve_equilibrium(P, lay, c0, flat_start(lay));
if res > cfg.check.tolEq
    error('GFM:equilibrium', ['No equilibrium found (residual %.2e). Check the ' ...
          'parameters: total Pref, load and line values.'], res);
end

% 2. Proposition 1: J and D must not move the equilibrium
rs  = RandStream('mt19937ar', 'Seed', 1);      % local RNG, global one untouched
err = 0;
for k = 1:cfg.check.nProp1
    cr = c0;
    for i = 1:P.nInv
        Jb = P.inv(i).Jbox;
        cr(i, 1) = Jb(1) + rand(rs) * (Jb(2) - Jb(1));
        cr(i, 2) = P.inv(i).Dmin + rand(rs) * (2*P.inv(i).D - P.inv(i).Dmin);
    end
    [xr, rr] = solve_equilibrium(P, lay, cr, flat_start(lay));
    if rr > cfg.check.tolEq
        err = Inf;
    else
        err = max(err, max(abs(xr - x)));
    end
end

% 3. Load-step direction Ed = -dx*/dP_load (central difference)
kL = P.gridCode.stepLoad;
h  = 1e-4;
Pp = P;  Pp.loads(kL).P = P.loads(kL).P + h;
Pm = P;  Pm.loads(kL).P = P.loads(kL).P - h;
xp = solve_equilibrium(Pp, network_layout(Pp), c0, x);
xm = solve_equilibrium(Pm, network_layout(Pm), c0, x);
Ed = -(xp - xm) / (2*h);

% Summary of the operating point
[y, u] = network_signals(lay, x, c0, P.base.wb);
sm.invP = zeros(1, P.nInv);
sm.invQ = zeros(1, P.nInv);
sm.invV = zeros(1, P.nInv);
sm.invDelta = zeros(1, P.nInv);
for i = 1:P.nInv
    s  = lay.subs{i};
    d  = 0;
    if ~s.isRef
        d = x(lay.iDelta(i));
    end
    vc = x(lay.iVc(:, i));
    io = [cos(d), sin(d); -sin(d), cos(d)] * u(s.iu(1:2));   % common -> own frame
    sm.invP(i) = vc' * io;
    sm.invQ(i) = vc(2)*io(1) - vc(1)*io(2);
    sm.invV(i) = norm(vc);
    sm.invDelta(i) = d;
end
sm.busV = nan(1, P.net.nBus);           % NaN: bus eliminated by the static (Kron) reduction
for b = 1:P.net.nBus
    if all(isfinite(lay.busV(:, b)))
        sm.busV(b) = norm(y(lay.busV(:, b)));
    end
end

eq.x          = x;
eq.c0         = c0;
eq.omegaStar  = x(lay.iOmega(1));
eq.fStar      = P.base.fb * eq.omegaStar;
eq.prop1Error = err;
eq.Ed         = Ed;
eq.summary    = sm;
eq.residual   = res;

log_msg(cfg, '   Equilibrium: f* = %.4f Hz, residual %.1e, Proposition 1 error %.1e', ...
        eq.fStar, res, err);
for i = 1:P.nInv
    log_msg(cfg, '   inverter %d: P = %.4f, Q = %.4f, |V| = %.4f pu, delta = %+.4f rad', ...
            i, sm.invP(i), sm.invQ(i), sm.invV(i), sm.invDelta(i));
end
end

% -------------------------------------------------------------------------
function x0 = flat_start(lay)
% omega = x_w = 1 pu, v_c,d = 1 pu, everything else 0.
x0 = zeros(lay.nx, 1);
x0(lay.iOmega)     = 1;
x0(lay.iOmega + 1) = 1;
x0(lay.iVc(1, :))  = 1;
end

function [x, res] = solve_equilibrium(P, lay, c, x0)
% fsolve on vsm_nonlinear = 0; falls back to Levenberg-Marquardt.
f   = @(x) vsm_nonlinear(0, x, c, P, lay);
opt = optimoptions('fsolve', 'Display', 'off', ...
        'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14, ...
        'OptimalityTolerance', 1e-14, 'MaxIterations', 2000, ...
        'MaxFunctionEvaluations', 2e5);
x   = fsolve(f, x0, opt);
res = max(abs(f(x)));
if res > 1e-9
    opt2 = optimoptions(opt, 'Algorithm', 'levenberg-marquardt');
    x2   = fsolve(f, x0, opt2);
    r2   = max(abs(f(x2)));
    if r2 < res
        x   = x2;
        res = r2;
    end
end
end
