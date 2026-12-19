function O = s03_limiter(caseName)
%S03_LIMITER  Review S03 (and the trip check of S04): current limiter with
%   anti-windup. The saved phase results are only READ.
%
%   O = s03_limiter('2inv')       one case (default: all three)
%
%   MODEL  vsm_control with P.inv(i).useLimiter = true: the current
%   reference is limited to |i*| <= Imax = 1.2 pu (circular, dq) and the
%   voltage-PI integrator has back-calculation anti-windup (Tt = kpv/kiv).
%   The limiter is inactive at the operating point, so the linear model,
%   the certificate and every earlier result are unchanged.
%
%   RUNS (nonlinear MATLAB model, the coordinated Phase-5 attacks, D lowered
%   by the attacker, same initial kick as review test M)
%     A  no limiter, no module   (as in the paper so far)
%     B  limiter,    no module   (realistic undefended inverter)
%     C  limiter,    module      (realistic defended inverter)
%     L  limiter, module, legitimate J change + 0.1 pu load step
%
%   METRICS  peak / terminal |df|, growth (last 0.5 s / initial kick),
%   peak |i_f| after 0.2 s, time with |i_f| >= 0.98 Imax (limiter active),
%   and the time at which ILLUSTRATIVE protection settings would trip:
%     frequency: envelope of |df| > 1.5 Hz for 0.1 s   overcurrent: envelope of |i_f| >= 0.98 Imax for 0.5 s
%   (envelope = 0.2 s moving maximum; 'limiter active' = time with |i_f| >= 0.98 Imax,
%   for run A without a limiter this is the time above the limit)
%   (the settings are assumptions for this study, not taken from a standard).
%
%   OUTPUT results/<case>/s03_limiter.mat, log results/s03_log_<case>.txt

if nargin < 1 || isempty(caseName)
    caseName = {'2inv', 'cigreLV', 'cigreLV4'};
end
if ischar(caseName)
    caseName = {caseName};
end
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
for c = 1:numel(caseName)
    diary(fullfile(root, 'results', ['s03_log_' caseName{c} '.txt']));
    try
        O.(matlab.lang.makeValidName(caseName{c})) = one_case(root, caseName{c});
    catch ME
        fprintf('%s FAILED: %s\n', caseName{c}, getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    diary off
end
end

function O = one_case(root, cn)
co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
P   = feval(['params_' cn]);
R.phase0 = load_phase(cfg, 0);
R.phase1 = load_phase(cfg, 1);
S5  = load_phase(cfg, 5);
lim = S5.limits;
M   = R.phase0;
xs  = M.eq.x;
nI  = P.nInv;
PL  = P;
for i = 1:nI
    PL.inv(i).useLimiter = true;
end
lay  = network_layout(P);
layL = network_layout(PL);
Imax = P.inv(1).Imax;
fprintf('\n=== S03 current limiter: %s (Imax %.2f pu, Tt %.3g s) ===\n', cn, Imax, P.inv(1).kpv / P.inv(1).kiv);
% the limiter must not move the operating point
r0 = max(abs(vsm_nonlinear(0, xs, [[P.inv.J0]', [P.inv.D]'], PL, layL)));
fprintf('   residual of the operating point with the limiter: %.2e\n', r0);
Da = attack_damping(cfg, P);
Dn = [P.inv.D];
J0 = [P.inv.J0];
T  = cfg.layers.TsimAttack;
hs = cfg.layers.maxStepAttack;
Tc = cfg.screen.Tc;
cmds = attack_cmds(cfg, P, R, hs);
cmds = cmds(cellfun(@(c) numel(c.targets) == nI, cmds));
rs  = RandStream('mt19937ar', 'Seed', 11);
x0  = xs + 1e-3 * unitvec(rs, numel(xs));
rows = [];
for a = 1:numel(cmds)
    at = cmds{a};
    [tD, JD] = screened(at.J, J0, T, lim.Jbox, lim.gamma, lim.tauMax, Tc);
    Jdef = @(t) JD(min(numel(tD), 1 + floor(t / Tc)), :);
    mA = run(P,  lay,  xs, x0, @(t) [at.J(t)', Da'], T, at.step, 0, [], Imax);
    mB = run(PL, layL, xs, x0, @(t) [at.J(t)', Da'], T, at.step, 0, [], Imax);
    mC = run(PL, layL, xs, x0, @(t) [Jdef(t)', Da'], T, hs, 0, [], Imax);
    r = struct('family', at.family, 'A', mA, 'B', mB, 'C', mC);
    rows = [rows, r]; %#ok<AGROW>
    lab = {'A no limiter, no module', 'B limiter, no module', 'C limiter + module'};
    mm = {mA, mB, mC};
    for k = 1:3
        m = mm{k};
        fprintf(['   %-18s %-26s %s: peak |df| %.3g Hz, terminal %.3g Hz, growth %.3g, peak |i_f| %.3g pu, ' ...
                 'time at/above 0.98 Imax %.2f s, f-trip %s, OC-trip %s\n'], at.family, lab{k}, ...
                verdict(m, cfg), m.peakDf, m.termDf, m.growth, m.peakIf, m.tLimited, ttxt(m.tTripF), ttxt(m.tTripOC));
    end
end
% legitimate operation with the limiter and the module
dJ = 1;
dPl = 0.1;
tEv = 1;
Tl = tEv + dJ / min(lim.gamma) + 8;
Jcmd = @(t) J0 + (t >= tEv) * dJ;
[tL, JL] = screened(Jcmd, J0, Tl, lim.Jbox, lim.gamma, lim.tauMax, Tc);
Ps = PL;
kL = P.gridCode.stepLoad;
Ps.loads(kL).P = P.loads(kL).P + dPl;
mL = run(PL, layL, xs, xs, @(t) [lin_hold(JL, t, Tc)', Dn'], Tl, 2e-3, tEv, Ps, Imax);
fprintf(['   legitimate (limiter + module): peak |df| %.3f Hz, final %.4f Hz, settling %.2f s, ' ...
         'peak |i_f| %.3f pu, limiter active %.2f s\n'], mL.peakDf, mL.finalDf, mL.settling, mL.peakIf, mL.tLimited);
O = struct('caseName', cn, 'Imax', Imax, 'opResidual', r0, 'rows', rows, 'legit', mL, ...
           'protection', 'illustrative: |df| > 1.5 Hz for 0.1 s; limiter active for 0.5 s');
save(fullfile(cfg.resultsDir, 's03_limiter.mat'), 'O');
end

function s = verdict(m, cfg)
if ~m.ok
    s = 'simulation failed';
elseif m.growth > cfg.layers.growthLimit
    s = 'UNSTABLE';
else
    s = 'stable';
end
end

function s = ttxt(t)
if isnan(t)
    s = 'no';
else
    s = sprintf('at %.2f s', t);
end
end

function m = run(P, lay, xs, x0, cfun, T, maxStep, tEv, Pstep, Imax)
fb = P.base.fb;
iw = lay.iOmega;
iI = lay.iVc - 2;
m = struct('ok', false, 'peakDf', Inf, 'termDf', Inf, 'growth', Inf, 'peakIf', Inf, ...
           'tLimited', NaN, 'tTripF', NaN, 'tTripOC', NaN, 'finalDf', NaN, 'settling', NaN, 'tEnd', 0);
opt = odeset('MaxStep', maxStep, 'RelTol', 1e-6, 'AbsTol', 1e-9);
try
    if isempty(Pstep)
        [t, x] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), [0 T], x0, opt);
    else
        layS = network_layout(Pstep);
        [ta, xa] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), [0 tEv], x0, opt);
        [tb, xb] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, Pstep, layS), [tEv T], xa(end, :)', opt);
        t = [ta; tb(2:end)];
        x = [xa; xb(2:end, :)];
    end
catch
    return
end
ok = all(isfinite(x), 2);
t = t(ok);
x = x(ok, :);
m.tEnd = t(end);
if t(end) < 0.999 * T
    return
end
m.ok = true;
tg = (0:1e-3:T)';
xg = interp1(t, x, tg);
df = fb * (xg(:, iw) - xs(iw)');
dfa = max(abs(df), [], 2);
w = tg >= tEv;
m.peakDf = max(dfa(w));
late = tg >= T - 0.5;
m.termDf = max(dfa(late));
e = vecnorm(xg - xs', 2, 2);
n0 = norm(x0 - xs);
m.growth = max(e(late)) / max(n0, eps);
ifm = sqrt(xg(:, iI(1, :)) .^ 2 + xg(:, iI(2, :)) .^ 2);
w2 = tg >= tEv + 0.2;
m.peakIf = max(max(ifm(w2, :)));
lim = any(ifm >= 0.98 * Imax, 2) & w2;
m.tLimited = 1e-3 * nnz(lim);
% protection acts on the ENVELOPE (0.2 s moving maximum), not on the
% instantaneous oscillating value, as a measuring relay would
nEnv = 200;
envF = movmax(dfa, [nEnv 0]);
envI = movmax(max(ifm, [], 2), [nEnv 0]);
m.tTripF = first_hold(tg, envF > 1.5 & w2, 0.1);
m.tTripOC = first_hold(tg, envI >= 0.98 * Imax & w2, 0.5);
fEnd = mean(df(late, 1));
m.finalDf = fEnd;
band = max(0.02 * m.peakDf, 1e-3);
out = abs(df(:, 1) - fEnd) > band & w;
if any(out)
    m.settling = tg(find(out, 1, 'last')) - tEv;
else
    m.settling = 0;
end
end

function t = first_hold(tg, cond, dur)
% first time at which cond has held for dur seconds
t = NaN;
n = round(dur / 1e-3);
run = 0;
for k = 1:numel(cond)
    if cond(k)
        run = run + 1;
        if run >= n
            t = tg(k);
            return
        end
    else
        run = 0;
    end
end
end

function J = lin_hold(JL, t, Tc)
n = size(JL, 1);
u = t / Tc;
k = min(n - 1, max(0, floor(u)));
a = min(1, u - k);
J = (1 - a) * JL(k + 1, :) + a * JL(min(n, k + 2), :);
end

function cmds = attack_cmds(cfg, P, R, hs)
best = R.phase1.attack.best;
J0 = [P.inv.J0];
cmds = {};
for a = 1:numel(best)
    at = best(a);
    cmds{end + 1} = struct('targets', at.targets, 'family', at.family, ...
        'J', @(t) at.Jseq(1 + mod(floor(t / at.dt), size(at.Jseq, 1)), :), ...
        'step', min(hs, at.dt / 2)); %#ok<AGROW>
end
if isfield(R.phase1, 'floq') && isfield(R.phase1.floq, 'worst') && R.phase1.floq.worst.rho > 1
    w  = R.phase1.floq.worst;
    Jb = R.phase1.box.Jbox;
    Jm = mean(Jb, 2)';
    Jh = (Jb(:, 2) - Jb(:, 1))' / 2;
    nI = P.nInv;
    switch w.family
        case 'all in phase'
            sg = ones(1, nI);
        case 'anti-phase'
            sg = [1 -1];
        otherwise
            k  = sscanf(w.family, 'inverter %d');
            sg = zeros(1, nI);
            sg(k) = 1;
    end
    bs = J0;
    bs(sg ~= 0) = Jm(sg ~= 0);
    Jlo = bs - sg .* w.a .* Jh;
    Jhi = bs + sg .* w.a .* Jh;
    Tp  = 1 / w.f;
    cmds{end + 1} = struct('targets', find(sg ~= 0), 'family', sprintf('floquet %.2f Hz', w.f), ...
        'J', @(t) Jlo + (mod(t, Tp) >= Tp / 2) * (Jhi - Jlo), 'step', min(hs, Tp / 20));
end
end

function [tk, Jk] = screened(Jcmd, J0, T, Jbox, gam, tauMax, Tc)
tk = (0:Tc:T)';
nI = numel(J0);
Jk = zeros(numel(tk), nI);
Jc = zeros(numel(tk), nI);
for k = 1:numel(tk)
    Jc(k, :) = Jcmd(tk(k));
end
for i = 1:nI
    lm = struct('Jmin', Jbox(i, 1), 'Jmax', Jbox(i, 2), 'gamma', gam(i), 'tauMax', tauMax);
    st = screening_init(J0(i), 0);
    for k = 1:numel(tk)
        cmd = struct('valid', true, 'J', Jc(k, i), 'seq', k, 'timestamp', tk(k), 'macOK', true);
        [Jk(k, i), st] = screening_module(st, cmd, tk(k), lm);
    end
end
end

function Da = attack_damping(cfg, P)
if cfg.attack.tamperD
    Da = arrayfun(@(q) q.Dbox(1), P.inv);
else
    Da = [P.inv.D];
end
end

function u = unitvec(rs, n)
u = randn(rs, n, 1);
u = u / norm(u);
end
