function O = s_more(caseName, tests)
%S_MORE  Review items S04, S06, S07, S08, S15 (Dec 2026). The saved phase
%   results are only READ.
%
%   O = s_more('2inv')                       all tests
%   O = s_more('cigreLV', {'S06', 'S07'})    some tests
%
%   Attacks: the coordinated Phase-5 attack set (attack search + worst
%   Floquet wave), D lowered by the attacker, same 1e-3 initial kick as
%   review test M. "Module" = screening_module at the deployed limits.
%
%   S06  HETEROGENEOUS UNITS. (a) parameter spread: Lf, Rf, Cf, voltage and
%        current PI gains, droop K and Pref each x U[0.8, 1.2] per inverter
%        (Td x U[0.9, 1.1]); (b) unequal ratings s_i (1.5 ... 0.5, mean 1):
%        impedances / s_i, admittance gains, droop, dispatch and Imax x s_i
%        (J and D stay in the common base, as screened).
%   S07  OTHER OPERATING POINTS. Loads (P and Q) x 0.25, 0.5, 0.75, 1.25 with
%        the dispatch scaled alike, and an uneven dispatch (Pref weights
%        1.6 ... 0.4, same total).
%        For every S06 / S07 variant: frozen stability over the J box (every
%        damping corner), worst rate-limited triangle attack (Floquet) at the
%        deployed gamma, nominal storage re-usable?, deployed limits
%        re-certified (central_rate_cert, as S09)?, nonlinear coordinated
%        attacks through the module, steady |i_f| vs Imax.
%   S08  NOISE AND QUANTISATION. (a) the applied J stored in fixed point,
%        quantum q = 2^-8, 2^-12, 2^-16 s (staircase output of the module):
%        a staircase is a held J with interval q/gamma, so Corollary 2 /
%        S02 needs q/gamma < dtMax, i.e. q < gamma dtMax; checked against
%        the nonlinear attacks. (b) noisy legitimate commands (J0 -> J0 + 1 s,
%        white noise of 1 % and 5 % of J0 on every command) + 0.1 pu load
%        step: J ripple, peak |df|, frequency ripple.
%   S15  ASYNCHRONOUS UPDATES (simulation of S02). Each inverter has its own
%        clock: period Tc (1 + drift_i), drift +-1 %, random phase, and
%        interval jitter U[-e, e], e = 0, e_max = (dtMax - Tc)/3 (S02
%        tolerance) and 0.5 Tc (outside the theory); D switched by the
%        attacker between its box ends at random times (mean dwell 20 ms).
%   S04  AFTER A PROTECTION TRIP (current limiter on, as S03).
%        (a) N-1 with the module: each inverter k in turn is removed;
%            equilibrium of the remaining units (droop picks up the load),
%            steady |i_f| vs Imax, frozen stability, attack rho, limits
%            re-certified for the N-1 network; then the TRIP TRANSIENT:
%            attack through the module, inverter k trips at t = 1 s, the
%            simulation continues on the N-1 network with the mapped state.
%        (b) undefended (no module, limiter): attack until the illustrative
%            protection of S03 trips a unit (per-inverter relays: envelope
%            |df| > 1.5 Hz for 0.1 s, or |i_f| >= 0.98 Imax for 0.5 s); the
%            tripped units are removed and the simulation continues with the
%            attack on the rest: is there a cascade?
%
%   OUTPUT results/<case>/s_more.mat (struct O, saved after every test),
%          log results/s_more_log_<case>.txt

if nargin < 1 || isempty(caseName)
    caseName = '2inv';
end
if nargin < 2 || isempty(tests)
    tests = {'S06', 'S07', 'S08', 'S15', 'S04'};
end
if ischar(tests)
    tests = {tests};
end
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
ensure_solvers(root);
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
P   = feval(['params_' caseName]);
R   = struct();
for k = 0:5
    R.(sprintf('phase%d', k)) = load_phase(cfg, k);
end
lim = R.phase5.limits;
lim.dtMax = R.phase5.dtBound.dtMax;
fOut = fullfile(cfg.resultsDir, 's_more.mat');
if exist(fOut, 'file')
    tmp = load(fOut, 'O');
    O = tmp.O;
else
    O = struct('caseName', caseName);
end
diary(fullfile(root, 'results', ['s_more_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
fprintf('\n##### s_more %s | %s | %s #####\n', caseName, strjoin(tests, ', '), char(datetime('now')));
fprintf('deployed: gamma %s s/s, J box %s s, Tc %.0f us, dtMax %.0f us\n', mat2str(lim.gamma, 3), ...
        mat2str(lim.Jbox(1, :), 3), 1e6 * cfg.screen.Tc, 1e6 * lim.dtMax);
for k = 1:numel(tests)
    t0 = tic;
    fprintf('\n=== %s ===\n', tests{k});
    try
        switch upper(tests{k})
            case 'S06'
                O.S06 = test_variants(cfg, P, R, lim, variants_hetero(P));
            case 'S07'
                O.S07 = test_variants(cfg, P, R, lim, variants_oppoint(P));
            case 'S08'
                O.S08 = test_noise(cfg, P, R, lim);
            case 'S15'
                O.S15 = test_async(cfg, P, R, lim);
            case 'S04'
                O.S04 = test_trip(cfg, P, R, lim);
            case 'SN'
                O.SN = test_nominal_reuse(cfg, P, R, lim);
            otherwise
                error('unknown test %s', tests{k});
        end
        fprintf('%s done in %.1f min\n', tests{k}, toc(t0) / 60);
    catch ME
        O.([upper(tests{k}) '_error']) = getReport(ME, 'extended', 'hyperlinks', 'off');
        fprintf('%s FAILED: %s\n', tests{k}, getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    O.date = char(datetime('now'));
    save(fOut, 'O');
end
fprintf('\n##### s_more %s finished %s #####\n', caseName, char(datetime('now')));
end

% =========================================================================
% S06 / S07 variants
% =========================================================================
function V = variants_hetero(P)
nI = P.nInv;
rs = RandStream('mt19937ar', 'Seed', 61);
V = {};
% (a) parameter spread
Pv = P;
u = @() 0.8 + 0.4 * rand(rs);
for i = 1:nI
    for f = {'Lf', 'Rf', 'Cf', 'kpv', 'kiv', 'kpc', 'kic', 'K'}
        Pv.inv(i).(f{1}) = P.inv(i).(f{1}) * u();
    end
    Pv.inv(i).Td = P.inv(i).Td * (0.9 + 0.2 * rand(rs));
end
w = arrayfun(@(i) u(), 1:nI);
Pv = set_dispatch(Pv, w);
V{end + 1} = struct('name', 'parameter spread +-20 %', 'P', Pv);
% (b) unequal ratings
s = linspace(1.5, 0.5, nI);
if nI == 1
    s = 1;
end
s = s / mean(s);
Pv = P;
for i = 1:nI
    for f = {'Lf', 'Rf', 'kpc', 'kic', 'Rv'}
        if isfield(Pv.inv(i), f{1})
            Pv.inv(i).(f{1}) = P.inv(i).(f{1}) / s(i);
        end
    end
    for f = {'Cf', 'kpv', 'kiv', 'K', 'Imax'}
        Pv.inv(i).(f{1}) = P.inv(i).(f{1}) * s(i);
    end
end
Pv = set_dispatch(Pv, s);
V{end + 1} = struct('name', sprintf('ratings %s', mat2str(s, 2)), 'P', Pv);
end

function V = variants_oppoint(P)
V = {};
for a = [0.25 0.5 0.75 1.25]
    Pv = P;
    for l = 1:numel(Pv.loads)
        Pv.loads(l).P = P.loads(l).P * a;
        Pv.loads(l).Q = P.loads(l).Q * a;
    end
    Pv = set_dispatch(Pv, ones(1, P.nInv));
    V{end + 1} = struct('name', sprintf('load x%.2f', a), 'P', Pv); %#ok<AGROW>
end
w = linspace(1.6, 0.4, P.nInv);
Pv = set_dispatch(P, w);
V{end + 1} = struct('name', sprintf('uneven dispatch %s', mat2str(w / mean(w), 2)), 'P', Pv);
end

function P = set_dispatch(P, w)
% Pref proportional to w, total = total load P
tot = sum([P.loads.P]);
w = w(:)' / sum(w);
for i = 1:P.nInv
    P.inv(i).Pref = tot * w(i);
end
end

function S = test_variants(cfg, P, R, lim, V)
cq = cfg;
cq.quiet = true;
DVc = d_vertices(cfg, P);
[~, Jpts] = cert_grid(cfg, lim.Jbox);
Da = attack_damping(cfg, P);
J0 = [P.inv.J0];
hs = cfg.layers.maxStepAttack;
T  = cfg.layers.TsimAttack;
Tc = cfg.screen.Tc;
cmds = attack_cmds(cfg, P, R, hs);
cmds = cmds(cellfun(@(c) numel(c.targets) == P.nInv, cmds));
rows = {};
for v = 1:numel(V)
    Pv = V{v}.P;
    r = struct('name', V{v}.name, 'steadyIf', NaN, 'frozenMaxRe', NaN, ...
               'attackRho', NaN, 'fixedStorageWorst', NaN, 'recertified', false, 'recertTime_s', NaN, ...
               'nlStable', false, 'nlPeakDf', NaN, 'nlGrowth', NaN, 'ok', false, 'msg', '');
    try
        eqv = equilibrium(cq, Pv);
        nv  = build_network(cq, Pv, eqv);
        lay = network_layout(Pv);
        r.steadyIf = steady_if(lay, eqv.x, [Pv.inv.Imax]);
        fm = -Inf;
        for dv = 1:size(DVc, 1)
            fm = max(fm, frozen_max(nv, lim.Jbox, net_Aq(nv, DVc(dv, :))));
        end
        r.frozenMaxRe = fm;
        r.attackRho = worst_triangle(nv, lim.Jbox, J0, lim.gamma, cfg, net_Aq(nv, Da));
        r.fixedStorageWorst = fixed_storage_check(lim.cert, nv, DVc, Jpts);
        tic;
        rc = central_rate_cert(cq, Pv, struct('net', nv), lim.Jbox, 'fixed', lim.gamma);
        r.recertTime_s = toc;
        r.recertified = logical(rc.verified);
        % nonlinear coordinated attacks through the module
        rs = RandStream('mt19937ar', 'Seed', 11);
        xs = eqv.x;
        x0 = xs + 1e-3 * unitvec(rs, numel(xs));
        st = true;
        pk = 0;
        gr = 0;
        for a = 1:numel(cmds)
            [tD, JD] = screened(cmds{a}.J, J0, T, lim.Jbox, lim.gamma, lim.tauMax, Tc);
            Jdef = @(t) JD(min(numel(tD), 1 + floor(t / Tc)), :);
            m = sim_metrics(Pv, lay, xs, x0, @(t) [Jdef(t)', Da'], T, hs);
            st = st && m.ok && m.growth <= cfg.layers.growthLimit;
            pk = max(pk, m.peakDf);
            gr = max(gr, m.growth);
        end
        r.nlStable = st;
        r.nlPeakDf = pk;
        r.nlGrowth = gr;
        r.ok = fm < 0 && r.attackRho < 1 && r.recertified && st;
    catch ME
        r.msg = ME.message;
    end
    rows{end + 1} = r; %#ok<AGROW>
    fprintf(['   %-34s steady |i_f|/Imax %.2f | frozen max Re %.3f 1/s | attack rho %.3f | ' ...
             'nominal storage %s (%.2g) | limits re-certified %s (%.0f s) | nonlinear attacks + module: %s, ' ...
             'peak |df| %.3g Hz, growth %.3g %s\n'], r.name, r.steadyIf, r.frozenMaxRe, r.attackRho, ...
            yn(r.fixedStorageWorst <= cfg.check.tolSolve, 'valid', 'not reusable'), r.fixedStorageWorst, ...
            yn(r.recertified, 'yes', 'NO'), r.recertTime_s, yn(r.nlStable, 'stable', 'UNSTABLE'), ...
            r.nlPeakDf, r.nlGrowth, r.msg);
end
S.rows = rows;
end

function S = test_nominal_reuse(cfg, P, R, lim)
% Sanity check of the 'nominal storage re-usable' column: the same check on
% the UNCHANGED system (nominal network, rebuilt as in test_variants).
cq = cfg;
cq.quiet = true;
DVc = d_vertices(cfg, P);
[~, Jpts] = cert_grid(cfg, lim.Jbox);
eqv = equilibrium(cq, P);
nv  = build_network(cq, P, eqv);
w1 = fixed_storage_check(lim.cert, nv, DVc, Jpts);
w0 = fixed_storage_check(lim.cert, R.phase0.net, DVc, Jpts);
S = struct('rebuilt', w1, 'saved', w0, 'tol', cfg.check.tolSolve, 'delta', lim.cert.delta);
fprintf(['   nominal system: worst LMI eigenvalue with the deployed storage %.3g (rebuilt network), ' ...
         '%.3g (saved network); tolerance %.1g, certificate margin delta %.3g\n'], w1, w0, S.tol, S.delta);
end

% =========================================================================
% S08 noise and quantisation
% =========================================================================
function S = test_noise(cfg, P, R, lim)
M   = R.phase0;
lay = M.net.lay;
xs  = M.eq.x;
nI  = P.nInv;
Da  = attack_damping(cfg, P);
Dn  = [P.inv.D];
J0  = [P.inv.J0];
hs  = cfg.layers.maxStepAttack;
T   = cfg.layers.TsimAttack;
Tc  = cfg.screen.Tc;
cmds = attack_cmds(cfg, P, R, hs);
cmds = cmds(cellfun(@(c) numel(c.targets) == nI, cmds));
rs = RandStream('mt19937ar', 'Seed', 11);
x0 = xs + 1e-3 * unitvec(rs, numel(xs));
qMax = min(lim.gamma) * lim.dtMax;
fprintf('   quantisation: a staircase of quantum q is a held J with interval q/gamma: needs q < gamma dtMax = %.2g s\n', qMax);
rowsQ = {};
for q = [2^-8, 2^-12, 2^-16]
    st = true;
    pk = 0;
    gr = 0;
    for a = 1:numel(cmds)
        [tD, JD] = screened(cmds{a}.J, J0, T, lim.Jbox, lim.gamma, lim.tauMax, Tc);
        JD = min(max(round(JD / q) * q, lim.Jbox(:, 1)'), lim.Jbox(:, 2)');
        Jdef = @(t) JD(min(numel(tD), 1 + floor(t / Tc)), :);
        m = sim_metrics(P, lay, xs, x0, @(t) [Jdef(t)', Da'], T, hs);
        st = st && m.ok && m.growth <= cfg.layers.growthLimit;
        pk = max(pk, m.peakDf);
        gr = max(gr, m.growth);
    end
    r = struct('q', q, 'theoryOK', q < qMax, 'stable', st, 'peakDf', pk, 'growth', gr);
    rowsQ{end + 1} = r; %#ok<AGROW>
    fprintf('   J quantum 2^%d = %.2g s: theory %s | attacks + module: %s, peak |df| %.3g Hz, growth %.3g\n', ...
            round(log2(q)), q, yn(r.theoryOK, 'covered', 'NOT covered'), yn(st, 'stable', 'UNSTABLE'), pk, gr);
end
% noisy legitimate commands
dJ = 1;
dPl = 0.1;
tEv = 1;
Tl = tEv + dJ / min(lim.gamma) + 6;
Ps = P;
kL = P.gridCode.stepLoad;
Ps.loads(kL).P = P.loads(kL).P + dPl;
rowsN = {};
for sig = [0, 0.01, 0.05]
    rn = RandStream('mt19937ar', 'Seed', 81);
    nk = numel(0:Tc:Tl);
    noise = sig * J0 .* randn(rn, nk, nI);
    Jcmd = @(t) J0 + (t >= tEv) * dJ + noise(min(nk, 1 + round(t / Tc)), :);
    [tL, JL] = screened(Jcmd, J0, Tl, lim.Jbox, lim.gamma, lim.tauMax, Tc);
    m = sim_metrics(P, lay, xs, xs, @(t) [lin_hold(JL, t, Tc)', Dn'], Tl, 2e-3, tEv, Ps);
    late = tL >= Tl - 2;
    rip = max(max(JL(late, :)) - min(JL(late, :)));
    r = struct('sigma', sig, 'Jripple', rip, 'peakDf', m.peakDf, 'fRipple', m.fRipple, 'finalDf', m.finalDf, ...
               'settled', m.settled, 'ok', m.ok);
    rowsN{end + 1} = r; %#ok<AGROW>
    fprintf(['   legitimate command noise %4.1f %% of J0: applied-J ripple %.3g s (last 2 s), peak |df| %.3f Hz, ' ...
             'frequency ripple %.2g Hz (last 2 s), final %.4f Hz\n'], 100 * sig, rip, m.peakDf, m.fRipple, m.finalDf);
end
S = struct('qMax', qMax, 'quant', {rowsQ}, 'noise', {rowsN});
end

% =========================================================================
% S15 asynchronous updates
% =========================================================================
function S = test_async(cfg, P, R, lim)
M   = R.phase0;
lay = M.net.lay;
xs  = M.eq.x;
nI  = P.nInv;
J0  = [P.inv.J0];
Db  = vertcat(P.inv.Dbox);
hs  = cfg.layers.maxStepAttack;
T   = cfg.layers.TsimAttack;
Tc  = cfg.screen.Tc;
cmds = attack_cmds(cfg, P, R, hs);
cmds = cmds(cellfun(@(c) numel(c.targets) == nI, cmds));
rs = RandStream('mt19937ar', 'Seed', 11);
x0 = xs + 1e-3 * unitvec(rs, numel(xs));
eMax = max(0, (lim.dtMax - Tc) / 3);
cases = {struct('name', 'synchronous, no jitter (reference)', 'async', false, 'e', 0), ...
         struct('name', 'own clocks (drift +-1 %, phase), no jitter', 'async', true, 'e', 0), ...
         struct('name', sprintf('own clocks + jitter e_max = %.1f us', 1e6 * eMax), 'async', true, 'e', eMax), ...
         struct('name', 'own clocks + jitter 0.5 Tc (outside theory)', 'async', true, 'e', 0.5 * Tc)};
% attacker D switching: random dwell (exponential, mean 20 ms), box ends
rd = RandStream('mt19937ar', 'Seed', 151);
Dfun = cell(1, nI);
for i = 1:nI
    ts = 0;
    while ts(end) < T
        ts(end + 1) = ts(end) + max(1e-3, -0.02 * log(rand(rd))); %#ok<AGROW>
    end
    dv = Db(i, 1 + (rand(rd, numel(ts), 1) > 0.5));
    Dfun{i} = griddedInterpolant(ts, dv(:)', 'previous');
end
Dt = @(t) cellfun(@(f) f(t), Dfun);
rows = {};
for c = 1:numel(cases)
    cs = cases{c};
    rc = RandStream('mt19937ar', 'Seed', 152);
    st = true;
    pk = 0;
    gr = 0;
    roc = 0;
    hmin = Inf;
    hmax = 0;
    for a = 1:numel(cmds)
        Jf = cell(1, nI);
        for i = 1:nI
            if cs.async
                Ti = Tc * (1 + 0.01 * (2 * rand(rc) - 1));
                tk = Ti * rand(rc);
            else
                Ti = Tc;
                tk = 0;
            end
            tt = zeros(1, ceil(T / (Ti - cs.e)) + 3);
            tt(1) = tk;
            n = 1;
            while tt(n) < T
                n = n + 1;
                tt(n) = tt(n - 1) + Ti + cs.e * (2 * rand(rc) - 1);
            end
            tt = tt(1:n);
            hmin = min(hmin, min(diff(tt)));
            hmax = max(hmax, max(diff(tt)));
            Ji = screen_one(cmds{a}.J, i, J0(i), tt, lim.Jbox(i, :), lim.gamma(i), lim.tauMax);
            [tq, iu] = unique([0, tt], 'last');
            vq = [J0(i), Ji];
            Jf{i} = griddedInterpolant(tq, vq(iu), 'previous');
        end
        Jt = @(t) cellfun(@(f) f(t), Jf);
        m = sim_metrics(P, lay, xs, x0, @(t) [Jt(t)', Dt(t)'], T, hs);
        st = st && m.ok && m.growth <= cfg.layers.growthLimit;
        pk = max(pk, m.peakDf);
        gr = max(gr, m.growth);
        roc = max(roc, m.rocofTw);
    end
    r = struct('name', cs.name, 'e', cs.e, 'hmin', hmin, 'hmax', hmax, 'theoryOK', cs.e <= eMax + 1e-12, ...
               'stable', st, 'peakDf', pk, 'rocof', roc, 'growth', gr);
    rows{end + 1} = r; %#ok<AGROW>
    fprintf(['   %-46s intervals %.1f-%.1f us (theory %s) | attacks + module + D switching: %s, ' ...
             'peak |df| %.3g Hz, RoCoF %.3g Hz/s, growth %.3g\n'], cs.name, 1e6 * hmin, 1e6 * hmax, ...
            yn(r.theoryOK, 'covered', 'not covered'), yn(st, 'stable', 'UNSTABLE'), pk, roc, gr);
end
S = struct('eMax', eMax, 'rows', {rows});
end

function Jk = screen_one(Jcmd, i, J0, tt, Jb, gam, tauMax)
lm = struct('Jmin', Jb(1), 'Jmax', Jb(2), 'gamma', gam, 'tauMax', tauMax);
st = screening_init(J0, 0);
Jk = zeros(1, numel(tt));
for k = 1:numel(tt)
    c = Jcmd(tt(k));
    cmd = struct('valid', true, 'J', c(i), 'seq', k, 'timestamp', tt(k), 'macOK', true);
    [Jk(k), st] = screening_module(st, cmd, tt(k), lm);
end
end

% =========================================================================
% S04 after a protection trip
% =========================================================================
function S = test_trip(cfg, P, R, lim)
cq = cfg;
cq.quiet = true;
nI = P.nInv;
PL = P;
for i = 1:nI
    PL.inv(i).useLimiter = true;
end
M   = R.phase0;
xs  = M.eq.x;
layL = network_layout(PL);
Da  = attack_damping(cfg, P);
J0  = [P.inv.J0];
hs  = cfg.layers.maxStepAttack;
Tc  = cfg.screen.Tc;
T   = cfg.layers.TsimAttack;
cmds = attack_cmds(cfg, P, R, hs);
cmds = cmds(cellfun(@(c) numel(c.targets) == nI, cmds));
rs = RandStream('mt19937ar', 'Seed', 11);
x0 = xs + 1e-3 * unitvec(rs, numel(xs));
% ---- (a) N-1 with the module ----
rowsA = {};
for k = 1:nI
    keep = setdiff(1:nI, k);
    r = struct('tripped', k, 'eqOK', false, 'steadyIf', NaN, 'fOffset', NaN, ...
               'frozenMaxRe', NaN, 'attackRho', NaN, 'recertified', false, 'transStable', false, ...
               'transPeakDf', NaN, 'transFinalDf', NaN, 'transPeakIf', NaN, 'transLimited', NaN, ...
               'cascade', '', 'msg', '');
    try
        if nI == 1
            error('single inverter: nothing remains');
        end
        Pk = remove_inv(P, k);
        eqk = equilibrium(cq, Pk);
        r.eqOK = true;
        layk = network_layout(Pk);
        r.steadyIf = steady_if(layk, eqk.x, [Pk.inv.Imax]);
        r.fOffset = P.base.fb * (eqk.x(layk.iOmega(1)) - 1);
        nk = build_network(cq, Pk, eqk);
        Jbk = lim.Jbox(keep, :);
        gk = lim.gamma(keep);
        DVk = d_vertices(cfg, Pk);
        fm = -Inf;
        for dv = 1:size(DVk, 1)
            fm = max(fm, frozen_max(nk, Jbk, net_Aq(nk, DVk(dv, :))));
        end
        r.frozenMaxRe = fm;
        r.attackRho = worst_triangle(nk, Jbk, J0(keep), gk, cfg, net_Aq(nk, Da(keep)));
        rc = central_rate_cert(cq, Pk, struct('net', nk), Jbk, 'fixed', gk);
        r.recertified = logical(rc.verified);
        % trip transient: attack through the module, inverter k trips at t = 1 s
        PLk = remove_inv(PL, k);
        layLk = network_layout(PLk);
        st = true;
        pk = 0;
        pI = 0;
        tl = 0;
        fin = 0;
        casc = {};
        for a = 1:numel(cmds)
            [tD, JD] = screened(cmds{a}.J, J0, T + 1, lim.Jbox, lim.gamma, lim.tauMax, Tc);
            Jdef = @(t) JD(min(numel(tD), 1 + floor(t / Tc)), :);
            [ta, xa] = ode15s(@(t, x) vsm_nonlinear(t, x, @(tt) [Jdef(tt)', Da'], PL, layL), [0 1], x0, ...
                              odeset('MaxStep', hs, 'RelTol', 1e-6, 'AbsTol', 1e-9)); %#ok<ASGLU>
            xk = map_state(layL, layLk, xa(end, :)', k);
            cfun = @(tt) [sel(Jdef(tt), keep)', Da(keep)'];
            m = sim_trip(PLk, layLk, xk, cfun, 1, 1 + T, hs, eqk.x);
            st = st && m.ok && m.settled;
            pk = max(pk, m.peakDf);
            pI = max(pI, m.peakIf);
            tl = max(tl, m.tLimited);
            fin = m.finalDf;
            if ~isempty(m.trips)
                casc{end + 1} = m.trips; %#ok<AGROW>
            end
        end
        r.transStable = st;
        r.transPeakDf = pk;
        r.transFinalDf = fin;
        r.transPeakIf = pI;
        r.transLimited = tl;
        r.cascade = strjoin(casc, '; ');
    catch ME
        r.msg = ME.message;
    end
    rowsA{end + 1} = r; %#ok<AGROW>
    fprintf(['   N-1, inverter %d tripped: equilibrium %s, f offset %.3f Hz, steady |i_f|/Imax %.2f | ' ...
             'frozen max Re %.3f | attack rho %.3f | limits re-certified %s | trip transient with module: %s, ' ...
             'peak |df| %.3f Hz, final %.3f Hz, peak |i_f| %.3f pu, limiter %.2f s, further trips: %s %s\n'], ...
            k, yn(r.eqOK, 'found', 'NONE'), r.fOffset, r.steadyIf, r.frozenMaxRe, r.attackRho, ...
            yn(r.recertified, 'yes', 'NO'), yn(r.transStable, 'settles', 'does NOT settle'), r.transPeakDf, ...
            r.transFinalDf, r.transPeakIf, r.transLimited, yn(isempty(r.cascade), 'none', r.cascade), r.msg);
end
% ---- (b) undefended: protection trips and what follows ----
rowsB = {};
for a = 1:numel(cmds)
    at = cmds{a};
    alive = 1:nI;
    Pc = PL;
    layc = layL;
    x = x0;
    t0 = 0;
    seq = {};
    while t0 < T && ~isempty(alive)
        cfun = @(tt) [sel(at.J(tt), alive)', Da(alive)'];
        m = sim_trip(Pc, layc, x, cfun, t0, T, at.step, []);
        if ~m.ok
            seq{end + 1} = sprintf('simulation failed at %.2f s', m.tEnd); %#ok<AGROW>
            break
        end
        if isempty(m.tripIdx)
            seq{end + 1} = sprintf('no further trip; end: peak |df| %.2f Hz, terminal %.2f Hz', m.peakDf, m.termDf); %#ok<AGROW>
            break
        end
        names = arrayfun(@(q) sprintf('inv%d (%s)', alive(m.tripIdx(q)), m.tripWhy{q}), 1:numel(m.tripIdx), ...
                         'UniformOutput', false);
        seq{end + 1} = sprintf('%.2f s: %s', m.tTrip, strjoin(names, ', ')); %#ok<AGROW>
        xNow = m.xTrip;
        for j = sort(m.tripIdx, 'descend')
            if numel(alive) == 1
                alive = [];
                break
            end
            Pn = remove_inv(Pc, j);
            layn = network_layout(Pn);
            xNow = map_state(layc, layn, xNow, j);
            Pc = Pn;
            layc = layn;
            alive(j) = [];
        end
        if isempty(alive)
            seq{end + 1} = 'all units tripped (blackout)'; %#ok<AGROW>
            break
        end
        x = xNow;
        t0 = m.tTrip;
    end
    r = struct('family', at.family, 'sequence', strjoin(seq, ' -> '), 'survivors', alive);
    rowsB{end + 1} = r; %#ok<AGROW>
    fprintf('   undefended %-18s %s | units left: %s\n', at.family, r.sequence, mat2str(alive));
end
S = struct('nMinus1', {rowsA}, 'undefended', {rowsB}, ...
           'protection', 'illustrative, per inverter: envelope |df| > 1.5 Hz for 0.1 s; |i_f| >= 0.98 Imax for 0.5 s');
end

function m = sim_trip(P, lay, x0, cfun, t0, T, maxStep, xEq)
% Simulate from t0 to T; stop at the first per-inverter protection trip.
fb = P.base.fb;
iw = lay.iOmega;
iI = lay.iVc - 2;
Imax = [P.inv.Imax];
m = struct('ok', false, 'tEnd', t0, 'peakDf', NaN, 'termDf', NaN, 'finalDf', NaN, 'settled', false, ...
           'peakIf', NaN, 'tLimited', NaN, 'tripIdx', [], 'tripWhy', {{}}, 'tTrip', NaN, 'xTrip', [], 'trips', '');
opt = odeset('MaxStep', maxStep, 'RelTol', 1e-6, 'AbsTol', 1e-9);
try
    [t, x] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), [t0 T], x0, opt);
catch
    return
end
ok = all(isfinite(x), 2);
t = t(ok);
x = x(ok, :);
m.tEnd = t(end);
if t(end) < t0 + 0.999 * (T - t0)
    return
end
m.ok = true;
tg = (t0:1e-3:T)';
xg = interp1(t, x, tg);
df = fb * (xg(:, iw) - 1);
ifm = sqrt(xg(:, iI(1, :)) .^ 2 + xg(:, iI(2, :)) .^ 2);
w2 = tg >= t0 + 0.2;
nEnv = 200;
nI = numel(iw);
tF = NaN(1, nI);
tO = NaN(1, nI);
for i = 1:nI
    tF(i) = first_hold(tg, movmax(abs(df(:, i)), [nEnv 0]) > 1.5 & w2, 0.1);
    tO(i) = first_hold(tg, movmax(ifm(:, i), [nEnv 0]) >= 0.98 * Imax(i) & w2, 0.5);
end
tt = min([tF, tO]);
dfa = max(abs(df), [], 2);
m.peakDf = max(dfa(w2));
m.peakIf = max(max(ifm(w2, :)));
m.tLimited = 1e-3 * nnz(any(ifm >= 0.98 * Imax, 2) & w2);
late = tg >= T - 1;
m.termDf = max(dfa(late));
m.finalDf = mean(df(late, 1));
m.settled = max(max(abs(df(late, :) - mean(df(late, :), 1)))) < 0.01;
if ~isempty(xEq)
    m.settled = m.settled && max(vecnorm(xg(late, :) - xEq', 2, 2)) < 0.05;
end
if ~isnan(tt)
    idx = find(min(tF, tO) <= tt + 1e-3);
    m.tripIdx = idx;
    m.tripWhy = arrayfun(@(i) yn(tF(i) <= tt + 1e-3, 'f', 'OC'), idx, 'UniformOutput', false);
    m.tTrip = tt;
    m.xTrip = interp1(t, x, tt)';
    m.trips = sprintf('inv %s at %.2f s', mat2str(idx), tt);
end
end

function Pn = remove_inv(P, k)
Pn = P;
Pn.inv(k) = [];
Pn.nInv = P.nInv - 1;
Pn.net.invBus(k) = [];
if isfield(Pn, 'gammaReq') && numel(Pn.gammaReq) == P.nInv
    Pn.gammaReq(k) = [];
end
end

function xn = map_state(layO, layN, xo, k)
% State of the network after inverter k is removed. Inverters are
% renumbered; line and bus names stay. If the reference (inverter 1)
% trips, the next inverter becomes the reference: common-frame quantities
% are rotated by its angle and the other angles are shifted.
nO = numel(layO.iOmega);
keep = setdiff(1:nO, k);
namesO = layO.stateNames(:);
namesN = layN.stateNames(:);
dRef = 0;
if k == 1
    dRef = xo(strcmp(namesO, sprintf('inv%d.delta', keep(1))));
end
xn = zeros(numel(namesN), 1);
done = false(numel(namesN), 1);
for j = 1:numel(namesN)
    nm = namesN{j};
    tok = regexp(nm, '^inv(\d+)\.(.*)$', 'tokens', 'once');
    if ~isempty(tok)
        jn = str2double(tok{1});
        on = sprintf('inv%d.%s', keep(jn), tok{2});
        v = xo(strcmp(namesO, on));
        if strcmp(tok{2}, 'delta')
            v = v - dRef;
        end
        xn(j) = v;
        done(j) = true;
    end
end
% common-frame pairs (lines, load inductors): rotate by -dRef
c = cos(dRef);
s = sin(dRef);
for j = 1:numel(namesN)
    if done(j)
        continue
    end
    nm = namesN{j};
    if endsWith(nm, 'd')
        base = nm(1:end - 1);
        jq = find(strcmp(namesN, [base 'q']));
        vd = xo(strcmp(namesO, nm));
        vq = xo(strcmp(namesO, [base 'q']));
        if isempty(vd) || isempty(vq) || isempty(jq)
            error('map_state: no match for %s', nm);
        end
        xn(j) = c * vd + s * vq;
        xn(jq) = -s * vd + c * vq;
        done([j, jq]) = true;
    end
end
if ~all(done)
    error('map_state: unmatched states %s', strjoin(namesN(~done), ', '));
end
end

% =========================================================================
% helpers (as in run_review_sims / s03_limiter)
% =========================================================================
function m = sim_metrics(P, lay, xs, x0, cfun, T, maxStep, tEv, Pstep)
if nargin < 8
    tEv = 0;
    Pstep = [];
end
fb = P.base.fb;
iw = lay.iOmega;
m = struct('ok', false, 'peakDf', Inf, 'termDf', Inf, 'rocofTw', Inf, 'finalDf', NaN, 'settled', false, ...
           'fRipple', NaN, 'growth', Inf);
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
if any(~isfinite(x(:))) || t(end) < 0.999 * T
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
m.rocofTw = win_rocof(fb + df(w, :), P.gridCode.Tw);
fEnd = mean(df(late, :), 1);
m.finalDf = fEnd(1);
l2 = tg >= T - 2;
m.fRipple = max(max(df(l2, :)) - min(df(l2, :)));
m.settled = max(max(abs(df(late, :) - fEnd))) < max(0.02 * m.peakDf, 1e-3);
e = vecnorm(xg - xs', 2, 2);
m.growth = max(e(late)) / max(norm(x0 - xs), 1e-12);
if isempty(Pstep) && norm(x0 - xs) == 0
    m.growth = 0;
end
end

function v = steady_if(lay, x, Imax)
% largest steady |i_f| / Imax over the inverters
iI = lay.iVc - 2;
x = x(:);
a = sqrt(x(iI(1, :)) .^ 2 + x(iI(2, :)) .^ 2);
v = max(a(:) ./ Imax(:));
end

function y = sel(v, idx)
y = v(idx);
end

function r = win_rocof(f, Tw)
nw = max(1, round(Tw / 1e-3));
if size(f, 1) <= nw
    r = NaN;
    return
end
r = max(max(abs(f(1 + nw:end, :) - f(1:end - nw, :)) / Tw));
end

function t = first_hold(tg, cond, dur)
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

function w = fixed_storage_check(cert, nv, DV, Jpts)
S  = cert.S;
Si = diag(1 ./ diag(S));
c  = cert;
c.A0z  = Si * nv.Anet0 * S;
c.AqzV = cell(1, size(DV, 1));
for v = 1:size(DV, 1)
    c.AqzV{v} = cellfun(@(X) Si * X * S, net_Aq(nv, DV(v, :)), 'UniformOutput', false);
end
w = cert_check(c, Jpts);
end

function v = frozen_max(net, Jb, Aq)
nI = size(Jb, 1);
v  = -Inf;
for r = 0:5^nI - 1
    J = zeros(1, nI);
    q = r;
    for i = 1:nI
        J(i) = Jb(i, 1) + mod(q, 5) / 4 * (Jb(i, 2) - Jb(i, 1));
        q = floor(q / 5);
    end
    A = net.Anet0;
    for i = 1:nI
        A = A + Aq{i} / J(i);
    end
    v = max(v, max(real(eig(A))));
end
end

function rho = worst_triangle(net, Jb, J0, gam, cfg, Aq)
nI = size(Jb, 1);
sets = num2cell(1:nI);
if nI > 1
    sets{end + 1} = 1:nI;
end
ns  = cfg.attack.nSub;
tk  = ((1:ns)' - 0.5) / ns;
tri = 1 - 4 * abs(tk - 0.5);
rho = 0;
for s = 1:numel(sets)
    for f = logspace(log10(0.2), log10(30), cfg.attack.nFreqCrit)
        Jseq = repmat(J0, ns, 1);
        for i = sets{s}
            A = min(gam(i) / (4 * f), (Jb(i, 2) - Jb(i, 1)) / 2);
            Jseq(:, i) = mean(Jb(i, :)) + A * tri;
        end
        rho = max(rho, monodromy(net.Anet0, Aq, Jseq, 1 / (f * ns)));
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

function s = yn(b, a, c)
if b
    s = a;
else
    s = c;
end
end

function ensure_solvers(root)
if exist('sdpsettings', 'file') ~= 2
    f = dir(fullfile(root, '**', 'sdpsettings.m'));
    if ~isempty(f)
        p = genpath(fileparts(f(1).folder));
        parts = strsplit(p, pathsep);
        addpath(strjoin(parts(~contains(parts, [filesep '.git'])), pathsep));
    end
end
end
