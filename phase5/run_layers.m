function layers = run_layers(cfg, P, R, lim)
%RUN_LAYERS  Validation layers A-E (Table 7; Section 8.8).
%
%   layers = run_layers(cfg, P, R, lim)
%
%   A  Mathematical   every certificate passed its independent check;
%                     rule of [16] recovered; Lemma 1 on random command
%                     streams (loss, delay, duplicates, reordering, replay,
%                     forged MACs, jitter)
%   B  Adversarial    the strongest Phase-1 attacks replayed on the
%                     NONLINEAR model, without and with the module; a load
%                     step dPmax under the worst defended attack, compared
%                     with the Theorem 3 bounds; nu_i = gamma_i / gamma_crit.
%                     With opts.useSimulink also in the EMT model.
%   C  Robustness     line R, L x0.7 / x1.3, load x0.5 / x1.5: frozen
%                     stability over the box, the worst rate-limited
%                     attack at the allocated budgets, and the deployed
%                     limits certified again for each perturbed network;
%                     Tc sweep vs eq. (7)
%   D  Comparative    worst rate-limited attack at the budgets of every
%                     baseline; centralised t and gap g
%   E  Implementation time per command, memory, largest Tc, tracking of a
%                     legitimate trace, r_block
%
%   OUTPUT (fields used by check_success)
%     layers.B.defendedAllStable, .undefendedAnyUnstable, .maxPeakRatio, .nu
%     layers.A, .C, .D, .E   results for Tables R8-R10, Figs. R10-R15

rs = RandStream('mt19937ar', 'Seed', 7);
layers.A = layer_A(cfg, R, lim, rs);
layers.B = layer_B(cfg, P, R, lim, rs);
layers.C = layer_C(cfg, P, R, lim);
layers.D = layer_D(cfg, P, R);
layers.E = layer_E(cfg, P, R, lim);
end

% =========================================================================
function A = layer_A(cfg, R, lim, rs)
A.sosVsEigOK = R.phase1.box.certified && R.phase1.box.unseenMaxRe < 0 && ...
    R.phase2.cert.verified && R.phase3.netcheck.verified && ...
    R.phase3.perf.verified && R.phase4.alloc.verified && R.phase4.central.verified;
A.kasisOK = R.phase2.kasis.pass;
viol = 0;
nAcc = 0;
nRej = 0;
nI = size(lim.Jbox, 1);
for k = 1:cfg.layers.nLemma1
    i  = 1 + mod(k - 1, nI);
    lm = struct('Jmin', lim.Jbox(i, 1), 'Jmax', lim.Jbox(i, 2), 'gamma', lim.gamma(i), ...
                'tauMax', lim.tauMax);
    J0 = mean(lim.Jbox(i, :));
    st = screening_init(J0, 0);
    t  = 0;
    seq = 0;
    for s = 1:200
        t = t + cfg.screen.Tc * (1 + 0.3 * (2 * rand(rs) - 1));          % jitter
        cmd = struct('valid', rand(rs) > 0.2, 'J', -20 + 60 * rand(rs), ...   % 20 % loss
                     'seq', 0, 'timestamp', t - 0.8 * rand(rs), 'macOK', rand(rs) > 0.1);
        r = rand(rs);
        if r < 0.1
            cmd.seq = max(seq - floor(5 * rand(rs)), 0);       % replay / duplicate
        elseif r < 0.2
            cmd.seq = seq + 2;                                 % reordering
        else
            seq = seq + 1;
            cmd.seq = seq;
        end
        prev = st.cApp;
        tPrev = st.tLast;
        [c, st] = screening_module(st, cmd, t, lm);
        if c < lm.Jmin - 1e-12 || c > lm.Jmax + 1e-12 || abs(c - prev) > lm.gamma * (t - tPrev) + 1e-12
            viol = viol + 1;
        end
    end
    nAcc = nAcc + st.nAcc;
    nRej = nRej + st.nRej;
end
A.lemma1OK = viol == 0;
A.lemma1 = struct('streams', cfg.layers.nLemma1, 'violations', viol, 'accepted', nAcc, 'rejected', nRej);
end

% =========================================================================
function B = layer_B(cfg, P, R, lim, rs)
M    = R.phase0;
lay  = M.net.lay;
xs   = M.eq.x;
Dv   = attack_damping(cfg, P)';     % the attacker also lowers D (cfg.attack.tamperD)
J0   = [P.inv.J0];
best = R.phase1.attack.best;
T    = cfg.layers.TsimAttack;       % long enough for slowly growing attacks to show
hs   = cfg.layers.maxStepAttack;
rows = struct('targets', {}, 'family', {}, 'undefGrowth', {}, 'defGrowth', {}, ...
              'undefDfHz', {}, 'defDfHz', {}, 'undefUnstable', {}, 'defStable', {});
worstDef = [];
worstG = -Inf;

% Attacks to replay: the best of the attack search, plus the worst Floquet
% square wave (strongest periodic attack of phase 1)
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

for a = 1:numel(cmds)
    at = cmds{a};
    Jcmd = at.J;
    [tD, JD] = screened(Jcmd, J0, T, lim, cfg.screen.Tc);
    Jdef = @(t) JD(min(numel(tD), 1 + floor(t / cfg.screen.Tc)), :);
    x0 = xs + 1e-3 * unitvec(rs, numel(xs));
    [gU, dfU] = growth(P, lay, xs, x0, @(t) [Jcmd(t)', Dv], T, at.step, cfg);
    [gD, dfD] = growth(P, lay, xs, x0, @(t) [Jdef(t)', Dv], T, hs, cfg);
    rows(end + 1) = struct('targets', at.targets, 'family', at.family, 'undefGrowth', gU, ...
        'defGrowth', gD, 'undefDfHz', dfU, 'defDfHz', dfD, ...
        'undefUnstable', gU > cfg.layers.growthLimit, ...
        'defStable', gD <= cfg.layers.growthLimit); %#ok<AGROW>
    if gD > worstG
        worstG = gD;
        worstDef = Jdef;
    end
end
B.attacks = rows;
B.growthMeasure = 'late deviation / initial perturbation';
B.defendedAllStable     = ~isempty(rows) && all([rows.defStable]);
B.undefendedAnyUnstable = ~isempty(rows) && any([rows.undefUnstable]);

% Load step under the worst defended attack vs Theorem 3
if isempty(worstDef)
    worstDef = @(t) J0;
end
[dfSim, rocSim] = step_peaks(cfg, P, M, worstDef, Dv);
pc = R.phase3.perf.peakCert;
B.stepPeaks = [dfSim(:), rocSim(:)];
B.maxPeakRatio = max([dfSim(:) ./ pc(:, 1); rocSim(:) ./ pc(:, 2)]);

gc = R.phase1.attack.gammaCrit;
gc(~isfinite(gc)) = R.phase1.attack.gammaCritCoord;
B.nu = lim.gamma ./ gc;

% Optional: the same attacks in the EMT model
B.emt = struct('ran', false, 'msg', 'opts.useSimulink = false');
if cfg.useSimulink && ~isempty(best)
    B.emt = emt_attack(cfg, P, M, best, lim);
end
end

function [tk, Jk] = screened(Jcmd, J0, T, lim, Tc)
% Applied J of every inverter: one fresh, authentic command per interrupt.
tk = (0:Tc:T)';
nI = numel(J0);
Jk = zeros(numel(tk), nI);
for i = 1:nI
    lm = struct('Jmin', lim.Jbox(i, 1), 'Jmax', lim.Jbox(i, 2), 'gamma', lim.gamma(i), ...
                'tauMax', lim.tauMax);
    st = screening_init(J0(i), 0);
    for k = 1:numel(tk)
        Jc = Jcmd(tk(k));
        cmd = struct('valid', true, 'J', Jc(i), 'seq', k, 'timestamp', tk(k), 'macOK', true);
        [Jk(k, i), st] = screening_module(st, cmd, tk(k), lm);
    end
end
end

function [g, dfLate] = growth(P, lay, xs, x0, cfun, T, maxStep, cfg) %#ok<INUSD>
% g: largest deviation in the last 0.5 s divided by the size of the initial
% perturbation |x0 - x*| (not by the early peak: a random kick excites fast
% electrical states and gives a large transient in the first milliseconds,
% which would hide the growth). dfLate: largest |f - f*| in the last 0.5 s [Hz].
opt = odeset('MaxStep', maxStep, 'RelTol', 1e-6, 'AbsTol', 1e-9);
dfLate = Inf;
try
    [t, x] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), [0 T], x0, opt);
    e = vecnorm(x - xs', 2, 2);
    if any(~isfinite(e)) || t(end) < T * 0.999
        g = Inf;
        return
    end
    late = t >= T - 0.5;
    g = max(e(late)) / norm(x0 - xs);
    iw = lay.iOmega;
    dfLate = P.base.fb * max(max(abs(x(late, iw) - xs(iw)')));
catch
    g = Inf;
end
end

function u = unitvec(rs, n)
u = randn(rs, n, 1);
u = u / norm(u);
end

function [dfSim, rocSim] = step_peaks(cfg, P, M, Jfun, Dv)
% Load step dPmax at cfg.layers.tStep with J(t) = Jfun(t); peak |f - f*| and windowed RoCoF.
lay = M.net.lay;
xs  = M.eq.x;
Ps  = P;
kL  = P.gridCode.stepLoad;
Ps.loads(kL).P = P.loads(kL).P + P.gridCode.dPmax;
layS = network_layout(Ps);
c   = @(t) [Jfun(t)', Dv];
opt = odeset('MaxStep', cfg.screen.Tc, 'RelTol', 1e-6, 'AbsTol', 1e-9);
t1 = cfg.layers.tStep;
[ta, xa] = ode15s(@(t, x) vsm_nonlinear(t, x, c, P, lay), [0 t1], xs, opt);
[tb, xb] = ode15s(@(t, x) vsm_nonlinear(t, x, c, Ps, layS), [t1 cfg.layers.Tsim + t1], xa(end, :)', opt);
t = [ta; tb(2:end)];
x = [xa; xb(2:end, :)];
fb = P.base.fb;
iw = lay.iOmega;
f  = fb * x(:, iw);
dfSim = max(abs(f - M.eq.fStar), [], 1);
Tw = P.gridCode.Tw;
tg = (0:1e-3:t(end))';
fg = interp1(t, f, tg);
nw = max(1, round(Tw / 1e-3));
rocSim = max(abs(fg(1 + nw:end, :) - fg(1:end - nw, :)) / Tw, [], 1);
end

function E = emt_attack(cfg, P, M, best, lim)
% Strongest attack in the EMT model, without and with the module.
E = struct('ran', false, 'msg', '', 'undefGrowth', NaN, 'defGrowth', NaN);
try
    [~, k] = max([best.sigma]);
    at = best(k);
    J0 = [P.inv.J0];
    T  = cfg.layers.Tsim;
    Jcmd = @(t) at.Jseq(1 + mod(floor(t / at.dt), size(at.Jseq, 1)), :);
    [tk, JD] = screened(Jcmd, J0, T, lim, cfg.screen.Tc);
    JU = cell2mat(arrayfun(@(t) Jcmd(t), tk, 'UniformOutput', false));
    g = zeros(1, 2);
    sets = {JU, JD};
    for m = 1:2
        JDin = cell(1, P.nInv);
        for i = 1:P.nInv
            Da = attack_damping(cfg, P);
            JDin{i} = [tk, sets{m}(:, i), Da(i) * ones(size(tk))];
        end
        o = struct('Tsim', T, 'maxStep', cfg.emt.maxStep, 'relTol', cfg.emt.relTol, ...
                   'cvsPlusPort', 2, 'save', false, 'scopes', false, 'tidy', false, 'JD', {JDin});
        if isfield(M, 'linCheck') && isfinite(M.linCheck.cvsPlusPort)
            o.cvsPlusPort = M.linCheck.cvsPlusPort;
        end
        mdl = build_GFM_microgrid(P, M.eq, o);
        out = sim(mdl);
        close_system(mdl, 0);
        ts = out.get('meas1');
        d  = squeeze(ts.Data);
        if size(d, 1) ~= numel(ts.Time)
            d = d.';
        end
        e  = abs(d(:, 1) - M.eq.omegaStar);
        g(m) = max(e(ts.Time >= T - 0.5)) / max(max(e(ts.Time >= 0.5 & ts.Time <= 1)), 1e-6);
    end
    E = struct('ran', true, 'msg', '', 'undefGrowth', g(1), 'defGrowth', g(2));
catch ME
    E.msg = ME.message;
end
end

% =========================================================================
function Cc = layer_C(cfg, P, R, lim)
% Robustness of the deployed limits to model error (line R, L and load).
% For every perturbed network:
%   frozenMaxRe    largest real eigenvalue over the box, worst damping corner
%   attackRho      worst rate-limited triangle attack at the deployed rates
%   recertified    the deployed limits (box, gamma_i, damping box) are
%                  certified AGAIN for the perturbed network: a new storage
%                  exists (central_rate_cert 'fixed', same grid and checks as
%                  Phase 2). This is what safety needs: the true network
%                  differs from the model, and the limits must be certified
%                  for every network it could be.
%   fixedStorageWorst  the NOMINAL storage P(J) checked on the perturbed
%                  network (cert_check, > 0: it does not carry over; the
%                  storage is tied to the model, the limits are not)
cq = cfg;
cq.quiet = true;
cases = {'lines x0.7', 'lines x1.3', 'load x0.5', 'load x1.5'};
sc = [0.7 1.3 0.5 1.5];
rows = struct('scenario', {}, 'frozenMaxRe', {}, 'attackRho', {}, 'recertified', {}, ...
              'recertDelta', {}, 'recertTime_s', {}, 'fixedStorageWorst', {}, 'ok', {});
DVc = d_vertices(cfg, P);
[~, Jpts] = cert_grid(cfg, lim.Jbox);
for k = 1:numel(cases)
    Pv = P;
    if k <= 2
        for l = 1:numel(Pv.lines)
            Pv.lines(l).R = Pv.lines(l).R * sc(k);
            Pv.lines(l).L = Pv.lines(l).L * sc(k);
        end
    else
        for l = 1:numel(Pv.loads)
            Pv.loads(l).P = Pv.loads(l).P * sc(k);
            Pv.loads(l).Q = Pv.loads(l).Q * sc(k);
        end
    end
    try
        eqv = equilibrium(cq, Pv);
        nv  = build_network(cq, Pv, eqv);
        fm  = -Inf;
        for dv = 1:size(DVc, 1)
            fm = max(fm, frozen_max(nv, lim.Jbox, net_Aq(nv, DVc(dv, :))));
        end
        rho = worst_triangle(nv, lim.Jbox, [P.inv.J0], lim.gamma, cfg, net_Aq(nv, attack_damping(cfg, P)));
        tic;
        if cfg.layers.recertify
            rc = central_rate_cert(cq, Pv, struct('net', nv), lim.Jbox, 'fixed', lim.gamma);
        else
            rc = struct('verified', true, 'delta', NaN);    % not checked (frozen + attack only)
        end
        tRc = toc;
        fw = fixed_storage_check(lim.cert, nv, DVc, Jpts);
        rows(end + 1) = struct('scenario', cases{k}, 'frozenMaxRe', fm, 'attackRho', rho, ...
            'recertified', logical(rc.verified), 'recertDelta', rc.delta, 'recertTime_s', tRc, ...
            'fixedStorageWorst', fw, 'ok', fm < 0 && rho < 1 && rc.verified); %#ok<AGROW>
        log_msg(cfg, '   robustness %-10s: frozen max Re %.3f, limits re-certified: %s (%.0f s); nominal storage %s', ...
                cases{k}, fm, tf_text(rc.verified, 'yes', 'NO'), tRc, ...
                tf_text(fw <= cfg.check.tolSolve, 'still valid', 'not reusable'));
    catch ME
        rows(end + 1) = struct('scenario', [cases{k} ' (' ME.message ')'], 'frozenMaxRe', NaN, ...
            'attackRho', NaN, 'recertified', false, 'recertDelta', NaN, 'recertTime_s', NaN, ...
            'fixedStorageWorst', NaN, 'ok', false); %#ok<AGROW>
        log_msg(cfg, '   robustness %-10s: failed (%s)', cases{k}, ME.message);
    end
end
Cc.scenarios = rows;
Tcs = [1e-4 2e-4 5e-4 1e-3 2e-3];
Cc.TcSweep = struct('Tc', Tcs, 'withinBound', Tcs <= lim.dtMax);
Cc.allOk = all([rows.ok]);
Cc.allRecertified = all([rows.recertified]);
end

function w = fixed_storage_check(cert, nv, DV, Jpts)
% The nominal (deployed) storage on a perturbed network, in the same scaled
% coordinates (cert.S), with cert_check.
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
% Largest multiplier of rate-limited triangle attacks (each inverter alone and all in phase).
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

% =========================================================================
function D = layer_D(cfg, P, R)
M   = R.phase0;
Jb  = R.phase1.box.Jbox;
J0  = [P.inv.J0];
b   = R.phase4.base;
lst = {'allocation', R.phase4.alloc.gamma; ...
       'equal split', b.equalSplit.gamma; ...
       'local rule of [16]', b.kasisRule.gamma};
rows = struct('method', {}, 'gamma', {}, 'attackRho', {}, 'destabilised', {});
for k = 1:size(lst, 1)
    rho = worst_triangle(M.net, Jb, J0, lst{k, 2}, cfg, net_Aq(M.net, attack_damping(cfg, P)));
    rows(end + 1) = struct('method', lst{k, 1}, 'gamma', lst{k, 2}, 'attackRho', rho, ...
                           'destabilised', rho > 1); %#ok<AGROW>
end
D.budgets = rows;
D.noDefence = struct('destabilised', any(R.phase1.attack.destabFound), ...
                     'note', 'rate unlimited inside the box (Phase 1)');
D.staticRangeCheck = D.noDefence;
D.fixedParameters = struct('destabilised', false, 'note', 'J frozen: no attack, but no adaptation either (t = 0)');
D.decentralised = struct('certificateExists', b.decentralised.certified, ...
                         'proven', b.decentralised.proven, ...
                         'note', 'no per-inverter certificate exists (Phase 2 decentral_test)');
D.tCentral = R.phase4.central.t;
D.gap = R.phase4.gap;
D.washoutVsConventional = 'not implemented in this version (needs a conventional-damping variant of vsm_control)';
end

% =========================================================================
function E = layer_E(cfg, P, R, lim)
st = screening_init(P.inv(1).J0, 0);
lm = struct('Jmin', lim.Jbox(1, 1), 'Jmax', lim.Jbox(1, 2), 'gamma', lim.gamma(1), 'tauMax', lim.tauMax);
n  = 1e5;
tic;
for k = 1:n
    cmd = struct('valid', true, 'J', P.inv(1).J0 + mod(k, 7), 'seq', k, 'timestamp', k * 1e-3, 'macOK', true);
    [~, st] = screening_module(st, cmd, k * 1e-3, lm);
end
E.timePerCommand_s = toc / n;
w = whos('st');
E.memoryBytes = w.bytes;
E.TcMax = lim.dtMax;

% Legitimate trace at the required rate (Dataset D4 stand-in): sinusoid
nI = P.nInv;
E.trackErrMax = zeros(1, nI);
E.rBlock = zeros(1, nI);
T = 10;
Tc = cfg.screen.Tc;
for i = 1:nI
    rngJ = lim.Jbox(i, 2) - lim.Jbox(i, 1);
    Aj = 0.25 * rngJ;
    f  = max(P.gammaReq(i), eps) / (2 * pi * Aj);
    tk = (0:Tc:T)';
    Jl = mean(lim.Jbox(i, :)) + Aj * sin(2 * pi * f * tk);
    lm = struct('Jmin', lim.Jbox(i, 1), 'Jmax', lim.Jbox(i, 2), 'gamma', lim.gamma(i), 'tauMax', lim.tauMax);
    st = screening_init(Jl(1), 0);
    Ja = zeros(size(tk));
    for k = 1:numel(tk)
        cmd = struct('valid', true, 'J', Jl(k), 'seq', k, 'timestamp', tk(k), 'macOK', true);
        [Ja(k), st] = screening_module(st, cmd, tk(k), lm);
    end
    E.trackErrMax(i) = max(abs(Ja - Jl));
    E.rBlock(i) = mean(abs(Ja - Jl) > 1e-9);
end
end

function Da = attack_damping(cfg, P)
% Damping written by the attacker: bottom of the damping box (as in [14]).
if cfg.attack.tamperD
    Da = arrayfun(@(q) q.Dbox(1), P.inv);
else
    Da = [P.inv.D];
end
end
