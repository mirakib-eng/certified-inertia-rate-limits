function RV = run_review_sims(caseName, tests)
%RUN_REVIEW_SIMS  Extra simulations asked for in the technical review
%   (Dec 2026). The saved phase results are only READ, never changed.
%
%   RV = run_review_sims('2inv')                         all tests
%   RV = run_review_sims('cigreLV4', {'S05', 'S09'})     some tests
%
%   TESTS
%     M    peak / terminal / RMS / settling metrics of every Phase 5 attack
%          (same initial perturbation and the same windows for all runs;
%          review item 2.4)
%     S05  delay sensitivity: Td = 0.05 ... 0.25 ms with a first-order
%          Pade, a second-order Pade, and a cascade of 4 and of 8
%          second-order sections of Td/m (the 8-section cascade is used as
%          the near-exact delay; 4 vs 8 shows convergence). Frozen
%          stability over the J box at nominal and lowered D, least damped
%          fast mode, worst rate-limited attack at the deployed gamma.
%     S09  simultaneous line and load change (4 corners): frozen
%          stability, worst rate-limited attack, nominal storage re-used?,
%          deployed limits re-certified?
%     S13  rate sweep 0.1 ... 30 s/s (all inverters): worst rate-limited
%          triangle attack (Floquet), coordinated attacks through the
%          module (nonlinear model), and a legitimate J change + 0.1 pu
%          load step (peak df, RoCoF, settling, J tracking)
%     S12  complete settling of the legitimate run (part of S13 at the
%          deployed gamma, and the switching EMT: run tools/run_review_emt)
%     S14  screening execution time: per-command time distribution and
%          operation count of screening_module
%
%   OUTPUT  results/<case>/review.mat (struct RV, saved after every test)
%           results/<case>/logs/review_<date>.txt

if nargin < 1 || isempty(caseName)
    caseName = '2inv';
end
if nargin < 2 || isempty(tests)
    tests = {'S14', 'M', 'S05', 'S09', 'S13'};
end
if ischar(tests)
    tests = {tests};
end

root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', ...
       'simulink', 'tests', 'utils', 'ext', 'paper', 'tools'};
addpath(root);
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
P   = feval(['params_' caseName]);
R   = struct();
for k = 0:5
    R.(sprintf('phase%d', k)) = load_phase(cfg, k);
end
ensure_solvers();
lim = R.phase5.limits;
lim.dtMax = R.phase5.dtBound.dtMax;

fOut = fullfile(cfg.resultsDir, 'review.mat');
if exist(fOut, 'file')
    tmp = load(fOut, 'RV');
    RV = tmp.RV;
else
    RV = struct('caseName', caseName);
end
logFile = fullfile(cfg.logDir, ['review_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '.txt']);
diary(logFile);
cleanup = onCleanup(@() diary('off'));
log_msg(cfg, 'Review simulations | case %s | tests %s', caseName, strjoin(tests, ', '));
log_msg(cfg, 'Deployed: gamma %s s/s, J box %s s, Tc %.3g ms, dtMax %.3g ms', mat2str(lim.gamma, 3), ...
        mat2str(lim.Jbox(1, :), 3), 1e3 * cfg.screen.Tc, 1e3 * lim.dtMax);

for k = 1:numel(tests)
    t0 = tic;
    log_msg(cfg, '\n=== %s ===', tests{k});
    try
        switch upper(tests{k})
            case 'M'
                RV.M = test_metrics(cfg, P, R, lim);
            case 'S05'
                RV.S05 = test_delay(cfg, P, R, lim);
            case 'S09'
                RV.S09 = test_line_load(cfg, P, R, lim);
            case {'S13', 'S12'}
                RV.S13 = test_rate_sweep(cfg, P, R, lim);
            case 'S14'
                RV.S14 = test_exec_time(cfg, P, lim);
            otherwise
                error('unknown test %s', tests{k});
        end
        RV.([upper(tests{k}) '_time_s']) = toc(t0);
        log_msg(cfg, '%s done in %.1f min', tests{k}, toc(t0) / 60);
    catch ME
        RV.([upper(tests{k}) '_error']) = getReport(ME, 'extended', 'hyperlinks', 'off');
        log_msg(cfg, '%s FAILED: %s', tests{k}, ME.message);
    end
    RV.date = char(datetime('now'));
    save(fOut, 'RV');
end
log_msg(cfg, '\nSaved %s', fOut);
end

% =========================================================================
% M: metrics of the Phase 5 attacks (review 2.4)
% =========================================================================
function Mo = test_metrics(cfg, P, R, lim)
M   = R.phase0;
lay = M.net.lay;
xs  = M.eq.x;
Da  = attack_damping(cfg, P);
J0  = [P.inv.J0];
T   = cfg.layers.TsimAttack;
hs  = cfg.layers.maxStepAttack;
cmds = attack_cmds(cfg, P, R, hs);
rs  = RandStream('mt19937ar', 'Seed', 11);
x0  = xs + 1e-3 * unitvec(rs, numel(xs));     % the same kick for every run
rows = [];
for a = 1:numel(cmds)
    at = cmds{a};
    [tD, JD] = screened(at.J, J0, T, lim.Jbox, lim.gamma, lim.tauMax, cfg.screen.Tc);
    Jdef = @(t) JD(min(numel(tD), 1 + floor(t / cfg.screen.Tc)), :);
    mU = sim_metrics(P, lay, xs, x0, @(t) [at.J(t)', Da'], T, at.step, 0, []);
    mD = sim_metrics(P, lay, xs, x0, @(t) [Jdef(t)', Da'], T, hs, 0, []);
    r = struct('targets', mat2str(at.targets), 'family', at.family, 'undef', mU, 'def', mD);
    rows = [rows, r]; %#ok<AGROW>
    log_msg(cfg, ['   %-8s %-18s WITHOUT: peak %.3g Hz, terminal %.3g Hz, RMS %.3g Hz, RoCoF %.3g Hz/s, ' ...
                  'peak |i_f| %.3g pu (after 0.2 s %.3g), growth %.3g | WITH: peak %.3g Hz, terminal %.2g Hz, RMS %.3g Hz, ' ...
                  'RoCoF %.3g Hz/s, settling %.2f s, peak |i_f| %.3g pu (after 0.2 s %.3g; steady %.3g), growth %.2g'], ...
            r.targets, at.family, mU.peakDf, mU.termDf, mU.rmsDf, mU.rocofTw, mU.peakIf, mU.peakIfAfter02, mU.growth, ...
            mD.peakDf, mD.termDf, mD.rmsDf, mD.rocofTw, mD.settling, mD.peakIf, mD.peakIfAfter02, mD.steadyIf, mD.growth);
end
Mo.rows = rows;
Mo.note = ['Same initial perturbation (|x0-x*| = 1e-3, seed 11) for every run; ' ...
           'peak/RMS over the whole run, terminal = last 0.5 s, RoCoF over Tw and 100 ms windows, ' ...
           'settling = band max(2 % of peak, 1 mHz) around the final value'];
end

% =========================================================================
% S05: delay sensitivity
% =========================================================================
function S = test_delay(cfg, P, R, lim)
cq = cfg;
cq.quiet = true;
cq.check.nProp1 = 0;
Tds = [0.05 0.10 0.15 0.20 0.25] * 1e-3;
models = {1, 'Pade 1'; 2, 'Pade 2'; -4, 'cascade 4 x Pade 2'; -8, 'cascade 8 x Pade 2 (near-exact)'};
Dn = [P.inv.D];
Da = attack_damping(cfg, P);
J0 = [P.inv.J0];
rows = struct('model', {}, 'Td_ms', {}, 'nStates', {}, 'frozenMaxReNomD', {}, ...
              'frozenMaxReLowD', {}, 'fastZetaMin', {}, 'fastModeHz', {}, 'attackRho', {}, 'msg', {});
for m = 1:size(models, 1)
    for d = 1:numel(Tds)
        Pv = P;
        for i = 1:P.nInv
            Pv.inv(i).Td = Tds(d);
            Pv.inv(i).padeOrder = models{m, 1};
        end
        r = struct('model', models{m, 2}, 'Td_ms', 1e3 * Tds(d), 'nStates', NaN, 'frozenMaxReNomD', NaN, ...
                   'frozenMaxReLowD', NaN, 'fastZetaMin', NaN, 'fastModeHz', NaN, 'attackRho', NaN, 'msg', '');
        try
            eqv = equilibrium(cq, Pv);
            nv  = net_light(Pv, eqv);
            r.nStates = size(nv.Anet0, 1);
            r.frozenMaxReNomD = frozen_max(nv, lim.Jbox, net_Aq(nv, Dn));
            r.frozenMaxReLowD = frozen_max(nv, lim.Jbox, net_Aq(nv, Da));
            A = nv.Anet0;
            Aq = net_Aq(nv, Dn);
            for i = 1:P.nInv
                A = A + Aq{i} / J0(i);
            end
            ev = eig(A);
            % current/voltage-loop modes; poles above 5 kHz belong to the
            % delay approximation itself and are left out
            fast = abs(ev) > 2 * pi * 200 & abs(ev) < 2 * pi * 5000;
            z = -real(ev(fast)) ./ abs(ev(fast));
            [r.fastZetaMin, kz] = min(z);
            evf = ev(fast);
            r.fastModeHz = abs(imag(evf(kz))) / (2 * pi);
            if r.frozenMaxReLowD < 0
                r.attackRho = worst_triangle(nv, lim.Jbox, J0, lim.gamma, cfg, net_Aq(nv, Da));
            end
        catch ME
            r.msg = ME.message;
        end
        rows(end + 1) = r; %#ok<AGROW>
        log_msg(cfg, ['   %-32s Td %.2f ms (%d states): frozen max Re %.3f (nominal D) / %.3f (lowered D) 1/s, ' ...
                      'least damped fast mode zeta %.3f at %.0f Hz, attack rho %.3f %s'], r.model, r.Td_ms, ...
                r.nStates, r.frozenMaxReNomD, r.frozenMaxReLowD, r.fastZetaMin, r.fastModeHz, r.attackRho, r.msg);
    end
end
S.rows = rows;
S.note = ['Linearised model; frozen stability on a 5-point-per-inverter J grid; ' ...
          'fast modes = 2*pi*200 < |lambda| < 2*pi*5000 rad/s at nominal J and D; attack rho = worst ' ...
          'rate-limited triangle attack at the deployed gamma with D lowered (only if frozen-stable)'];
end

% =========================================================================
% S09: simultaneous line and load change
% =========================================================================
function S = test_line_load(cfg, P, R, lim)
cq = cfg;
cq.quiet = true;
corners = [0.7 0.5; 0.7 1.5; 1.3 0.5; 1.3 1.5];
DVc = d_vertices(cfg, P);
[~, Jpts] = cert_grid(cfg, lim.Jbox);
rows = struct('lines', {}, 'loads', {}, 'frozenMaxRe', {}, 'attackRho', {}, 'fixedStorageWorst', {}, ...
              'recertified', {}, 'recertDelta', {}, 'recertTime_s', {}, 'ok', {}, 'msg', {});
for k = 1:size(corners, 1)
    Pv = P;
    for l = 1:numel(Pv.lines)
        Pv.lines(l).R = Pv.lines(l).R * corners(k, 1);
        Pv.lines(l).L = Pv.lines(l).L * corners(k, 1);
    end
    for l = 1:numel(Pv.loads)
        Pv.loads(l).P = Pv.loads(l).P * corners(k, 2);
        Pv.loads(l).Q = Pv.loads(l).Q * corners(k, 2);
    end
    r = struct('lines', corners(k, 1), 'loads', corners(k, 2), 'frozenMaxRe', NaN, 'attackRho', NaN, ...
               'fixedStorageWorst', NaN, 'recertified', false, 'recertDelta', NaN, 'recertTime_s', NaN, ...
               'ok', false, 'msg', '');
    try
        eqv = equilibrium(cq, Pv);
        nv  = build_network(cq, Pv, eqv);
        fm  = -Inf;
        for dv = 1:size(DVc, 1)
            fm = max(fm, frozen_max(nv, lim.Jbox, net_Aq(nv, DVc(dv, :))));
        end
        r.frozenMaxRe = fm;
        r.attackRho = worst_triangle(nv, lim.Jbox, [P.inv.J0], lim.gamma, cfg, net_Aq(nv, attack_damping(cfg, P)));
        r.fixedStorageWorst = fixed_storage_check(lim.cert, nv, DVc, Jpts);
        tic;
        rc = central_rate_cert(cq, Pv, struct('net', nv), lim.Jbox, 'fixed', lim.gamma);
        r.recertTime_s = toc;
        r.recertified = logical(rc.verified);
        r.recertDelta = rc.delta;
        r.ok = fm < 0 && r.attackRho < 1 && r.recertified;
    catch ME
        r.msg = ME.message;
    end
    rows(end + 1) = r; %#ok<AGROW>
    log_msg(cfg, ['   lines x%.1f + loads x%.1f: frozen max Re %.3f 1/s, attack rho %.3f, nominal storage %s ' ...
                  '(worst %.3g), limits re-certified: %s (%.0f s) %s'], r.lines, r.loads, r.frozenMaxRe, ...
            r.attackRho, tf_text(r.fixedStorageWorst <= cfg.check.tolSolve, 'still valid', 'not reusable'), ...
            r.fixedStorageWorst, tf_text(r.recertified, 'yes', 'NO'), r.recertTime_s, r.msg);
end
S.rows = rows;
end

% =========================================================================
% S13 (+ S12): rate sweep
% =========================================================================
function S = test_rate_sweep(cfg, P, R, lim)
M   = R.phase0;
lay = M.net.lay;
xs  = M.eq.x;
nI  = P.nInv;
Da  = attack_damping(cfg, P);
Dn  = [P.inv.D];
J0  = [P.inv.J0];
hs  = cfg.layers.maxStepAttack;
Tc  = cfg.screen.Tc;
rates = [0.1 0.5 1 2 5 10 20 30 60 100];   % review asks 0.1-30; 60 and 100 pass the destabilising rate
tCert = R.phase4.central.t * P.gammaReq(1);   % per-inverter rate [s/s] (t is in units of gammaReq)
cmds = attack_cmds(cfg, P, R, hs);
coord = cellfun(@(c) numel(c.targets) == nI, cmds);
cmds = cmds(coord);
rs  = RandStream('mt19937ar', 'Seed', 11);
x0  = xs + 1e-3 * unitvec(rs, numel(xs));
Ta  = cfg.layers.TsimAttack;
dJ  = 1;                       % legitimate J change [s]
dPl = 0.1;                     % legitimate load step [pu]
tEv = 1;                       % J command and load step at t = 1 s
rows = struct('gamma', {}, 'stabilityCertified', {}, 'triangleRho', {}, 'attackFamily', {}, ...
              'attackStable', {}, 'attackPeakDf', {}, 'attackRocof', {}, 'attackSettling', {}, ...
              'attackTermDf', {}, 'legitPeakDf', {}, 'legitRocofTw', {}, 'legitRocof100', {}, ...
              'legitSettling', {}, 'legitSettled', {}, 'legitFinalDf', {}, 'Jreach_s', {}, ...
              'JtrackIAE', {}, 'legitStable', {});
for g = rates
    gam = g * ones(1, nI);
    r = struct('gamma', g, 'stabilityCertified', g <= tCert + 1e-9, 'triangleRho', NaN, ...
               'attackFamily', '', 'attackStable', true, 'attackPeakDf', 0, 'attackRocof', 0, ...
               'attackSettling', 0, 'attackTermDf', 0, 'legitPeakDf', NaN, 'legitRocofTw', NaN, ...
               'legitRocof100', NaN, 'legitSettling', NaN, 'legitSettled', false, 'legitFinalDf', NaN, ...
               'Jreach_s', NaN, 'JtrackIAE', NaN, 'legitStable', false);
    r.triangleRho = worst_triangle(M.net, lim.Jbox, J0, gam, cfg, net_Aq(M.net, Da));
    % coordinated attacks through a module with this rate limit (worst of them)
    fam = {};
    for a = 1:numel(cmds)
        at = cmds{a};
        [tD, JD] = screened(at.J, J0, Ta, lim.Jbox, gam, lim.tauMax, Tc);
        Jdef = @(t) JD(min(numel(tD), 1 + floor(t / Tc)), :);
        mD = sim_metrics(P, lay, xs, x0, @(t) [Jdef(t)', Da'], Ta, hs, 0, []);
        fam{end + 1} = at.family; %#ok<AGROW>
        st = mD.growth <= cfg.layers.growthLimit;
        r.attackStable = r.attackStable && st;
        if mD.peakDf >= r.attackPeakDf
            r.attackFamily = at.family;
        end
        r.attackPeakDf   = max(r.attackPeakDf, mD.peakDf);
        r.attackRocof    = max(r.attackRocof, mD.rocofTw);
        r.attackSettling = max(r.attackSettling, mD.settling);
        r.attackTermDf   = max(r.attackTermDf, mD.termDf);
    end
    % legitimate: all inverters J0 -> J0 + dJ at tEv, 0.1 pu load step at tEv
    Tl = tEv + dJ / g + 8;
    Jcmd = @(t) J0 + (t >= tEv) * dJ;
    [tL, JL] = screened(Jcmd, J0, Tl, lim.Jbox, gam, lim.tauMax, Tc);
    Jtgt = J0 + dJ;
    reach = find(all(abs(JL - Jtgt) < 1e-9, 2) & tL >= tEv, 1);
    if ~isempty(reach)
        r.Jreach_s = tL(reach) - tEv;
    end
    Jc = cell2mat(arrayfun(@(t) Jcmd(t), tL, 'UniformOutput', false));
    r.JtrackIAE = Tc * sum(mean(abs(Jc - JL), 2));
    Jleg = @(t) lin_hold(JL, t, Tc);                % piecewise-linear between module updates
    Ps = P;
    kL = P.gridCode.stepLoad;
    Ps.loads(kL).P = P.loads(kL).P + dPl;
    mL = sim_metrics(P, lay, xs, xs, @(t) [Jleg(t)', Dn'], Tl, 2e-3, tEv, Ps);
    r.legitPeakDf   = mL.peakDf;
    r.legitRocofTw  = mL.rocofTw;
    r.legitRocof100 = mL.rocof100;
    r.legitSettling = mL.settling;
    r.legitSettled  = mL.settled;
    r.legitFinalDf  = mL.finalDf;
    r.legitStable   = mL.ok && mL.settled;
    rows(end + 1) = r; %#ok<AGROW>
    log_msg(cfg, ['   gamma %5.1f s/s (stability certified: %s): triangle rho %.3f | attacks (%s): %s, ' ...
                  'peak %.3g Hz, RoCoF %.3g Hz/s, settling %.2f s | legit: peak %.3f Hz, RoCoF %.3f Hz/s ' ...
                  '(%.3f over 100 ms), final %.4f Hz, settling %.2f s (%s), J reached in %.2f s, IAE %.3g s^2'], ...
            g, tf_text(r.stabilityCertified, 'yes', 'no'), r.triangleRho, strjoin(fam, ', '), ...
            tf_text(r.attackStable, 'stable', 'UNSTABLE'), r.attackPeakDf, r.attackRocof, r.attackSettling, ...
            r.legitPeakDf, r.legitRocofTw, r.legitRocof100, r.legitFinalDf, r.legitSettling, ...
            tf_text(r.legitSettled, 'settled', 'NOT settled'), r.Jreach_s, r.JtrackIAE);
end
S.rows = rows;
S.tCert = tCert;
S.deployedGamma = lim.gamma;
S.legit = struct('dJ', dJ, 'dPload', dPl, 'tEvent', tEv, 'D', 'nominal');
S.attack = struct('D', 'lowered (attacker)', 'T', Ta, 'families', {cellfun(@(c) c.family, cmds, 'UniformOutput', false)});
S.droopPredictedHz = -P.base.fb * dPl / sum([P.inv.K]);
end

% =========================================================================
% S14: execution time of the screening module
% =========================================================================
function S = test_exec_time(cfg, P, lim)
lm = struct('Jmin', lim.Jbox(1, 1), 'Jmax', lim.Jbox(1, 2), 'gamma', lim.gamma(1), 'tauMax', lim.tauMax);
n  = 2e5;
Tc = cfg.screen.Tc;
cases = {'accepted, inside the box', 'rate-limited', 'clamped to the box', 'rejected (MAC/sequence)'};
S.cases = cases;
S.median_us = zeros(1, 4);
S.p99_us = zeros(1, 4);
S.max_us = zeros(1, 4);
for c = 1:4
    st = screening_init(P.inv(1).J0, 0);
    tt = zeros(n, 1);
    for k = 1:n
        t = k * Tc;
        switch c
            case 1
                Jc = st.cApp + 0.5 * lm.gamma * Tc * (2 * mod(k, 2) - 1);
                cmd = struct('valid', true, 'J', Jc, 'seq', k, 'timestamp', t, 'macOK', true);
            case 2
                cmd = struct('valid', true, 'J', lm.Jmin + mod(k, 2) * (lm.Jmax - lm.Jmin), ...
                             'seq', k, 'timestamp', t, 'macOK', true);
            case 3
                cmd = struct('valid', true, 'J', 100, 'seq', k, 'timestamp', t, 'macOK', true);
            otherwise
                cmd = struct('valid', true, 'J', 3, 'seq', k, 'timestamp', t, 'macOK', false);
        end
        t1 = tic;
        [~, st] = screening_module(st, cmd, t, lm);
        tt(k) = toc(t1);
    end
    tt = tt(1001:end) * 1e6;          % skip warm-up
    S.median_us(c) = median(tt);
    S.p99_us(c) = prctile_simple(tt, 99);
    S.max_us(c) = max(tt);
    log_msg(cfg, '   %-26s median %.2f us, 99th percentile %.2f us, max %.1f us (MATLAB, per command)', ...
            cases{c}, S.median_us(c), S.p99_us(c), S.max_us(c));
end
S.budget_us = 1e6 * Tc;
S.cpu = getenv('PROCESSOR_IDENTIFIER');
src = fileread(which('screening_module'));
S.sourceLines = numel(regexp(src, '\n', 'match'));
S.note = ['MATLAB interpreter timing on the PC (tic/toc per call, includes call overhead); ' ...
          'an embedded C version needs a few comparisons, one multiply-add and one clamp per command'];
log_msg(cfg, '   budget per command: %.0f us (Tc); CPU: %s', S.budget_us, S.cpu);
end

function ensure_solvers()
% YALMIP and MOSEK on the path (needed by the re-certification in S09).
home = getenv('USERPROFILE');
root = fileparts(fileparts(mfilename('fullpath')));
if exist('sdpsettings', 'file') ~= 2
    f = dir(fullfile(root, '**', 'sdpsettings.m'));       % YALMIP-master in the project folder
    if ~isempty(f)
        yroot = fileparts(f(1).folder);
        p = genpath(yroot);
        parts = strsplit(p, pathsep);
        parts = parts(~contains(parts, [filesep '.git']));
        addpath(strjoin(parts, pathsep));
        fprintf('YALMIP added from %s\n', yroot);
    end
end
if exist('sdpsettings', 'file') ~= 2
    bases = {fileparts(fileparts(mfilename('fullpath'))), userpath, fullfile(home, 'Documents', 'MATLAB'), fullfile(home, 'Documents'), ...
             fullfile(home, 'Downloads'), fullfile(home, 'Desktop'), home, 'D:\', 'C:\'};
    found = '';
    for b = 1:numel(bases)
        if isempty(bases{b}) || ~exist(bases{b}, 'dir')
            continue
        end
        for lev = 1:3
            pat = [repmat('*\', 1, lev) 'sdpsettings.m'];
            f = dir(fullfile(bases{b}, pat));
            if ~isempty(f)
                found = fileparts(f(1).folder);      % YALMIP root (sdpsettings is in extras)
                break
            end
        end
        if ~isempty(found)
            break
        end
    end
    if ~isempty(found)
        p = genpath(found);
        parts = strsplit(p, pathsep);
        parts = parts(~contains(parts, [filesep '.git']));
        addpath(strjoin(parts, pathsep));
        fprintf('YALMIP added from %s\n', found);
    else
        fprintf('YALMIP NOT found: S09 re-certification will fail\n');
    end
end
if exist('mosekopt', 'file') ~= 3
    f = dir(fullfile(home, 'mosek', '**', 'mosekopt.mexw64'));
    if ~isempty(f)
        addpath(f(end).folder);
        fprintf('MOSEK added from %s\n', f(end).folder);
    else
        fprintf('MOSEK NOT found\n');
    end
end
end

function p = prctile_simple(x, q)
x = sort(x(:));
p = x(max(1, min(numel(x), ceil(q / 100 * numel(x)))));
end

% =========================================================================
% helpers
% =========================================================================
function m = sim_metrics(P, lay, xs, x0, cfun, T, maxStep, tEv, Pstep)
% Simulate the nonlinear model and return frequency / current metrics.
% With Pstep (a parameter set with a larger load) the load steps at tEv.
fb = P.base.fb;
iw = lay.iOmega;
iI = lay.iVc - 2;               % i_f (d,q) of every inverter
m = struct('ok', false, 'peakDf', Inf, 'termDf', Inf, 'rmsDf', Inf, 'rocofTw', Inf, 'rocof100', Inf, ...
           'settling', NaN, 'settled', false, 'finalDf', NaN, 'peakIf', Inf, 'peakIfAfter02', Inf, ...
           'steadyIf', NaN, 'growth', Inf);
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
    m.growth = Inf;
    return
end
m.ok = true;
df = fb * (x(:, iw) - xs(iw)');               % Hz, one column per inverter
w  = t >= tEv;
dfa = max(abs(df), [], 2);
m.peakDf = max(dfa(w));
late = t >= T - 0.5;
m.termDf = max(dfa(late));
tg = (tEv:1e-3:T)';
dg = interp1(t, df, tg);
m.rmsDf = sqrt(mean(max(abs(dg), [], 2) .^ 2));
f  = fb + dg;
m.rocofTw  = win_rocof(f, P.gridCode.Tw);
m.rocof100 = win_rocof(f, 0.1);
fEnd = mean(dg(tg >= T - 0.5, :), 1);
m.finalDf = fEnd(1);
band = max(0.02 * m.peakDf, 1e-3);
out = any(abs(dg - fEnd) > band, 2);
if any(out)
    tl = tg(find(out, 1, 'last'));
else
    tl = tEv;
end
m.settling = tl - tEv;
m.settled = tl < T - 0.5;
ifm = sqrt(x(:, iI(1, :)) .^ 2 + x(:, iI(2, :)) .^ 2);
m.peakIf = max(max(ifm(w, :)));
% after the first 0.2 s: the random initial kick (all states, 1e-3) gives a
% short current spike that is not caused by the attack
w2 = t >= tEv + 0.2;
m.peakIfAfter02 = max(max(ifm(w2, :)));
m.steadyIf = max(sqrt(xs(iI(1, :)) .^ 2 + xs(iI(2, :)) .^ 2));
e = vecnorm(x - xs', 2, 2);
n0 = norm(x0 - xs);
if n0 > 0
    m.growth = max(e(late)) / n0;
else
    m.growth = 0;
end
end

function J = lin_hold(JL, t, Tc)
% J between module updates k and k+1 (row vector), linear in time
n = size(JL, 1);
u = t / Tc;
k = min(n - 1, max(0, floor(u)));
a = min(1, u - k);
J = (1 - a) * JL(k + 1, :) + a * JL(min(n, k + 2), :);
end

function r = win_rocof(f, Tw)
nw = max(1, round(Tw / 1e-3));
if size(f, 1) <= nw
    r = NaN;
    return
end
r = max(max(abs(f(1 + nw:end, :) - f(1:end - nw, :)) / Tw));
end

function cmds = attack_cmds(cfg, P, R, hs)
% The Phase 5 attack set: best of the attack search + worst Floquet square wave.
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
% Applied J of every inverter: one fresh, authentic command per interrupt.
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

function net = net_light(P, eq)
% A(J, D) of the network only (no port models): enough for eigenvalues and
% Floquet multipliers, and works for every delay model.
lay = network_layout(P);
x0  = eq.x(:);
c0  = eq.c0;
nI  = P.nInv;
cZ  = c0;
cZ(:, 1) = Inf;
net.Anet0 = network_jacobian(P, lay, x0, cZ);
net.Anetq = cell(1, nI);
net.Anetd = cell(1, nI);
net.Dnom  = c0(:, 2)';
for i = 1:nI
    ci = cZ;
    ci(i, 1) = 1;
    net.Anetq{i} = network_jacobian(P, lay, x0, ci) - net.Anet0;
    cd = ci;
    cd(i, 2) = ci(i, 2) + 1;
    net.Anetd{i} = network_jacobian(P, lay, x0, cd) - network_jacobian(P, lay, x0, ci);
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
