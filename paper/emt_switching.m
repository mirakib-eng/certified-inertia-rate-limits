function R = emt_switching(caseName, opts)
%EMT_SWITCHING  Switching-level EMT test of a finished case (default 2inv).
%   The saved phase results are only READ, never changed.
%
%   R = emt_switching                 2-inverter case, all three runs
%   R = emt_switching('2inv', struct('runs', [1 2]))   attack runs only
%
%   MODEL (simulink/build_GFM_microgrid.m with .switching = true)
%     Each inverter is a two-level IGBT/diode bridge (Universal Bridge) fed
%     from a split DC link (opts.Vdc, midpoint grounded), driven by
%     sine-triangle PWM at f_sw = 10 kHz. The controller (vsm_control.m, the
%     same code as the MATLAB model) samples v_c, i_f, i_o at the carrier
%     peaks and valleys (2 f_sw), and the transport delay is reduced by the
%     mean sampling delay, so the total control delay stays Td = 1/f_sw.
%     Fixed step opts.Ts = 1 us (100 steps per carrier period).
%
%   RUNS
%     1  steady state, then the strongest coordinated attack of Phase 1
%        (J switching on all inverters, D lowered) from opts.tAttack,
%        WITHOUT the screening module, plus a small dispatch step on
%        inverter 1 (opts.dPref) that excites the antisymmetric mode
%     2  the same, WITH the screening module (deployed limits of Phase 5)
%     3  legitimate operation, module active: operator raises J of
%        inverter 1 from J0 to opts.Jlegit at opts.tJ (rate-limited by the
%        module) and a resistive load step of opts.dPload pu is switched on
%        at bus 3 at opts.tLoad
%
%   TESTS AND METRICS
%     PWM switching effects  THD of v_c, i_f, i_o (phase a, up to
%                            opts.fThd), i_f ripple peak-to-peak, spectra
%                            around f_sw (steady-state window of run 1)
%     Steady state           f, P, Q, |v_c| vs the MATLAB equilibrium
%     Frequency response     |df| of runs 1-2 (also vs the averaged EMT of
%                            emt_validation, if saved); run 3: largest |df|
%                            and RoCoF (window P.gridCode.Tw and 20 ms)
%     Current response       i_o waveforms, peak |i_o| per cycle vs the
%                            1.2 pu current limit
%     Module active/inactive verdicts as in emt_validation
%
%   OUTPUT  results/<case>/emt_switching.mat (struct R, waveform windows
%   only); figures results/paper/fig_emt_sw_{freq,current,spectrum,legit}.(pdf|png)

if nargin < 1 || isempty(caseName)
    caseName = '2inv';
end
if nargin < 2
    opts = struct();
end
def = struct('runs', [1 2 3], 'Ts', 1e-6, 'Vdc', 800, 'tAttack', 2.0, 'Tafter', 3.0, ...
             'dPref', 0.01, 'wfDecimation', 5, 'measEvery', 50e-6, ...
             'Jlegit', [], 'tJ', 1.0, 'dPload', [], 'tLoad', 2.5, 'Tlegit', 4.0, ...
             'fThd', 25e3, 'Ilimit', 1.2, 'nPlot', 4000, 'tag', '', 'limiter', false);
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k})
        opts.(fn{k}) = def.(fn{k});
    end
end

root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', ...
       'simulink', 'tests', 'utils', 'paper'};
addpath(root);
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
co  = struct('caseName', caseName, 'phases', 5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', true);
cfg = default_settings(co, root);
P   = feval(['params_' caseName]);
if opts.limiter                       % review S03: current limiter + anti-windup in every inverter
    for i = 1:P.nInv
        P.inv(i).useLimiter = true;
    end
end
p0  = load_saved(cfg, 0);
p1  = load_saved(cfg, 1);
p5  = load_saved(cfg, 5);
outDir = fullfile(root, 'results', 'paper');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
nI  = P.nInv;
fb  = P.base.fb;
wS  = p0.eq.omegaStar;
lim = p5.limits;
Tc  = p5.dtBound.Tc;
J0  = [P.inv.J0];
D0  = [P.inv.D];
fsw = P.inv(1).fsw;
if isempty(opts.Jlegit)
    opts.Jlegit = min(J0(1) + 1, lim.Jbox(1, 2));
end
if isempty(opts.dPload)
    opts.dPload = 0.1;                    % certified load step of the 2-inverter case: 0.100 pu
end
R = struct('caseName', caseName, 'date', char(datetime('now')), 'opts', opts, 'fsw', fsw, ...
           'runs', [], 'steady', [], 'pwm', [], 'legit', [], 'pass', false);
tStart = tic;
fprintf('\n=== Switching-level EMT (%s): two-level IGBT bridges, Vdc %g V, f_sw %g kHz, Ts %g us ===\n', ...
        caseName, opts.Vdc, fsw / 1e3, opts.Ts * 1e6);

% ---- the attack, as in emt_validation ----
best = p1.attack.best;
pick = numel(best);
for k = 1:numel(best)
    if numel(best(k).targets) == nI
        pick = k;
    end
end
at  = best(pick);
Da  = p1.attack.Dattack(:)';
tA  = opts.tAttack;
T   = tA + opts.Tafter;
tk  = (0:Tc:T)';
on  = tk >= tA;
JU  = repmat(J0, numel(tk), 1);
JU(on, :) = at.Jseq(1 + mod(floor((tk(on) - tA) / at.dt), size(at.Jseq, 1)), :);
Dk  = repmat(D0, numel(tk), 1);
Dk(on, :) = repmat(Da, nnz(on), 1);
JD  = screened(JU, tk, J0, lim);

runs = [];
names = {'attack WITHOUT screening module', 'attack WITH screening module', ...
         'legitimate J change + load step, module active'};
for m = opts.runs
    o = base_opts(opts, root, m);
    if m <= 2
        Jset = {JU, JD};
        JDin = cell(1, nI);
        for i = 1:nI
            dP = zeros(numel(tk), 1);
            if i == 1
                dP(on) = opts.dPref;
            end
            JDin{i} = [tk, Jset{m}(:, i), Dk(:, i), dP];
        end
        o.Tsim = T;
        o.JD = JDin;
    else
        Tl  = opts.Tlegit;
        tl  = (0:Tc:Tl)';
        JUl = repmat(J0, numel(tl), 1);
        JUl(tl >= opts.tJ, 1) = opts.Jlegit;           % operator writes a new J once
        JDl = screened(JUl, tl, J0, lim);
        JDin = cell(1, nI);
        for i = 1:nI
            JDin{i} = [tl, JDl(:, i), repmat(D0(i), numel(tl), 1), zeros(numel(tl), 1)];
        end
        o.Tsim = Tl;
        o.JD = JDin;
        o.loadStep = struct('bus', P.loads(P.gridCode.stepLoad).bus, 'dP', opts.dPload, 't', opts.tLoad);
    end
    fprintf('   run %d (%s): building and simulating %.1f s ...\n', m, names{m}, o.Tsim);
    r = simulate(P, p0.eq, o, nI, fb, wS, P.base.Ipk);
    r.name = names{m};
    % windows of waveforms kept for the figures
    if m <= 2
        r = verdict_attack(r, m, tA, T, P);
        r.win = keep_windows(r, [tA - 0.06, tA - 0.02; T - 0.06, T - 0.02]);
    else
        r.win = keep_windows(r, [opts.tLoad - 0.04, opts.tLoad + 0.06]);
        r.verdict = '';
    end
    fprintf('   run %d: %s | %.0f s%s\n', m, r.verdict, r.simTime_s, ifmsg(r.finished, r.msg));
    % ---- analyses that need the full waveforms ----
    if m == 1 && ~isempty(r.t)
        R.steady = steady_check(r, p0.eq, fb, tA, cfg, P);
        R.pwm    = pwm_effects(r, tA, opts, fsw, P);
    end
    if m == 3 && ~isempty(r.t)
        R.legit = legit_metrics(r, opts, fb, P, lim);
    end
    r = strip_full(r);
    if isempty(runs)
        runs = r;
    else
        runs(end + 1) = r; %#ok<AGROW>
    end
end
R.runs = runs;

% ---- averaged EMT for comparison (emt_validation), if saved ----
fav = fullfile(cfg.resultsDir, 'emt_validation.mat');
if exist(fav, 'file')
    tmp = load(fav, 'R');
    R.averaged = tmp.R.runs;
end

% ---- verdict ----
ok = true;
for k = 1:numel(runs)
    v = runs(k).verdict;
    if startsWith(runs(k).name, 'attack WITHOUT')
        ok = ok && startsWith(v, 'unstable');
    elseif startsWith(runs(k).name, 'attack WITH')
        ok = ok && startsWith(v, 'stable');
    end
end
if ~isempty(R.legit)
    ok = ok && R.legit.withinLimits;
end
if ~isempty(R.steady)
    ok = ok && R.steady.ok;               % the power stage must reach the operating point
end
R.pass = ok;
R.elapsed_s = toc(tStart);
plot_all(R, P, outDir, opts.tag);
fOut = fullfile(cfg.resultsDir, ['emt_switching' opts.tag '.mat']);
save(fOut, 'R');
print_summary(R, P);
fprintf('Saved: %s and figures fig_emt_sw_*%s.pdf/.png in %s\n', fOut, opts.tag, outDir);
end

% =========================================================================
function o = base_opts(opts, root, m)
o = struct('name', sprintf('GFM_emt_sw%d', m), 'save', false, 'scopes', false, 'tidy', false, ...
           'folder', fullfile(root, 'simulink'), 'discrete', true, 'Ts', opts.Ts, ...
           'logDecimation', max(1, round(opts.measEvery / opts.Ts)), 'switching', true, ...
           'Vdc', opts.Vdc, 'logWaveforms', true, 'wfDecimation', opts.wfDecimation);
end

function r = simulate(P, eq, o, nI, fb, wS, Ipk)
r = struct('name', '', 'finished', false, 'msg', '', 'simTime_s', NaN, 'verdict', '', ...
           'dfPre', NaN, 'dfLate', Inf, 'dfSwing', Inf, 'IpkMax', NaN, 'tEnv', [], 'dfEnv', [], ...
           'tI', [], 'IpkCycle', [], 'win', [], 't', [], 'meas', [], 'tw', [], 'wf', [], 'df', []);
t0 = tic;
mdl = '';
try
    mdl = build_GFM_microgrid(P, eq, o);
    so  = sim(mdl, 'CaptureErrors', 'on');
    if ~isempty(so.ErrorMessage)
        r.msg = so.ErrorMessage;
    end
    [r.t, r.meas] = read_meas(so, nI);
    [r.tw, r.wf]  = read_ts(so, 'wf1');
    close_system(mdl, 0);
catch err
    r.msg = err.message;
    if ~isempty(mdl) && bdIsLoaded(mdl)
        close_system(mdl, 0);
    end
end
r.simTime_s = toc(t0);
if ~isempty(r.t)
    r.finished = r.t(end) >= o.Tsim - 1e-4;
    df = fb * (squeeze(r.meas(:, 1, :)) - wS);
    if isvector(df)
        df = df(:);
    end
    r.df = df;
    [r.tEnv, r.dfEnv] = envelope_of(r.t, max(abs(df), [], 2), 4000);
end
if ~isempty(r.tw)
    io = r.wf(:, 7:9) / Ipk;                         % pu
    cyc = 1 / fb;
    nb  = max(1, floor((r.tw(end) - r.tw(1)) / cyc));
    edges = r.tw(1) + (0:nb) * cyc;
    [~, ~, bin] = histcounts(r.tw, edges);
    okb = bin > 0;
    r.IpkCycle = accumarray(bin(okb), max(abs(io(okb, :)), [], 2), [nb 1], @max, NaN);
    r.tI = (edges(1:end-1) + edges(2:end))' / 2;
end
end

function r = verdict_attack(r, m, tA, T, P)
if isempty(r.t) || r.t(end) < tA
    r.verdict = 'simulation failed before the attack';
    return
end
a = max(abs(r.df), [], 2);
r.dfPre = max(a(r.t >= tA - 0.3 & r.t < tA));
dfAfter = max(a(r.t >= tA));
if r.finished
    late = a(r.t >= T - 0.5);
    r.dfLate  = max(late);
    r.dfSwing = max(late) - min(late);
end
if ~isempty(r.tI)
    r.IpkMax = max(r.IpkCycle(r.tI >= tA));
end
if m == 1
    bad = (r.finished && r.dfLate > P.gridCode.dfMax) || (~r.finished && dfAfter > P.gridCode.dfMax);
    r.verdict = yesno(bad, 'unstable (as expected)', 'NOT destabilised');
else
    % switching ripple leaves a small wobble on the VSM frequency: 5 mHz allowed
    good = r.finished && r.dfLate < P.gridCode.dfMax && r.dfSwing < 5e-3;
    r.verdict = yesno(good, 'stable (as expected)', 'NOT stable');
end
r.verdict = sprintf('%s | |df| before %.2e Hz, last 0.5 s %.2e Hz (swing %.1e) | peak |i_o| after attack %.2f pu', ...
                    r.verdict, r.dfPre, r.dfLate, r.dfSwing, r.IpkMax);
end

function S = steady_check(r, eq, fb, tA, cfg, P)
% Means over the 0.5 s before the attack vs the MATLAB equilibrium.
w = r.t >= tA - 0.5 & r.t < tA;
sm = eq.summary;
S.f_emt = fb * squeeze(mean(r.meas(w, 1, :), 1))';
S.P_emt = squeeze(mean(r.meas(w, 2, :), 1))';
S.Q_emt = squeeze(mean(r.meas(w, 3, :), 1))';
S.V_emt = squeeze(mean(r.meas(w, 4, :), 1))';
S.f_model = eq.fStar * ones(1, P.nInv);
S.P_model = sm.invP(:)';
S.Q_model = sm.invQ(:)';
S.V_model = sm.invV(:)';
S.maxErr = max([abs(S.f_emt - S.f_model), abs(S.P_emt - S.P_model), ...
                abs(S.Q_emt - S.Q_model), abs(S.V_emt - S.V_model)]);
S.tol = 1e-2;      % switching ripple and dead-zone-free averaging: 1 % in pu (Hz for f)
S.ok = S.maxErr <= S.tol;
fprintf('   steady state (0.5 s before the attack) vs MATLAB equilibrium: largest difference %.2e (tolerance %.0e) -> %s\n', ...
        S.maxErr, S.tol, yesno(S.ok, 'PASS', 'FAIL'));
for i = 1:P.nInv
    fprintf('      inverter %d  EMT f %.4f Hz, P %.4f, Q %.4f, |V| %.4f | model %.4f, %.4f, %.4f, %.4f\n', i, ...
            S.f_emt(i), S.P_emt(i), S.Q_emt(i), S.V_emt(i), S.f_model(i), S.P_model(i), ...
            S.Q_model(i), S.V_model(i));
end
end

function W = pwm_effects(r, tA, opts, fsw, P)
% PWM switching effects in the steady state: THD, ripple, spectra (phase a).
W = struct();
if isempty(r.tw)
    return
end
fb  = P.base.fb;
nC  = 10;                                    % 10 fundamental cycles before the attack
w   = r.tw >= tA - nC / fb - 0.01 & r.tw < tA - 0.01;
t   = r.tw(w);
dt  = median(diff(t));
x   = {r.wf(w, 1) / P.base.Vpk, r.wf(w, 4) / P.base.Ipk, r.wf(w, 7) / P.base.Ipk};
lab = {'v_c', 'i_f', 'i_o'};
for k = 1:3
    [thd, f, A] = thd_of(x{k}, dt, fb, opts.fThd);
    W.(lab{k}).thd = thd;
    keep = f <= 2.6 * fsw;
    W.(lab{k}).f = f(keep);
    W.(lab{k}).A = A(keep);
end
nS = max(3, round(1 / (fsw * dt)));          % one carrier period
rip = x{2} - movmean(x{2}, nS);
W.ifRipplePkPk = max(rip) - min(rip);
W.fsw = fsw;
fprintf(['   PWM effects (steady state, phase a, up to %.0f kHz): THD v_c %.2f %%, i_f %.2f %%, i_o %.2f %%; ' ...
         'i_f ripple %.3f pu peak-to-peak\n'], opts.fThd / 1e3, 100 * W.v_c.thd, 100 * W.i_f.thd, ...
        100 * W.i_o.thd, W.ifRipplePkPk);
end

function [thd, f, A] = thd_of(x, dt, f1, fmax)
x = x(:) - mean(x);
N = numel(x);
wn = 0.5 - 0.5 * cos(2 * pi * (0:N-1)' / N);      % Hann window (no toolbox needed)
X = fft(x .* wn);
A = 2 * abs(X(1:floor(N/2))) / sum(wn);
f = (0:floor(N/2) - 1)' / (N * dt);
k1 = round(f1 * N * dt) + 1;
band = max(1, k1 - 2):min(numel(A), k1 + 2);
fund = sqrt(sum(A(band).^2));
rest = true(size(A));
rest(1:band(end)) = false;
rest(f > fmax) = false;
thd = sqrt(sum(A(rest).^2)) / fund;
end

function L = legit_metrics(r, opts, fb, P, lim)
% Legitimate operation: largest |df| and RoCoF after the load step.
L = struct();
wPre = r.t >= opts.tLoad - 0.2 & r.t < opts.tLoad;
fpre = mean(r.df(wPre, :), 1);
wPost = r.t >= opts.tLoad;
dev = abs(r.df(wPost, :) - fpre);
L.dfMax = max(dev(:));
f = fb + r.df;                                % Hz
dt = median(diff(r.t));
n20 = max(2, round(0.02 / dt));
nTw = max(2, round(P.gridCode.Tw / dt));
L.rocof20 = max_rocof(f, n20, dt, r.t, opts.tLoad);
L.rocofTw = max_rocof(f, nTw, dt, r.t, opts.tLoad);
L.IpkMax = max(r.IpkCycle(r.tI >= opts.tLoad));
% complete settling (review S12): 20 ms moving mean removes the PWM ripple;
% settled = stays within max(2 % of the largest deviation, 1 mHz) of the
% final value (mean of the last 0.5 s) from the settling time on
nm = max(1, round(0.02 / dt));
dfs = movmean(r.df, nm, 1);
wEnd = r.t >= r.t(end) - 0.5;
fEnd = mean(dfs(wEnd, :), 1);
L.dfFinal = fEnd;
Ksum = sum([P.inv.K]);
L.dfDroopPredicted = -fb * opts.dPload / Ksum;
band = max(0.02 * L.dfMax, 1e-3);
out = any(abs(dfs - fEnd) > band, 2) & r.t >= opts.tLoad;
if any(out)
    tLast = r.t(find(out, 1, 'last'));
else
    tLast = opts.tLoad;
end
L.settleBand = band;
L.settlingTime = tLast - opts.tLoad;
L.settled = tLast < r.t(end) - 0.5;
fprintf(['   settling: final df %s Hz (droop predicts %.4f Hz), band %.4f Hz, settling time %.2f s ' ...
         'after the load step -> %s\n'], mat2str(fEnd, 4), L.dfDroopPredicted, band, L.settlingTime, ...
        yesno(L.settled, 'settled', 'NOT settled within the run'));
L.Jfinal = opts.Jlegit;
L.gamma = lim.gamma(1);
L.withinLimits = L.dfMax <= P.gridCode.dfMax && L.rocofTw <= P.gridCode.rocofMax && ...
                 L.IpkMax <= opts.Ilimit;
fprintf(['   legitimate run: J of inverter 1 %g -> %g s at %.2g s/s, load step %.3g pu at %.1f s: ' ...
         'largest |df| %.3f Hz (limit %.1f), RoCoF %.2f Hz/s over %.1f s (limit %.1f; %.2f Hz/s over 20 ms), ' ...
         'peak |i_o| %.2f pu -> %s\n'], P.inv(1).J0, opts.Jlegit, L.gamma, opts.dPload, opts.tLoad, ...
        L.dfMax, P.gridCode.dfMax, L.rocofTw, P.gridCode.Tw, P.gridCode.rocofMax, L.rocof20, L.IpkMax, ...
        yesno(L.withinLimits, 'within limits', 'LIMIT EXCEEDED'));
end

function m = max_rocof(f, n, dt, t, t0)
d = (f(1 + n:end, :) - f(1:end - n, :)) / (n * dt);
tm = t(1 + n:end);
m = max(max(abs(d(tm >= t0, :))));
end

function W = keep_windows(r, wins)
W = struct('t', {}, 'io', {}, 'iff', {}, 'vc', {}, 'tm', {}, 'df', {});
if isempty(r.tw)
    return
end
for k = 1:size(wins, 1)
    w  = r.tw >= wins(k, 1) & r.tw < wins(k, 2);
    wm = r.t >= wins(k, 1) & r.t < wins(k, 2);
    W(k).t   = r.tw(w);
    W(k).vc  = r.wf(w, 1:3);
    W(k).iff = r.wf(w, 4:6);
    W(k).io  = r.wf(w, 7:9);
    W(k).tm  = r.t(wm);
    W(k).df  = r.df(wm, :);
end
end

function r = strip_full(r)
% keep envelopes, cycle peaks and windows only (the full waveforms are large)
r.t = [];
r.meas = [];
r.tw = [];
r.wf = [];
r.df = [];
end

% ---- plots ----
function plot_all(R, P, outDir, tag)
if nargin < 4
    tag = '';
end
col.blue = [37 125 224] / 255;
col.orange = [244 114 48] / 255;
col.gray = [0.55 0.55 0.55];
fb = P.base.fb;
runs = R.runs;
% 1. frequency response, runs 1-2, switching vs averaged
f1 = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 9]);
tl = tiledlayout(f1, 1, 2, 'TileSpacing', 'compact');
for m = 1:min(2, numel(runs))
    ax = nexttile(tl);
    hold(ax, 'on');
    if isfield(R, 'averaged') && numel(R.averaged) >= m && ~isempty(R.averaged(m).t)
        plot(ax, R.averaged(m).t, R.averaged(m).dfEnv, '-', 'Color', col.gray, 'LineWidth', 1);
    end
    plot(ax, runs(m).tEnv, runs(m).dfEnv, '-', 'Color', col.blue, 'LineWidth', 1);
    yline(ax, P.gridCode.dfMax, '--', 'Color', col.orange);
    set(ax, 'YScale', 'log');
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'max_i |\Delta f_i| (Hz)');
    title(ax, runs(m).name, 'FontWeight', 'normal', 'FontSize', 8);
    legend(ax, {'averaged EMT', 'switching EMT', '|\Delta f| limit'}, 'Location', 'northwest', 'FontSize', 7);
    grid(ax, 'on');
end
save_fig(f1, fullfile(outDir, ['fig_emt_sw_freq' tag]));
% 2. current response
f2 = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 11]);
tl = tiledlayout(f2, 2, 2, 'TileSpacing', 'compact');
ttl = {'before attack', 'end of attack'};
for m = 1:min(2, numel(runs))
    for k = 1:min(2, numel(runs(m).win))
        ax = nexttile(tl);
        w = runs(m).win(k);
        plot(ax, 1e3 * (w.t - w.t(1)), w.io / P.base.Ipk, 'LineWidth', 0.6);
        hold(ax, 'on');
        yline(ax, [-1 1] * R.opts.Ilimit, '--', 'Color', col.orange);
        xlabel(ax, 'Time in window (ms)');
        ylabel(ax, 'i_{o,abc} (pu)');
        title(ax, sprintf('%s, %s', strrep(runs(m).name, 'attack ', ''), ttl{k}), ...
              'FontWeight', 'normal', 'FontSize', 8);
        grid(ax, 'on');
    end
end
save_fig(f2, fullfile(outDir, ['fig_emt_sw_current' tag]));
% 3. spectra (PWM effects)
if ~isempty(R.pwm) && isfield(R.pwm, 'i_f')
    f3 = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 7]);
    tl = tiledlayout(f3, 1, 3, 'TileSpacing', 'compact');
    lab = {'v_c', 'i_f', 'i_o'};
    for k = 1:3
        ax = nexttile(tl);
        s = R.pwm.(lab{k});
        semilogy(ax, s.f / 1e3, max(s.A, 1e-7), 'Color', col.blue, 'LineWidth', 0.6);
        xline(ax, [1 2] * R.fsw / 1e3, ':', 'Color', col.gray);
        xlabel(ax, 'Frequency (kHz)');
        ylabel(ax, 'Amplitude (pu)');
        title(ax, sprintf('%s, THD %.2f %%', lab{k}, 100 * s.thd), 'FontWeight', 'normal', 'FontSize', 8);
        grid(ax, 'on');
    end
    save_fig(f3, fullfile(outDir, ['fig_emt_sw_spectrum' tag]));
end
% 4. legitimate run
k3 = find(startsWith({runs.name}, 'legitimate'), 1);
if ~isempty(k3) && ~isempty(runs(k3).tEnv)
    f4 = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 17 7]);
    tl = tiledlayout(f4, 1, 2, 'TileSpacing', 'compact');
    ax = nexttile(tl);
    plot(ax, runs(k3).tEnv, runs(k3).dfEnv, 'Color', col.blue);
    yline(ax, P.gridCode.dfMax, '--', 'Color', col.orange);
    xline(ax, [R.opts.tJ R.opts.tLoad], ':', {'J command', 'load step'});
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'max_i |\Delta f_i| (Hz)');
    title(ax, 'Legitimate operation, module active', 'FontWeight', 'normal', 'FontSize', 8);
    grid(ax, 'on');
    ax = nexttile(tl);
    if ~isempty(runs(k3).win)
        w = runs(k3).win(1);
        plot(ax, 1e3 * (w.t - R.opts.tLoad), w.io / P.base.Ipk, 'LineWidth', 0.6);
        yline(ax, [-1 1] * R.opts.Ilimit, '--', 'Color', col.orange);
    end
    xlabel(ax, 'Time after the load step (ms)');
    ylabel(ax, 'i_{o,abc} of inverter 1 (pu)');
    title(ax, 'Current response to the load step', 'FontWeight', 'normal', 'FontSize', 8);
    grid(ax, 'on');
    save_fig(f4, fullfile(outDir, ['fig_emt_sw_legit' tag]));
end
end

function save_fig(f, base)
try
    exportgraphics(f, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(f, [base '.png'], 'Resolution', 300);
catch
    print(f, base, '-dpng', '-r300');
end
close(f);
end

function print_summary(R, P)
fprintf('\n--- Switching-level EMT summary (%s) ---\n', R.caseName);
if ~isempty(R.steady)
    fprintf('Steady state vs MATLAB model: largest difference %.2e -> %s\n', R.steady.maxErr, ...
            yesno(R.steady.ok, 'ok', 'check'));
end
if ~isempty(R.pwm) && isfield(R.pwm, 'i_f')
    fprintf('PWM: THD v_c %.2f %%, i_f %.2f %%, i_o %.2f %%, i_f ripple %.3f pu p-p\n', ...
            100 * R.pwm.v_c.thd, 100 * R.pwm.i_f.thd, 100 * R.pwm.i_o.thd, R.pwm.ifRipplePkPk);
end
for k = 1:numel(R.runs)
    fprintf('%s: %s\n', R.runs(k).name, R.runs(k).verdict);
end
if ~isempty(R.legit)
    fprintf('Legitimate run: |df| %.3f Hz, RoCoF %.2f Hz/s (%.1f s window), peak |i_o| %.2f pu -> %s\n', ...
            R.legit.dfMax, R.legit.rocofTw, P.gridCode.Tw, R.legit.IpkMax, ...
            yesno(R.legit.withinLimits, 'within limits', 'LIMIT EXCEEDED'));
end
fprintf('Switching EMT (%s): %s in %.0f min\n', R.caseName, yesno(R.pass, 'PASS', 'FAIL'), R.elapsed_s / 60);
end

% ---- small helpers ----
function S = load_saved(cfg, k)
f = fullfile(cfg.resultsDir, sprintf('phase%d.mat', k));
if ~exist(f, 'file')
    error('emt_switching: %s not found. Run the pipeline for this case first.', f);
end
tmp = load(f, 'S');
S = tmp.S;
end

function JD = screened(JU, tk, J0, lim)
nI = numel(J0);
JD = zeros(size(JU));
for i = 1:nI
    lm = struct('Jmin', lim.Jbox(i, 1), 'Jmax', lim.Jbox(i, 2), 'gamma', lim.gamma(i), ...
                'tauMax', lim.tauMax);
    st = screening_init(J0(i), 0);
    for k = 1:numel(tk)
        cmd = struct('valid', true, 'J', JU(k, i), 'seq', k, 'timestamp', tk(k), 'macOK', true);
        [JD(k, i), st] = screening_module(st, cmd, tk(k), lm);
    end
end
end

function [t, M] = read_meas(so, nI)
% M(:, q, i): q = [omega P Q |vc| theta], i = inverter
t = [];
M = [];
for i = 1:nI
    [ti, d] = read_ts(so, sprintf('meas%d', i));
    if isempty(ti)
        return
    end
    if i == 1
        t = ti;
        M = NaN(numel(t), size(d, 2), nI);
    end
    n = min(numel(t), numel(ti));
    M(1:n, :, i) = d(1:n, :);
end
end

function [t, d] = read_ts(so, name)
t = [];
d = [];
try
    if ~any(strcmp(so.who, name))
        return
    end
    ts = so.get(name);
catch
    return
end
if isempty(ts)
    return
end
t = ts.Time(:);
d = squeeze(ts.Data);
if size(d, 1) ~= numel(t)
    d = d.';
end
end

function [tb, eb] = envelope_of(t, a, n)
edges = linspace(t(1), t(end), n + 1);
[~, ~, bin] = histcounts(t, edges);
bin(bin == 0) = n;
eb = accumarray(bin(:), a(:), [n 1], @max, NaN);
tb = (edges(1:end-1) + edges(2:end))' / 2;
keep = isfinite(eb);
tb = tb(keep);
eb = eb(keep);
end

function s = ifmsg(finished, msg)
s = '';
if ~finished
    s = sprintf(' (run ended early: %s)', msg);
end
end

function s = yesno(b, yes, no)
if b
    s = yes;
else
    s = no;
end
end
