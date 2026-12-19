function R = emt_validation(caseName, opts)
%EMT_VALIDATION  Averaged EMT (Simulink / Simscape Electrical) check of a
%   finished case. The saved phase results are only READ, never changed.
%
%   R = emt_validation              2-inverter case
%   R = emt_validation('cigreLV')   another case
%   R = emt_validation('2inv', struct('steadyState', false))   attack part only
%
%   The EMT model (simulink/build_GFM_microgrid.m) is an AVERAGED abc model:
%   physical three-phase LC filters, lines and loads (Specialized Power
%   Systems blocks), each inverter a controlled voltage source driven by the
%   same control law as the MATLAB model (vsm_control.m), the PWM and control
%   delay as a transport delay Td. No switching ripple.
%
%   1. Steady state: the operating point the EMT model settles to is compared
%      with the MATLAB equilibrium (check_against_simulink; f, P, Q, |V|, delta).
%   2. Attack: the strongest coordinated attack of Phase 1 (J switching on all
%      inverters, D lowered as in the threat model) starts at opts.tAttack,
%      once WITHOUT and once WITH the screening module (deployed limits of
%      Phase 5, one command per control period Tc). At the same instant the
%      dispatch of inverter 1 changes by opts.dPref (0.01 pu): identical
%      inverters started from the same state stay exactly symmetric, and the
%      destabilising mode of this attack is antisymmetric (inverters against
%      each other), so without any asymmetric disturbance it is never excited
%      (checked with the averaged model, exact delay: no disturbance or a
%      symmetric load step -> no growth; 0.01 pu dispatch step -> 5 Hz).
%
%   OUTPUT (also saved as results/<case>/emt_validation.mat; figure
%   results/paper/fig_emt_attack.pdf/.png)
%     R.linCheck            steady-state comparison (step 1)
%     R.runs(m)             m = 1 without, 2 with the module:
%                           .finished, .msg, .tEnd, .dfPre (largest |df| in the
%                           0.3 s before the attack), .dfLate (last 0.5 s),
%                           .verdict, .simTime_s
%     R.pass                steady state matches, the attack destabilises the
%                           system without the module, and not with it

if nargin < 1 || isempty(caseName)
    caseName = '2inv';
end
if nargin < 2
    opts = struct();
end
def = struct('steadyState', true, 'attack', true, 'tAttack', 2.0, 'Tafter', 3.0, ...
             'cvsPlusPort', [], 'nPlot', 4000, 'dPref', 0.01);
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
p0  = load_saved(cfg, 0);
p1  = load_saved(cfg, 1);
p5  = load_saved(cfg, 5);
outDir = fullfile(root, 'results', 'paper');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
nI = P.nInv;
fb = P.base.fb;
R = struct('caseName', caseName, 'date', char(datetime('now')), 'opts', opts, ...
           'linCheck', [], 'runs', [], 'pass', false);
tStart = tic;

% ---- 1. Steady state ----
ssOK = true;
if opts.steadyState
    fprintf('\n=== EMT 1/2: steady state, EMT model vs MATLAB equilibrium (%s) ===\n', caseName);
    R.linCheck = check_against_simulink(cfg, P, p0.net, p0.eq);
    ssOK = R.linCheck.settled && R.linCheck.maxErr <= cfg.check.tolEMT;
    fprintf('   settled: %d, largest difference %.2e (tolerance %.0e) -> %s\n', ...
            R.linCheck.settled, R.linCheck.maxErr, cfg.check.tolEMT, yesno(ssOK, 'PASS', 'FAIL'));
end

% ---- 2. Attack without and with the screening module ----
atkOK = true;
if opts.attack
    pp = opts.cvsPlusPort;
    if isempty(pp)
        pp = 2;
        if ~isempty(R.linCheck) && isfinite(R.linCheck.cvsPlusPort)
            pp = R.linCheck.cvsPlusPort;
        end
    end
    best = p1.attack.best;
    pick = numel(best);
    for k = 1:numel(best)
        if numel(best(k).targets) == nI
            pick = k;                     % the coordinated attack
        end
    end
    at  = best(pick);
    J0  = [P.inv.J0];
    D0  = [P.inv.D];
    Da  = p1.attack.Dattack(:)';
    lim = p5.limits;
    Tc  = p5.dtBound.Tc;
    tA  = opts.tAttack;
    T   = tA + opts.Tafter;
    tk  = (0:Tc:T)';
    on  = tk >= tA;
    JU  = repmat(J0, numel(tk), 1);
    JU(on, :) = at.Jseq(1 + mod(floor((tk(on) - tA) / at.dt), size(at.Jseq, 1)), :);
    Dk  = repmat(D0, numel(tk), 1);
    Dk(on, :) = repmat(Da, nnz(on), 1);
    JD  = screened(JU, tk, J0, lim);
    sets  = {JU, JD};
    names = {'without screening module', 'with screening module'};
    fprintf(['\n=== EMT 2/2: coordinated attack (%s, J switched every %.1f ms on all inverters, ' ...
             'D lowered to %s) and a %.3g pu dispatch step on inverter 1, from t = %.1f s ===\n'], ...
            at.family, 1e3 * at.dt, mat2str(Da, 3), opts.dPref, tA);
    runs = struct('name', {}, 'finished', {}, 'msg', {}, 'tEnd', {}, 'dfPre', {}, 'dfLate', {}, 'dfSwing', {}, ...
                  'verdict', {}, 'simTime_s', {}, 't', {}, 'dfEnv', {});
    for m = 1:2
        JDin = cell(1, nI);
        for i = 1:nI
            dP = zeros(numel(tk), 1);
            if i == 1
                dP(on) = opts.dPref;
            end
            JDin{i} = [tk, sets{m}(:, i), Dk(:, i), dP];
        end
        o = struct('name', sprintf('GFM_emt_attack%d', m), 'Tsim', T, 'maxStep', cfg.emt.maxStep, ...
                   'relTol', cfg.emt.relTol, 'cvsPlusPort', pp, 'save', false, 'scopes', false, ...
                   'tidy', false, 'folder', fullfile(root, 'simulink'));
        o.JD = JDin;
        fprintf('   %s: building and simulating %.1f s ...\n', names{m}, T);
        t0 = tic;
        msg = '';
        t = [];
        df = [];
        try
            mdl = build_GFM_microgrid(P, p0.eq, o);
            so  = sim(mdl, 'CaptureErrors', 'on');
            if ~isempty(so.ErrorMessage)
                msg = so.ErrorMessage;
            end
            [t, df] = read_df(so, nI, fb, p0.eq.omegaStar);
            close_system(mdl, 0);
        catch err
            msg = err.message;
            if exist('mdl', 'var') && bdIsLoaded(mdl)
                close_system(mdl, 0);
            end
        end
        r = struct('name', names{m}, 'finished', ~isempty(t) && t(end) >= T - 1e-6, 'msg', msg, ...
                   'tEnd', NaN, 'dfPre', NaN, 'dfLate', Inf, 'dfSwing', Inf, 'verdict', '', ...
                   'simTime_s', toc(t0), 't', [], 'dfEnv', []);
        dfAfter = NaN;
        if ~isempty(t)
            a = max(abs(df), [], 2);
            r.tEnd  = t(end);
            r.dfPre = max(a(t >= tA - 0.3 & t < tA));
            if any(t >= tA)
                dfAfter = max(a(t >= tA));
            end
            if r.finished
                late = a(t >= T - 0.5);
                r.dfLate  = max(late);
                r.dfSwing = max(late) - min(late);   % oscillation left at the end
            end
            [r.t, r.dfEnv] = envelope_of(t, a, opts.nPlot);
        end
        if isempty(t) || r.tEnd < tA
            r.verdict = 'simulation failed before the attack';
        elseif m == 1
            % unstable: large deviation at the end, or the run broke down
            % after the attack started with a large deviation
            bad = (r.finished && r.dfLate > P.gridCode.dfMax) || ...
                  (~r.finished && dfAfter > P.gridCode.dfMax);
            r.verdict = yesno(bad, 'unstable (as expected)', 'NOT destabilised');
        else
            % settled: inside the limit and no oscillation left (the dispatch
            % step moves the steady frequency by dPref/(2K) fb, about 0.0125 Hz)
            good = r.finished && r.dfLate < P.gridCode.dfMax && r.dfSwing < 1e-3;
            r.verdict = yesno(good, 'stable (as expected)', 'NOT stable');
        end
        fprintf(['   %s: %s | largest |df| before the attack %.2e Hz, in the last 0.5 s %.2e Hz ' ...
                 '(swing %.1e) | %.0f s%s\n'], names{m}, r.verdict, r.dfPre, r.dfLate, r.dfSwing, r.simTime_s, ...
                 ifmsg(r.finished, r.tEnd, msg));
        runs(m) = r; %#ok<AGROW>
    end
    R.runs = runs;
    atkOK = startsWith(runs(1).verdict, 'unstable') && startsWith(runs(2).verdict, 'stable');
    R.attack = struct('family', at.family, 'dt', at.dt, 'Dattack', Da, 'tAttack', tA, 'T', T, ...
                      'gamma', lim.gamma, 'Tc', Tc, 'tJ', tk(1:10:end), 'JU', JU(1:10:end, :), ...
                      'JD', JD(1:10:end, :));
    plot_runs(R, P, outDir);
end

R.pass = ssOK && atkOK;
R.elapsed_s = toc(tStart);
save(fullfile(cfg.resultsDir, 'emt_validation.mat'), 'R');
fprintf('\nEMT validation (%s): %s  (steady state %s, attack %s) in %.0f min\n', caseName, ...
        yesno(R.pass, 'PASS', 'FAIL'), yesno(ssOK, 'ok', 'FAIL'), yesno(atkOK, 'ok', 'FAIL'), ...
        R.elapsed_s / 60);
fprintf('Saved: %s\n', fullfile(cfg.resultsDir, 'emt_validation.mat'));
end

% =========================================================================
function S = load_saved(cfg, k)
f = fullfile(cfg.resultsDir, sprintf('phase%d.mat', k));
if ~exist(f, 'file')
    error('emt_validation: %s not found. Run the pipeline for this case first.', f);
end
tmp = load(f, 'S');
S = tmp.S;
end

function JD = screened(JU, tk, J0, lim)
% Applied J of every inverter: the screening module, one command per period.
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

function [t, df] = read_df(so, nI, fb, wStar)
t = [];
df = [];
for i = 1:nI
    ts = so.get(sprintf('meas%d', i));
    if isempty(ts)
        return
    end
    ti = ts.Time(:);
    d  = squeeze(ts.Data);
    if size(d, 1) ~= numel(ti)
        d = d.';
    end
    if i == 1
        t  = ti;
        df = zeros(numel(t), nI);
    end
    n = min(numel(t), numel(ti));
    df(1:n, i) = fb * (d(1:n, 1) - wStar);
end
end

function [tb, eb] = envelope_of(t, a, n)
% Largest value in each of n time bins (keeps peaks, small file).
edges = linspace(t(1), t(end), n + 1);
[~, ~, bin] = histcounts(t, edges);
bin(bin == 0) = n;
eb = accumarray(bin(:), a(:), [n 1], @max, NaN);
tb = (edges(1:end-1) + edges(2:end))' / 2;
keep = isfinite(eb);
tb = tb(keep);
eb = eb(keep);
end

function plot_runs(R, P, outDir)
col.blue   = [37 125 224] / 255;
col.orange = [244 114 48] / 255;
col.gray   = [0.55 0.55 0.55];
A = R.attack;
fig = figure('Units', 'inches', 'Position', [1 1 3.5 3.6], 'Color', 'w');
set(fig, 'DefaultAxesFontSize', 8, 'DefaultTextFontSize', 8);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);
cs = {col.orange, col.blue};
lw = [1 1.2];
h = gobjects(1, 2);
for m = 1:2
    if ~isempty(R.runs(m).t)
        h(m) = semilogy(ax1, R.runs(m).t, max(R.runs(m).dfEnv, 1e-12), 'Color', cs{m}, 'LineWidth', lw(m));
        hold(ax1, 'on');
    end
end
yline(ax1, P.gridCode.dfMax, ':', 'Color', col.gray, 'LineWidth', 1);
xline(ax1, A.tAttack, '--', 'Color', col.gray);
text(ax1, A.tAttack, 3e2, ' attack starts', 'FontSize', 7, 'VerticalAlignment', 'top');
ylim(ax1, [1e-8 1e3]);
set(ax1, 'YTick', 10.^(-8:2:2));
ylabel(ax1, 'max_i |\Delta f_i| (Hz)');
ok = isgraphics(h);
legend(h(ok), {'without screening module', 'with screening module'}, 'Location', 'southeast', ...
       'Box', 'off', 'FontSize', 7);
title(ax1, sprintf('Averaged EMT model, D lowered to %.1f, %.2f pu dispatch step', A.Dattack(1), R.opts.dPref), 'FontWeight', 'normal', 'FontSize', 8);
ax2 = nexttile(tl);
stairs(ax2, A.tJ, A.JU(:, 1), 'Color', col.orange, 'LineWidth', 0.5);
hold(ax2, 'on');
plot(ax2, A.tJ, A.JD(:, 1), 'Color', col.blue, 'LineWidth', 1.5);
ylim(ax2, [0 9]);
ylabel(ax2, 'J_1 (s)');
xlabel(ax2, 'time (s)');
legend(ax2, {'attacker command', sprintf('applied (\\leq %.1f s/s)', max(A.gamma))}, ...
       'Location', 'northoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
linkaxes([ax1 ax2], 'x');
xlim(ax1, [0 A.T]);
ax1.XTickLabel = {};
for a = [ax1 ax2]
    set(a, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.5);
    grid(a, 'on');
    a.GridColor = [0.85 0.85 0.85];
    a.GridAlpha = 1;
    a.MinorGridLineStyle = 'none';
end
exportgraphics(fig, fullfile(outDir, 'fig_emt_attack.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'fig_emt_attack.png'), 'Resolution', 300);
close(fig);
end

function s = ifmsg(finished, tEnd, msg)
if finished
    s = '';
else
    s = sprintf(' | stopped at t = %.2f s: %s', tEnd, msg);
end
end

function s = yesno(b, yes, no)
if b
    s = yes;
else
    s = no;
end
end
