function rev_ablation_nl()
% REV_ABLATION_NL  Nonlinear check of the ablation (review Dec 2026).
%   For every system, the strongest optimised inertia-only attack found by
%   rev_ablation at NOMINAL damping (level D = Dnom, "damping restored") is
%   replayed on the nonlinear averaged model (vsm_nonlinear), damping at its
%   nominal value:
%     WITHOUT module : the attack as commanded
%     WITH module    : every command screened at the deployed rate limit
%                      (6 inverters: module period 50 us, as in Theorem 2)
%   Same initial kick as the paper's attack runs (|x0 - x*| = 1e-3, seed 11).
%   RUN ON YOUR PC from the GFM_RateCert folder (after rev_ablation):
%       rev_ablation_nl
%   Log: results/rev_ablation_nl_log.txt; data: results/<case>/rev_ablation_nl.mat

cases = {'2inv', 'cigreLV', 'cigreLV4', 'cigreLV6'};
root = pwd;
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
diary(fullfile(root, 'results', 'rev_ablation_nl_log.txt'));
fprintf('\n===== REV_ABLATION_NL  %s =====\n', datestr(now));
summ = {};
for k = 1:numel(cases)
    cn = cases{k};
    try
        if strcmp(cn, 'cigreLV6')
            setenv('GFM_TC', '50e-6');
        else
            setenv('GFM_TC', '');
        end
        co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
                     'continueAfterFail', false, 'useSimulink', false);
        cfg = default_settings(co, root);
        cfg.quiet = true;
        fA = fullfile(cfg.resultsDir, 'rev_ablation.mat');
        if ~exist(fA, 'file')
            fprintf('%s: no rev_ablation.mat, skipped\n', cn);
            continue
        end
        t = load(fA);
        AB = t.AB;
        P  = feval(['params_' cn]);
        M  = load_phase(cfg, 0);
        S5 = load_phase(cfg, 5);
        lim = S5.limits;
        lay = M.net.lay;
        xs  = M.eq.x;
        J0  = [P.inv.J0];
        Dn  = [P.inv.D];
        T   = cfg.layers.TsimAttack;
        hs  = cfg.layers.maxStepAttack;
        Tc  = cfg.screen.Tc;
        L   = AB.level(end);                 % D = Dnom
        b   = L.best;
        rs  = RandStream('mt19937ar', 'Seed', 11);
        x0  = xs + 1e-3 * unitvec(rs, numel(xs));
        Jcmd = @(tt) b.Jseq(1 + mod(floor(tt / b.dt), size(b.Jseq, 1)), :);
        fprintf('\n%s: attack %s on %s, period %.3g s, linear rho %.3f at D = Dnom; T = %.1f s, Tc = %.0f us\n', ...
                cn, b.family, mat2str(b.target), b.Tp, L.rhoMaxUndef, T, 1e6 * Tc);
        t0 = tic;
        mU = sim_metrics(P, lay, xs, x0, @(tt) [Jcmd(tt)', Dn'], T, min(hs, b.dt / 2));
        [tD, JD] = screened(Jcmd, J0, T, lim.Jbox, lim.gamma, lim.tauMax, Tc);
        Jdef = @(tt) JD(min(numel(tD), 1 + floor(tt / Tc)), :);
        mD = sim_metrics(P, lay, xs, x0, @(tt) [Jdef(tt)', Dn'], T, hs);
        fprintf(['   WITHOUT module: peak %.3g Hz, terminal %.3g Hz, RoCoF %.3g Hz/s, peak |i_f| %.3g pu, ' ...
                 'growth %.3g  -> %s\n'], mU.peakDf, mU.termDf, mU.rocofTw, mU.peakIf, mU.growth, verdict(mU));
        fprintf(['   WITH module:    peak %.3g Hz, terminal %.2g Hz, RoCoF %.3g Hz/s, peak |i_f| %.3g pu ' ...
                 '(after 0.2 s %.3g), growth %.2g  -> %s  (%.0f s)\n'], mD.peakDf, mD.termDf, mD.rocofTw, ...
                mD.peakIf, mD.peakIfAfter02, mD.growth, verdict(mD), toc(t0));
        R = struct('caseName', cn, 'attack', b, 'rhoLinear', L.rhoMaxUndef, 'undef', mU, 'def', mD, ...
                   'Tc', Tc, 'T', T);
        save(fullfile(cfg.resultsDir, 'rev_ablation_nl.mat'), 'R');
        summ{end + 1} = R; %#ok<AGROW>
    catch err
        fprintf(2, '%s FAILED: %s\n', cn, getReport(err));
    end
end
setenv('GFM_TC', '');
fprintf('\n===== SUMMARY: strongest inertia-only attack at NOMINAL damping, nonlinear model =====\n');
fprintf('%-9s %8s %14s %14s\n', 'case', 'lin rho', 'without', 'with module');
for k = 1:numel(summ)
    fprintf('%-9s %8.3f %14s %14s\n', summ{k}.caseName, summ{k}.rhoLinear, verdict(summ{k}.undef), ...
            verdict(summ{k}.def));
end
fprintf('*** REV_ABLATION_NL FINISHED %s ***\n', datestr(now));
diary('off');
end

% -------------------------------------------------------------------------
function s = verdict(m)
if ~m.ok || ~isfinite(m.growth) || m.growth > 10
    s = 'UNSTABLE';
elseif m.growth < 1
    s = 'stable';
else
    s = 'not decaying';
end
end

function m = sim_metrics(P, lay, xs, x0, cfun, T, maxStep)
fb = P.base.fb;
iw = lay.iOmega;
iI = lay.iVc - 2;
m = struct('ok', false, 'peakDf', Inf, 'termDf', Inf, 'rocofTw', Inf, 'peakIf', Inf, ...
           'peakIfAfter02', Inf, 'growth', Inf);
opt = odeset('MaxStep', maxStep, 'RelTol', 1e-6, 'AbsTol', 1e-9);
try
    [t, x] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), [0 T], x0, opt);
catch
    return
end
if any(~isfinite(x(:))) || t(end) < 0.999 * T
    return
end
m.ok = true;
df = fb * (x(:, iw) - xs(iw)');
dfa = max(abs(df), [], 2);
m.peakDf = max(dfa);
late = t >= T - 0.5;
m.termDf = max(dfa(late));
tg = (0:1e-3:T)';
dg = interp1(t, df, tg);
m.rocofTw = win_rocof(fb + dg, P.gridCode.Tw);
ifm = sqrt(x(:, iI(1, :)) .^ 2 + x(:, iI(2, :)) .^ 2);
m.peakIf = max(ifm(:));
m.peakIfAfter02 = max(max(ifm(t >= 0.2, :)));
e = vecnorm(x - xs', 2, 2);
m.growth = max(e(late)) / norm(x0 - xs);
end

function r = win_rocof(f, Tw)
nw = max(1, round(Tw / 1e-3));
if size(f, 1) <= nw
    r = NaN;
    return
end
r = max(max(abs(f(1 + nw:end, :) - f(1:end - nw, :)) / Tw));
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

function u = unitvec(rs, n)
u = randn(rs, n, 1);
u = u / norm(u);
end
