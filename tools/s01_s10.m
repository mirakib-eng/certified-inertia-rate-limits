function O = s01_s10(caseName, which)
%S01_S10  Review S01 (continuous-domain certificate) and S10 (one robust
%   certificate for several networks), with cont_rate_cert.
%
%   O = s01_s10('2inv')                 both, one case
%   O = s01_s10('cigreLV4', {'S01'})    S01 only
%
%   S01  1. the DEPLOYED limits (J box, gamma_i, damping box) with the
%           deployed decay rate alpha; if that is infeasible, the largest
%           alpha (bisection) - then the rigorous N_i and dtMax (Corollary 2)
%        2. the largest equal rate gamma that is certified for stability
%           alone (alpha = 0), to compare with the gridded 31-34 s/s
%   S10  the deployed limits with ONE storage for the nominal network and
%        the 4 corners of the line/load test (lines x0.7/x1.3 with loads
%        x0.5/x1.5): largest alpha (bisection), dtMax
%
%   OUTPUT results/<case>/s01_s10.mat, log results/s01_log_<case>.txt

if nargin < 2 || isempty(which)
    which = {'S01', 'S10'};
end
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
ensure_yalmip(root);
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
cfg.quiet = true;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s01_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
lim = S5.limits;
Jb  = lim.Jbox;
gam = lim.gamma(:)';
aDep = lim.cert.alpha;
Tc  = cfg.screen.Tc;
fOut = fullfile(cfg.resultsDir, 's01_s10.mat');
if exist(fOut, 'file')
    tmp = load(fOut, 'O');
    O = tmp.O;
else
    O = struct('caseName', caseName);
end
fprintf('\n=== S01/S10 continuous certificate: %s | gamma %s s/s, deployed alpha %.4f, Tc %.0f us ===\n', ...
        caseName, mat2str(gam, 3), aDep, 1e6 * Tc);
nets = {M.net};
if any(strcmp(which, 'S01'))
    t0 = tic;
    [c, aBest, hist] = best_alpha(cfg, P, nets, Jb, gam, aDep);
    O.S01.deployed = summary(c, aBest, hist, Tc);
    report('S01 deployed limits, nominal network', O.S01.deployed);
    % stability only: largest equal gamma
    lo = 0;
    hi = 64;
    okLo = [];
    for it = 1:8
        mid = (lo + hi) / 2;
        cm = cont_rate_cert(cfg, P, nets, Jb, mid * ones(1, P.nInv), 0, struct('feasOnly', true));
        fprintf('   stability only: gamma %.2f s/s -> %s (%.0f s)\n', mid, tf(cm.solveInfo.ok), cm.solveInfo.time_s);
        if cm.solveInfo.ok
            lo = mid;
            okLo = cm;
        else
            hi = mid;
        end
    end
    O.S01.gammaStabilityOnly = lo;
    O.S01.gammaStabilityOnlyUpper = hi;
    O.S01.gammaGridded = S5.limits.cert.gamma;      % for reference
    fprintf('   S01: largest equal rate certified on the WHOLE box (stability only): %.2f s/s (next tried %.2f fails)\n', lo, hi);
    O.S01.time_s = toc(t0);
    save(fOut, 'O');
end
if any(strcmp(which, 'S10'))
    t0 = tic;
    corners = [0.7 0.5; 0.7 1.5; 1.3 0.5; 1.3 1.5];
    cq = cfg;
    cq.check.nProp1 = 0;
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
        eqv = equilibrium(cq, Pv);
        nets{end + 1} = build_network(cq, Pv, eqv); %#ok<AGROW>
    end
    [c, aBest, hist] = best_alpha(cfg, P, nets, Jb, gam, aDep);
    O.S10.networks = [1 1; corners];
    O.S10.result = summary(c, aBest, hist, Tc);
    report('S10 ONE storage for nominal + 4 corner networks', O.S10.result);
    O.S10.time_s = toc(t0);
    save(fOut, 'O');
end
fprintf('Saved %s\n', fOut);
end

function [best, aBest, hist] = best_alpha(cfg, P, nets, Jb, gam, aDep)
% deployed alpha first; else bisection on alpha in [0, aDep]
hist = zeros(0, 3);
c = cont_rate_cert(cfg, P, nets, Jb, gam, aDep);
hist(end + 1, :) = [aDep, c.solveInfo.ok, c.solveInfo.time_s];
fprintf('   alpha %.4f -> %s (%.0f s)\n', aDep, tf(c.solveInfo.ok), c.solveInfo.time_s);
if c.solveInfo.ok
    best = c;
    aBest = aDep;
    return
end
c0 = cont_rate_cert(cfg, P, nets, Jb, gam, 0);
hist(end + 1, :) = [0, c0.solveInfo.ok, c0.solveInfo.time_s];
fprintf('   alpha 0 -> %s (%.0f s)\n', tf(c0.solveInfo.ok), c0.solveInfo.time_s);
best = c0;
aBest = 0;
if ~c0.solveInfo.ok
    return
end
lo = 0;
hi = aDep;
for it = 1:6
    mid = (lo + hi) / 2;
    cm = cont_rate_cert(cfg, P, nets, Jb, gam, mid);
    hist(end + 1, :) = [mid, cm.solveInfo.ok, cm.solveInfo.time_s]; %#ok<AGROW>
    fprintf('   alpha %.4f -> %s (%.0f s)\n', mid, tf(cm.solveInfo.ok), cm.solveInfo.time_s);
    if cm.solveInfo.ok
        lo = mid;
        best = cm;
        aBest = mid;
    else
        hi = mid;
    end
end
end

function s = summary(c, a, hist, Tc)
s = struct('feasible', c.solveInfo.ok, 'alpha', a, 'deltaZ', NaN, 'Nrig', c.Nrig, 'dtMax', c.dtMax, ...
           'dtMaxOK', c.dtMax >= Tc, 'worstCheck', c.worstCheck, 'verified', c.verified, ...
           'history', hist, 'solveText', c.solveInfo.text);
if c.solveInfo.ok
    s.deltaZ = c.deltaZ;
    s.cert = rmfield(c, intersect(fieldnames(c), {'AqzV', 'Aqz', 'A0z'}));
end
end

function report(name, s)
fprintf(['   %s: feasible %s, alpha %.4f 1/s, rigorous N %s, dtMax %.1f us (%s Tc), ' ...
         'code test on 500 random points %.1e, verified %s\n'], name, tf(s.feasible), s.alpha, ...
        mat2str(s.Nrig, 4), 1e6 * s.dtMax, tf(s.dtMaxOK, '>=', '<'), s.worstCheck, tf(s.verified));
end

function s = tf(b, y, n)
if nargin < 2
    y = 'yes';
    n = 'NO';
end
if b
    s = y;
else
    s = n;
end
end

function ensure_yalmip(root)
if exist('sdpsettings', 'file') ~= 2
    f = dir(fullfile(root, '**', 'sdpsettings.m'));
    if ~isempty(f)
        p = genpath(fileparts(f(1).folder));
        parts = strsplit(p, pathsep);
        parts = parts(~contains(parts, [filesep '.git']));
        addpath(strjoin(parts, pathsep));
    end
end
end
