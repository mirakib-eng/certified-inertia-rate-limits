function out = s02_check(caseName, T)
%S02_CHECK  Review S02: the deployed certificate under the real digital
%   implementation - J held between updates (zero-order hold), jumps of at
%   most gamma_i * (measured interval), timing jitter, every inverter on its
%   own clock (asynchronous), and the damping D_i switched at random at
%   every update between its box corners.
%
%   out = s02_check('2inv')            all cases if no argument
%
%   THEORY (sampled-data Corollary 2, general form)
%   Inverter i updates at its own instants t_k (no common clock), with
%   intervals h_k in [hmin_i, hmax_i], and the module guarantees
%   |J(t_{k+1}) - J(t_k)| <= gamma_i * h_k (measured dt, Lemma 1).
%   Comparison curve J_lin,i: continuous, piecewise linear; the jump at
%   t_{k+1} is replaced by a ramp that starts h_k - hmin_i/2 before t_{k+1}
%   and ends hmin_i/2 after it. Its slope is <= gamma_i, the ramps never
%   overlap, and |J_held - J_lin| <= gamma_i (hmax_i - hmin_i/2).
%   V = x' P(J_lin) x is continuous (no jump at the updates) and, with the
%   rate certificate at J_lin and N_i as in dt_max_bound,
%       dV/dt <= (-2 alpha + sum_i N_i gamma_i (hmax_i - hmin_i/2) / Jmin_i^2) V.
%   P does not depend on D and A is affine in D, so D may jump at any time.
%   Condition:  sum_i N_i gamma_i (hmax_i - hmin_i/2) / Jmin_i^2 < 2 alpha.
%   Equal clocks, period Tc +- e:  Tc + 3 e < dtMax  ->  e_max = (dtMax - Tc)/3.
%   No jitter (e = 0): Tc < dtMax (Corollary 2). Unknown jitter (hmin -> 0):
%   hmax < dtMax / 2.
%
%   CHECK (linear network model in the certificate's scaled coordinates)
%   Bang-bang attack commands (box ends, random dwell 20-200 ms) through the
%   rate limiter, D at random corners at every update, clocks Tc +- e
%   with e = 0, e_max and 2 e_max (the last is outside the theory). V is
%   evaluated at every event; the theory says V(t) <= V(0) exp(-2 a_g t)
%   with a_g = alpha - sum_i N_i gamma_i (hmax - hmin/2) / (2 Jmin_i^2).
%
%   OUTPUT results/<case>/s02_check.mat, printed table

if nargin < 1 || isempty(caseName)
    caseName = {'2inv', 'cigreLV', 'cigreLV4'};
end
if ischar(caseName)
    caseName = {caseName};
end
if nargin < 2
    T = 2;
end
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
for c = 1:numel(caseName)
    out.(matlab.lang.makeValidName(caseName{c})) = one_case(root, caseName{c}, T);
end
end

function O = one_case(root, cn, T)
co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
P   = feval(['params_' cn]);
S5  = load_phase(cfg, 5);
lim = S5.limits;
c   = lim.cert;
bd  = S5.dtBound;
nI  = P.nInv;
Tc  = cfg.screen.Tc;
al  = c.alpha;
N   = bd.N;
g   = lim.gamma(:)';
Jb  = lim.Jbox;
Jmin = Jb(:, 1)';
K   = sum(N .* g ./ Jmin .^ 2);
dtMax = 4 * al / K;
eMax = max(0, (dtMax - Tc) / 3);
DV  = d_vertices(cfg, P);
AqV = c.AqzV;
% Aq_i depends only on D_i: corner index for (inverter i, low/high D)
corner = zeros(nI, 2);
for i = 1:nI
    lo = find(DV(:, i) == min(DV(:, i)), 1);
    hi = find(DV(:, i) == max(DV(:, i)), 1);
    corner(i, :) = [lo hi];
end
fprintf('\n=== S02 sampled-data check: %s ===\n', cn);
fprintf('alpha %.4f 1/s, N %s, gamma %s s/s, dtMax %.1f us, Tc %.0f us -> jitter tolerance e_max = %.1f us\n', ...
        al, mat2str(N, 4), mat2str(g, 3), 1e6 * dtMax, 1e6 * Tc, 1e6 * eMax);
es = [0, eMax, 2 * eMax];
lab = {'no jitter', 'jitter e_max', 'jitter 2 e_max (outside theory)'};
rows = struct('label', {}, 'e_us', {}, 'aGuaranteed', {}, 'aObserved', {}, 'ratioMax', {}, ...
              'nIncrease', {}, 'nEvents', {});
rs = RandStream('mt19937ar', 'Seed', 3);
for m = 1:numel(es)
    e = es(m);
    hmax = Tc + e;
    hmin = Tc - e;
    aG = al - K * (hmax - hmin / 2) / 2;
    % ---- event times and applied J of every inverter (own clocks) ----
    ev = cell(1, nI);
    Jv = cell(1, nI);
    Dk = cell(1, nI);
    for i = 1:nI
        n  = ceil(T / hmin) + 2;
        h  = Tc + e * (2 * rand(rs, n, 1) - 1);
        tk = [0; cumsum(h)];
        tk = tk(tk <= T);
        tk(1) = rand(rs) * Tc;             % random phase between the clocks
        tk = [0; tk(2:end) + tk(1)];
        tk = tk(tk <= T);
        J  = zeros(numel(tk), 1);
        J(1) = P.inv(i).J0;
        tgt = Jb(i, 1 + (rand(rs) > 0.5));
        tSw = 0.02 + 0.18 * rand(rs);
        for k = 2:numel(tk)
            if tk(k) >= tSw
                tgt = Jb(i, 1 + (tgt == Jb(i, 1)));
                tSw = tk(k) + 0.02 + 0.18 * rand(rs);
            end
            stp = g(i) * (tk(k) - tk(k - 1));          % measured interval
            J(k) = J(k - 1) + max(-stp, min(stp, tgt - J(k - 1)));
        end
        ev{i} = tk;
        Jv{i} = J;
        Dk{i} = 1 + (rand(rs, numel(tk), 1) > 0.5);   % D corner at every update
    end
    allT = unique([cell2mat(ev(:)); T]);
    % ---- simulate z' = A(J_held, D) z exactly between events ----
    nz = size(c.A0z, 1);
    z  = randn(rs, nz, 1);
    z  = z / norm(z);
    V  = zeros(numel(allT), 1);
    V(1) = z' * cert_storage(c, jlin(ev, Jv, 0, hmin, g), true) * z;
    nInc = 0;
    for k = 1:numel(allT) - 1
        t0 = allT(k);
        A  = c.A0z;
        for i = 1:nI
            idx = find(ev{i} <= t0 + 1e-12, 1, 'last');
            A = A + AqV{corner(i, Dk{i}(idx))}{i} / Jv{i}(idx);
        end
        z = expm(A * (allT(k + 1) - t0)) * z;
        PJ = cert_storage(c, jlin(ev, Jv, allT(k + 1), hmin, g), true);
        V(k + 1) = z' * ((PJ + PJ') / 2) * z;
        if V(k + 1) > V(k) * (1 + 1e-9)
            nInc = nInc + 1;
        end
    end
    tt = allT;
    ratio = V ./ (V(1) * exp(-2 * aG * tt));
    aObs = -log(V(end) / V(1)) / (2 * tt(end));
    r = struct('label', lab{m}, 'e_us', 1e6 * e, 'aGuaranteed', aG, 'aObserved', aObs, ...
               'ratioMax', max(ratio), 'nIncrease', nInc, 'nEvents', numel(allT));
    rows(end + 1) = r; %#ok<AGROW>
    fprintf(['  %-32s e = %5.1f us: guaranteed decay %.4f 1/s, observed %.4f 1/s, ' ...
             'max V/(V0 e^{-2 a_g t}) = %.3f (<= 1 required), V increases at %d of %d events\n'], ...
            r.label, r.e_us, r.aGuaranteed, r.aObserved, r.ratioMax, r.nIncrease, r.nEvents);
end
O = struct('caseName', cn, 'alpha', al, 'N', N, 'gamma', g, 'dtMax', dtMax, 'Tc', Tc, ...
           'eMax', eMax, 'T', T, 'rows', rows);
save(fullfile(cfg.resultsDir, 's02_check.mat'), 'O');
end

function J = jlin(ev, Jv, t, hmin, g) %#ok<INUSD>
% Comparison curve: the jump at t_{k+1} becomes a ramp on
% [t_{k+1} - (h_k - hmin/2), t_{k+1} + hmin/2].
nI = numel(ev);
J = zeros(1, nI);
b = hmin / 2;
for i = 1:nI
    tk = ev{i};
    Jk = Jv{i};
    k = find(tk <= t + b, 1, 'last');     % last update whose ramp may have started
    J(i) = Jk(1);
    if isempty(k)
        continue
    end
    % ramp of update k (if any) and of update k+1 (may already have started)
    J(i) = Jk(k);
    if k >= 2
        hk = tk(k) - tk(k - 1);
        s0 = tk(k) - (hk - b);
        s1 = tk(k) + b;
        if t < s1
            J(i) = Jk(k - 1) + (Jk(k) - Jk(k - 1)) * max(0, (t - s0)) / (s1 - s0);
        end
    end
    if k < numel(tk)
        hk = tk(k + 1) - tk(k);
        s0 = tk(k + 1) - (hk - b);
        if t > s0
            s1 = tk(k + 1) + b;
            J(i) = Jk(k) + (Jk(k + 1) - Jk(k)) * min(1, (t - s0) / (s1 - s0));
        end
    end
end
end
