function O = s01_perf(caseName, srcFile)
%S01_PERF  Theorem 3 (peak |df| and RoCoF after a load step) and the region
%   Omega, recomputed with the CONTINUOUS-domain storage of review S01
%   (2inv, cigreLV: results/<case>/s01b.mat; cigreLV4: s01e.mat).
%
%   THEOREM 3, every gain now rigorous on the whole J box:
%     ell1    = max_J Ed' P(J) Ed           P affine in J on each segment -> grid of
%                                           breakpoints and box corners (exact)
%     mu_df   = max_J h P(J)^-1 h'          convex in P -> same corners (exact)
%     mu_roc  = max_{J,D} a(D) P(J)^-1 a(D)' / J_i^2   (RoCoF row a/J_i)
%               the J_i range is cut into K segments; on each, the convex part
%               is maximised at the corners and 1/J_i^2 by its left end:
%               a rigorous UPPER bound, converging as K grows (K = 400,
%               geometric; the sampled maximum is printed for comparison)
%   peaks and dPmaxCert with the same formulas as perf_cert.
%
%   REGION OMEGA: the storage-dependent numbers (lambda bounds, ell1, the
%   current-limit level cSat) are exact at the corners; the nonlinear part
%   (dV/dt < 0 on the level set) is still checked on samples, as before.
%
%   OUTPUT results/<case>/s01_perf.mat, log results/s01_perf_log_<case>.txt

root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
cfg.quiet = true;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s01_perf_log_' caseName '.txt']));   % appends
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S3  = load_phase(cfg, 3);
S5  = load_phase(cfg, 5);
net = M.net;
nInv = P.nInv;
fb  = P.base.fb;
Ed  = M.eq.Ed(:);
iw  = net.lay.iOmega;

% ---- continuous storage, physical coordinates ----
if nargin >= 2 && ~isempty(srcFile)
    t = load(fullfile(cfg.resultsDir, [srcFile '.mat']));
    c = t.O.cert;
    src = [srcFile ' (storage tuned for Theorem 3)'];
elseif exist(fullfile(cfg.resultsDir, 's01e.mat'), 'file') && strcmp(caseName, 'cigreLV4')
    t = load(fullfile(cfg.resultsDir, 's01e.mat'));
    k = find(cellfun(@(r) r.ok && r.withNbound, t.O.runs), 1);
    c = t.O.runs{k}.cert;
    src = 's01e (per-inverter lower-bound form)';
else
    t = load(fullfile(cfg.resultsDir, 's01b.mat'));
    c = t.O.cert;
    src = 's01b';
end
[PJ, dPJ, T] = storage_fun(c, nInv);
Jb = c.Jbox;
gam = c.gamma(:)';
fprintf('\n=== Theorem 3 and region Omega with the continuous storage: %s (%s) ===\n', caseName, src);

% corner grid: box corners x breakpoints
Gc = grid_of(T);
ell1 = 0;
muDf = zeros(nInv, 1);
lamBar = 0;
epsv = Inf;
for g = 1:size(Gc, 1)
    Pm = PJ(Gc(g, :));
    ell1 = max(ell1, Ed' * Pm * Ed);
    ev = eig(Pm);
    lamBar = max(lamBar, max(ev));
    epsv = min(epsv, min(ev));
    for i = 1:nInv
        h = net.H.df(i, :);
        muDf(i) = max(muDf(i), h * (Pm \ h'));
    end
end

% RoCoF rows at the two damping ends of inverter i
DV = d_vertices(cfg, P);
Db = [min(DV, [], 1); max(DV, [], 1)]';
arow = cell(nInv, 2);
for i = 1:nInv
    for e = 1:2
        Dv = net.Dnom;
        Dv(i) = Db(i, e);
        Aq = net_Aq(net, Dv);
        arow{i, e} = fb * Aq{i}(iw(i), :);
    end
end
K = 400;
muRoc = zeros(nInv, 1);
muRocSampled = zeros(nInv, 1);
for i = 1:nInv
    seg = unique([geomspace(Jb(i, 1), Jb(i, 2), K + 1), T{i}(:)']);
    others = setdiff(1:nInv, i);
    To = T(others);
    Go = grid_of(To);                          % corners of the other inverters
    ub = 0;
    for s = 1:numel(seg) - 1
        best = 0;
        for jj = [seg(s), seg(s + 1)]
            for g = 1:max(1, size(Go, 1))
                J = zeros(1, nInv);
                J(i) = jj;
                if ~isempty(others)
                    J(others) = Go(g, :);
                end
                Pm = PJ(J);
                for e = 1:2
                    a = arow{i, e};
                    best = max(best, a * (Pm \ a'));
                end
            end
        end
        ub = max(ub, best / seg(s)^2);
    end
    muRoc(i) = ub;
    % sampled value, for comparison
    rs = RandStream('mt19937ar', 'Seed', 5);
    for k2 = 1:2000
        J = Jb(:, 1)' + rand(rs, 1, nInv) .* (Jb(:, 2) - Jb(:, 1))';
        Pm = PJ(J);
        for e = 1:2
            a = arow{i, e};
            muRocSampled(i) = max(muRocSampled(i), a * (Pm \ a') / J(i)^2);
        end
    end
end
EdW = abs(Ed(iw));
dfPU = fb * EdW(:) + sqrt(ell1 * muDf);
rocPU = sqrt(ell1 * muRoc);
rocWinPU = min(rocPU, 2 * sqrt(ell1 * muDf) / P.gridCode.Tw);
dP = P.gridCode.dPmax;
O.caseName = caseName;
O.source = src;
O.ell1 = ell1;
O.muDf = muDf;
O.muRoc = muRoc;
O.muRocSampled = muRocSampled;
O.peakCert = dP * [dfPU, rocWinPU];
O.dPmaxCert = min([P.gridCode.dfMax ./ dfPU(:)'; P.gridCode.rocofMax ./ rocWinPU(:)'], [], 'all');
O.dPmax = dP;
O.old = struct('peakCert', S3.perf.peakCert, 'dPmaxCert', min(S3.perf.dPmaxCert(:)));
fprintf(['   Theorem 3 (rigorous on the box): at dP = %.3g pu |df| <= %s Hz, RoCoF <= %s Hz/s; ' ...
         'dPmax_cert = %.3g pu\n'], dP, mat2str(O.peakCert(:, 1)', 3), mat2str(O.peakCert(:, 2)', 3), O.dPmaxCert);
fprintf('   (gridded storage: |df| <= %s Hz, RoCoF <= %s Hz/s, dPmax_cert = %.3g pu)\n', ...
        mat2str(S3.perf.peakCert(:, 1)', 3), mat2str(S3.perf.peakCert(:, 2)', 3), min(S3.perf.dPmaxCert(:)));
fprintf('   RoCoF gain: rigorous bound %s vs sampled max %s (ratio %s)\n', mat2str(muRoc', 4), ...
        mat2str(muRocSampled', 4), mat2str((muRoc ./ muRocSampled)', 4));

% ---- region Omega with the continuous storage ----
lay = net.lay;
x0 = M.eq.x;
ifMax = 0;
Esel = cell(1, nInv);
for i = 1:nInv
    s = lay.subs{i};
    o = double(~s.isRef);
    ifMax = max(ifMax, norm(x0(s.ix([8 9] + o))));
    E = zeros(2, net.nx);
    E(1, s.ix(8 + o)) = 1;
    E(2, s.ix(9 + o)) = 1;
    Esel{i} = E;
end
rSat = min([P.inv.Imax]) - ifMax;
cSat = Inf;
for g = 1:size(Gc, 1)
    Pm = PJ(Gc(g, :));
    for i = 1:nInv
        cSat = min(cSat, rSat^2 / max(eig(Esel{i} * (Pm \ Esel{i}'))));
    end
end
cLev = level_search(cfg, P, M, PJ, dPJ, Jb, gam, cSat, DV);
O.region = struct('lamBar', lamBar, 'eps', epsv, 'rSat', rSat, 'cSat', cSat, 'c', cLev, ...
                  'rOmega', sqrt(cLev / lamBar), 'dPOmega', sqrt(cLev / ell1), 'decay', c.alpha);
O.region.old = S3.omega;
fprintf(['   region Omega: c = %.3g (current-limit level %.3g, exact), rOmega %.3g pu, load steps up to ' ...
         '%.3g pu start inside, decay %.3g 1/s (gridded storage: rOmega %.3g pu, %.3g pu)\n'], cLev, cSat, ...
        O.region.rOmega, O.region.dPOmega, c.alpha, S3.omega.rOmega, S3.omega.dPOmega);
if nargin >= 2 && ~isempty(srcFile)
    save(fullfile(cfg.resultsDir, ['s01_perf_' srcFile '.mat']), 'O');
else
    save(fullfile(cfg.resultsDir, 's01_perf.mat'), 'O');
end
end

function c = level_search(cfg, P, M, PJ, dPJ, Jb, gam, cSat, DVr)
% largest level c <= cSat with dV/dt < 0 at sampled points of {V <= c}
% (nonlinear model, worst rate sign and damping corner), as region_omega
net = M.net;
lay = net.lay;
nInv = P.nInv;
x0 = M.eq.x;
Ed = M.eq.Ed(:);
nx = net.nx;
rs = RandStream('mt19937ar', 'Seed', 13);
nS = cfg.region.nLevel;
Js = Jb(:, 1)' + rand(rs, nS, nInv) .* (Jb(:, 2) - Jb(:, 1))';
U = randn(rs, nx, nS);
U = U ./ vecnorm(U);
sc = [ones(1, floor(nS / 2)), rand(rs, 1, nS - floor(nS / 2))];
dirEd = mod(1:nS, 10) == 0;
sgn = 2 * (rand(rs, 1, nS) > 0.5) - 1;
    function ok = level_ok(cc)
        ok = true;
        for kk = 1:nS
            Jk = Js(kk, :);
            Pk = PJ(Jk);
            if dirEd(kk)
                xk = sgn(kk) * sc(kk) * sqrt(cc / (Ed' * Pk * Ed)) * Ed;
            else
                Rk = chol(Pk);
                xk = sc(kk) * sqrt(cc) * (Rk \ U(:, kk));
            end
            Vrate = 0;
            for ii = 1:nInv
                Vrate = Vrate + gam(ii) * abs(xk' * dPJ(Jk, ii) * xk);
            end
            Vd = -Inf;
            for dd = 1:size(DVr, 1)
                fk = vsm_nonlinear(0, x0 + xk, [Jk(:), DVr(dd, :)'], P, lay);
                Vd = max(Vd, Vrate + 2 * xk' * Pk * fk);
            end
            if ~(Vd < 0)
                ok = false;
                return
            end
        end
    end
if level_ok(cSat)
    c = cSat;
    return
end
lo = log(cSat) - 60;
hi = log(cSat);
if ~level_ok(exp(lo))
    c = 0;
    return
end
for it = 1:cfg.region.nBisect
    mid = (lo + hi) / 2;
    if level_ok(exp(mid))
        lo = mid;
    else
        hi = mid;
    end
end
c = exp(lo);
end

function [PJ, dPJ, T] = storage_fun(c, nInv)
% physical P(J) and dP/dJ_i for the continuous certificates
Si = diag(1 ./ diag(c.S));
if isfield(c, 'Wz')
    T = c.breaks;
    PJ = @(J) sym2(Si' * pw_storage(c, J) * Si);
    dPJ = @(J, i) sym2(Si' * pw_slope(c, i, J(i)) * Si);
else
    T = arrayfun(@(i) c.Jbox(i, :), 1:nInv, 'UniformOutput', false);
    PJ = @(J) sym2(Si' * aff_storage(c, J) * Si);
    dPJ = @(J, i) sym2(Si' * c.Pzk{i} * Si);
end
end

function P = aff_storage(c, J)
P = c.Pz0;
for i = 1:numel(J)
    P = P + J(i) * c.Pzk{i};
end
end

function P = pw_storage(c, J)
P = c.Pz0;
for i = 1:numel(J)
    t = c.breaks{i};
    s = min(numel(t) - 1, max(1, find(J(i) >= t, 1, 'last')));
    a = (J(i) - t(s)) / (t(s + 1) - t(s));
    P = P + (1 - a) * c.Wz{i}{s} + a * c.Wz{i}{s + 1};
end
end

function B = pw_slope(c, i, J)
t = c.breaks{i};
s = min(numel(t) - 1, max(1, find(J >= t, 1, 'last')));
B = (c.Wz{i}{s + 1} - c.Wz{i}{s}) / (t(s + 1) - t(s));
end

function X = sym2(X)
X = (X + X') / 2;
end

function G = grid_of(T)
if isempty(T)
    G = zeros(1, 0);
    return
end
G = T{1}(:);
for i = 2:numel(T)
    G = [repmat(G, numel(T{i}), 1), kron(T{i}(:), ones(size(G, 1), 1))];
end
end

function v = geomspace(a, b, n)
v = exp(linspace(log(a), log(b), n));
end
