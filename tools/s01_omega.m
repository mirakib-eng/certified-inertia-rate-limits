function O = s01_omega(caseName)
%S01_OMEGA  RIGOROUS region Omega with the Theorem-3-tuned continuous storage
%   (results/<case>/s01f.mat) and the rigorous Taylor constant of lg_rigorous.
%
%   On the box (every J, |dJ/dt| <= gamma, every D) the certificate gives
%       dV/dt <= -2 alpha V + 2 xi' P(J) g(xi),   |g(xi)| <= Lg(r) |xi|^2  (|xi| <= r)
%   so with eps = min eig P(J), lamBar = max eig P(J) (box corners / breakpoint
%   grid, exact: P affine in J on every cell, min eig concave, max eig convex)
%       dV/dt <= -2 alpha eps |xi|^2 + 2 lamBar Lg |xi|^3 < 0   for 0 < |xi| < r*,
%       r* = alpha eps / (lamBar Lg(r)).
%   The largest r <= cfg.region.r with r <= r*(r) is found by bisection. Then
%   Omega = {V <= c}, c = min(eps r^2, cSat) is invariant, every trajectory
%   in it decays, and no current limit is reached: a PROOF, no sampling.
%   The sampled level set of s01_perf (larger) is kept as an estimate.
%
%   CHECKS printed: f(x0) ~ 0 and the jet gradient = finite-difference
%   Jacobian (the jet model is the same model), and sampled |g|/|xi|^2 <= Lg.
%   OUTPUT results/<case>/s01_omega.mat, log results/s01_omega_log_<case>.txt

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
diary(fullfile(root, 'results', ['s01_omega_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
net = M.net;
lay = net.lay;
nInv = P.nInv;
x0  = M.eq.x(:);
Ed  = M.eq.Ed(:);
t   = load(fullfile(cfg.resultsDir, 's01f.mat'));
c   = t.O.cert;
Jb  = c.Jbox;
al  = c.alpha;
[PJ, T] = storage_fun(c, nInv);
fprintf('\n=== Rigorous region Omega (Theorem-3-tuned continuous storage): %s ===\n', caseName);

% storage numbers, exact on the corner / breakpoint grid
Gc = grid_of(T);
lamBar = 0;
epsv = Inf;
ell1 = 0;
for g = 1:size(Gc, 1)
    Pm = PJ(Gc(g, :));
    ev = eig(Pm);
    lamBar = max(lamBar, max(ev));
    epsv = min(epsv, min(ev));
    ell1 = max(ell1, Ed' * Pm * Ed);
end
% current-limit level (as region_omega / s01_perf)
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

% ---- checks of the jet model ----
Jmin = Jb(:, 1);
Dn = net.Dnom(:);
L0 = lg_rigorous(P, lay, x0, Jmin, Dn, cfg.region.r);
f0 = vsm_nonlinear(0, x0, [Jmin, Dn], P, lay);
Afd = zeros(net.nx);
h = 1e-6;
for j = 1:net.nx
    e = zeros(net.nx, 1);
    e(j) = h;
    Afd(:, j) = (vsm_nonlinear(0, x0 + e, [Jmin, Dn], P, lay) - vsm_nonlinear(0, x0 - e, [Jmin, Dn], P, lay)) / (2 * h);
end
errF = norm(L0.f0 - f0);
errA = norm(L0.A0 - Afd) / norm(Afd);
fprintf('   check: |f_jet(x0) - f(x0)| = %.1e, |f(x0)| = %.1e, Jacobian rel. error %.1e\n', errF, norm(f0), errA);

% ---- P-shaped coordinates w = T xi, T = chol(P(J centre)) ----
% V = w' Q(J) w with Q = T^-T P T^-1; e1 = min eig Q, e2 = max eig Q (grid, exact).
% dV/dt <= -2 alpha V + 2 xi' P g <= -2 alpha V + 2 sqrt(V) sqrt(e2) |T g|,
% |T g| <= Lg(rho) |w|^2 <= Lg V / e1   on |w| <= rho, so dV/dt < 0 for
% sqrt(V) < alpha e1 / (sqrt(e2) Lg(rho)); and V <= e1 rho^2 keeps |w| <= rho.
Jc = mean(Jb, 2)';
T = chol(PJ(Jc));
Ti = inv(T);
e1 = Inf;
e2 = 0;
for g = 1:size(Gc, 1)
    Q = Ti' * PJ(Gc(g, :)) * Ti;
    ev = eig((Q + Q') / 2);
    e1 = min(e1, min(ev));
    e2 = max(e2, max(ev));
end
cOf = @(rho) min((al * e1 / (sqrt(e2) * lg_of(P, lay, x0, Jmin, Dn, rho, T)))^2, e1 * rho^2);
rhos = exp(linspace(log(1e-6), log(10), 57));
cs = arrayfun(cOf, rhos);
[cBest, kb] = max(cs);
lo = log(rhos(max(1, kb - 1)));
hi = log(rhos(min(numel(rhos), kb + 1)));
for it = 1:40                                % golden-section refinement on log(rho)
    m1 = lo + 0.382 * (hi - lo);
    m2 = lo + 0.618 * (hi - lo);
    if cOf(exp(m1)) >= cOf(exp(m2))
        hi = m2;
    else
        lo = m1;
    end
end
rho = exp((lo + hi) / 2);
if cOf(rho) < cBest
    rho = rhos(kb);
end
Lr = lg_rigorous(P, lay, x0, Jmin, Dn, rho, T);
r = rho;

% ---- sampled sanity check of |T g| <= Lg |w|^2 (at radii where the
% subtraction is numerically meaningful; Lg grows with the radius) ----
rhoS = max(rho, 1e-2);
LgS = lg_of(P, lay, x0, Jmin, Dn, rhoS, T);
DV = d_vertices(cfg, P);
rs = RandStream('mt19937ar', 'Seed', 21);
ratio = 0;
for k = 1:1000
    J = Jb(:, 1) + rand(rs, nInv, 1) .* (Jb(:, 2) - Jb(:, 1));
    Dv = DV(randi(rs, size(DV, 1)), :)';
    Aq = net_Aq(net, Dv');
    A = net.Anet0;
    for i = 1:nInv
        A = A + Aq{i} / J(i);
    end
    d = randn(rs, net.nx, 1);
    for sc = [1, 0.5, 0.2]
        w = sc * rhoS * d / norm(d);
        xi = Ti * w;
        gk = vsm_nonlinear(0, x0 + xi, [J, Dv], P, lay) - vsm_nonlinear(0, x0, [J, Dv], P, lay) - A * xi;
        ratio = max(ratio, norm(T * gk) / norm(w)^2);
    end
end
epsv = e1;
lamBar = e2;
cRig = min(cOf(rho), cSat);
O = struct('caseName', caseName, 'alpha', al, 'eps', epsv, 'lamBar', lamBar, 'ell1', ell1, ...
           'Lg', Lr.Lg, 'LgSampledMax', ratio, 'LgAtSample', LgS, 'rhoSample', rhoS, 'r', r, 'cSat', cSat, 'c', cRig, ...
           'rOmegaW', sqrt(cRig / e2), 'dPOmega', sqrt(cRig / ell1), 'errA', errA, 'errF', errF);
fprintf(['   P-shaped coordinates: Q(J) eigenvalues in [%.3g, %.3g] on the box\n' ...
         '   rigorous Lg %.3g on |w| <= %.3g; c = %.3g (current-limit level %.3g), alpha %.3f\n' ...
         '   check at |w| <= %.3g: rigorous Lg %.3g >= sampled max |Tg|/|w|^2 %.3g (ratio %.2f)\n' ...
         '   RIGOROUS Omega: load steps up to %.3g pu start inside\n'], ...
        e1, e2, Lr.Lg, rho, cRig, cSat, al, rhoS, LgS, ratio, LgS / max(ratio, eps), O.dPOmega);
if ratio > LgS * (1 + 1e-9)
    fprintf('   *** WARNING: a sample exceeds the rigorous bound: check the jet model ***\n');
end
save(fullfile(cfg.resultsDir, 's01_omega.mat'), 'O');
end

function L = lg_of(P, lay, x0, Jmin, Dn, r, T)
out = lg_rigorous(P, lay, x0, Jmin, Dn, r, T);
L = out.Lg;
end

function [PJ, T] = storage_fun(c, nInv)
Si = diag(1 ./ diag(c.S));
if isfield(c, 'Wz')
    T = c.breaks;
    PJ = @(J) sym2(Si' * pw_storage(c, J) * Si);
else
    T = arrayfun(@(i) c.Jbox(i, :), 1:nInv, 'UniformOutput', false);
    PJ = @(J) sym2(Si' * aff_storage(c, J) * Si);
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

function X = sym2(X)
X = (X + X') / 2;
end

function G = grid_of(T)
G = T{1}(:);
for i = 2:numel(T)
    G = [repmat(G, numel(T{i}), 1), kron(T{i}(:), ones(size(G, 1), 1))];
end
end
