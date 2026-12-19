function omega = region_omega(cfg, P, M, p2, netcheck) %#ok<INUSD>
%REGION_OMEGA  Certified region Omega for the nonlinear model (Corollary 1).
%
%   omega = region_omega(cfg, P, M, p2, netcheck)
%
%   alpha  = delta of the network certificate, eps = min lambda_min(P),
%            lamBar = max lambda_max(P) over the J box, with the
%            centralised storage P(J) = P0 + sum J_i P_i at the deployed budgets (Phase 2 certDeploy)
%   Lg     ||g(xi, J)|| <= Lg ||xi||^2 for ||xi|| <= r, where g is the
%          Taylor remainder f(x* + xi) - A(J) xi of vsm_nonlinear.
%          ESTIMATED by sampling (cfg.region.nSample points); a rigorous
%          bound needs an interval/Lipschitz analysis - state this.
%   rStar  = min(r, alpha / (4 lamBar Lg))
%   rSat   = Imax - largest |i_f*| (no current limit reached inside)
%   rBar   = min(rStar, rSat),  rOmega = rBar sqrt(eps / lamBar)
%   decay  = alpha / (2 lamBar)  (exponential rate in Theorem 2)
%   This Euclidean chain is very conservative (lamBar/eps and Lg are taken
%   separately); it is kept as omega.rOmegaEuclid.
%
%   LEVEL-SET ESTIMATE (used when the deployed storage has a decay rate):
%   Omega = {xi : xi' P(J) xi <= c}. c is the largest level for which
%       dV/dt = sum_i gamma_i |xi' P_i xi| + 2 xi' P(J) f(x* + xi, J, D) < 0
%   (worst rate vertex and worst damping corner, nonlinear model vsm_nonlinear) at cfg.region.nLevel
%   sampled (J, xi) with xi' P xi <= c (surface and interior, plus the
%   load-step direction Ed), and no current limit is reached inside
%   (exact: c <= rSat^2 / lambda_max(E P(J)^-1 E') at the corners).
%   Sampled, not a rigorous bound - state this. Reported as
%       rOmega  = sqrt(c / lamBar)  radius of the Euclidean ball inside Omega [pu]
%       dPOmega = sqrt(c / ell1)    largest load step whose initial
%                                   deviation dP*Ed lies inside Omega [pu]
%       decay   = alpha of the certificate (dV/dt <= -2 alpha V)
%
%   OUTPUT  omega.alpha .eps .lamBar .Lg .r .rStar .rSat .rBar .rOmega
%           .rOmegaEuclid .c .dPOmega .decay .method

net  = M.net;
lay  = net.lay;
cert = p2.certDeploy;     % deployed budgets (storage from perf_storage)
nInv = P.nInv;
Jb   = cert.Jbox;

% Storage bounds over the box (P affine in J: extremes at the vertices)
lamBar = 0;
epsv   = Inf;
for r = 0:2^nInv - 1
    J = Jb(:, 1)';
    for i = 1:nInv
        if bitand(r, 2^(i - 1))
            J(i) = Jb(i, 2);
        end
    end
    Pv = cert_storage(cert, J);
    ev = eig((Pv + Pv') / 2);
    lamBar = max(lamBar, max(ev));
    epsv   = min(epsv, min(ev));
end
alpha = cert.delta;

% Taylor-remainder constant by sampling
rad = cfg.region.r;
rs  = RandStream('mt19937ar', 'Seed', 3);
x0  = M.eq.x;
Dv  = [P.inv.D]';
Lg  = 0;
for k = 1:cfg.region.nSample
    J  = Jb(:, 1) + rand(rs, nInv, 1) .* (Jb(:, 2) - Jb(:, 1));
    d  = randn(rs, net.nx, 1);
    xi = rad * (0.05 + 0.95 * rand(rs)) * d / norm(d);
    A  = net.Anet0;
    for i = 1:nInv
        A = A + net.Anetq{i} / J(i);
    end
    g  = vsm_nonlinear(0, x0 + xi, [J, Dv], P, lay) - A * xi;
    Lg = max(Lg, norm(g) / norm(xi)^2);
end

% Current-limit radius
ifMax = 0;
for i = 1:nInv
    s = lay.subs{i};
    o = double(~s.isRef);
    ifMax = max(ifMax, norm(x0(s.ix([8 9] + o))));
end
rSat = min([P.inv.Imax]) - ifMax;

omega.alpha  = alpha;
omega.eps    = epsv;
omega.lamBar = lamBar;
omega.Lg     = Lg;
omega.r      = rad;
omega.rStar  = min(rad, alpha / (4 * lamBar * Lg));
omega.rSat   = rSat;
omega.rBar   = max(0, min(omega.rStar, rSat));
omega.rOmegaEuclid = omega.rBar * sqrt(max(epsv, 0) / lamBar);
omega.rOmega = omega.rOmegaEuclid;
omega.decay  = alpha / (2 * lamBar);
omega.c      = NaN;
omega.dPOmega = NaN;
omega.method = 'Euclidean (Taylor bound)';

al = 0;
if isfield(cert, 'alpha')
    al = cert.alpha;
end
if al > 0 && cert.verified && rSat > 0
    [omega.c, omega.dPOmega, ell1] = level_set(cfg, P, M, cert, Jb, rSat, Dv);
    omega.rOmega = sqrt(omega.c / lamBar);
    omega.decay  = al;
    omega.method = 'level set of V (sampled)';
    log_msg(cfg, ['   region Omega (level set): c = %.3g (ell1 %.3g), rOmega %.3g pu, ' ...
                  'load steps up to dP = %.3g pu start inside, decay %.3g 1/s ' ...
                  '(Euclidean estimate %.2e pu)'], omega.c, ell1, omega.rOmega, ...
            omega.dPOmega, omega.decay, omega.rOmegaEuclid);
else
    log_msg(cfg, ['   region Omega: alpha %.2e, eps %.2e, lamBar %.2e, Lg %.2e (sampled), ' ...
                  'rSat %.3f -> rOmega %.2e pu, decay %.2e 1/s'], ...
            alpha, epsv, lamBar, Lg, rSat, omega.rOmega, omega.decay);
end
end

function [c, dPOmega, ell1] = level_set(cfg, P, M, cert, Jb, rSat, Dv)
net  = M.net;
lay  = net.lay;
nInv = P.nInv;
x0   = M.eq.x;
Ed   = M.eq.Ed(:);
nx   = net.nx;
g    = cert.gamma(:)';

% Corners: load-step level and current-limit level (both exact at the corners)
crn = zeros(2^nInv, nInv);
for r = 0:2^nInv - 1
    for i = 1:nInv
        crn(r + 1, i) = Jb(i, 1 + (bitand(r, 2^(i - 1)) > 0));
    end
end
ell1 = 0;
cSat = Inf;
for v = 1:size(crn, 1)
    Pv = cert_storage(cert, crn(v, :));
    Pv = (Pv + Pv') / 2;
    ell1 = max(ell1, Ed' * Pv * Ed);
    for i = 1:nInv
        s = lay.subs{i};
        o = double(~s.isRef);
        E = zeros(2, nx);
        E(1, s.ix(8 + o)) = 1;
        E(2, s.ix(9 + o)) = 1;
        cSat = min(cSat, rSat^2 / max(eig(E * (Pv \ E'))));
    end
end

DVr = d_vertices(cfg, P);

% Fixed samples (common random numbers for every level tested)
rs = RandStream('mt19937ar', 'Seed', 13);
nS = cfg.region.nLevel;
Js = Jb(:, 1)' + rand(rs, nS, nInv) .* (Jb(:, 2) - Jb(:, 1))';
U  = randn(rs, nx, nS);
U  = U ./ vecnorm(U);
sc = [ones(1, floor(nS / 2)), rand(rs, 1, nS - floor(nS / 2))];   % surface / interior
dirEd = mod(1:nS, 10) == 0;                                         % every 10th: +-Ed
sgn   = 2 * (rand(rs, 1, nS) > 0.5) - 1;

    function ok = level_ok(cc)
        ok = true;
        for kk = 1:nS
            Jk = Js(kk, :);
            Pk = cert_storage(cert, Jk);
            Pk = (Pk + Pk') / 2;
            if dirEd(kk)
                xk = sgn(kk) * sc(kk) * sqrt(cc / (Ed' * Pk * Ed)) * Ed;
            else
                Rk = chol(Pk);
                xk = sc(kk) * sqrt(cc) * (Rk \ U(:, kk));
            end
            Vrate = 0;
            for ii = 1:nInv
                Vrate = Vrate + g(ii) * abs(xk' * cert.Pk{ii} * xk);
            end
            Vd = -Inf;
            for dd = 1:size(DVr, 1)          % worst damping corner (dV/dt is affine in D)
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
else
    lo = log(cSat) - 60;
    hi = log(cSat);
    if ~level_ok(exp(lo))
        c = 0;
        dPOmega = 0;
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
dPOmega = sqrt(c / ell1);
end
