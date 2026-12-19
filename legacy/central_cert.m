function central = central_cert(cfg, P, M, p2, p3) %#ok<INUSD>
%CENTRAL_CERT  Centralised benchmark (Proposition 3; Section 8.7).
%
%   central = central_cert(cfg, P, M, p2, p3)
%
%   Same objective as (5): the largest t with |dJ_i/dt| <= t*gammaReq_i,
%   but with a FREE network-wide storage P(J) = P0 + sum_i J_i P_i (not
%   block-diagonal) on the closed network A(J) = Anet0 + sum Anetq{i}/J_i:
%       He(P(J) A(J)) + sum_i v_i P_i + delta I <= 0,   v_i = +-t*gammaReq_i
%   imposed on a grid of J (cfg.central.nGrid per inverter, box corners
%   included) - a GRIDDED LPV benchmark, then checked on unseen points.
%   Any block-diagonal certificate of phases 2-4 is feasible here, so
%   t_central >= t_alloc (Proposition 3) up to the gridding.
%   For fixed t the problem is an LMI: bisection on t.
%
%   OUTPUT
%     central.t          t_central
%     central.verified   unseen-point check passed at t_central
%     central.history    [t, feasible] of every bisection step
%     central.solveInfo  last check_solve, size, grid, time per solve (Fig. R9)

net  = M.net;
nInv = P.nInv;
J0   = [P.inv.J0];
req  = P.gammaReq(:)';
Jb   = zeros(nInv, 2);
for i = 1:nInv
    Jb(i, :) = p2.local{i}.Jbox;
end
Anom = net.Anet0;
for i = 1:nInv
    Anom = Anom + net.Anetq{i} / J0(i);
end
S   = state_scaling(Anom);
Si  = diag(1 ./ diag(S));
A0  = Si * net.Anet0 * S;
Aq  = cellfun(@(X) Si * X * S, net.Anetq, 'UniformOutput', false);
n   = size(A0, 1);
ops = lmi_options(cfg);

nG = cfg.central.nGrid;
if nInv > 2
    nG = 3;
end
grids = cell(1, nInv);
for i = 1:nInv
    grids{i} = linspace(Jb(i, 1), Jb(i, 2), nG);
end
G = cell(1, nInv);
[G{:}] = ndgrid(grids{:});
pts = zeros(numel(G{1}), nInv);
for i = 1:nInv
    pts(:, i) = G{i}(:);
end
sg = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;      % rate vertices, 2^nInv x nInv

hist = zeros(0, 2);
tSolve = [];
feasible = @(t) solve_at(t);
lo = 0;
hi = cfg.central.tMax;
[ok0, sol0] = feasible(0);
best = sol0;
if ~ok0
    central = pack(0, false, hist, sol0, size(pts, 1));
    log_msg(cfg, '   central_cert: not even frozen J is certified on the grid.');
    return
end
[okHi, solHi] = feasible(hi);
if okHi
    lo = hi;
    best = solHi;
else
    while (hi - lo) > 0.02 * hi
        mid = (lo + hi) / 2;
        [okm, solm] = feasible(mid);
        if okm
            lo = mid;
            best = solm;
        else
            hi = mid;
        end
    end
end

% Independent check on unseen points
rs = RandStream('mt19937ar', 'Seed', 6);
worst = -Inf;
for k = 1:cfg.central.nUnseen
    J = Jb(:, 1) + rand(rs, nInv, 1) .* (Jb(:, 2) - Jb(:, 1));
    worst = max(worst, lmi_value(best, J, lo));
end
central = pack(lo, worst <= 0, hist, best, size(pts, 1));
central.worstCheck = worst;
central.solveInfo.timePerSolve = mean(tSolve);
log_msg(cfg, '   central_cert: t_central = %.3g (grid %d points), unseen check %.2e', ...
        lo, size(pts, 1), worst);

    function [ok, sol] = solve_at(t)
        yalmip('clear');
        P0 = sdpvar(n);
        Pk = cell(1, nInv);
        for ii = 1:nInv
            Pk{ii} = sdpvar(n);
        end
        Fc = [];
        for v = 1:size(sg, 1)                 % P(J) >= I at the box vertices
            Jv = Jb(sub2ind(size(Jb), 1:nInv, 1 + (sg(v, :) > 0)));
            Pv = P0;
            for ii = 1:nInv
                Pv = Pv + Jv(ii) * Pk{ii};
            end
            Fc = [Fc, Pv >= eye(n)]; %#ok<AGROW>
        end
        for g = 1:size(pts, 1)
            J  = pts(g, :);
            A  = A0;
            PJ = P0;
            for ii = 1:nInv
                A  = A + Aq{ii} / J(ii);
                PJ = PJ + J(ii) * Pk{ii};
            end
            base = PJ * A + A' * PJ + cfg.lmi.deltaMin * eye(n);
            for v = 1:size(sg, 1)
                Ldot = 0;
                for ii = 1:nInv
                    Ldot = Ldot + sg(v, ii) * t * req(ii) * Pk{ii};
                end
                Fc = [Fc, -(base + Ldot) >= 0]; %#ok<AGROW>
            end
        end
        tic;
        dg = optimize(Fc, [], ops);
        tSolve(end + 1) = toc;
        inf_ = check_solve(dg, Fc, cfg.check.tolSolve);
        ok = inf_.ok;
        hist(end + 1, :) = [t, ok];
        sol.info = inf_;
        sol.P0 = [];
        sol.Pk = {};
        if ok
            sol.P0 = value(P0);
            sol.Pk = cellfun(@value, Pk, 'UniformOutput', false);
        end
    end

    function w = lmi_value(sol, J, t)
        A  = A0;
        PJ = sol.P0;
        for ii = 1:nInv
            A  = A + Aq{ii} / J(ii);
            PJ = PJ + J(ii) * sol.Pk{ii};
        end
        w = -Inf;
        for v = 1:size(sg, 1)
            L = PJ * A + A' * PJ;
            for ii = 1:nInv
                L = L + sg(v, ii) * t * req(ii) * sol.Pk{ii};
            end
            L = (L + L') / 2;
            w = max(w, max(eig(L)) / max(1, norm(L, 'fro')));
        end
    end
end

function c = pack(t, ver, hist, sol, nPts)
c.t = t;
c.verified = ver;
c.history = hist;
c.solveInfo = sol.info;
c.solveInfo.gridPoints = nPts;
c.P0 = sol.P0;
c.Pk = sol.Pk;
end
