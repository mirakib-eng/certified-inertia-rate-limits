function bound = dt_max_bound(cfg, P, M, lim)
%DT_MAX_BOUND  Largest admissible update interval, eq. (7) (Corollary 2),
%   for the centralised network certificate, in the storage metric.
%
%   bound = dt_max_bound(cfg, P, M, lim)
%
%   The screening module applies J piecewise constant, updated every Tc,
%   with jumps <= gamma_i Tc. Compare with the rate-limited interpolant
%   J_lin (certified, dV/dt <= -2 alpha V with V = x' P(J_lin) x). J_lin is
%   the piecewise-linear curve through the held values placed at the MIDDLE
%   of their hold intervals: its slope is a jump / Tc <= gamma_i (so it is
%   rate-certified and stays in the box), and it is within gamma_i Tc / 2 of
%   the held value at every instant (half the distance of the interpolant
%   through the interval starts used before):
%       A(J_held) = A(J_lin) + sum_i c_i Aq_i,  |c_i| <= gamma_i Tc / (2 Jmin_i^2)
%   (the network matrix contains both A and B of eq. (1), so L_B is included).
%   With N_i = max_{J,D} max|eig(He(P(J) Aq_i(D)), P(J))|  (relative to P,
%   so no condition-number penalty; grid of the box, damping corners):
%       dV/dt <= (-2 alpha + sum_i N_i gamma_i Tc / (2 Jmin_i^2)) V
%   so the certificate survives sampling if
%       Tc < dtMax = 4 alpha / sum_i (N_i gamma_i / Jmin_i^2)
%   lim.cert: deployed certificate (Phase 2 certDeploy, with alpha).
%   If the certificate has no decay rate (alpha = 0), the Euclidean form
%   delta / (lamUp sum_i ||Aq_i|| gamma_i / Jmin_i^2) is used (same factor 2).
%
%   OUTPUT  bound.N .alpha .dtMaxEach (each inverter alone) .dtMax .Tc .ok .metric

nInv = P.nInv;
c    = lim.cert;
g    = max(lim.gamma(:)', eps);
Jmin = lim.Jbox(:, 1)';
al   = 0;
if isfield(c, 'alpha')
    al = c.alpha;
end

if al > 0 && c.verified
    grids = cert_grid(cfg, lim.Jbox);
    for i = 1:nInv                       % grid points and the midpoints between them
        ax = grids{i};
        grids{i} = sort([ax, (ax(1:end-1) + ax(2:end)) / 2]);
    end
    G = cell(1, nInv);
    [G{:}] = ndgrid(grids{:});
    N = zeros(1, nInv);
    for k = 1:numel(G{1})
        J  = cellfun(@(X) X(k), G);
        PJ = cert_storage(c, J, true);
        PJ = (PJ + PJ') / 2;
        AqV = {c.Aqz};
        if isfield(c, 'AqzV') && ~isempty(c.AqzV)
            AqV = c.AqzV;                % every damping corner
        end
        for dv = 1:numel(AqV)
            for i = 1:nInv
                H = PJ * AqV{dv}{i};
                H = H + H';
                N(i) = max(N(i), max(abs(eig(H, PJ, 'chol'))));
            end
        end
    end
    bound.metric = 'storage (P-weighted)';
    bound.N = N;
    bound.alpha = al;
    bound.dtMaxEach = 4 * al ./ (N .* g ./ Jmin.^2);
    bound.dtMax = 4 * al / sum(N .* g ./ Jmin.^2);
else
    L = zeros(1, nInv);
    for i = 1:nInv
        L(i) = norm(M.net.Anetq{i}) / Jmin(i)^2;
    end
    bound.metric = 'Euclidean';
    bound.N = L;
    bound.alpha = 0;
    bound.dtMaxEach = lim.delta ./ (lim.lamUp * L .* g);
    bound.dtMax = lim.delta / (lim.lamUp * sum(L .* g));
end
if ~isfinite(bound.dtMax) || bound.dtMax < 0
    bound.dtMax = 0;
end
bound.Tc = cfg.screen.Tc;
bound.ok = bound.dtMax >= cfg.screen.Tc;
log_msg(cfg, '   Corollary 2 (%s metric): dtMax = %.3g s (Tc = %.3g s) -> %s', bound.metric, ...
        bound.dtMax, cfg.screen.Tc, tf_text(bound.ok, 'OK', 'Tc too large for the certificate'));
end
