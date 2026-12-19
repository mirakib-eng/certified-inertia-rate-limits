function ds = damping_sproc(cfg, P, net, S)
%DAMPING_SPROC  Data for covering ALL damping values with one LMI per grid
%   point (S-procedure / Young bound) instead of the 2^nInv damping corners.
%
%   ds = damping_sproc(cfg, P, net, S)        S: diagonal state scaling
%
%   D_i = Dc_i + rho_i delta_i, |delta_i| <= 1 (P.inv(i).Dbox). D enters
%   eq. (1) as q_i D_i, so  A(J, D) = Ac(J) + sum_i (rho_i delta_i / J_i) Ad_i
%   with Ac(J) at the box centre and Ad_i = net.Anetd{i} = U_i V_i' of low
%   rank (rank 1: only the frequency row of inverter i). For every tau_i > 0
%   (Young's inequality, c_i = rho_i / J_i):
%     delta_i c_i He(P U_i V_i') <= c_i (tau_i V_i V_i' + tau_i^-1 P U_i U_i' P)
%   so the certificate holds for every damping (also switching arbitrarily
%   fast, P does not depend on D) if, at each grid point,
%     [ L(P, Ac) + sum_i c_i tau_i V_i V_i'    P U ]
%     [ U' P                       -diag(tau ./ c) ]  <= 0.
%   One LMI of size n + rank instead of 2^nInv LMIs of size n. Checked
%   numerically on the 4-inverter CIGRE model (tools: Python).
%
%   cfg.central.dampingSproc  true | false | 'auto' (3 or more inverters)
%   OUTPUT ds.use, ds.Dc, ds.rho, ds.AqC (scaled, at Dc), ds.U{i}, ds.V{i} (scaled)

nInv = P.nInv;
use = cfg.central.dampingSproc;
if ischar(use)
    use = nInv >= 3;   % 3 inverters too: 53 states x 8 damping corners exceeded MOSEK/16 GB
end
ds.use = use && cfg.attack.tamperD;
if ~ds.use
    return
end
Db = vertcat(P.inv.Dbox);
ds.Dc  = mean(Db, 2)';
ds.rho = (Db(:, 2) - Db(:, 1))' / 2;
Si = diag(1 ./ diag(S));
ds.AqC = cellfun(@(X) Si * X * S, net_Aq(net, ds.Dc), 'UniformOutput', false);
ds.U = cell(1, nInv);
ds.V = cell(1, nInv);
for i = 1:nInv
    Adz = Si * net.Anetd{i} * S;
    [Uu, Sg, Vv] = svd(Adz);
    sv = diag(Sg);
    r  = max(1, sum(sv > 1e-9 * max(sv)));
    ds.U{i} = Uu(:, 1:r) * diag(sv(1:r));
    ds.V{i} = Vv(:, 1:r);
end
end
