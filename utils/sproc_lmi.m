function F = sproc_lmi(L, PJ, J, ds)
%SPROC_LMI  One LMI that makes L + sum_i delta_i c_i He(PJ U_i V_i') <= 0 for
%   every |delta_i| <= 1 (all dampings in the box), see damping_sproc.
%
%   F = sproc_lmi(L, PJ, J, ds)
%
%   L   the LMI expression at the damping-box centre (YALMIP, n x n)
%   PJ  storage at this grid point (YALMIP, n x n);  J: grid point (1 x nInv)

nInv = numel(ds.U);
c    = ds.rho ./ J(:)';
tau  = sdpvar(nInv, 1);
Lv = L;
W  = [];
Dg = [];
for i = 1:nInv
    Lv = Lv + c(i) * tau(i) * (ds.V{i} * ds.V{i}');
    W  = [W, PJ * ds.U{i}]; %#ok<AGROW>
    Dg = blkdiag(Dg, (tau(i) / c(i)) * eye(size(ds.U{i}, 2)));
end
F = [tau >= 0, -[Lv, W; W', -Dg] >= 0];
end
