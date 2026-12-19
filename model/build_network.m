function net = build_network(cfg, P, eq)
%BUILD_NETWORK  Port-based LPV model of the whole microgrid (eq. 2; A4-A7).
%
%   net = build_network(cfg, P, eq)
%
%   WHAT IT DOES
%     1. Full network matrix, affine in q_i = 1/J_i (A7):
%            A_net(q) = Anet0 + sum_i q_i * Anetq{i}
%        from central-difference Jacobians of vsm_nonlinear at eq.x.
%        The common frame rotates with inverter 1, so there is no
%        common-angle (zero) eigenvalue.
%     2. Port model of every subsystem (vsm_lin, line_rl, shunts).
%     3. Interconnection for Theorem 2: w = T*z, z = [u; y] = N*y.
%     4. Three self-checks (used by gate_G0_model):
%          affineError  A_net(q0) vs Anet0 + sum q0_i Anetq{i}
%          qRowError    q_i changes only the omega_i row
%          decompError  subsystems composed through M vs the full model
%     5. Output rows for Theorem 3: delta f and RoCoF of each inverter.
%
%   OUTPUT
%     net.nInv, net.nx, net.stateNames, net.lay
%     net.Anet0, net.Anetq{i}       A_net(q) = Anet0 + sum q_i Anetq{i}  (nominal D)
%     net.Anetd{i}, net.Dnom        A(J,D): use net_Aq(net, D) for other dampings
%     net.inv{i}                    vsm_lin port models
%     net.lines{l}, net.shunts{m}   port models
%     net.T, net.N                  interconnection (Theorem 2)
%     net.H.df(i,:)                 delta f_i [Hz] = H.df(i,:) * xi
%     net.H.rocofNum(i,:)           RoCoF_i [Hz/s] = H.rocofNum(i,:) * xi / J_i
%     net.qBox                      nInv x 2, [1/Jmax 1/Jmin]
%     net.eigNominal                eigenvalues at J0 (information only)
%     net.affineError, net.qRowError, net.decompError

wb   = P.base.wb;
lay  = network_layout(P);
x0   = eq.x(:);
c0   = eq.c0;
nInv = P.nInv;
nx   = lay.nx;
nu   = lay.nu;
ny   = lay.ny;

% ---- 1. Full network, affine in q ----
cZero = c0;
cZero(:, 1) = Inf;                                   % q = 0
net.Anet0 = network_jacobian(P, lay, x0, cZero);
net.Anetq = cell(1, nInv);
for i = 1:nInv
    ci = cZero;
    ci(i, 1) = 1;                                    % q_i = 1
    net.Anetq{i} = network_jacobian(P, lay, x0, ci) - net.Anet0;
end
% Sensitivity to the damping gain (D enters as q_i*D_i): A is affine in D_i
% for fixed q, so one difference is exact. Used by net_Aq / d_vertices.
net.Anetd = cell(1, nInv);
net.Dnom  = c0(:, 2)';
for i = 1:nInv
    ci = cZero;
    ci(i, 1) = 1;
    cd = ci;
    cd(i, 2) = ci(i, 2) + 1;
    net.Anetd{i} = network_jacobian(P, lay, x0, cd) - network_jacobian(P, lay, x0, ci);
end
Anom  = network_jacobian(P, lay, x0, c0);
scale = max(abs(Anom(:)));
Aaff  = net.Anet0;
for i = 1:nInv
    Aaff = Aaff + (1 / c0(i, 1)) * net.Anetq{i};
end
net.affineError = max(abs(Aaff(:) - Anom(:))) / scale;
qRow = 0;
for i = 1:nInv
    rows = setdiff(1:nx, lay.iOmega(i));
    qRow = max(qRow, max(max(abs(net.Anetq{i}(rows, :)))));
end
net.qRowError = qRow / scale;

% ---- 2. Port model of every subsystem, at the nominal q ----
[~, u0] = network_signals(lay, x0, c0, wb);
Ad = zeros(nx);
Bd = zeros(nx, nu);
Cd = zeros(ny, nx);
Dd = zeros(ny, nu);
net.inv    = cell(1, nInv);
net.lines  = {};
net.shunts = {};
for k = 1:numel(lay.subs)
    s  = lay.subs{k};
    xs = x0(s.ix);
    us = u0(s.iu);
    switch s.kind
        case 'inv'
            mdl = vsm_lin(s, xs, us, c0(s.idx, 2), P.base);
            q   = 1 / c0(s.idx, 1);
            A = mdl.A0 + q*mdl.Aq;
            B = mdl.B0 + q*mdl.Bq;
            C = mdl.C;
            D = mdl.D;
            net.inv{s.idx} = mdl;
        case 'line'
            lin = line_rl(s, xs, us, wb);
            A = lin.A;  B = lin.B;  C = lin.C;  D = lin.D;
            net.lines{end+1} = lin;
        otherwise
            [A, B, C, D] = port_jacobian(s, xs, us, [], wb);
            sh = struct('name', s.name, 'kind', s.kind);
            sh.A = A;  sh.B = B;  sh.C = C;  sh.D = D;
            net.shunts{end+1} = sh;
    end
    Ad(s.ix, s.ix) = A;
    Bd(s.ix, s.iu) = B;
    Cd(s.iy, s.ix) = C;
    Dd(s.iy, s.iu) = D;
end
Acomp = Ad + Bd * lay.M * ((eye(ny) - Dd * lay.M) \ Cd);
net.decompError = max(abs(Acomp(:) - Anom(:))) / scale;

% ---- 3. Interconnection for Theorem 2: w = T*z, z = [u; y] = N*y ----
net.N = [lay.M; eye(ny)];
perm  = zeros(1, nu + ny);
p     = 0;
net.wRange = zeros(numel(lay.subs), 2);
for k = 1:numel(lay.subs)
    s = lay.subs{k};
    net.wRange(k, 1) = p + 1;
    perm(p + (1:s.nu)) = s.iu;        p = p + s.nu;
    perm(p + (1:s.ny)) = nu + s.iy;   p = p + s.ny;
    net.wRange(k, 2) = p;
end
Iz    = eye(nu + ny);
net.T = Iz(perm, :);

% ---- 4. Output rows for Theorem 3 ----
fb = P.base.fb;
net.H.df       = zeros(nInv, nx);
net.H.rocofNum = zeros(nInv, nx);
for i = 1:nInv
    net.H.df(i, lay.iOmega(i)) = fb;
    net.H.rocofNum(i, :) = fb * net.Anetq{i}(lay.iOmega(i), :);   % nominal D
end

% ---- Other fields ----
net.nInv       = nInv;
net.nx         = nx;
net.stateNames = lay.stateNames;
net.lay        = lay;
net.qBox       = 1 ./ fliplr(vertcat(P.inv.Jbox));
net.eigNominal = eig(Anom);
net.x0         = x0;

log_msg(cfg, ['   Network: %d states; A affine in 1/J (error %.1e, other rows %.1e); ' ...
              'port decomposition error %.1e'], nx, net.affineError, net.qRowError, net.decompError);
log_msg(cfg, '   Slowest mode at J0: Re = %.4f (information only; Phase 1 certifies the box)', ...
        max(real(net.eigNominal)));
end
