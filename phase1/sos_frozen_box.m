function box = sos_frozen_box(cfg, P, M, scan)
%SOS_FROZEN_BOX  Certify the frozen-stable box C (Phase 1, Step 1; Sec. 8.4).
%
%   box = sos_frozen_box(cfg, P, M, scan)
%
%   Certifies  A(q)'P(q) + P(q)A(q) < 0  for ALL q in the box (the gamma = 0
%   case of Theorem 1), q_i = 1/J_i, with P(q) = P0 + sum q_i Pq_i and the
%   SOS / S-procedure certificate of box_psd (YALMIP + MOSEK), in balanced
%   coordinates. If the suggested box is not certified it is shrunk toward
%   J0 (cfg.sos.maxShrink times). Then an independent check on
%   cfg.sos.nUnseen random points (eig of A and of the certificate).
%
%   OUTPUT
%     box.Jbox         nInv x 2 certified [Jmin Jmax]   (used by all later phases)
%     box.certified    solver ok (check_solve) AND certificate holds at unseen points
%     box.Pfrozen      .P0, .Pq{i} in physical coordinates   (Fig. R3)
%     box.unseenMaxRe  largest real part of eig(A) at unseen points (must be < 0)
%     box.certMaxEig   largest eigenvalue of the certificate at unseen points
%     box.solveInfo    check_solve output, sizes, shrink steps

net  = M.net;
nInv = P.nInv;
J0   = [P.inv.J0];
Jb   = scan.suggestedBox;
A0   = net.Anet0;
Aq   = net.Anetq;
n    = size(A0, 1);
DV   = d_vertices(cfg, P);          % damping corners; one storage for all of them
nDV  = size(DV, 1);

Anom = A0;
for i = 1:nInv
    Anom = Anom + Aq{i} / J0(i);
end
S   = state_scaling(Anom);
Si  = diag(1 ./ diag(S));
As  = Si * A0 * S;
AqsV = cell(1, nDV);
for v = 1:nDV
    Aqv = net_Aq(net, DV(v, :));
    AqsV{v} = cellfun(@(X) Si * X * S, Aqv, 'UniformOutput', false);
end
ops = lmi_options(cfg);

if nInv > cfg.sos.maxInvSOS
    box = gridded_box(cfg, P, M, Jb, J0, DV);
    return
end

ok = false;
for attempt = 0:cfg.sos.maxShrink
    a = 1 ./ Jb(:, 2);              % q box
    b = 1 ./ Jb(:, 1);
    yalmip('clear');
    P0 = sdpvar(n);
    Pq = cell(1, nInv);
    for i = 1:nInv
        Pq{i} = sdpvar(n);
    end
    M0 = -(P0*As + As'*P0) - cfg.lmi.eps * eye(n);
    F = [];
    for v = 1:nDV
        Aqs = AqsV{v};
        Ml = cell(1, nInv);
        Mq = cell(nInv);
        for i = 1:nInv
            Ml{i} = -(P0*Aqs{i} + Aqs{i}'*P0 + Pq{i}*As + As'*Pq{i});
            for k = 1:nInv
                Mq{i, k} = -0.5 * (Pq{i}*Aqs{k} + Aqs{k}'*Pq{i} + Pq{k}*Aqs{i} + Aqs{i}'*Pq{k});
            end
        end
        F = [F, box_psd(M0, Ml, Mq, a, b)]; %#ok<AGROW>
    end
    V = box_vertices(a, b);
    for r = 1:size(V, 1)
        Pv = P0;
        for i = 1:nInv
            Pv = Pv + V(r, i) * Pq{i};
        end
        F = [F, Pv >= eye(n)]; %#ok<AGROW>
    end
    dg   = optimize(F, [], ops);
    info = check_solve(dg, F, cfg.check.tolSolve);
    if info.ok
        ok = true;
        break
    end
    log_msg(cfg, '   sos_frozen_box: box %s not certified (%s); shrinking.', mat2str(Jb, 3), info.text);
    Jb = [J0' - 0.8 * (J0' - Jb(:, 1)), J0' + 0.8 * (Jb(:, 2) - J0')];
end

box.Jbox = Jb;
box.solveInfo = info;
box.solveInfo.shrinkSteps = attempt;
box.solveInfo.size = [(nInv + 1) * n, n];
box.Dvertices = DV;
box.method = 'SOS, storage affine in 1/J';
box.unseenMaxRe = NaN;
box.certMaxEig  = NaN;
box.Pfrozen = struct();
if ~ok
    box.certified = false;
    return
end

P0v = value(P0);
Pqv = cellfun(@value, Pq, 'UniformOutput', false);
box.Pfrozen.P0 = Si' * P0v * Si;
box.Pfrozen.Pq = cellfun(@(X) Si' * X * Si, Pqv, 'UniformOutput', false);
box.Pfrozen.S  = S;

% Independent check on unseen points
rs = RandStream('mt19937ar', 'Seed', 2);
worstRe = -Inf;
worstC  = -Inf;
Dlo = min(DV, [], 1);
Dhi = max(DV, [], 1);
for k = 1:cfg.sos.nUnseen
    q  = a + rand(rs, nInv, 1) .* (b - a);
    Dk = Dlo + rand(rs, 1, nInv) .* (Dhi - Dlo);     % any damping in the box
    Aqk = net_Aq(net, Dk);
    Aqz = As;
    Ax  = A0;
    Pz  = P0v;
    for i = 1:nInv
        Aqz = Aqz + q(i) * (Si * Aqk{i} * S);
        Ax  = Ax + q(i) * Aqk{i};
        Pz  = Pz + q(i) * Pqv{i};
    end
    worstRe = max(worstRe, max(real(eig(Ax))));
    L = Pz*Aqz + Aqz'*Pz;
    worstC = max(worstC, max(eig((L + L') / 2)));
end
box.unseenMaxRe = worstRe;
box.certMaxEig  = worstC;
box.certified   = worstC < 0;
log_msg(cfg, '   sos_frozen_box: box %s certified: %d (unseen: max Re %.3f, certificate %.2e)', ...
        mat2str(Jb, 3), box.certified, worstRe, worstC);
end

function V = box_vertices(a, b)
N = numel(a);
V = zeros(2^N, N);
for r = 0:2^N - 1
    for i = 1:N
        if bitand(r, 2^(i - 1))
            V(r + 1, i) = b(i);
        else
            V(r + 1, i) = a(i);
        end
    end
end
end

function box = gridded_box(cfg, P, M, Jb, J0, DV)
% 3 or more inverters: the SOS Gram matrix ((nInv+1) n square) is too large.
% The frozen box is certified with the gridded network certificate at zero
% rate (central_rate_cert, 'fixed', gamma = 0): storage P(J) = P0 + sum J_i P_i
% on the log-spaced grid of cert_grid, all damping corners, with a share of
% the largest margin kept as slack between grid points, then checked on
% unseen points (cert_check). Shrinks the box toward J0 if not verified.
nInv = P.nInv;
ok = false;
for attempt = 0:cfg.sos.maxShrink
    c = central_rate_cert(cfg, P, M, Jb, 'fixed', zeros(1, nInv));
    if c.verified
        ok = true;
        break
    end
    log_msg(cfg, '   frozen box (gridded): box %s not verified (unseen check %.2e); shrinking.', ...
            mat2str(Jb, 3), c.worstCheck);
    Jb = [J0' - 0.8 * (J0' - Jb(:, 1)), J0' + 0.8 * (Jb(:, 2) - J0')];
end
box.Jbox = Jb;
box.method = 'gridded, storage affine in J (central_rate_cert at zero rate)';
box.solveInfo = c.solveInfo;
box.solveInfo.shrinkSteps = attempt;
box.Dvertices = DV;
box.Pfrozen = struct('P0', c.P0, 'Pk', {c.Pk});
box.certMaxEig = c.worstCheck;
% eigenvalues at unseen points (any J in the box, any damping in its box)
rs  = RandStream('mt19937ar', 'Seed', 2);
Dlo = min(DV, [], 1);
Dhi = max(DV, [], 1);
worstRe = -Inf;
for k = 1:cfg.sos.nUnseen
    J  = Jb(:, 1)' + rand(rs, 1, nInv) .* (Jb(:, 2) - Jb(:, 1))';
    Dk = Dlo + rand(rs, 1, nInv) .* (Dhi - Dlo);
    Aq = net_Aq(M.net, Dk);
    A  = M.net.Anet0;
    for i = 1:nInv
        A = A + Aq{i} / J(i);
    end
    worstRe = max(worstRe, max(real(eig(A))));
end
box.unseenMaxRe = worstRe;
box.certified = ok && worstRe < 0;
log_msg(cfg, '   frozen box (gridded): box %s certified: %d (unseen: max Re %.3f, certificate check %.2e)', ...
        mat2str(Jb, 3), box.certified, worstRe, c.worstCheck);
end
