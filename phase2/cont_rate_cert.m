function cert = cont_rate_cert(cfg, P, nets, Jb, gamma, alpha, opts)
%CONT_RATE_CERT  Continuous-domain rate certificate (review S01) for one or
%   several networks with ONE common storage (review S10).
%
%   cert = cont_rate_cert(cfg, P, nets, Jb, gamma, alpha)
%   cert = cont_rate_cert(cfg, P, nets, Jb, gamma, alpha, opts)
%
%   nets   cell array of network models (build_network); nets{1} = nominal
%          (its scaling is used for all). One network: S01; several: S10.
%   Jb     nInv x 2 box,  gamma 1 x nInv rates [s/s],  alpha decay rate [1/s]
%   opts   .feasOnly (true: feasibility with delta >= deltaMin; false:
%          maximise delta), .rateSlack (true: Q_i >= +-P_i, one LMI per
%          damping corner; false: both rate signs), .condMax,
%          .Nbar (1 x nInv): also impose -Nbar_i P(J) <= He(P(J) Aq_i(D)) <=
%          Nbar_i P(J) on the whole box (affine in J and D: box and damping
%          corners are exact), so that Corollary 2 holds with N_i <= Nbar_i
%
%   WHY IT HOLDS FOR EVERY J IN THE BOX (not only on a grid)
%   Storage P(J) = P0 + sum_i J_i P_i with P_i acting only on the states of
%   inverter i (block form). A(J, D) = A0 + sum_i Aq_i(D_i) / J_i, and
%   Aq_i is non-zero only in the frequency row of inverter i (checked:
%   net.qRowError). So P_k Aq_i = 0 for k ~= i and the dissipation matrix
%       L = He(P(J) A(J, D)) + sum_i v_i P_i + 2 alpha P(J) + delta I
%   is a SUM of one-variable terms:
%       L = C0 + sum_i [ X_i(D_i) / J_i + J_i Y_i + Z_i(D_i) + v_i P_i ]
%       C0 = He(P0 A0) + 2 alpha P0 + delta I,  X_i = He(P0 Aq_i),
%       Y_i = He(P_i A0) + 2 alpha P_i,         Z_i = He(P_i Aq_i).
%   Split C0 = sum_i C_i (free symmetric C_i). If for every i, every damping
%   corner of D_i and every rate sign
%       G_i(J) = C_i + X_i / J + J Y_i + Z_i + v_i P_i <= 0   for all J in [Jmin_i, Jmax_i]
%   then L <= 0 on the whole box (sum of non-positive terms). J * G_i is a
%   quadratic matrix polynomial in the single variable J; box_psd gives the
%   exact (Lukacs) LMI for it on the interval. G_i is affine in D_i and in
%   v_i, so the corners cover every D_i in its box (switching arbitrarily)
%   and every rate |v_i| <= gamma_i. P(J) >= I on the box: P is affine in
%   J, so the 2^n box corners suffice. No grid, no unseen-point check needed
%   (one is still made, as a test of the code).
%
%   OUTPUT  same fields as central_rate_cert (scaled .Pz0 .Pzk .A0z .AqzV
%   .S .deltaZ, physical .P0 .Pk .delta), plus .alpha, .continuous = true,
%   .nNets, .Nrig (rigorous N_i of Corollary 2 over the whole box), .dtMax

if nargin < 7
    opts = struct();
end
def = struct('feasOnly', false, 'rateSlack', true, 'condMax', cfg.central.condMax, 'Nbar', [], 'NbarLowM', false, ...
             'perfEd', [], 'perfRoc', false, 'perfW', 1, 'perfLow', 1e-3, 'perfHigh', 1e2);
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k})
        opts.(fn{k}) = def.(fn{k});
    end
end
if ~iscell(nets)
    nets = {nets};
end
nInv = P.nInv;
net1 = nets{1};
J0   = [P.inv.J0];
gamma = gamma(:)';

% scaling from the nominal network
Anom = net1.Anet0;
for i = 1:nInv
    Anom = Anom + net1.Anetq{i} / J0(i);
end
S  = state_scaling(Anom);
Si = diag(1 ./ diag(S));
n  = size(Anom, 1);
DV = d_vertices(cfg, P);
Db = [min(DV, [], 1); max(DV, [], 1)]';        % nInv x 2 damping box

% scaled data per network: A0, Aq_i at each end of D_i
nN = numel(nets);
A0 = cell(1, nN);
AqD = cell(nN, nInv, 2);
for m = 1:nN
    A0{m} = Si * nets{m}.Anet0 * S;
    for i = 1:nInv
        for e = 1:2
            Dv = nets{m}.Dnom;
            Dv(i) = Db(i, e);
            Aq = net_Aq(nets{m}, Dv);
            AqD{m, i, e} = Si * Aq{i} * S;
        end
    end
end

yalmip('clear');
P0 = sdpvar(n);
Pk = cell(1, nInv);
Qk = cell(1, nInv);
F  = [];
for i = 1:nInv
    ix = net1.lay.subs{i}.ix;
    E  = zeros(numel(ix), n);
    E(:, ix) = eye(numel(ix));
    Sb = sdpvar(numel(ix));
    Pk{i} = E' * Sb * E;
    if opts.rateSlack
        Qs = sdpvar(numel(ix));
        Qk{i} = E' * Qs * E;
        F = [F, Qs - Sb >= 0, Qs + Sb >= 0]; %#ok<AGROW>
    end
end
if opts.feasOnly
    dl = cfg.lmi.deltaMin;
else
    dl = sdpvar(1);
    F = [F, dl >= cfg.lmi.deltaMin];
end
% P(J) >= I (and <= condMax I) at the box corners
sg = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;
for v = 1:size(sg, 1)
    Pv = P0;
    for i = 1:nInv
        Pv = Pv + Jb(i, 1 + (sg(v, i) > 0)) * Pk{i};
    end
    if isempty(opts.perfEd)
        F = [F, Pv >= eye(n), Pv <= opts.condMax * eye(n)]; %#ok<AGROW>
    else
        F = [F, Pv >= opts.perfLow * eye(n), Pv <= opts.perfHigh * eye(n)]; %#ok<AGROW>
    end
end
% Theorem-3 storage (opts.perfEd = equilibrium shift per unit load step):
% Ed' P(J) Ed <= 1 at the corners (scale) and minimise nu_f with
% h_i P(J)^-1 h_i' <= nu_f (Schur, affine in J -> corners exact), as
% perf_storage; optionally the RoCoF rows at the corners (heuristic only,
% the exact RoCoF bound is evaluated afterwards).
if ~isempty(opts.perfEd)
    Edz = Si * opts.perfEd(:);
    Edz = Edz / norm(Edz);
    Hf  = net1.H.df * S;
    sf  = max(vecnorm(Hf, 2, 2));
    Hf  = Hf / sf;
    nuf = sdpvar(1);
    nur = 0;
    if opts.perfRoc
        nur = sdpvar(1);
        Hr = cell(nInv, 2);
        sr = 0;
        for i = 1:nInv
            for e = 1:2
                Tq = S * AqD{1, i, e};
                Hr{i, e} = P.base.fb * Tq(net1.lay.iOmega(i), :);
                sr = max(sr, norm(Hr{i, e}));
            end
        end
    end
    for v = 1:size(sg, 1)
        Pv = P0;
        Jv = zeros(1, nInv);
        for i = 1:nInv
            Jv(i) = Jb(i, 1 + (sg(v, i) > 0));
            Pv = Pv + Jv(i) * Pk{i};
        end
        F = [F, Edz' * Pv * Edz <= 1]; %#ok<AGROW>
        for i = 1:nInv
            F = [F, [Pv, Hf(i, :)'; Hf(i, :), nuf] >= 0]; %#ok<AGROW>
            if opts.perfRoc
                for e = 1:2
                    r = Hr{i, e} / sr;
                    F = [F, [Pv, r'; r, nur * Jv(i)^2] >= 0]; %#ok<AGROW>
                end
            end
        end
    end
end
% one-variable conditions, per network
for m = 1:nN
    C0 = P0 * A0{m} + A0{m}' * P0 + 2 * alpha * P0 + dl * eye(n);
    Ci = cell(1, nInv);
    Csum = 0;
    for i = 1:nInv - 1
        Ci{i} = sdpvar(n);
        Csum = Csum + Ci{i};
    end
    Ci{nInv} = C0 - Csum;                    % sum_i C_i = C0
    for i = 1:nInv
        Y = Pk{i} * A0{m} + A0{m}' * Pk{i} + 2 * alpha * Pk{i};
        for e = 1:2
            Aq = AqD{m, i, e};
            X = P0 * Aq + Aq' * P0;
            Z = Pk{i} * Aq + Aq' * Pk{i};
            if opts.rateSlack
                rates = {gamma(i) * Qk{i}};
            else
                rates = {gamma(i) * Pk{i}, -gamma(i) * Pk{i}};
            end
            for r = 1:numel(rates)
                X1 = Ci{i} + Z + rates{r};
                % J * G_i(J) = X + J X1 + J^2 Y <= 0 on [Jmin, Jmax]
                F = [F, box_psd(-X, {-X1}, {-Y}, Jb(i, 1), Jb(i, 2))]; %#ok<AGROW>
            end
        end
    end
end
% Corollary-2 constant N_i bounded by Nbar_i (nominal network)
if ~isempty(opts.Nbar) && opts.NbarLowM
    % lighter, more conservative form (large cases): one constant M with
    % M <= P(J) on the box (corners) and -Nbar_i M <= He(P(J) Aq_i) <= Nbar_i M.
    % He(P(J) Aq_i) depends on J_i only (P_k Aq_i = 0, k ~= i), so its two
    % J_i ends and the two D_i ends suffice; then He <= Nbar M <= Nbar P(J).
    Mlow = sdpvar(n);
    for v = 1:size(sg, 1)
        PJ = P0;
        for i = 1:nInv
            PJ = PJ + Jb(i, 1 + (sg(v, i) > 0)) * Pk{i};
        end
        F = [F, PJ - Mlow >= 0]; %#ok<AGROW>
    end
    F = [F, Mlow >= 0];
    for i = 1:nInv
        for je = 1:2
            for e = 1:2
                Aq = AqD{1, i, e};
                PJi = P0 + Jb(i, je) * Pk{i};      % only P0 and P_i act on Aq_i
                H = PJi * Aq + Aq' * PJi;
                F = [F, opts.Nbar(i) * Mlow - H >= 0, opts.Nbar(i) * Mlow + H >= 0]; %#ok<AGROW>
            end
        end
    end
elseif ~isempty(opts.Nbar)
    for v = 1:size(sg, 1)
        PJ = P0;
        for i = 1:nInv
            PJ = PJ + Jb(i, 1 + (sg(v, i) > 0)) * Pk{i};
        end
        for i = 1:nInv
            for e = 1:2
                Aq = AqD{1, i, e};
                H = PJ * Aq + Aq' * PJ;
                F = [F, opts.Nbar(i) * PJ - H >= 0, opts.Nbar(i) * PJ + H >= 0]; %#ok<AGROW>
            end
        end
    end
end
if ~isempty(opts.perfEd)
    if opts.perfRoc
        obj = nuf + opts.perfW * (sr / sf)^2 * nur;
    else
        obj = nuf;
    end
elseif opts.feasOnly
    obj = [];
else
    obj = -dl;
end
t0 = tic;
dg = optimize(F, obj, lmi_options(cfg));
info = check_solve(dg, F, cfg.check.tolSolve);
info.time_s = toc(t0);

cert = struct('mode', 'continuous', 'continuous', true, 'nNets', nN, 'gamma', gamma, ...
              'alpha', alpha, 'Jbox', Jb, 'S', S, 'A0z', A0{1}, 'solveInfo', info, ...
              'verified', false, 'Nrig', NaN(1, nInv), 'dtMax', NaN, 'worstCheck', NaN);
cert.AqzV = cell(1, size(DV, 1));
for v = 1:size(DV, 1)
    cert.AqzV{v} = cellfun(@(X) Si * X * S, net_Aq(net1, DV(v, :)), 'UniformOutput', false);
end
cert.Aqz = cellfun(@(X) Si * X * S, net1.Anetq, 'UniformOutput', false);
if ~info.ok
    return
end
cert.Pz0 = value(P0);
cert.Pzk = cellfun(@value, Pk, 'UniformOutput', false);
cert.deltaZ = value(dl);
cert.P0 = Si' * cert.Pz0 * Si;
cert.Pk = cellfun(@(X) Si' * X * Si, cert.Pzk, 'UniformOutput', false);
cert.delta = cert.deltaZ / max(diag(S))^2;
if ~isempty(opts.perfEd)
    cert.nu = [value(nuf) * sf^2, NaN];
    if opts.perfRoc
        cert.nu(2) = value(nur) * sr^2;
    end
end
% code test: random points of the box, every network (no tolerance games)
rs = RandStream('mt19937ar', 'Seed', 8);
Ju = Jb(:, 1)' + rand(rs, 500, nInv) .* (Jb(:, 2) - Jb(:, 1))';
w = -Inf;
for m = 1:nN
    c = cert;
    c.A0z = A0{m};
    for v = 1:size(DV, 1)
        Dv = DV(v, :);
        c.AqzV{v} = cellfun(@(X) Si * X * S, net_Aq(nets{m}, Dv), 'UniformOutput', false);
    end
    w = max(w, cert_check(c, Ju));
end
cert.worstCheck = w;
% rigorous N_i of Corollary 2: He(P(J) Aq_i) <= N_i P(J) and >= -N_i P(J)
% for all J in the box. Both sides are affine in J (P_k Aq_i = 0, k ~= i),
% so the box corners suffice; N_i by bisection on the corners, every D corner.
Nr = zeros(1, nInv);
for i = 1:nInv
    lo = 0;
    hi = 1;
    while ~n_ok(cert, i, hi, sg, Jb, DV, Si, S, net1)
        hi = 2 * hi;
    end
    for it = 1:40
        mid = (lo + hi) / 2;
        if n_ok(cert, i, mid, sg, Jb, DV, Si, S, net1)
            hi = mid;
        else
            lo = mid;
        end
    end
    Nr(i) = hi;
end
cert.Nrig = Nr;
if alpha > 0
    cert.dtMax = 4 * alpha / sum(Nr .* gamma ./ Jb(:, 1)' .^ 2);
end
epsP = Inf;
for v = 1:size(sg, 1)
    Jc = arrayfun(@(i) Jb(i, 1 + (sg(v, i) > 0)), 1:nInv);
    epsP = min(epsP, min(eig(sym2(cert_storage(cert, Jc, true)))));
end
cert.epsLowZ = epsP;
cert.verified = info.ok && epsP > 0 && w <= cfg.check.tolSolve;
end

function ok = n_ok(cert, i, N, sg, Jb, DV, Si, S, net)
ok = true;
for v = 1:size(sg, 1)
    Jc = arrayfun(@(k) Jb(k, 1 + (sg(v, k) > 0)), 1:size(Jb, 1));
    PJ = sym2(cert_storage(cert, Jc, true));
    for d = 1:size(DV, 1)
        Aq = net_Aq(net, DV(d, :));
        Az = Si * Aq{i} * S;
        H = PJ * Az + Az' * PJ;
        if min(eig(N * PJ - H)) < 0 || min(eig(N * PJ + H)) < 0
            ok = false;
            return
        end
    end
end
end

function X = sym2(X)
X = (X + X') / 2;
end
