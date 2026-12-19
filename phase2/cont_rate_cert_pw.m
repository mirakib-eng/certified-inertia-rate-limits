function cert = cont_rate_cert_pw(cfg, P, net, Jb, gamma, alpha, opts)
%CONT_RATE_CERT_PW  Continuous-domain rate certificate (review S01) with a
%   PIECEWISE-AFFINE storage: the J range of every inverter is split into a
%   few segments and the storage may change slope from segment to segment
%   (it stays continuous in J, so V has no jumps).
%
%   cert = cont_rate_cert_pw(cfg, P, net, Jb, gamma, alpha, opts)
%   opts.breaks  1 x m vector of interior breakpoints, common to every inverter
%                (empty = one segment = cont_rate_cert)
%   opts.Nbar    1 x nInv: also require N_i <= Nbar_i (Corollary 2), empty = no bound
%
%   STORAGE  P(J) = P0 + sum_i Phi_i(J_i). Phi_i acts only on the states of
%   inverter i and is continuous and affine on each segment [t_s, t_s+1]:
%   Phi_i(J) = A_is + J B_is. Its values W_i,s at the breakpoints are the
%   unknowns. As in cont_rate_cert, Phi_k Aq_i = 0 for k ~= i, so the
%   dissipation matrix is a constant plus one term per inverter that
%   depends on J_i alone; on every segment that term times J is a quadratic
%   matrix polynomial in one variable and box_psd (Lukacs) is exact on the
%   segment. V = x' P(J) x is absolutely continuous in t (Phi continuous),
%   so the segment-wise derivative bound holds along any trajectory.
%
%   SUFFICIENT FORMS USED (conservative, all rigorous)
%   - P(J) >= I: P0 - I = sum_i E_i with Phi_i(t) + E_i >= 0 at the
%     breakpoints of inverter i (Phi_i is piecewise affine).
%   - N bound: L_k <= Phi_k(t) at the breakpoints of k, and
%     -Nbar_i Q <= He((P0 + Phi_i(t)) Aq_i) <= Nbar_i Q with
%     Q = P0 + Phi_i(t) + sum_{k~=i} L_k <= P(J), at the breakpoints t of i.
%   After the solve, the N_i are computed EXACTLY on the full breakpoint grid
%   (both sides are affine on every sub-box, so its vertices suffice).

if nargin < 7
    opts = struct();
end
if ~isfield(opts, 'breaks')
    opts.breaks = [];
end
if ~isfield(opts, 'Nbar')
    opts.Nbar = [];
end
% Theorem-3 storage: Ed' P Ed <= 1 and min nu_f, h_i P^-1 h_i' <= nu_f on the
% breakpoint grid (P affine on every sub-box -> exact); see cont_rate_cert
if ~isfield(opts, 'perfEd')
    opts.perfEd = [];
end
if ~isfield(opts, 'perfEllOnly')
    opts.perfEllOnly = false;          % light form: keep I <= P, minimise max Ed' P Ed only
end
pLow = 1;
pHigh = cfg.central.condMax;
if ~isempty(opts.perfEd) && ~opts.perfEllOnly
    pLow = 1e-3;
    pHigh = 1e2;
end
nInv = P.nInv;
J0 = [P.inv.J0];
gamma = gamma(:)';
Anom = net.Anet0;
for i = 1:nInv
    Anom = Anom + net.Anetq{i} / J0(i);
end
S  = state_scaling(Anom);
Si = diag(1 ./ diag(S));
n  = size(Anom, 1);
DV = d_vertices(cfg, P);
Db = [min(DV, [], 1); max(DV, [], 1)]';
A0 = Si * net.Anet0 * S;
AqD = cell(nInv, 2);
for i = 1:nInv
    for e = 1:2
        Dv = net.Dnom;
        Dv(i) = Db(i, e);
        Aq = net_Aq(net, Dv);
        AqD{i, e} = Si * Aq{i} * S;
    end
end
T = cell(1, nInv);                          % breakpoints incl. ends
for i = 1:nInv
    br = opts.breaks(opts.breaks > Jb(i, 1) & opts.breaks < Jb(i, 2));
    T{i} = [Jb(i, 1), sort(br(:))', Jb(i, 2)];
end
he = @(X) X + X';

yalmip('clear');
P0 = sdpvar(n);
W  = cell(1, nInv);                         % W{i}{s}: Phi_i at breakpoint s
E  = cell(1, nInv);
F  = [];
for i = 1:nInv
    ix = net.lay.subs{i}.ix;
    Ei = zeros(numel(ix), n);
    Ei(:, ix) = eye(numel(ix));
    W{i} = cell(1, numel(T{i}));
    for s = 1:numel(T{i})
        W{i}{s} = Ei' * sdpvar(numel(ix)) * Ei;
    end
    E{i} = Ei;
end
% P(J) >= I and P(J) <= condMax I via the split P0 = sum_i (Elo_i) ...
Elo = cell(1, nInv);
Ehi = cell(1, nInv);
sumLo = 0;
sumHi = 0;
for i = 1:nInv - 1
    Elo{i} = sdpvar(n);
    Ehi{i} = sdpvar(n);
    sumLo = sumLo + Elo{i};
    sumHi = sumHi + Ehi{i};
end
Elo{nInv} = (P0 - pLow * eye(n)) - sumLo;
Ehi{nInv} = (pHigh * eye(n) - P0) - sumHi;
for i = 1:nInv
    for s = 1:numel(T{i})
        F = [F, W{i}{s} + Elo{i} >= 0, Ehi{i} - W{i}{s} >= 0]; %#ok<AGROW>
    end
end
% dissipation, per inverter and segment
dl = cfg.lmi.deltaMin;
C0 = he(P0 * A0) + 2 * alpha * P0 + dl * eye(n);
Ci = cell(1, nInv);
Csum = 0;
for i = 1:nInv - 1
    Ci{i} = sdpvar(n);
    Csum = Csum + Ci{i};
end
Ci{nInv} = C0 - Csum;
for i = 1:nInv
    ix = net.lay.subs{i}.ix;
    for s = 1:numel(T{i}) - 1
        ta = T{i}(s);
        tb = T{i}(s + 1);
        B  = (W{i}{s + 1} - W{i}{s}) / (tb - ta);
        Aa = W{i}{s} - ta * B;
        Qs = sdpvar(numel(ix));
        Q  = E{i}' * Qs * E{i};
        F  = [F, Q - B >= 0, Q + B >= 0]; %#ok<AGROW>
        Y  = he(B * A0) + 2 * alpha * B;
        for e = 1:2
            Aq = AqD{i, e};
            X  = he((P0 + Aa) * Aq);
            X1 = Ci{i} + he(Aa * A0) + 2 * alpha * Aa + he(B * Aq) + gamma(i) * Q;
            F  = [F, box_psd(-X, {-X1}, {-Y}, ta, tb)]; %#ok<AGROW>
        end
    end
end
% N bound
if ~isempty(opts.Nbar)
    L = cell(1, nInv);
    for k = 1:nInv
        ix = net.lay.subs{k}.ix;
        L{k} = E{k}' * sdpvar(numel(ix)) * E{k};
        for s = 1:numel(T{k})
            F = [F, W{k}{s} - L{k} >= 0]; %#ok<AGROW>
        end
    end
    for i = 1:nInv
        Lo = 0;
        for k = setdiff(1:nInv, i)
            Lo = Lo + L{k};
        end
        for s = 1:numel(T{i})
            Pi = P0 + W{i}{s};
            Qlow = Pi + Lo;
            for e = 1:2
                H = he(Pi * AqD{i, e});
                F = [F, opts.Nbar(i) * Qlow - H >= 0, opts.Nbar(i) * Qlow + H >= 0]; %#ok<AGROW>
            end
        end
    end
end
obj = [];
if ~isempty(opts.perfEd)
    Edz = Si * opts.perfEd(:);
    Edz = Edz / norm(Edz);
    Hf  = net.H.df * S;
    sf  = max(vecnorm(Hf, 2, 2));
    Hf  = Hf / sf;
    nuf = sdpvar(1);
    cnt = cellfun(@numel, T);
    for g = 1:prod(cnt)
        sub = cell(1, nInv);
        [sub{:}] = ind2sub(cnt, g);
        Pg = P0;
        for i = 1:nInv
            Pg = Pg + W{i}{sub{i}};
        end
        if opts.perfEllOnly
            F = [F, Edz' * Pg * Edz <= nuf]; %#ok<AGROW>
        else
            F = [F, Edz' * Pg * Edz <= 1]; %#ok<AGROW>
            for i = 1:nInv
                F = [F, [Pg, Hf(i, :)'; Hf(i, :), nuf] >= 0]; %#ok<AGROW>
            end
        end
    end
    obj = nuf;
end
t0 = tic;
dg = optimize(F, obj, lmi_options(cfg));
info = check_solve(dg, F, cfg.check.tolSolve);
info.time_s = toc(t0);
cert = struct('continuous', true, 'piecewise', true, 'breaks', {T}, 'gamma', gamma, 'alpha', alpha, ...
              'Jbox', Jb, 'S', S, 'solveInfo', info, 'verified', false, 'Nrig', NaN(1, nInv), ...
              'dtMax', NaN, 'worstCheck', NaN, 'epsLow', NaN);
if ~info.ok
    return
end
cert.Pz0 = value(P0);
cert.Wz = cellfun(@(c) cellfun(@value, c, 'UniformOutput', false), W, 'UniformOutput', false);
if ~isempty(opts.perfEd)
    cert.nu = [value(nuf) * sf^2, NaN];
    if opts.perfEllOnly
        cert.nu = [NaN NaN];
        cert.ellZ = value(nuf);
    end
end
PJ = @(J) storage(cert, J);
% exact N_i and P(J) > 0 on the full breakpoint grid
grid = breakpoint_grid(T);
epsLow = Inf;
for g = 1:size(grid, 1)
    epsLow = min(epsLow, min(eig(PJ(grid(g, :)))));
end
cert.epsLow = epsLow;
Nr = zeros(1, nInv);
for i = 1:nInv
    lo = 0;
    hi = 1;
    while ~n_ok(PJ, AqD, i, hi, grid)
        hi = 2 * hi;
    end
    for it = 1:40
        mid = (lo + hi) / 2;
        if n_ok(PJ, AqD, i, mid, grid)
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
% code test at random points of the box: every damping corner, both rate signs
rs = RandStream('mt19937ar', 'Seed', 8);
w = -Inf;
sgn = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;
for k = 1:100
    J = Jb(:, 1)' + rand(rs, 1, nInv) .* (Jb(:, 2) - Jb(:, 1))';
    Pm = PJ(J);
    for v = 1:size(DV, 1)
        Aq = net_Aq(net, DV(v, :));
        A = A0;
        for i = 1:nInv
            A = A + Si * Aq{i} * S / J(i);
        end
        base = he(Pm * A) + 2 * alpha * Pm + dl * eye(n);
        for r = 1:size(sgn, 1)
            Lm = base;
            for i = 1:nInv
                Lm = Lm + sgn(r, i) * gamma(i) * slope(cert, i, J(i));
            end
            w = max(w, max(eig((Lm + Lm') / 2)));
        end
    end
end
cert.worstCheck = w;
cert.verified = epsLow > 0 && w <= cfg.check.tolSolve;
end

function P = storage(c, J)
P = c.Pz0;
for i = 1:numel(J)
    t = c.breaks{i};
    s = min(numel(t) - 1, max(1, find(J(i) >= t, 1, 'last')));
    a = (J(i) - t(s)) / (t(s + 1) - t(s));
    P = P + (1 - a) * c.Wz{i}{s} + a * c.Wz{i}{s + 1};
end
P = (P + P') / 2;
end

function B = slope(c, i, J)
t = c.breaks{i};
s = min(numel(t) - 1, max(1, find(J >= t, 1, 'last')));
B = (c.Wz{i}{s + 1} - c.Wz{i}{s}) / (t(s + 1) - t(s));
B = (B + B') / 2;
end

function G = breakpoint_grid(T)
G = T{1}(:);
for i = 2:numel(T)
    G = [repmat(G, numel(T{i}), 1), kron(T{i}(:), ones(size(G, 1), 1))];
end
end

function ok = n_ok(PJ, AqD, i, N, grid)
ok = true;
for g = 1:size(grid, 1)
    Pm = PJ(grid(g, :));
    for e = 1:2
        H = Pm * AqD{i, e} + AqD{i, e}' * Pm;
        if min(eig(N * Pm - H)) < -1e-9 * norm(Pm) || min(eig(N * Pm + H)) < -1e-9 * norm(Pm)
            ok = false;
            return
        end
    end
end
end
