function V = rev_verify_cert(cfg, P, net, cert, dl)
%REV_VERIFY_CERT  Independent a-posteriori verification of a continuous-domain
%   rate certificate (review 2026-12, comment 2). Works for certificates from
%   cont_rate_cert (P(J) = P0 + sum_i J_i P_i) and cont_rate_cert_pw
%   (piecewise-affine P, any number of segments).
%
%   V = rev_verify_cert(cfg, P, net, cert, dl)
%
%   cert  the certificate (scaled fields .Pz0 and .Pzk, or .Pz0 and .Wz/.breaks)
%   dl    the state margin delta used in the solve (scaled coordinates)
%
%   WHAT IS CHECKED
%   The storage P(J) is FIXED to the solved values. A new, small SDP then
%   searches the split C_0 = sum_i C_i, the rate slacks Q and the Lukacs
%   multipliers (S, skew W) that make every one-variable condition hold with
%   the LARGEST common margin t:
%       G_lukacs(i, segment, damping end) >= t I,   Q +- B >= t I.
%   For every J in a segment [a, b] the Lukacs identity gives
%       -J G_i(J) = Z' G Z + (J - a)(b - J) S >= t (1 + J^2) I,
%   so G_i(J) <= -2 t I, and the dissipation matrix of the paper satisfies
%       L <= -(2 sum_i t_i - ||R||) I,   R = C_0 - sum_i C_i (rounding).
%   The margin is then re-evaluated in double precision WITHOUT the solver:
%   t_i is replaced by lambda_min(G) - 2 n eps ||G|| (a bound on the
%   eigenvalue error of a backward-stable symmetric eigensolver), and the
%   rate-slack and storage-positivity margins are checked the same way.
%   If INTLAB is on the path, positive definiteness of every matrix is also
%   verified with interval arithmetic (isspd).
%
%   OUTPUT V: .t (solver margin), .tEff (per inverter), .normR, .margin
%   (certified extra margin on L, scaled), .epsP (min eig P at the grid of
%   breakpoints and box corners, after the error bound), .condP (largest
%   condition number of P there), .mosek (solver residual information),
%   .verified, .intlab, .time_s

t0 = tic;
nInv = P.nInv;
S  = cert.S;
Si = diag(1 ./ diag(S));
n  = size(S, 1);
Jb = cert.Jbox;
gam = cert.gamma(:)';
alpha = cert.alpha;
he = @(X) X + X';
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
P0 = sym2(cert.Pz0);
seg = cert_segments(cert, Jb);

% ---------------- fixed-P margin SDP ----------------
yalmip('clear');
t = sdpvar(1);
C0 = he(P0 * A0) + 2 * alpha * P0 + dl * eye(n);
Ci = cell(1, nInv);
Csum = 0;
for i = 1:nInv - 1
    Ci{i} = sdpvar(n);
    Csum = Csum + Ci{i};
end
Ci{nInv} = C0 - Csum;
F = [t <= 1];
Gs = {};            % symbolic Lukacs matrices, with their (i, s, e) labels
Qs = {};
lab = zeros(0, 3);
labQ = zeros(0, 2);
for i = 1:nInv
    ix = net.lay.subs{i}.ix;
    nb = numel(ix);
    E  = zeros(nb, n);
    E(:, ix) = eye(nb);
    for s = 1:numel(seg{i})
        ta = seg{i}(s).a;
        tb = seg{i}(s).b;
        B  = seg{i}(s).B;
        Aa = seg{i}(s).Aa;
        Bb = sym2(B(ix, ix));
        Qb = sdpvar(nb);
        F  = [F, Qb - Bb - t * eye(nb) >= 0, Qb + Bb - t * eye(nb) >= 0]; %#ok<AGROW>
        Qs{end + 1} = {Qb, Bb}; %#ok<AGROW>
        labQ(end + 1, :) = [i, s]; %#ok<AGROW>
        Q = E' * Qb * E;
        Y = he(B * A0) + 2 * alpha * B;
        for e = 1:2
            Aq = AqD{i, e};
            X  = he((P0 + Aa) * Aq);
            X1 = Ci{i} + he(Aa * A0) + 2 * alpha * Aa + he(B * Aq) + gam(i) * Q;
            Sv = sdpvar(n);
            Wk = sdpvar(n, n, 'skew');
            G12 = (-X1 - (ta + tb) * Sv) / 2 + Wk;
            G = [-X + ta * tb * Sv, G12; G12', -Y + Sv];
            F = [F, Sv >= 0, G - t * eye(2 * n) >= 0]; %#ok<AGROW>
            Gs{end + 1} = G; %#ok<AGROW>
            lab(end + 1, :) = [i, s, e]; %#ok<AGROW>
        end
    end
end
ops = lmi_options(cfg);
dg = optimize(F, -t, ops);
info = check_solve(dg, F, cfg.check.tolSolve);
V = struct('t', NaN, 'tEff', NaN(1, nInv), 'normR', NaN, 'margin', NaN, 'epsP', NaN, ...
           'condP', NaN, 'condPphys', NaN, 'qEff', NaN(1, nInv), 'mosek', mosek_info(dg), 'solve', info, ...
           'verified', false, 'intlab', 'not available', 'dl', dl, 'time_s', NaN);
fprintf('   fixed-P margin SDP: %s (code %d), t = %.3e, min primal residual %.2e\n', ...
        dg.info, dg.problem, value(t), info.minPrimalResidual);
print_mosek(V.mosek);
if dg.problem ~= 0 && dg.problem ~= 4
    V.time_s = toc(t0);
    return
end
V.t = value(t);

% ---------------- independent double-precision re-evaluation ----------------
haveIntlab = exist('intval') > 0 && exist('isspd') > 0; %#ok<EXIST>
intlabOk = true;
tEff = Inf(1, nInv);
for k = 1:numel(Gs)
    Gn = sym2(value(Gs{k}));
    lm = min(eig(Gn));
    err = 2 * size(Gn, 1) * eps * norm(Gn);
    tEff(lab(k, 1)) = min(tEff(lab(k, 1)), lm - err);
    if haveIntlab && lm - err > 0
        intlabOk = intlabOk && isspd(intval(Gn) - (lm - err) / 2 * eye(size(Gn)));
    end
end
qEff = Inf(1, nInv);
for k = 1:numel(Qs)
    Qn = sym2(value(Qs{k}{1}));
    Bb = Qs{k}{2};
    for sg = [-1, 1]
        Mq = sym2(Qn + sg * Bb);
        qEff(labQ(k, 1)) = min(qEff(labQ(k, 1)), min(eig(Mq)) - 2 * size(Mq, 1) * eps * norm(Mq));
    end
end
Cv = cellfun(@(X) sym2(value(X)), Ci, 'UniformOutput', false);
R = sym2(value(C0));
for i = 1:nInv
    R = R - Cv{i};
end
V.normR = norm(R);
V.tEff = tEff;
V.qEff = qEff;
rateCorr = sum(2 * gam .* max(0, -qEff));
V.margin = sum(2 * tEff) - V.normR - rateCorr;

% storage positivity and conditioning on the grid of breakpoints / corners
T = cell(1, nInv);
for i = 1:nInv
    T{i} = unique([arrayfun(@(x) x.a, seg{i}), seg{i}(end).b]);
end
grid = T{1}(:);
for i = 2:nInv
    grid = [repmat(grid, numel(T{i}), 1), kron(T{i}(:), ones(size(grid, 1), 1))]; %#ok<AGROW>
end
epsP = Inf;
condP = 0;
for g = 1:size(grid, 1)
    PJ = storage_at(P0, seg, grid(g, :));
    ev = eig(PJ);
    epsP = min(epsP, min(ev) - 2 * n * eps * max(abs(ev)));
    condP = max(condP, max(ev) / min(ev));
end
% physical coordinates: P_phys = Si' P Si
condPhys = 0;
for g = 1:size(grid, 1)
    PJ = Si' * storage_at(P0, seg, grid(g, :)) * Si;
    ev = eig(sym2(PJ));
    condPhys = max(condPhys, max(ev) / min(ev));
end
V.epsP = epsP;
V.condP = condP;
V.condPphys = condPhys;
if haveIntlab
    V.intlab = sprintf('isspd on every Lukacs matrix: %d', intlabOk);
end
V.verified = V.margin > 0 && epsP > 0 && (~haveIntlab || intlabOk);
V.time_s = toc(t0);
fprintf(['   independent check: min t_eff %.3e (solver t %.3e), ||R|| %.2e, rate corr %.2e\n', ...
         '   CERTIFIED EXTRA MARGIN on L: %.3e  (delta used in the LMI: %.1e)\n', ...
         '   min eig P(J) on grid (after error bound) %.3e, cond P scaled %.2e, physical %.2e\n', ...
         '   INTLAB: %s;  VERIFIED: %d  (%.0f s)\n'], ...
        min(tEff), V.t, V.normR, rateCorr, V.margin, dl, epsP, condP, condPhys, V.intlab, ...
        V.verified, V.time_s);
end

% ------------------------------------------------------------------------
function seg = cert_segments(cert, Jb)
% storage of inverter i on each segment: Phi_i(J) = Aa + J B (scaled)
nInv = size(Jb, 1);
seg = cell(1, nInv);
for i = 1:nInv
    if isfield(cert, 'Wz')
        Tb = cert.breaks{i};
        W = cert.Wz{i};
        for s = 1:numel(Tb) - 1
            B = sym2((W{s + 1} - W{s}) / (Tb(s + 1) - Tb(s)));
            seg{i}(s) = struct('a', Tb(s), 'b', Tb(s + 1), 'B', B, 'Aa', sym2(W{s} - Tb(s) * B));
        end
    else
        seg{i} = struct('a', Jb(i, 1), 'b', Jb(i, 2), 'B', sym2(cert.Pzk{i}), ...
                        'Aa', zeros(size(cert.Pz0)));
    end
end
end

function PJ = storage_at(P0, seg, J)
PJ = P0;
for i = 1:numel(seg)
    s = find(arrayfun(@(x) J(i) >= x.a - 1e-12 && J(i) <= x.b + 1e-12, seg{i}), 1);
    PJ = PJ + seg{i}(s).Aa + J(i) * seg{i}(s).B;
end
PJ = sym2(PJ);
end

function M = mosek_info(dg)
M = struct();
try
    ri = dg.solveroutput.res.info;
    keys = {'MSK_DINF_INTPNT_PRIMAL_FEAS', 'MSK_DINF_INTPNT_DUAL_FEAS', ...
            'MSK_DINF_SOL_ITR_MAX_PEQI', 'MSK_DINF_SOL_ITR_MAX_DEQI', ...
            'MSK_DINF_SOL_ITR_MAX_PBARI', 'MSK_DINF_SOL_ITR_MAX_DBARI', ...
            'MSK_DINF_SOL_ITR_PRIMAL_OBJ', 'MSK_DINF_SOL_ITR_DUAL_OBJ', 'MSK_IINF_INTPNT_ITER'};
    for k = 1:numel(keys)
        if isfield(ri, keys{k})
            M.(keys{k}) = ri.(keys{k});
        end
    end
    M.prosta = dg.solveroutput.res.sol.itr.prosta;
    M.solsta = dg.solveroutput.res.sol.itr.solsta;
catch
end
end

function print_mosek(M)
fn = fieldnames(M);
for k = 1:numel(fn)
    v = M.(fn{k});
    if isnumeric(v)
        fprintf('      %-30s %.3e\n', fn{k}, v);
    else
        fprintf('      %-30s %s\n', fn{k}, v);
    end
end
end

function X = sym2(X)
X = (X + X') / 2;
end
