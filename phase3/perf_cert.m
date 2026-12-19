function perf = perf_cert(cfg, P, M, p2)
%PERF_CERT  Grid-code performance certificate (Theorem 3; Section 8.6).
%   Peak bounds on |delta f| and RoCoF for every admissible J trajectory
%   and every load step |dP| <= dPmax.
%
%   perf = perf_cert(cfg, P, M, p2)
%
%   The storage is NOT redesigned: V = xi' P(J) xi with the centralised
%   network storage P(J) = P0 + sum J_i P_i of phase 2 (certDeploy). Since V never increases (Theorem 2),
%   V(t) <= V(0) = dP^2 Ed' P Ed <= ell1 dP^2, and |z_k| <= sqrt(mu_k V).
%     ell1     = max_J Ed' P(J) Ed            P affine in J -> box vertices (exact)
%     mu_df,i  = max_J h P(J)^-1 h'           convex in J  -> box vertices (exact)
%     mu_roc,i = max_{J,D} h P(J)^-1 h' / J_i^2   RoCoF row h(D)/J_i: dense grid +
%                local refinement (not an SOS bound; checked on unseen points)
%   Peaks for a step dP:
%     |f - f0| <= dP (fb Ed_omega + sqrt(ell1 mu_df))   (steady offset + transient)
%     RoCoF    <= dP sqrt(ell1 mu_roc), windowed: min(that, 2 dP sqrt(ell1 mu_df)/Tw)
%   dPmaxCert = largest dP keeping both within P.gridCode limits.
%
%   OUTPUT
%     perf.mu           nInv x 2 [mu_df, mu_roc]
%     perf.ell1         level per unit step squared
%     perf.peakCert     nInv x 2 certified peaks at P.gridCode.dPmax [Hz, Hz/s] (Fig. R13)
%     perf.dPmaxCert    largest certified step [pu] (Gate G4, Fig. R14)
%     perf.rocofWindow  windowed RoCoF bound at dPmax
%     perf.feasible     the phase-2 certificate is verified (the bound rests on it)
%     perf.verified     sampled values never exceed mu and ell1

net  = M.net;
nInv = P.nInv;
cert = p2.certDeploy;     % deployed budgets (storage from perf_storage)
Jb   = cert.Jbox;
Ed = M.eq.Ed(:);
fb = P.base.fb;
Pof = @(J) cert_storage(cert, J);

% Vertices
V = zeros(2^nInv, nInv);
for r = 0:2^nInv - 1
    for i = 1:nInv
        V(r + 1, i) = Jb(i, 1 + (bitand(r, 2^(i - 1)) > 0));
    end
end

ell1  = 0;
muDf  = zeros(nInv, 1);
for r = 1:size(V, 1)
    Pv   = Pof(V(r, :));
    ell1 = max(ell1, Ed' * Pv * Ed);
    for i = 1:nInv
        h = net.H.df(i, :);
        muDf(i) = max(muDf(i), h * (Pv \ h'));
    end
end

% RoCoF gains: grid + refinement
nG = cfg.perf.nGrid;
if nInv > 2
    nG = max(3, round(2000^(1/nInv)));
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
muRoc = zeros(nInv, 1);
% RoCoF row of inverter i depends on the damping: worst over the damping
% corners (h P^-1 h' is convex in the row, the row is affine in D)
DV = d_vertices(cfg, P);
Hroc = cell(1, size(DV, 1));
for v = 1:size(DV, 1)
    Aqv = net_Aq(net, DV(v, :));
    Hroc{v} = zeros(nInv, net.nx);
    for i = 1:nInv
        Hroc{v}(i, :) = fb * Aqv{i}(net.lay.iOmega(i), :);
    end
end
froc  = @(J, i) max(cellfun(@(H) H(i, :) * (Pof(J) \ H(i, :)'), Hroc)) / J(i)^2;
for i = 1:nInv
    vals = arrayfun(@(k) froc(pts(k, :), i), 1:size(pts, 1));
    [muRoc(i), kb] = max(vals);
    opt = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp');
    try
        Jr = fmincon(@(J) -froc(J(:)', i), pts(kb, :)', [], [], [], [], Jb(:, 1), Jb(:, 2), [], opt);
        muRoc(i) = max(muRoc(i), froc(Jr(:)', i));
    catch
    end
end

% Peaks and the largest certified step
iw  = net.lay.iOmega;
EdW = abs(Ed(iw));                       % steady frequency offset per unit step [pu]
dfPU    = fb * EdW(:) + sqrt(ell1 * muDf);
rocPU   = sqrt(ell1 * muRoc);
rocWinPU = min(rocPU, 2 * sqrt(ell1 * muDf) / P.gridCode.Tw);
dP = P.gridCode.dPmax;
perf.mu          = [muDf, muRoc];
perf.ell1        = ell1;
perf.dfSteadyPerPu = fb * EdW(:);
perf.peakCert    = dP * [dfPU, rocWinPU];
perf.rocofWindow = dP * rocWinPU;
perf.dPmaxCert   = min([P.gridCode.dfMax ./ dfPU; P.gridCode.rocofMax ./ rocWinPU]);

% Independent check on unseen points
rs = RandStream('mt19937ar', 'Seed', 4);
ok = true;
for k = 1:cfg.perf.nUnseen
    J  = (Jb(:, 1) + rand(rs, nInv, 1) .* (Jb(:, 2) - Jb(:, 1)))';
    Pv = Pof(J);
    ok = ok && Ed' * Pv * Ed <= ell1 * (1 + 1e-9);
    for i = 1:nInv
        h  = net.H.df(i, :);
        ok = ok && h * (Pv \ h') <= muDf(i) * (1 + 1e-9) && froc(J, i) <= muRoc(i) * (1 + 1e-6);
    end
end
allCerts = cert.verified;
perf.feasible = allCerts && all(isfinite(perf.peakCert(:)));
perf.verified = ok;
log_msg(cfg, '   Theorem 3: at dP = %.3g pu, |df| <= %s Hz, RoCoF <= %s Hz/s; dPmax_cert = %.3g pu', ...
        dP, mat2str(perf.peakCert(:, 1)', 3), mat2str(perf.peakCert(:, 2)', 3), perf.dPmaxCert);
end
