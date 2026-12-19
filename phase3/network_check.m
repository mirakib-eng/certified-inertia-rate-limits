function nc = network_check(cfg, P, p2)
%NETWORK_CHECK  Independent check of the network certificate (Theorem 2,
%   centralised form). Replaces the coupling LMI (4), which only exists
%   for block-diagonal certificates.
%
%   nc = network_check(cfg, P, p2)
%
%   Re-evaluates both Phase-2 certificates (cert at t*, certDeploy at the
%   deployed budgets) with their returned numbers only
%   (cert_check, no solver) on
%     - cfg.netcheck.nUnseen fresh random J (different seed from Phase 2),
%     - the midpoints between grid points (worst case for a gridded LMI),
%     - the box corners and edges (dense line search).
%
%   OUTPUT  nc.verified, nc.worst, nc.worstRandom, nc.worstMid, nc.worstEdge, nc.nPoints

Jb   = p2.cert.Jbox;
nInv = P.nInv;
tol  = cfg.check.tolSolve;

rs = RandStream('mt19937ar', 'Seed', 31);
Jr = Jb(:, 1)' + rand(rs, cfg.netcheck.nUnseen, nInv) .* (Jb(:, 2) - Jb(:, 1))';

ax = cert_grid(cfg, Jb);
mids = cell(1, nInv);
for i = 1:nInv
    g = ax{i};
    mids{i} = [g, (g(1:end-1) + g(2:end)) / 2];
end
G = cell(1, nInv);
[G{:}] = ndgrid(mids{:});
Jm = zeros(numel(G{1}), nInv);
for i = 1:nInv
    Jm(:, i) = G{i}(:);
end

nE = 50;
Je = zeros(0, nInv);
for i = 1:nInv
    for side = 1:2
        blk = repmat(Jb(:, side)', nE, 1);
        blk(:, i) = linspace(Jb(i, 1), Jb(i, 2), nE)';
        Je = [Je; blk]; %#ok<AGROW>
    end
end

certs = {p2.cert, p2.certDeploy};
[nc.worstRandom, nc.worstMid, nc.worstEdge] = deal(-Inf);
nc.strict = -Inf;
nc.deltaEff = Inf;
okAll = true;
for c = 1:2
    cert = certs{c};
    okAll = okAll && cert.verified;
    if ~cert.verified
        [nc.worstRandom, nc.worstMid, nc.worstEdge, nc.strict] = deal(Inf);
        nc.deltaEff = NaN;
        break
    end
    [w1, s1, d1] = cert_check(cert, Jr);
    [w2, s2, d2] = cert_check(cert, Jm);
    [w3, s3, d3] = cert_check(cert, Je);
    nc.worstRandom = max(nc.worstRandom, w1);
    nc.worstMid    = max(nc.worstMid,    w2);
    nc.worstEdge   = max(nc.worstEdge,   w3);
    nc.strict   = max([nc.strict, s1, s2, s3]);
    nc.deltaEff = min([nc.deltaEff, d1, d2, d3]);
end
nc.worst    = max([nc.worstRandom, nc.worstMid, nc.worstEdge]);
nc.nPoints  = size(Jr, 1) + size(Jm, 1) + size(Je, 1);
nc.verified = okAll && nc.worst <= tol;
nc.verifiedBy = 'margin';
% Strict form (review S16): the strict inequality, which is what Theorem 2
% needs, holds at every checked point with a smaller margin deltaEff.
if ~nc.verified && okAll && nc.strict < -tol
    nc.verified = true;
    nc.verifiedBy = 'strict';
end
log_msg(cfg, '   network check: %d points, worst %.2e (random %.2e, grid midpoints %.2e, edges %.2e), strict %.2e (eff. margin %.2g) -> %s (%s)', ...
        nc.nPoints, nc.worst, nc.worstRandom, nc.worstMid, nc.worstEdge, nc.strict, nc.deltaEff, ...
        tf_text(nc.verified, 'verified', 'NOT verified'), nc.verifiedBy);
end
