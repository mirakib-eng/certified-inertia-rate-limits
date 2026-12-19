function alloc = alloc_central(cfg, P, M, p2) %#ok<INUSL>
%ALLOC_CENTRAL  Rate budgets loaded into the screening modules (O4,
%   Section 8.7) - centralised design, enforced locally.
%
%   alloc = alloc_central(cfg, P, M, p2)
%
%   Phase 2 gives the largest certified scale t* (gamma_i = t* gammaReq_i)
%   and the deployed certificate certDeploy at gamma_i = tDep gammaReq_i,
%   the largest budget (<= backoff t*, >= the legitimate need) whose
%   Theorem 3 bound is useful, with a storage designed for that bound
%   (perf_storage). This function packages it.
%
%   OUTPUT
%     alloc.gamma     1 x nInv budgets [s/s]           (Fig. R8, Table R7)
%     alloc.t         tDep
%     alloc.delta, .deltaZ, .lamUp, .epsLow   margins of the deployed storage
%     alloc.cert      the deployed certificate
%     alloc.solved, alloc.verified

c = p2.certDeploy;
alloc.cert     = c;
alloc.t        = c.t;
alloc.gamma    = c.gamma;
alloc.solved   = p2.cert.verified && c.t > 0;
alloc.verified = c.verified;
alloc.delta    = c.delta;
alloc.deltaZ   = c.deltaZ;
alloc.lamUp    = c.lamUp;
alloc.epsLow   = c.epsLow;
log_msg(cfg, '   allocation: gamma = %s s/s (t = %.3g of t* = %.3g), delta %.2e, verified %d', ...
        mat2str(alloc.gamma, 3), alloc.t, p2.cert.t, alloc.delta, alloc.verified);
end
