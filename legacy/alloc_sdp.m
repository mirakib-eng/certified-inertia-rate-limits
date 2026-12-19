function alloc = alloc_sdp(cfg, P, M, p2, p3) %#ok<INUSD>
%ALLOC_SDP  Contract-based rate-budget allocation, problem (5)
%   (Proposition 2; Section 8.7, Stage 2).
%
%   alloc = alloc_sdp(cfg, P, M, p2, p3)
%
%   maximise t  subject to  gamma_i >= t * gammaReq_i, every local
%   certificate with its FROZEN storage (phase 2), and the coupling budget.
%   One SDP; all constraints are LMIs because the storages are fixed.
%   If t* < 1 the requirements cannot all be met; t* says by how much.
%
%   OUTPUT
%     alloc.solved      SDP solved and passed check_solve
%     alloc.verified    independent check passed (Gate G4)
%     alloc.t           t* (minimum normalised rate)
%     alloc.gamma       1 x nInv budgets gamma_i (loaded into the screening module)
%     alloc.delta       margins (scaled coordinates), alloc.theta = supply weights
%     alloc.solveInfo

r = alloc_core(cfg, P, M, p2, 'max_t');
alloc.solved    = r.solved;
alloc.verified  = r.verified;
alloc.t         = r.t;
alloc.gamma     = r.gamma;
alloc.delta     = r.deltaZ;
alloc.kappa     = r.kappa;
alloc.theta     = struct('Pi', {r.Pi});      % re-optimised supply matrices
alloc.solveInfo = r.solveInfo;
log_msg(cfg, '   allocation (5): solved %d, verified %d, t* = %.3g, gamma = %s s/s', ...
        r.solved, r.verified, r.t, mat2str(r.gamma, 3));
end
