function coupling = coupling_lmi(cfg, P, M, p2) %#ok<INUSL>
%COUPLING_LMI  Network coupling condition (4) of Theorem 2 (Section 8.6).
%
%   coupling = coupling_lmi(cfg, P, M, p2)
%
%   Pi_tot = blockdiag of every subsystem's supply matrix Pi_s from
%   phase 2, in the port order w = [u_1; y_1; u_2; y_2; ...]. Checks
%       N' T' Pi_tot T N <= 0
%   independently, by computing its largest eigenvalue (relative to its
%   size) with the stored numbers - no solver.
%
%   OUTPUT
%     coupling.feasible   maxEig <= cfg.check.tolLMI
%     coupling.maxEig     largest eigenvalue of N'T'Pi_tot T N
%     coupling.budget     NaN (power-balance budget, diagnostic only)
%     coupling.PiTot      assembled supply matrix
%     coupling.solveInfo  method

net = M.net;
C   = subsystem_certs(M, p2);
blocks = cellfun(@(c) c.Pi, C, 'UniformOutput', false);
PiTot = blkdiag(blocks{:});
Q = net.N' * net.T' * PiTot * net.T * net.N;
Q = (Q + Q') / 2;

coupling.maxEig   = max(eig(Q)) / max(1, norm(Q, 'fro'));
coupling.feasible = coupling.maxEig <= cfg.check.tolLMI;
coupling.budget   = NaN;      % only meaningful for the power-balance supply (diagnostic)
coupling.PiTot    = PiTot;
coupling.solveInfo = struct('method', 'direct eigenvalue check');
log_msg(cfg, '   coupling (4): max eig %.2e -> feasible %d', coupling.maxEig, coupling.feasible);
end
