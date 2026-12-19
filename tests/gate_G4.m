function [pass, msg] = gate_G4(cfg, P, R)
%GATE_G4  Gate G4 (end of W8): the deployed budgets are certified with
%   their re-solved storage, the Phase-2 reference is verified, the margin
%   share g is valid (0 <= g < 1), the deployed budgets still meet the
%   legitimate need gammaReq, and Theorem 3 is feasible and verified for a
%   useful load step dPmax.

a  = R.phase4.alloc;
c  = R.phase4.central;
g  = R.phase4.gap;
pf = R.phase3.perf;

okAlloc = a.solved && a.verified && c.verified && g >= -cfg.check.tolGap && g < 1 && ...
          all(a.gamma(:)' >= P.gammaReq(:)');
okPerf  = pf.feasible && pf.verified && pf.dPmaxCert >= P.gridCode.minUsefulDP;
pass    = okAlloc && okPerf;

yn  = @(x) tf_text(x, 'yes', 'no');
msg = sprintf(['allocation solved/verified: %s/%s, centralised verified: %s; ' ...
               't* = %.3g, t_central = %.3g, g = %.3g; Theorem 3 feasible/verified: %s/%s, ' ...
               'certified dPmax = %.3g pu (useful from %.3g pu)'], ...
              yn(a.solved), yn(a.verified), yn(c.verified), a.t, c.t, g, ...
              yn(pf.feasible), yn(pf.verified), pf.dPmaxCert, P.gridCode.minUsefulDP);
end
