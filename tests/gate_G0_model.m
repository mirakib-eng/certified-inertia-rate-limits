function [pass, msg] = gate_G0_model(cfg, P, R) %#ok<INUSL>
%GATE_G0_MODEL  Model check at the end of WP1.
%
%   Not a formal gate in Table 14, but nothing later is valid without it.
%   Passes when
%     (i)   Proposition 1 holds: J and D do not move the equilibrium,
%     (ii)  A_net is affine in q = 1/J and q_i only changes the omega_i row,
%     (iii) the subsystem port models, composed through the interconnection,
%           reproduce the full network model (needed for Theorem 2), and
%     (iv)  if opts.useSimulink, the EMT model settles to the same operating
%           point (P, Q, |V|, frequency, angle).

eq  = R.phase0.eq;
net = R.phase0.net;
tol = cfg.check;

ok1 = eq.prop1Error <= tol.tolModel;
ok2 = net.affineError <= tol.tolLin && net.qRowError <= tol.tolLin;
ok3 = net.decompError <= tol.tolLin;
pass = ok1 && ok2 && ok3;
msg  = sprintf(['Proposition 1 error %.1e (tol %.0e); affine in 1/J: %.1e / %.1e; ' ...
                'port decomposition: %.1e (tol %.0e)'], ...
               eq.prop1Error, tol.tolModel, net.affineError, net.qRowError, ...
               net.decompError, tol.tolLin);

if cfg.useSimulink && isfield(R.phase0, 'linCheck')
    e    = R.phase0.linCheck.maxErr;
    pass = pass && R.phase0.linCheck.settled && e <= tol.tolEMT;
    msg  = [msg, sprintf('; EMT vs model: largest steady-state difference %.1e (tol %.0e)', ...
                         e, tol.tolEMT)];
end
end
