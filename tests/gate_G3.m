function [pass, msg] = gate_G3(cfg, P, R) %#ok<INUSL>
%GATE_G3  Gate G3 (end of W6): the network certificate passes the
%   independent re-check (fresh random points, grid midpoints, box edges)
%   and the certified region Omega is not empty.

c = R.phase3.netcheck;
o = R.phase3.omega;

pass = c.verified && o.rOmega > 0;
msg  = sprintf(['network certificate re-checked on %d points: %s (worst relative eig %.2e, ' ...
                'must be <= %.0e); region radius r_Omega = %.3g pu (%s), load steps up to %.3g pu start inside'], ...
               c.nPoints, tf_text(c.verified, 'yes', 'no'), c.worst, cfg.check.tolSolve, o.rOmega, ...
               o.method, o.dPOmega);
end
