function ops = lmi_options(cfg)
%LMI_OPTIONS  YALMIP/MOSEK settings from cfg.solver (Section 8.12).
%
%   ops = lmi_options(cfg)
%   Default MOSEK tolerances while exploring; cfg.solver.final = true
%   tightens them to cfg.solver.tolFinal for the certificates in the paper.

ops = sdpsettings('solver', cfg.solver.name, 'verbose', cfg.solver.verbose, 'cachesolvers', 1);
if cfg.solver.final && strcmpi(cfg.solver.name, 'mosek')
    t = cfg.solver.tolFinal;
    ops.mosek.MSK_DPAR_INTPNT_CO_TOL_PFEAS   = t;
    ops.mosek.MSK_DPAR_INTPNT_CO_TOL_DFEAS   = t;
    ops.mosek.MSK_DPAR_INTPNT_CO_TOL_REL_GAP = t;
end
end
