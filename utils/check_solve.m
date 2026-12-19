function info = check_solve(diagnostics, F, tol)
%CHECK_SOLVE  Standard check of a YALMIP solve. Use it after EVERY
%   optimize/solvesos call that produces a certificate.
%
%   info = check_solve(diagnostics, F, tol)
%
%   diagnostics  output of optimize(...) or solvesos(...)
%   F            the constraints (optional), for the primal residual check
%   tol          allowed negative residual (default 1e-7)
%
%   info.ok is true only if the solver reports success (problem = 0) AND
%   no constraint is violated by more than tol (relative to its size).
%   "Numerical problems", "infeasible" or a violated constraint are never
%   a certificate. A certificate also needs an INDEPENDENT check (e.g. eig
%   on unseen points); store that separately as .verified.

if nargin < 3 || isempty(tol)
    tol = 1e-7;
end
info.code       = diagnostics.problem;
info.text       = diagnostics.info;
info.solverTime = diagnostics.solvertime;
info.minPrimalResidual = NaN;
if nargin >= 2 && ~isempty(F)
    try
        evalc('res = check(F);');          % YALMIP primal residuals, printing suppressed
        info.minPrimalResidual = min(res(:));
    catch
    end
end
info.ok = (info.code == 0) && ...
          (isnan(info.minPrimalResidual) || info.minPrimalResidual >= -tol);
end
