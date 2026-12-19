function worst = rate_lmi_check(sys, Jbox, P0, P1, gam, Pi, delta, kappa, kmask, nPts, rs)
%RATE_LMI_CHECK  Independent numerical check of a rate certificate.
%
%   worst = rate_lmi_check(sys, Jbox, P0, P1, gam, Pi, delta, kappa, kmask, nPts, rs)
%
%   Evaluates the ORIGINAL (not multiplied by J) dissipation matrix L(J, v)
%   of rate_lmi_J at nPts random J (plus both box ends) and v = +-gam,
%   and returns the largest eigenvalue found, relative to the size of the
%   matrices. It also includes -lambda_min(P(J)), so worst <= 0 means the
%   certificate holds at every checked point.

nx = size(sys.A0, 1);
nu = size(sys.B0, 2);
Mz  = [zeros(nu, nx), eye(nu); sys.C, sys.D];
SPi = Mz' * Pi * Mz;
Js  = [Jbox(1), Jbox(2), Jbox(1) + rand(rs, 1, nPts) * (Jbox(2) - Jbox(1))];
worst = -Inf;
for J = Js
    A  = sys.A0 + sys.Aq / J;
    B  = sys.B0 + sys.Bq / J;
    PJ = P0 + J * P1;
    for v = [-gam, gam]
        L = [PJ*A + A'*PJ + v*P1 + delta*eye(nx), PJ*B; B'*PJ, kappa*diag(kmask)] - SPi;
        L = (L + L') / 2;
        sc = max(1, norm(L, 'fro'));
        worst = max(worst, max(eig(L)) / sc);
    end
    worst = max(worst, -min(eig((PJ + PJ') / 2)) / max(1, norm(PJ, 'fro')));
end
end
