function [F, X] = rate_lmi_J(sys, Jbox, P0, P1, gam, Pi, delta, kappa, kmask)
%RATE_LMI_J  Rate-dependent dissipation inequality (Theorem 1, eq. 3) for
%   one subsystem whose matrices depend on J only through 1/J.
%
%   F = rate_lmi_J(sys, Jbox, P0, P1, gam, Pi, delta, kappa, kmask)
%
%   sys      .A0 .Aq .B0 .Bq .C .D:  A(J) = A0 + Aq/J,  B(J) = B0 + Bq/J
%   Jbox     [Jmin Jmax]
%   P0, P1   storage P(J) = P0 + J*P1   (sdpvar or fixed numbers)
%   gam      rate bound |dJ/dt| <= gam  (number or sdpvar, not both with P1)
%   Pi       supply-rate matrix (supply_matrix)
%   delta    state margin;  kappa*diag(kmask) input margin
%
%   Condition, for all J in Jbox and v = dJ/dt in {-gam, +gam}:
%     L = [He(P A) + v P1 + delta I,  P B;  B' P,  kappa K] - M' Pi M  <= 0,
%   M = [0 I; C D] maps [xi; u] to [u; y]. Multiplying by J > 0 makes it a
%   quadratic matrix polynomial in J:  J*L = X0 + J X1 + J^2 X2, which
%   box_psd certifies on the interval. P affine in J (not in 1/J) is what
%   recovers the inertia rule of [16] exactly on the swing model.

nx = size(sys.A0, 1);
nu = size(sys.B0, 2);
Mz  = [zeros(nu, nx), eye(nu); sys.C, sys.D];
SPi = Mz' * Pi * Mz;
K   = diag(kmask);

X0 = [P0*sys.Aq + sys.Aq'*P0,   P0*sys.Bq; ...
      sys.Bq'*P0,               zeros(nu)];
X2 = [P1*sys.A0 + sys.A0'*P1,   P1*sys.B0; ...
      sys.B0'*P1,               zeros(nu)];
PB1 = P0*sys.B0 + P1*sys.Bq;
F = [];
X = cell(1, 2);
sg = [-1 1];
for k = 1:2
    X1 = [P0*sys.A0 + sys.A0'*P0 + P1*sys.Aq + sys.Aq'*P1 + sg(k)*gam*P1 + delta*eye(nx), PB1; ...
          PB1',                                                                         kappa*K] - SPi;
    F = [F, box_psd(-X0, {-X1}, {-X2}, Jbox(1), Jbox(2))]; %#ok<AGROW>
    X{k} = {X0, X1, X2};
end
end
