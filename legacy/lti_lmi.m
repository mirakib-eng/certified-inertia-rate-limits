function [F, L] = lti_lmi(sys, Pst, Pi, delta)
%LTI_LMI  Dissipation inequality of a subsystem that does not depend on J
%   (line, load or virtual resistor):
%
%   L = [He(P A) + delta I,  P B;  B' P,  0] - M' Pi M  <= 0,   M = [0 I; C D]
%
%   F = lti_lmi(sys, Pst, Pi, delta)   sys.A .B .C .D;  Pst storage (sdpvar
%   or numbers; [] when the subsystem has no states).

nx = size(sys.A, 1);
nu = size(sys.B, 2);
Mz  = [zeros(nu, nx), eye(nu); sys.C, sys.D];
SPi = Mz' * Pi * Mz;
if nx == 0
    L = -SPi;
else
    L = [Pst*sys.A + sys.A'*Pst + delta*eye(nx), Pst*sys.B; ...
         sys.B'*Pst,                             zeros(nu)] - SPi;
end
F = [-L >= 0];
end
