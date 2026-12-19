function [rho, Phi] = monodromy(A0, Aq, Jseq, dt)
%MONODROMY  Floquet multiplier of a periodic J trajectory (Phase 1).
%
%   [rho, Phi] = monodromy(A0, Aq, Jseq, dt)
%
%   A(J) = A0 + sum_i Aq{i}/J_i. Jseq is nSteps x nInv: J held constant
%   over each step of length dt (scalar or nSteps x 1), so one period is
%   Phi = prod_k expm(A(J_k) dt_k). rho = max |eig(Phi)|; rho > 1 means
%   repeating this J pattern destabilises the system (Floquet theory).

n   = size(A0, 1);
Phi = eye(n);
ns  = size(Jseq, 1);
if isscalar(dt)
    dt = dt * ones(ns, 1);
end
for k = 1:ns
    A = A0;
    for i = 1:numel(Aq)
        A = A + Aq{i} / Jseq(k, i);
    end
    Phi = expm(A * dt(k)) * Phi;
end
rho = max(abs(eig(Phi)));
end
