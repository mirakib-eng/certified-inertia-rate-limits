function Aq = net_Aq(net, Dv)
%NET_AQ  1/J-coefficients of the network matrix at damping values Dv.
%
%   Aq = net_Aq(net, Dv)        Dv: 1 x nInv damping gains [pu]
%
%   The damping gain enters eq. (1) as q_i * D_i, so for fixed D
%       A(J, D) = Anet0 + sum_i Aq{i} / J_i,
%       Aq{i}   = Anetq{i} + (D_i - Dnom_i) * Anetd{i}
%   (exact: A is affine in D_i for fixed J). With Dv = net.Dnom this is
%   net.Anetq. The equilibrium does not depend on D (Proposition 1).

Aq = net.Anetq;
if nargin < 2 || isempty(Dv) || ~isfield(net, 'Anetd')
    return
end
for i = 1:numel(Aq)
    Aq{i} = Aq{i} + (Dv(i) - net.Dnom(i)) * net.Anetd{i};
end
end
