function S = state_scaling(A)
%STATE_SCALING  Diagonal state scaling that balances A (better-conditioned LMIs).
%
%   S = state_scaling(A)    x = S*z,  A_z = S\A*S
%
%   Certificates are computed in z coordinates and converted back:
%   P_x = S^-T P_z S^-1. Returns [] for a subsystem without states.

if isempty(A)
    S = [];
    return
end
[S, ~] = balance(A, 'noperm');
S = diag(diag(S));
end
