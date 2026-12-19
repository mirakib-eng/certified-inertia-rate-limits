function A = network_jacobian(P, lay, x0, c)
%NETWORK_JACOBIAN  Jacobian of the full nonlinear model at x0 (central differences).
%
%   A = network_jacobian(P, lay, x0, c)     c is nInv x 2 [J D]

x0 = x0(:);
n  = numel(x0);
A  = zeros(n);
for k = 1:n
    h = 1e-6 * max(1, abs(x0(k)));
    e = zeros(n, 1);
    e(k) = h;
    A(:, k) = (vsm_nonlinear(0, x0 + e, c, P, lay) - vsm_nonlinear(0, x0 - e, c, P, lay)) / (2*h);
end
end
