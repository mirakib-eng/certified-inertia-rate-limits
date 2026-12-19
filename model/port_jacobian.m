function [A, B, C, D] = port_jacobian(s, x0, u0, cs, wb)
%PORT_JACOBIAN  Linear port model of one subsystem by central differences.
%
%   [A, B, C, D] = port_jacobian(s, x0, u0, cs, wb)
%
%   dx = A*dxi + B*du,  dy = C*dxi + D*du  around (x0, u0), with cs = [q D]
%   for an inverter ([] otherwise). See subsystem_rhs.

x0 = x0(:);
u0 = u0(:);
[A, C] = jac2(@(x) subsystem_rhs(s, x, u0, cs, wb), x0);
[B, D] = jac2(@(u) subsystem_rhs(s, x0, u, cs, wb), u0);
end

function [Jf, Jg] = jac2(fun, z0)
% Central-difference Jacobians of both outputs of fun.
n = numel(z0);
[f0, g0] = fun(z0);
Jf = zeros(numel(f0), n);
Jg = zeros(numel(g0), n);
for k = 1:n
    h = 1e-6 * max(1, abs(z0(k)));
    e = zeros(n, 1);
    e(k) = h;
    [fp, gp] = fun(z0 + e);
    [fm, gm] = fun(z0 - e);
    Jf(:, k) = (fp - fm) / (2*h);
    Jg(:, k) = (gp - gm) / (2*h);
end
end
