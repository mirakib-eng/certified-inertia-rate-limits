function [y, u] = network_signals(lay, x, c, wb)
%NETWORK_SIGNALS  All port outputs y and inputs u = M*y for state x.
%
%   [y, u] = network_signals(lay, x, c, wb)     c is nInv x 2 [J D]
%
%   Two passes are exact: inverter and line outputs depend only on their
%   states, and shunt inputs depend only on inverter and line outputs.

y = zeros(lay.ny, 1);
u = zeros(lay.nu, 1);
for pass = 1:2
    for k = 1:numel(lay.subs)
        s = lay.subs{k};
        [~, ys] = subsystem_rhs(s, x(s.ix), u(s.iu), subsystem_c(s, c), wb);
        y(s.iy) = ys;
    end
    u = lay.M * y;
end
end
