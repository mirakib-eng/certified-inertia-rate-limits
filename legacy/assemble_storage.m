function Pn = assemble_storage(C, nx, J)
%ASSEMBLE_STORAGE  Network storage V = sum_s xi_s' P_s xi_s as one matrix.
%
%   Pn = assemble_storage(C, nx, J)   C from subsystem_certs, J = 1 x nInv
%   Block diagonal, physical coordinates; inverter blocks P0 + J_i*P1.

Pn = zeros(nx);
inv = 0;
for k = 1:numel(C)
    c = C{k};
    if isempty(c.ix)
        continue
    end
    if c.isInv
        inv = inv + 1;
        Pk = c.P0 + J(inv) * c.P1;
    else
        Pk = c.P;
    end
    Pn(c.ix, c.ix) = Pk;
end
end
