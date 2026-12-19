function Zr = static_Z(P, st)
%STATIC_Z  Kron-reduced impedance of a static (algebraic) cable network.
%
%   Zr = static_Z(P, st)
%
%   st.nodes  buses that belong to the static network (cables + loads)
%   st.keep   buses of st.nodes where interface lines attach (kept ports)
%
%   Every line with both ends in st.nodes is a cable; every load at one of
%   these buses is part of the network. The nodal admittance matrix at
%   nominal frequency (X = L in pu) is reduced to the kept buses
%   (Y_red = Y_KK - Y_KE Y_EE^-1 Y_EK) and inverted, so that
%       v_keep = Z i_injected        (dq, real 2x2-block form Zr)
%   Valid when the cables are short: their own dynamics are much faster
%   than the inverter dynamics (checked against the dynamic cable model,
%   tools/ref_model.py). Loads use the same R || (Rs + jX) branches as the
%   dynamic model (load_branches).

nodes = st.nodes(:)';
keep  = st.keep(:)';
nN = numel(nodes);
pos = zeros(1, max(nodes));
pos(nodes) = 1:nN;
Y = complex(zeros(nN));
for l = 1:numel(P.lines)
    a = P.lines(l).from;
    b = P.lines(l).to;
    if any(nodes == a) && any(nodes == b)
        y = 1 / (P.lines(l).R + 1i * P.lines(l).L);
        ia = pos(a);
        ib = pos(b);
        Y(ia, ia) = Y(ia, ia) + y;
        Y(ib, ib) = Y(ib, ib) + y;
        Y(ia, ib) = Y(ia, ib) - y;
        Y(ib, ia) = Y(ib, ia) - y;
    end
end
for k = 1:numel(P.loads)
    b = P.loads(k).bus;
    if any(nodes == b)
        [Rp, Rs, L] = load_branches(P.loads(k));
        y = 1 / Rp;
        if P.loads(k).Q > 0
            y = y + 1 / (Rs + 1i * L);
        end
        Y(pos(b), pos(b)) = Y(pos(b), pos(b)) + y;
    end
end
K = pos(keep);
E = setdiff(1:nN, K);
Yr = Y(K, K) - Y(K, E) * (Y(E, E) \ Y(E, K));
Z  = inv(Yr);
nk = numel(K);
Zr = zeros(2 * nk);
for a = 1:nk
    for b = 1:nk
        z = Z(a, b);
        Zr(2*a-1:2*a, 2*b-1:2*b) = [real(z), -imag(z); imag(z), real(z)];
    end
end
end
