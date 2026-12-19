function Dv = d_vertices(cfg, P)
%D_VERTICES  Damping values the certificates must cover (threat model).
%
%   Dv = d_vertices(cfg, P)     rows = damping vectors (1 x nInv each)
%
%   cfg.attack.tamperD = true: the attacker may write any damping
%   D_i in [Dmin_i, Dmax_i] (P.inv(i).Dbox), switching arbitrarily fast,
%   as in the parameter-tampering case of [14] (H and D reduced by 90 %).
%   A is affine in D for fixed J, so every certificate condition that is
%   affine in A only needs the 2^nInv corners of the damping box; the
%   storage P(J) does not depend on D (D may switch arbitrarily).
%   cfg.attack.tamperD = false: D stays at its nominal value.

nInv = P.nInv;
if ~cfg.attack.tamperD
    Dv = [P.inv.D];
    return
end
Db = vertcat(P.inv.Dbox);
Dv = zeros(2^nInv, nInv);
for r = 0:2^nInv - 1
    for i = 1:nInv
        Dv(r + 1, i) = Db(i, 1 + (bitand(r, 2^(i - 1)) > 0));
    end
end
Dv = unique(Dv, 'rows', 'stable');
end
