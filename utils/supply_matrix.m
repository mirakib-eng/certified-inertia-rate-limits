function Pi = supply_matrix(kind, mu, nu)
%SUPPLY_MATRIX  Supply-rate matrix of one subsystem, s = [u; y]' * Pi * [u; y].
%
%   Pi = supply_matrix(kind, mu, nu)      mu, nu: numbers or sdpvars
%
%   Power-balance supply rates: s = (incremental power flowing INTO the
%   subsystem) + mu*|omega_com|^2 - nu*|omega|^2. With these, the sum over
%   the network is zero by Tellegen's theorem, so the coupling condition
%   (4) reduces to the frequency budget  nu_1 >= sum of all mu.
%
%   kind      u                       y          power into subsystem
%   'inv'     [i_o(2); omega_com]     [v_c; w]   -v_c' i_o   (+mu, -nu)
%   'line'    [v_f(2); v_t(2); w_c]   i          (v_f - v_t)' i   (+mu)
%   'zshunt'  [i_inj(2); w_c]         v_b        v_b' i_inj   (+mu)
%   'yshunt'  [v_b(2); w_c]           i_load     v_b' i_load  (+mu)
%   'swing'   u (power)               omega      u*omega (Kasis check)

switch kind
    case 'inv'
        E = zeros(6);
        E(1, 4) = -0.5;  E(2, 5) = -0.5;
        E = E + E';
        Emu = zeros(6);  Emu(3, 3) = 1;
        Enu = zeros(6);  Enu(6, 6) = 1;
        Pi = E + mu * Emu - nu * Enu;
    case 'line'
        E = zeros(7);
        E(1, 6) = 0.5;  E(2, 7) = 0.5;  E(3, 6) = -0.5;  E(4, 7) = -0.5;
        E = E + E';
        Emu = zeros(7);  Emu(5, 5) = 1;
        Pi = E + mu * Emu;
    case {'zshunt', 'yshunt'}
        E = zeros(5);
        E(1, 4) = 0.5;  E(2, 5) = 0.5;
        E = E + E';
        Emu = zeros(5);  Emu(3, 3) = 1;
        Pi = E + mu * Emu;
    case 'swing'
        Pi = [0 0.5; 0.5 0];
    otherwise
        error('GFM:supply', 'Unknown subsystem kind "%s".', kind);
end
end
