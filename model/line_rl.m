function lin = line_rl(s, x0, u0, wb)
%LINE_RL  Linear port model of one RL line (A5; Section 8.6).
%
%   lin = line_rl(s, x0, u0, wb)
%
%   (L/wb) di/dt = v_from - v_to - R i - omega_com L J2 i,  J2 = [0 -1; 1 0]
%   PORT  u = [v_from; v_to; omega_com] (common frame),  y = i
%   With storage S = (L/(2 wb)) |i|^2 the dq term is skew-symmetric, so
%   S_dot = (v_from - v_to)' i - R |i|^2 + (omega_com term): the line is
%   strictly dissipative in its voltage-current port with margin R.
%
%   OUTPUT  lin.A, lin.B, lin.C, lin.D, lin.nx, lin.stateNames
%           lin.Pstore  storage matrix L/(2 wb) * I
%           lin.delta   dissipation margin R

[lin.A, lin.B, lin.C, lin.D] = port_jacobian(s, x0, u0, [], wb);
lin.name       = s.name;
lin.nx         = s.nx;
lin.stateNames = s.stateNames;
lin.Pstore     = (s.L / (2*wb)) * eye(2);
lin.delta      = s.R;
lin.x0 = x0(:);
lin.u0 = u0(:);
end
