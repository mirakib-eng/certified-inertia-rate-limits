function mdl = vsm_lin(s, x0, u0, D, base)
%VSM_LIN  Linear port model of one VSM inverter (eq. 1 and eq. 2; Sec. 8.2).
%
%   mdl = vsm_lin(s, x0, u0, D, base)
%
%   s       inverter subsystem from network_layout
%   x0, u0  its states and port inputs at the operating point
%   D       washout damping gain;  base  P.base
%
%   Linearised around (x0, u0) with the scheduling variable q = 1/J:
%       xi_dot = A(q) xi + B(q) u,   y = C xi + D u
%   q appears only in the omega equation (omega_dot = q*h), so
%       A(q) = A0 + q*Aq,   B(q) = B0 + q*Bq
%   B depends on q because the output current u enters P in eq. (1);
%   so L_B in Corollary 2 is NOT zero. C and D do not depend on q.
%
%   STATES (13 for inverter 1, 14 otherwise; 2 more with a second-order
%   Pade of the delay), all in the own dq frame:
%     [delta]  omega  x_w  q_f  phi_d phi_q  gam_d gam_q  i_f(d,q)  v_c(d,q)  z(d,q)  [w_z(d,q)]
%   PORT (A4, A5), in the common frame:
%     u = [i_o (d,q); omega_com],   y = [v_c (d,q); omega]
%
%   OUTPUT
%     mdl.A0, mdl.Aq, mdl.B0, mdl.Bq, mdl.C, mdl.D
%     mdl.nx, mdl.stateNames, mdl.iOmega
%     mdl.H.df       delta f [Hz] = H.df * xi                     (Theorem 3)
%     mdl.H.rocofX,  mdl.H.rocofU
%                    RoCoF [Hz/s] = (H.rocofX*xi + H.rocofU*u) / J (Theorem 3)
%     mdl.x0, mdl.u0 operating point

wb = base.wb;
[A0, B0, C, Dm] = port_jacobian(s, x0, u0, [0, D], wb);
[A1, B1]        = port_jacobian(s, x0, u0, [1, D], wb);

mdl.name = s.name;
mdl.A0 = A0;
mdl.Aq = A1 - A0;
mdl.B0 = B0;
mdl.Bq = B1 - B0;
mdl.C  = C;
mdl.D  = Dm;
mdl.nx = s.nx;
mdl.stateNames = s.stateNames;
mdl.iOmega = 1 + double(~s.isRef);
mdl.H.df = zeros(1, s.nx);
mdl.H.df(mdl.iOmega) = base.fb;
mdl.H.rocofX = base.fb * mdl.Aq(mdl.iOmega, :);
mdl.H.rocofU = base.fb * mdl.Bq(mdl.iOmega, :);
mdl.x0 = x0(:);
mdl.u0 = u0(:);
end
