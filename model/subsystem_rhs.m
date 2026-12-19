function [dx, y] = subsystem_rhs(s, x, u, cs, wb)
%SUBSYSTEM_RHS  Nonlinear equations of one subsystem (per unit, time in s).
%
%   [dx, y] = subsystem_rhs(s, x, u, cs, wb)
%
%   s    subsystem struct from network_layout
%   x    its states, u its port inputs (see network_layout)
%   cs   [q D] for an inverter (q = 1/J), ignored otherwise
%   wb   base angular frequency [rad/s]
%   dx   state derivatives, y port outputs
%
%   All dq quantities of lines and shunts are in the common frame, which
%   rotates at omega_com (= omega of inverter 1). J2*x = [-x_q; x_d].

x = x(:);
u = u(:);
switch s.kind
    case 'inv'
        [dx, y] = inverter(s, x, u, cs, wb);

    case 'line'     % (L/wb) di/dt = v_from - v_to - R i - omega_com L J2 i
        i    = x;
        wcom = u(5);
        dx = (wb/s.L) * (u(1:2) - u(3:4) - s.R*i - wcom*s.L*[-i(2); i(1)]);
        y  = i;

    case 'zshunt'   % v_bus = Rp (i_injected - i_L)
        wcom = u(3);
        if s.nx > 0
            iL = x;
        else
            iL = [0; 0];
        end
        y = s.R * (u(1:2) - iL);
        if s.nx > 0
            dx = (wb/s.L) * (y - s.Rs*iL - wcom*s.L*[-iL(2); iL(1)]);
        else
            dx = zeros(0, 1);
        end

    case 'yshunt'   % i_load = v_bus / Rp + i_L
        vb   = u(1:2);
        wcom = u(3);
        if s.nx > 0
            iL = x;
        else
            iL = [0; 0];
        end
        y = vb / s.R + iL;
        if s.nx > 0
            dx = (wb/s.L) * (vb - s.Rs*iL - wcom*s.L*[-iL(2); iL(1)]);
        else
            dx = zeros(0, 1);
        end

    case 'znet'     % static cable network: v_ports = Z i_injected (Kron-reduced, static_Z)
        dx = zeros(0, 1);
        y  = s.Zr * u(1:end-1);

    otherwise
        error('GFM:subsystem', 'Unknown subsystem kind "%s".', s.kind);
end
end

% -------------------------------------------------------------------------
function [dx, y] = inverter(s, x, u, cs, wb)
% States: [delta (not inverter 1); omega x_w q_f phi_d phi_q gam_d gam_q;
%          i_f (d,q); v_c (d,q); delay states z (d,q) (and w_z (d,q) for a
%          second-order Pade)], all in the own frame except delta = theta_i - theta_1.
if s.isRef
    d  = 0;
    xs = x(1:7);
    r  = x(8:end);
else
    d  = x(1);
    xs = x(2:8);
    r  = x(9:end);
end
iff = r(1:2);
vc  = r(3:4);
z   = r(5:6);

Rd = [cos(d), -sin(d); sin(d), cos(d)];   % own frame -> common frame
io = Rd.' * u(1:2);                       % output current in the own frame
w  = xs(1);
if s.isRef
    wcom = w;
else
    wcom = u(3);
end

[dxs, vmref] = vsm_control(xs, vc, iff, io, cs(1), cs(2), s.pv);

% Pade approximation of the control + PWM delay Td, per axis
pade = 1;
if isfield(s, 'pade')
    pade = s.pade;
end
if pade < 0
    % cascade of m second-order Pade sections, each of Td/m (near-exact
    % delay for the delay-sensitivity study, review S05). States per
    % section k: z_k (d,q), w_k (d,q); layout [z1 w1 z2 w2 ...] after v_c
    m  = -pade;
    Th = s.Td / m;
    zw = reshape(r(5:4 + 4*m), 4, m);
    dzw = zeros(4, m);
    uk = vmref;
    for k = 1:m
        zk = zw(1:2, k);
        wk = zw(3:4, k);
        dzw(:, k) = [(2/Th) * wk; (6/Th) * (uk - zk - wk)];
        uk = uk - 2*wk;
    end
    dz = dzw(:);
    vm = uk;
elseif pade == 2
    % second order, (1 - sT/2 + s^2T^2/12)/(1 + sT/2 + s^2T^2/12):
    % z -> vmref and w_z -> 0 in steady state; phase error < 1 deg up to
    % w*Td = 1 (first order: 4 deg; it hid a current-loop instability at
    % Td = 1.5/fsw that the EMT model, with an exact delay, shows)
    wz = r(7:8);
    dz = [(2/s.Td) * wz; (6/s.Td) * (vmref - z - wz)];
    vm = vmref - 2*wz;
else
    dz = (2/s.Td) * (vmref - z);
    vm = 2*z - vmref;
end

% LC filter in the own frame (rotating at omega)
dif = (wb/s.Lf) * (vm - vc - s.Rf*iff - w*s.Lf*[-iff(2); iff(1)]);
dvc = (wb/s.Cf) * (iff - io - w*s.Cf*[-vc(2); vc(1)]);

if s.isRef
    dx = [dxs; dif; dvc; dz];
else
    dx = [wb*(w - wcom); dxs; dif; dvc; dz];
end
y = [Rd*vc; w];
end
