function [dxs, vmref] = vsm_control(xs, vc, iff, io, q, D, pv) %#codegen
%VSM_CONTROL  VSM control law of one inverter, in its own dq frame.
%   The SAME function is used by the MATLAB model (subsystem_rhs) and by
%   the Simulink EMT model (MATLAB Function block), so both always run
%   identical control code.
%
%   [dxs, vmref] = vsm_control(xs, vc, iff, io, q, D, pv)
%
%   xs   controller states [omega; x_w; q_f; phi_d; phi_q; gam_d; gam_q]
%   vc   capacitor voltage (d,q)          [pu]
%   iff  filter (inverter-side) current   [pu]
%   io   output current into the network [pu]
%   q    1/J  [1/s]   (J = 2H, the remotely writable inertia)
%   D    washout damping gain [pu]
%   pv   parameter vector, see vsm_param_vector
%
%   dxs    time derivatives of xs
%   vmref  modulation voltage reference (d,q) before the delay [pu]
%
%   EQUATIONS (Section 8.2; per unit, time in s)
%     omega_dot = q*(Pref - p - K*(omega - 1) - D*(omega - x_w))      eq. (1)
%     x_w_dot   = ww*(omega - x_w)                                    washout
%     q_f_dot   = wf*(q_meas - q_f)                                   Q filter
%     v*        = [Vref - kq*(q_f - Qref); 0]                         Q-V droop
%     phi_dot   = v* - vc                                             voltage PI
%     i*        = kpv*(v* - vc) + kiv*phi + kffi*io + omega*Cf*J2*vc
%     (optional, review S03: |i*| <= Imax with back-calculation anti-windup)
%     gam_dot   = i* - iff                                            current PI
%     vmref     = kpc*(i* - iff) + kic*gam + kffv*vc + omega*Lf*J2*iff
%   with J2*x = [-x_q; x_d], p = vc'*io, q_meas = vc_q*io_d - vc_d*io_q.

Pref = pv(1);  Qref = pv(2);  Vref = pv(3);  K   = pv(4);  kq  = pv(5);
wf   = pv(6);  ww   = pv(7);  kpv  = pv(8);  kiv = pv(9);  kpc = pv(10);
kic  = pv(11); Cf   = pv(12); Lf   = pv(13); kffi = pv(14); kffv = pv(15);
Rv = 0;
if numel(pv) >= 16
    Rv = pv(16);                % virtual resistance ([14]): v* = v_droop - Rv*io
end

w   = xs(1);
xw  = xs(2);
qf  = xs(3);
phi = [xs(4); xs(5)];
gam = [xs(6); xs(7)];
vc  = [vc(1); vc(2)];
iff = [iff(1); iff(2)];
io  = [io(1); io(2)];

p     = vc(1)*io(1) + vc(2)*io(2);
qmeas = vc(2)*io(1) - vc(1)*io(2);

vstar = [Vref - kq*(qf - Qref); 0] - Rv*io;
dphi  = vstar - vc;
iref  = kpv*dphi + kiv*phi + kffi*io + w*Cf*[-vc(2); vc(1)];
if numel(pv) >= 18 && pv(17) > 0
    % Review S03: circular limit |i*| <= Imax on the current reference, and
    % back-calculation anti-windup on the voltage-PI integrator:
    %   phi_dot = (v* - vc) + (i*_sat - i*) / (kiv * Tt)
    Imax = pv(17);
    Tt   = pv(18);
    mag  = sqrt(iref(1)^2 + iref(2)^2);
    if mag > Imax
        isat = iref * (Imax / mag);
        dphi = dphi + (isat - iref) / (kiv * Tt);
        iref = isat;
    end
end
dgam  = iref - iff;
vmref = kpc*dgam + kic*gam + kffv*vc + w*Lf*[-iff(2); iff(1)];

dw  = q*(Pref - p - K*(w - 1) - D*(w - xw));
dxw = ww*(w - xw);
dqf = wf*(qmeas - qf);

dxs = [dw; dxw; dqf; dphi; dgam];
end
