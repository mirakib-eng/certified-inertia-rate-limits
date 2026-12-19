function P = params_2inv_example()
%PARAMS_2INV_EXAMPLE  The ORIGINAL example values of the two-inverter case.
%   Kept only for tests/test_model.m (checked against tools/ref_model.py).
%   The study uses params_2inv (literature values).
%
%   P = params_2inv_example()
%
%   ALL NUMBERS BELOW ARE EXAMPLE VALUES. Replace them with your final
%   Table R3 values (Dataset D2) before computing any result for the paper.
%   Per-unit values are on the common base P.base (all inverters are
%   rated P.base.Sb in this example).
%
%   Topology:  inv1 --line1-- bus3 (load) --line2-- inv2   (islanded)
%
%   About the example values: with D = 5 every frozen J in [1, 10] is
%   stable, but periodic J switching at about 10 Hz destabilises the
%   system (largest Floquet multiplier 1.24), so Phase 1 has a threat to
%   find. With D = 20 the same switching does NOT destabilise it
%   (multiplier 0.94). Your own values decide which case you are in.
%   tests/test_model.m checks the model against reference numbers
%   computed for exactly these values; it will fail once you change them,
%   which is expected.

P.name     = '2inv_example';
P.complete = true;            % false = data not filled in yet

% ---- Base values ----
P.base.Sb = 10e3;                         % VA
P.base.Vb = 400;                          % V, line-to-line rms
P.base.fb = 50;                           % Hz
P.base.wb = 2*pi*P.base.fb;               % rad/s
P.base.Zb = P.base.Vb^2 / P.base.Sb;      % ohm
P.base.Lb = P.base.Zb / P.base.wb;        % H
P.base.Cb = 1 / (P.base.Zb * P.base.wb);  % F
P.base.Vpk = P.base.Vb * sqrt(2/3);       % V, phase peak (dq base, amplitude-invariant Park)
P.base.Ipk = 2*P.base.Sb / (3*P.base.Vpk);% A, phase peak

% ---- Inverter template (per unit) ----
tpl.Jbox   = [1 10];         % permitted range of J = 2H [s]  (box C_i)
tpl.J0     = 4;              % nominal J [s]
tpl.D      = 5;              % washout damping gain [pu] (fixed in the MD)
tpl.Dmin   = 1;              % damping floor
tpl.Dbox   = [1 5];          % damping range an attacker may write
tpl.Rv     = 0;              % no virtual resistance in the example
tpl.K      = 20;             % droop gain [pu] (5 % droop), NOT remotely writable
tpl.ww     = 2;              % washout corner omega_w [rad/s]
tpl.Pref   = 0.4;            % [pu]
tpl.Qref   = 0;              % [pu]
tpl.Vref   = 1;              % [pu]
tpl.kq     = 0.05;           % Q-V droop [pu]                  -> note (1)
tpl.wf     = 2*pi*5;         % reactive-power filter [rad/s]    -> note (1)
tpl.Lf  = 0.08;  tpl.Rf  = 0.003;  tpl.Cf = 0.074;   % LC filter [pu]
tpl.kpv = 0.59;  tpl.kiv = 736;                      % voltage PI [pu]
tpl.kpc = 1.27;  tpl.kic = 14.3;                     % current PI [pu]
tpl.kffi = 1;               % output-current feed-forward in the voltage loop
tpl.kffv = 1;               % capacitor-voltage feed-forward in the current loop
tpl.fsw  = 10e3;            % switching frequency [Hz]
tpl.Td   = 1.5 / tpl.fsw;   % control + PWM delay (1.5 Tsw); Pade in the linear model
tpl.Imax = 1.2;             % current limit [pu], NOT remotely writable

P.inv  = repmat(tpl, 1, 2);
P.inv(1).Pref = 0.5;        % unequal set-points, so the angle delta_2 is not zero
P.inv(2).Pref = 0.3;
P.nInv = numel(P.inv);

% ---- Network ----
P.net.nBus   = 3;
P.net.invBus = [1 2];       % inverter i sits at bus invBus(i); inverter 1 is the angle reference
P.net.rN     = 100;         % virtual resistor [pu] at a bus with no inverter and no load
P.lines(1) = struct('from', 1, 'to', 3, 'R', 0.03, 'L', 0.15);   % [pu]
P.lines(2) = struct('from', 2, 'to', 3, 'R', 0.03, 'L', 0.15);
P.loads(1) = struct('bus', 3, 'P', 0.8, 'Q', 0.2, 'XR', 10);     % note (2)

% ---- Grid-code limits for Theorem 3 (Table 9) ----
P.gridCode.dfMax       = 0.5;    % |delta f| limit [Hz]       EXAMPLE
P.gridCode.rocofMax    = 2.0;    % RoCoF limit [Hz/s]         EXAMPLE
P.gridCode.Tw          = 0.5;    % RoCoF measurement window [s]
P.gridCode.dPmax       = 0.2;    % design load step [pu]
P.gridCode.minUsefulDP = 0.1;    % smallest dPmax counted as useful (Gate G4)
P.gridCode.stepLoad    = 1;      % which load in P.loads takes the step

% ---- Legitimate rate requirements gamma_req (Dataset D4) ----
P.gammaReq = [0.5 0.5];          % |dJ/dt| needed by legitimate schemes  EXAMPLE

% ---- Operating envelope E (Dataset D3) ----
P.envelope.P = [0.1 1.0];        % [pu]
P.envelope.Q = [-0.3 0.3];       % [pu]
P.envelope.V = [0.95 1.05];      % [pu]

% NOTES
% (1) Section 8.2 gives the frequency loop (eq. 1), the inner PI loops,
%     the LC filter and the delay, but not the reactive-power/voltage
%     loop. This model uses Q-V droop with a filtered Q (one state) and
%     the instantaneous P in eq. (1). State your choice in Table R3.
% (2) Each load is a resistor in parallel with an inductive branch
%     Rs + jX (X/Rs = XR), sized to draw P + jQ at 1 pu voltage. An ideal
%     inductor (XR = Inf) leaves an almost undamped DC mode (about 30 s
%     decay) that would make every certificate margin nearly zero.
%     A bus with neither an inverter nor a load gets the virtual
%     resistor rN, so the network has a unique state model (A7).
end
