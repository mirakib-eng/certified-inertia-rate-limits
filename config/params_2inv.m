function P = params_2inv()
%PARAMS_2INV  Two-inverter test system with parameters from the literature
%   (Section 8.8, first test system; Table R3, Dataset D2).
%
%   P = params_2inv()
%
%   SOURCES (state these in Table R3)
%     [14]  Ashraf et al., IEEE TPEL 2026 (two VSG inverters, 50 Hz):
%           line = grid-side + tie inductor, virtual resistance Rv,
%           switching frequency, current limit, |delta f| limit, Pref,
%           low end of the inertia range (H = 0.1 s) and the damping
%           attack (H and D reduced by 90 %).
%     [20]  Liu, Miura, Ise, IEEE TPEL 2016: K = 20 pu (5 % droop),
%           D = 17 pu, high end of the inertia range (H = 4 s).
%     [P07] Pogaku, Prodanovic, Green, IEEE TPEL 2007 (Table I, 10 kVA,
%           381 V, 50 Hz): LC filter, coupling inductor, voltage and
%           current PI gains, output-current feed-forward F = 0.75,
%           Q droop nq; no capacitor-voltage feed-forward; low power-filter
%           cut-off (value chosen: 5 Hz).
%   Per-unit values are transferred from each paper's own base to the
%   common base below (10 kVA, 381 V, 50 Hz = the base of [P07]).
%
%   Topology:  inv1 --line1-- bus3 (load) --line2-- inv2   (islanded)
%
%   Python pre-check of these values (linear model): every frozen
%   (J, D) in the box is stable, also with lines x0.7; J switching alone
%   does not destabilise the system at D = 17 (Floquet 0.97), but with
%   the damping lowered to 1.7 it does (1.05; 1.43 with lines x0.7).

P.name     = '2inv';
P.complete = true;

% ---- Base values (= [P07]) ----
P.base.Sb = 10e3;                         % VA
P.base.Vb = 381;                          % V, line-to-line rms (220 V phase)
P.base.fb = 50;                           % Hz
P.base.wb = 2*pi*P.base.fb;               % rad/s
P.base.Zb = P.base.Vb^2 / P.base.Sb;      % ohm
P.base.Lb = P.base.Zb / P.base.wb;        % H
P.base.Cb = 1 / (P.base.Zb * P.base.wb);  % F
P.base.Vpk = P.base.Vb * sqrt(2/3);       % V, phase peak (dq base, amplitude-invariant Park)
P.base.Ipk = 2*P.base.Sb / (3*P.base.Vpk);% A, phase peak

% ---- Inverter template (per unit) ----
tpl.Jbox   = [0.2 8];        % J = 2H [s]: H = 0.1 s [14] ... H = 4 s [20]
tpl.J0     = 2;              % nominal J [s] (H = 1 s)
tpl.D      = 17;             % nominal damping [pu] [20]
tpl.Dmin   = 1.7;            % damping after a 90 % reduction [14]
tpl.Dbox   = [1.7 17];       % damping range an attacker may write [14]
tpl.K      = 20;             % droop gain [pu] (5 % droop) [20]
tpl.ww     = 2;              % washout corner omega_w [rad/s] (this work)
tpl.Pref   = 0.5;            % [pu] [14]
tpl.Qref   = 0;              % [pu]
tpl.Vref   = 1;              % [pu]
tpl.kq     = 0.0341;         % Q-V droop nq = 1.3e-3 V/var [P07]
tpl.wf     = 2*pi*5;         % power filter: low cut-off [P07]
tpl.Lf  = 0.02922;  tpl.Rf  = 0.006889;  tpl.Cf = 0.2280;   % 1.35 mH, 0.1 ohm, 50 uF [P07]
tpl.kpv = 0.7258;   tpl.kiv = 5661;                         % Kpv 0.05 S, Kiv 390 S/s [P07]
tpl.kpc = 0.7233;   tpl.kic = 1102;                         % Kpc 10.5 ohm, Kic 16e3 ohm/s [P07]
tpl.kffi = 0.75;            % output-current feed-forward F [P07]
tpl.kffv = 0;               % no capacitor-voltage feed-forward [P07]
tpl.Rv   = 0.01653;         % virtual resistance 0.1 ohm [14]
tpl.fsw  = 10e3;            % switching frequency [Hz] [14]
tpl.Td   = 1 / tpl.fsw;     % control + PWM delay: one switching period
tpl.padeOrder = 2;          % second-order Pade of Td in the MATLAB model
% Td = 1.5/fsw made the current loop of these gains UNSTABLE in the EMT
% model (exact delay; stable up to ~1.25/fsw); the first-order Pade had
% hidden it (fast mode damping 0.06). With Td = 1/fsw and the second-order
% Pade the fast modes have damping 0.25 (2-inv and CIGRE cases, Python check).
tpl.Imax = 1.2;             % current limit [pu] [14]

P.inv  = repmat(tpl, 1, 2);
P.nInv = numel(P.inv);

% ---- Network ----
% line = coupling inductor of [P07] (0.35 mH, 0.03 ohm) + grid-side and tie
% inductors of [14] (1.6 + 1.0 mH, 0.05 + 0.10 ohm)
Rl = 0.02479 + 0.002067;
Ll = 0.13501 + 0.007575;
P.net.nBus   = 3;
P.net.invBus = [1 2];       % inverter i sits at bus invBus(i); inverter 1 is the angle reference
P.net.rN     = 100;         % virtual resistor [pu] at a bus with no inverter and no load
P.lines(1) = struct('from', 1, 'to', 3, 'R', Rl, 'L', Ll);   % [pu]
P.lines(2) = struct('from', 2, 'to', 3, 'R', Rl, 'L', Ll);
P.loads(1) = struct('bus', 3, 'P', 1.0, 'Q', 0.2, 'XR', 10);  % both inverters at Pref [14]

% ---- Grid-code limits for Theorem 3 (Table 9) ----
P.gridCode.dfMax       = 0.5;    % |delta f| limit [Hz] [14]
P.gridCode.rocofMax    = 2.0;    % RoCoF limit [Hz/s]
P.gridCode.Tw          = 0.5;    % RoCoF measurement window [s]
P.gridCode.dPmax       = 0.2;    % design load step [pu]
P.gridCode.minUsefulDP = 0.05;   % smallest dPmax counted as useful (Gate G4); agreed with supervisor
P.gridCode.stepLoad    = 1;      % which load in P.loads takes the step

% ---- Legitimate rate requirements gamma_req (Dataset D4) ----
% Legitimate J changes are assumed to be SLOW supervisory re-scheduling
% (decision with supervisor, option A). Fast adaptive-inertia schemes need
% far more: bang-bang alternating inertia [6] (J ratio 6, four switchings
% per oscillation, 2.5-5.7 Hz here) needs ~70 s/s (ramp over a quarter
% cycle) to ~700 s/s, i.e. MORE than the critical attack rate (57.6 s/s,
% phase 1); MPC re-scheduling every 10 ms [7] has no rate constraint
% (~10 s/s, rough estimate). Rate screening cannot tell such schemes from
% attacks: they need authentication, or a ramped version. A relative-rate
% limit on d(1/J)/dt with a tighter Corollary 2 is left as future work.
P.gammaReq = [0.5 0.5];          % |dJ/dt| of legitimate supervisory re-scheduling [s/s]

% ---- Operating envelope E (Dataset D3) ----
P.envelope.P = [0.1 1.0];        % [pu]
P.envelope.Q = [-0.3 0.3];       % [pu]
P.envelope.V = [0.95 1.05];      % [pu]
end
