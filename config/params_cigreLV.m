function P = params_cigreLV(nInv)
%PARAMS_CIGRELV  Islanded microgrid on the residential feeder of the CIGRE
%   European LV benchmark [46] (Section 8.8, second test system).
%
%   P = params_cigreLV()       3 grid-forming inverters (at R11, R15, R18)
%   P = params_cigreLV(4)      4 inverters (also at R16)
%   P = params_cigreLV(6)      6 inverters (R11, R13, R15, R16, R17, R18; review S16)
%   P = params_cigreLV(8)      8 inverters (also R5, R12, R14; review S16)
%
%   NETWORK (CIGRE TB 575, residential feeder, 0.4 kV, 50 Hz)
%     main path R3-R4-...-R10: UG1, 35 m each; branches: R3-R11 30 m,
%     R4-R12-R13-R14 35 m each, R14-R15 30 m, R6-R16, R9-R17, R10-R18 30 m,
%     all UG3. The stub R1-R2-R3 and the aggregate load at R1 (rest of the
%     LV network behind the transformer) are dropped: islanded feeder.
%     Cable data as reported from TB 575 in arXiv:2601.00289, Table I:
%       UG1 0.287 ohm/km, 0.5316 mH/km;  UG3 1.152 ohm/km, 1.4579 mH/km.
%     Loads [kVA, pf 0.95]: R11 15, R15 52, R16 55, R17 35, R18 47.
%   INVERTERS: same template as params_2inv ([14], [20], [P07]), each rated
%     at the base power below; Pref shares the total load equally. Each is
%     connected to its node through the interface impedance of params_2inv
%     (grid-side + tie inductor of [14], coupling inductor of [P07]).
%   STATIC CABLES: the cables are 1-10 % of the interface impedance and
%     their dynamics are far faster than the inverters, so the cable network
%     with its loads is Kron-reduced to the inverter nodes (P.net.static,
%     model/static_Z). Check with the dynamic cable model (Python, tools/):
%     slowest modes -8.07 +- 23.0j (static) vs -7.95 +- 23.0j (dynamic).
%     The EMT model (Simulink) uses the dynamic cables (P.lines, P.loads).

if nargin < 1
    nInv = 3;
end
switch nInv
    case 3
        invNodes = {'R11', 'R15', 'R18'};
    case 4
        invNodes = {'R11', 'R15', 'R16', 'R18'};
    case 6          % review item S16 (larger network)
        invNodes = {'R11', 'R13', 'R15', 'R16', 'R17', 'R18'};
    case 8          % review item S16 (larger network)
        invNodes = {'R5', 'R11', 'R12', 'R14', 'R15', 'R16', 'R17', 'R18'};
    otherwise
        error('GFM:cigre', 'params_cigreLV supports 3, 4, 6 or 8 inverters.');
end

T = params_2inv();               % inverter template, limits, envelope
P.name     = sprintf('cigreLV%d', nInv);
P.complete = true;

% ---- Base values: base power = inverter rating ----
P.base.Sb = 80e3;                % VA (3 x 80 kVA for 204 kVA of load)
P.base.Vb = 400;                 % V, line-to-line rms
P.base.fb = 50;
P.base.wb = 2*pi*P.base.fb;
P.base.Zb = P.base.Vb^2 / P.base.Sb;
P.base.Lb = P.base.Zb / P.base.wb;
P.base.Cb = 1 / (P.base.Zb * P.base.wb);
P.base.Vpk = P.base.Vb * sqrt(2/3);
P.base.Ipk = 2*P.base.Sb / (3*P.base.Vpk);

% ---- Nodes: inverter buses 1..nInv, then the CIGRE nodes ----
cig = {'R3', 'R4', 'R5', 'R6', 'R7', 'R8', 'R9', 'R10', 'R11', 'R12', 'R13', ...
       'R14', 'R15', 'R16', 'R17', 'R18'};
names = [arrayfun(@(k) sprintf('I%d', k), 1:nInv, 'UniformOutput', false), cig];
num = @(n) find(strcmp(names, n));
P.busNames = names;

% ---- Cables [from, to, length m, type] ----
ug1 = [0.287, 2*pi*50*0.5316e-3];     % ohm/km
ug3 = [1.152, 2*pi*50*1.4579e-3];
cab = {'R3','R4',35,ug1; 'R4','R5',35,ug1; 'R5','R6',35,ug1; 'R6','R7',35,ug1; ...
       'R7','R8',35,ug1; 'R8','R9',35,ug1; 'R9','R10',35,ug1; ...
       'R3','R11',30,ug3; 'R4','R12',35,ug3; 'R12','R13',35,ug3; 'R13','R14',35,ug3; ...
       'R14','R15',30,ug3; 'R6','R16',30,ug3; 'R9','R17',30,ug3; 'R10','R18',30,ug3};

lines = struct('from', {}, 'to', {}, 'R', {}, 'L', {});
Rif = T.lines(1).R;               % interface impedance of params_2inv
Lif = T.lines(1).L;
for k = 1:nInv
    lines(end+1) = struct('from', k, 'to', num(invNodes{k}), 'R', Rif, 'L', Lif); %#ok<AGROW>
end
for k = 1:size(cab, 1)
    z = cab{k, 4} * cab{k, 3} / 1000 / P.base.Zb;     % [R X] in pu
    lines(end+1) = struct('from', num(cab{k, 1}), 'to', num(cab{k, 2}), 'R', z(1), 'L', z(2)); %#ok<AGROW>
end
P.lines = lines;

% ---- Loads ----
ld = {'R11', 15; 'R15', 52; 'R16', 55; 'R17', 35; 'R18', 47};      % kVA, pf 0.95
pf = 0.95;
loads = struct('bus', {}, 'P', {}, 'Q', {}, 'XR', {});
for k = 1:size(ld, 1)
    S = ld{k, 2} * 1e3 / P.base.Sb;
    loads(end+1) = struct('bus', num(ld{k, 1}), 'P', S * pf, 'Q', S * sqrt(1 - pf^2), 'XR', 10); %#ok<AGROW>
end
P.loads = loads;

% ---- Inverters ----
tpl = T.inv(1);
tpl.Pref = sum([loads.P]) / nInv;     % equal sharing of the total load
P.inv  = repmat(tpl, 1, nInv);
P.nInv = nInv;

% ---- Network bookkeeping ----
P.net.nBus   = numel(names);
P.net.invBus = 1:nInv;
P.net.rN     = T.net.rN;
P.net.static = struct('nodes', nInv + (1:numel(cig)), ...
                      'keep', cellfun(num, invNodes));

% ---- Limits, requirements, envelope (as params_2inv) ----
P.gridCode = T.gridCode;
P.gridCode.stepLoad = 3;              % the load step is applied at R16
P.gammaReq = T.gammaReq(1) * ones(1, nInv);
P.envelope = T.envelope;
end
