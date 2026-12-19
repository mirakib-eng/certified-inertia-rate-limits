function lay = network_layout(P)
%NETWORK_LAYOUT  Subsystems, state and port indices, and interconnection.
%
%   lay = network_layout(P)
%
%   SUBSYSTEMS, in this order (A4, A5):
%     'inv'    one per inverter. Inverter 1 is the angle reference: the
%              common dq frame rotates with it, so it has no angle state.
%              u = [i_o (d,q, common frame); omega_com]
%              y = [v_c (d,q, common frame); omega]
%     'line'   one per line:        u = [v_from; v_to; omega_com],  y = i
%     'zshunt' one per bus WITHOUT an inverter: its load, or the virtual
%              resistor rN if there is no load. Feed-through:
%              u = [i_injected; omega_com],  y = v_bus
%     'yshunt' a load at a bus WITH an inverter:
%              u = [v_bus; omega_com],       y = i_load
%
%   INTERCONNECTION (Kirchhoff's laws):  u = M*y.
%   With z = [u; y] this is z = N*y with N = [M; I]; build_network gives
%   T, which orders z as w = [u_1; y_1; u_2; y_2; ...] (Theorem 2).
%
%   OUTPUT
%     lay.subs{k}     subsystem structs (kind, parameters, ix, iu, iy, names)
%     lay.nx, lay.nu, lay.ny, lay.M, lay.nInv
%     lay.iOmega(i)   state index of omega_i
%     lay.iDelta(i)   state index of delta_i (NaN for inverter 1)
%     lay.iVc(:,i)    state indices of v_c (d,q) of inverter i
%     lay.stateNames  names of all states, in order

nInv   = P.nInv;
invBus = P.net.invBus(:)';
if numel(invBus) ~= nInv || numel(unique(invBus)) ~= nInv
    error('GFM:layout', 'P.net.invBus must give one different bus for each inverter.');
end

subs = {};

% ---- Inverters ----
stNames = {'w', 'xw', 'qf', 'phid', 'phiq', 'gamd', 'gamq', ...
           'ifd', 'ifq', 'vcd', 'vcq', 'zd', 'zq'};
for i = 1:nInv
    s = struct();
    s.kind  = 'inv';
    s.name  = sprintf('inv%d', i);
    s.idx   = i;
    s.isRef = (i == 1);
    s.bus   = invBus(i);
    s.pv    = vsm_param_vector(P.inv(i));
    s.Td    = P.inv(i).Td;
    s.pade  = 1;                         % delay model: Pade order (1 or 2)
    if isfield(P.inv(i), 'padeOrder')
        s.pade = P.inv(i).padeOrder;
    end
    s.Lf    = P.inv(i).Lf;
    s.Rf    = P.inv(i).Rf;
    s.Cf    = P.inv(i).Cf;
    names = stNames;
    if s.pade == 2
        names = [names, {'wzd', 'wzq'}];
    elseif s.pade < 0
        % cascade of m = -pade second-order Pade sections of Td/m (review
        % S05: near-exact delay); section 1 uses zd, zq, wzd, wzq
        names = [names, {'wzd', 'wzq'}];
        for k = 2:-s.pade
            names = [names, strcat({'zd', 'zq', 'wzd', 'wzq'}, sprintf('_%d', k))]; %#ok<AGROW>
        end
    end
    if ~s.isRef
        names = [{'delta'}, names];
    end
    s.stateNames = strcat(s.name, '.', names);
    s.nx = numel(names);
    s.nu = 3;
    s.ny = 3;
    subs{end+1} = s; %#ok<AGROW>
end

% ---- Lines ----
% Static (Kron-reduced) cable network, if the case defines one
stNodes = [];
if isfield(P.net, 'static') && ~isempty(P.net.static)
    stNodes = P.net.static.nodes(:)';
end

for l = 1:numel(P.lines)
    if any(stNodes == P.lines(l).from) && any(stNodes == P.lines(l).to)
        continue                    % cable inside the static network
    end
    s = struct();
    s.kind = 'line';
    s.name = sprintf('line%d', l);
    s.idx  = l;
    s.from = P.lines(l).from;
    s.to   = P.lines(l).to;
    s.R    = P.lines(l).R;
    s.L    = P.lines(l).L;
    s.stateNames = strcat(s.name, '.', {'id', 'iq'});
    s.nx = 2;
    s.nu = 5;
    s.ny = 2;
    subs{end+1} = s; %#ok<AGROW>
end

% ---- Shunts (loads and virtual resistors) ----
if ~isempty(stNodes)
    s = struct();
    s.kind  = 'znet';
    s.name  = 'cables';
    s.idx   = 0;
    s.buses = P.net.static.keep(:)';
    s.Zr    = static_Z(P, P.net.static);
    s.stateNames = {};
    s.nx = 0;
    s.nu = 2 * numel(s.buses) + 1;
    s.ny = 2 * numel(s.buses);
    subs{end+1} = s;
end

loadBus = [];
if ~isempty(P.loads)
    loadBus = [P.loads.bus];
end
for b = 1:P.net.nBus
    if any(stNodes == b)
        continue                    % part of the static network
    end
    li = find(loadBus == b);
    isInvBus = any(invBus == b);
    if numel(li) > 1
        error('GFM:layout', 'Bus %d has more than one load; merge them into one.', b);
    end
    s = struct();
    s.name = sprintf('bus%d', b);
    s.idx  = b;
    s.bus  = b;
    if ~isempty(li)
        [s.R, s.Rs, s.L] = load_branches(P.loads(li));
        hasL = P.loads(li).Q > 0;
    elseif ~isInvBus
        s.R  = P.net.rN;
        s.Rs = 0;
        s.L  = Inf;
        hasL = false;
    else
        continue
    end
    if isInvBus
        s.kind = 'yshunt';
    else
        s.kind = 'zshunt';
    end
    if hasL
        s.stateNames = strcat(s.name, '.', {'iLd', 'iLq'});
    else
        s.stateNames = {};
    end
    s.nx = 2*hasL;
    s.nu = 3;
    s.ny = 2;
    subs{end+1} = s; %#ok<AGROW>
end

% ---- Index ranges ----
xo = 0;  uo = 0;  yo = 0;
for k = 1:numel(subs)
    subs{k}.ix = xo + (1:subs{k}.nx);  xo = xo + subs{k}.nx;
    subs{k}.iu = uo + (1:subs{k}.nu);  uo = uo + subs{k}.nu;
    subs{k}.iy = yo + (1:subs{k}.ny);  yo = yo + subs{k}.ny;
end
nu = uo;
ny = yo;

% ---- Which output gives the voltage of each bus ----
busV = nan(2, P.net.nBus);
for k = 1:numel(subs)
    if any(strcmp(subs{k}.kind, {'inv', 'zshunt'}))
        busV(:, subs{k}.bus) = subs{k}.iy(1:2)';
    end
    if strcmp(subs{k}.kind, 'znet')
        for j = 1:numel(subs{k}.buses)
            busV(:, subs{k}.buses(j)) = subs{k}.iy(2*j-1:2*j)';
        end
    end
end
if ~isempty(stNodes)
    inner = setdiff(stNodes, P.net.static.keep);
else
    inner = [];
end
chk = busV;
chk(:, inner) = 0;              % their voltages are eliminated (Kron reduction)
if any(isnan(chk(:)))
    error('GFM:layout', 'Bus %d has no voltage source (no inverter and no shunt).', ...
          find(any(isnan(chk), 1), 1));
end

% ---- Interconnection u = M*y ----
M    = zeros(nu, ny);
I2   = eye(2);
wcom = subs{1}.iy(3);                       % omega of inverter 1
kinds   = cellfun(@(s) s.kind, subs, 'UniformOutput', false);
lineIdx = find(strcmp(kinds, 'line'));
for k = 1:numel(subs)
    s = subs{k};
    switch s.kind
        case 'inv'          % i_o = lines leaving the bus + load at the bus
            for m = lineIdx
                ln = subs{m};
                if ln.from == s.bus
                    M(s.iu(1:2), ln.iy) = M(s.iu(1:2), ln.iy) + I2;
                end
                if ln.to == s.bus
                    M(s.iu(1:2), ln.iy) = M(s.iu(1:2), ln.iy) - I2;
                end
            end
            for m = 1:numel(subs)
                if strcmp(subs{m}.kind, 'yshunt') && subs{m}.bus == s.bus
                    M(s.iu(1:2), subs{m}.iy) = M(s.iu(1:2), subs{m}.iy) + I2;
                end
            end
            M(s.iu(3), wcom) = 1;
        case 'line'         % end voltages
            M(s.iu(1:2), busV(:, s.from)) = M(s.iu(1:2), busV(:, s.from)) + I2;
            M(s.iu(3:4), busV(:, s.to))   = M(s.iu(3:4), busV(:, s.to))   + I2;
            M(s.iu(5), wcom) = 1;
        case 'zshunt'       % current injected into the bus by the lines
            for m = lineIdx
                ln = subs{m};
                if ln.to == s.bus
                    M(s.iu(1:2), ln.iy) = M(s.iu(1:2), ln.iy) + I2;
                end
                if ln.from == s.bus
                    M(s.iu(1:2), ln.iy) = M(s.iu(1:2), ln.iy) - I2;
                end
            end
            M(s.iu(3), wcom) = 1;
        case 'yshunt'       % bus voltage = inverter capacitor voltage
            M(s.iu(1:2), busV(:, s.bus)) = M(s.iu(1:2), busV(:, s.bus)) + I2;
            M(s.iu(3), wcom) = 1;
        case 'znet'         % currents injected into each port by the interface lines
            for j = 1:numel(s.buses)
                rows = s.iu(2*j-1:2*j);
                for m = lineIdx
                    ln = subs{m};
                    if ln.to == s.buses(j)
                        M(rows, ln.iy) = M(rows, ln.iy) + I2;
                    end
                    if ln.from == s.buses(j)
                        M(rows, ln.iy) = M(rows, ln.iy) - I2;
                    end
                end
            end
            M(s.iu(end), wcom) = 1;
    end
end

% ---- Output ----
lay.subs = subs;
lay.nx   = xo;
lay.nu   = nu;
lay.ny   = ny;
lay.M    = M;
lay.nInv = nInv;
lay.busV = busV;
lay.stateNames = {};
for k = 1:numel(subs)
    lay.stateNames = [lay.stateNames, subs{k}.stateNames];
end
lay.iOmega = zeros(1, nInv);
lay.iDelta = nan(1, nInv);
lay.iVc    = zeros(2, nInv);
for i = 1:nInv
    s = subs{i};
    o = double(~s.isRef);
    lay.iOmega(i) = s.ix(1 + o);
    if ~s.isRef
        lay.iDelta(i) = s.ix(1);
    end
    lay.iVc(:, i) = s.ix([10 11] + o)';
end
end
